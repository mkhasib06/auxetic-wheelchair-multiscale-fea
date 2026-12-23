# -*- coding: utf-8 -*-
"""
Phase 2 - Script 1: Ansys Mechanical IronPython Meshing, Named Selections & QA Export
=====================================================================================
Executed inside each Static Structural system by phase2_mesh_qa.wbjn.
Expects globals injected before exec:
    DESIGN_NAME   (str)  e.g. "01_Solid_Control"
    OUT_JSON_PATH (str)  per-design JSON metrics output path
    IMG_DIR       (str)  mesh_qa/images directory path
    LOG_PATH      (str)  debug log path
    STUDENT_CAP   (int)  safe node/element budget (default 115000 for Student 128k cap)

DOES NOT SOLVE. Stops cleanly after meshing and QA exports.
"""

import json
import math
import os
import traceback

import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics


def log(msg):
    line = "[MECH QA | %s] %s" % (DESIGN_NAME, msg)
    print(line)
    try:
        with open(LOG_PATH, "a") as lf:
            lf.write(line + "\n")
    except Exception:
        pass


def set_attr_if_exists(obj, names, value):
    for n in names:
        if hasattr(obj, n):
            try:
                setattr(obj, n, value)
                return n
            except Exception as ex:
                log("  Note: setting %s failed: %s" % (n, str(ex)))
    return None


def run_qa():
    log("Starting Mechanical QA setup...")

    # 1. Units (mm, N, s, MPa)
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM
    log("ActiveUnitSystem set to StandardNMM")

    # 2. 2D Plane Strain & 60 mm Surface Body Thickness
    geom = Model.Geometry
    set_attr_if_exists(geom, ["Model2DBehavior"], Model2DBehavior.PlaneStrain)
    log("Model2DBehavior = %s" % str(getattr(geom, "Model2DBehavior", "N/A")))

    bodies = list(geom.GetChildren(DataModelObjectCategory.Body, True))
    if not bodies:
        raise RuntimeError("No geometry bodies found in Mechanical Model!")
    for b in bodies:
        b.Thickness = Quantity("60 [mm]")
    log("Set Thickness = 60 [mm] on %d body(ies)" % len(bodies))

    # 3. Collect GeoData faces, bodies, and edges & auto-detect GeoData length unit (mm vs m)
    geo_bodies = []
    all_edges = []
    raw_area_sum = 0.0
    for asm in ExtAPI.DataModel.GeoData.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                geo_bodies.append(gbody)
                for face in gbody.Faces:
                    raw_area_sum += float(face.Area)
                for edge in gbody.Edges:
                    all_edges.append(edge)

    body_geo_ids = [gb.Id for gb in geo_bodies]

    # Sample coordinates to determine whether GeoData is in mm (~38) or m (~0.038)
    sample_max = 0.0
    for e in all_edges[:20]:
        for v in e.Vertices:
            sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)))
    len_scale = 1.0 if sample_max > 1.0 else 1000.0
    area_scale = len_scale * len_scale
    total_area_mm2 = raw_area_sum * area_scale
    log("GeoData -> Bodies=%d, Edges=%d, len_scale=%.1f, 2D_Area=%.4f mm^2" % (
        len(geo_bodies), len(all_edges), len_scale, total_area_mm2
    ))

    # Build edge metadata table in millimeters using e.Points (exact for arcs) + e.Vertices fallback
    edge_info = []
    for e in all_edges:
        pts = []
        try:
            raw_pts = list(e.Points)
            for idx in range(0, len(raw_pts) - 2, 3):
                pts.append((
                    float(raw_pts[idx]) * len_scale,
                    float(raw_pts[idx + 1]) * len_scale,
                    float(raw_pts[idx + 2]) * len_scale,
                ))
        except Exception:
            pass
        if not pts:
            for v in e.Vertices:
                pts.append((float(v.X) * len_scale, float(v.Y) * len_scale, float(v.Z) * len_scale))

        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        zs = [p[2] for p in pts]
        xmin, xmax = min(xs), max(xs)
        ymin, ymax = min(ys), max(ys)
        zmin, zmax = min(zs), max(zs)

        try:
            cen = e.Centroid
            cx = float(cen[0]) * len_scale
            cy = float(cen[1]) * len_scale
        except Exception:
            cx = 0.5 * (xmin + xmax)
            cy = 0.5 * (ymin + ymax)

        length_mm = float(e.Length) * len_scale
        edge_info.append({
            "id": e.Id,
            "xmin": xmin, "ymin": ymin, "zmin": zmin,
            "xmax": xmax, "ymax": ymax, "zmax": zmax,
            "cx": cx, "cy": cy,
            "length": length_mm,
        })

    # 4. Coordinate-Based Named Selections (Zero Hardcoded Entity IDs)
    ns_bottom_ids = [
        d["id"] for d in edge_info
        if d["ymin"] >= -2.05 and d["ymax"] <= -1.95
    ]
    ns_top_ids = [
        d["id"] for d in edge_info
        if d["ymin"] >= 37.95 and d["ymax"] <= 38.05
    ]

    # Central vertical band Y in [12.0, 24.0] mm -> min X & max X exterior core edges
    band_edges = [d for d in edge_info if 12.0 <= d["cy"] <= 24.0]
    if not band_edges:
        band_edges = [d for d in edge_info if d["ymax"] >= 12.0 and d["ymin"] <= 24.0]

    min_x = min(d["xmin"] for d in band_edges)
    max_x = max(d["xmax"] for d in band_edges)

    ns_left_mid_ids = [
        d["id"] for d in band_edges
        if d["xmin"] <= min_x + 0.05 and d["xmax"] <= min_x + 0.05
    ]
    if not ns_left_mid_ids:
        ns_left_mid_ids = [d["id"] for d in band_edges if d["xmin"] <= min_x + 0.05]

    ns_right_mid_ids = [
        d["id"] for d in band_edges
        if d["xmax"] >= max_x - 0.05 and d["xmin"] >= max_x - 0.05
    ]
    if not ns_right_mid_ids:
        ns_right_mid_ids = [d["id"] for d in band_edges if d["xmax"] >= max_x - 0.05]

    # Self-contact edges for cellular designs 02, 03, 04 ONLY
    is_solid_control = ("01_Solid_Control" in DESIGN_NAME)
    excluded_ids = set(ns_bottom_ids) | set(ns_top_ids)
    ns_self_contact_ids = []
    if not is_solid_control:
        for d in edge_info:
            if d["id"] in excluded_ids:
                continue
            if d["ymin"] >= -0.05 and d["ymax"] <= 36.05:
                is_fp_end = (
                    (abs(d["xmin"]) >= 29.95 and abs(d["xmax"]) >= 29.95)
                    and (d["ymax"] <= 0.05 or d["ymin"] >= 35.95)
                )
                if not is_fp_end:
                    ns_self_contact_ids.append(d["id"])

    def add_edge_ns(name, ids):
        if not ids:
            return 0
        ns = Model.AddNamedSelection()
        ns.Name = name
        sel = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
        sel.Ids = list(ids)
        ns.Location = sel
        return len(ids)

    c_bot = add_edge_ns("NS_Bottom_Edge", ns_bottom_ids)
    c_top = add_edge_ns("NS_Top_Edge", ns_top_ids)
    c_lmid = add_edge_ns("NS_Left_Mid_Monitor", ns_left_mid_ids)
    c_rmid = add_edge_ns("NS_Right_Mid_Monitor", ns_right_mid_ids)
    c_self = add_edge_ns("NS_Self_Contact", ns_self_contact_ids) if not is_solid_control else 0

    log("Named Selections -> Bottom=%d, Top=%d, LeftMid=%d (X=%.3f), RightMid=%d (X=%.3f), SelfContact=%d" % (
        c_bot, c_top, c_lmid, min_x, c_rmid, max_x, c_self
    ))

    # 5. Hyperelastic-Ready Quadratic Meshing
    mesh = Model.Mesh
    mesh.ElementOrder = ElementOrder.Quadratic

    # Add Quad Dominant method on the 2D surface body
    method_ctrl = mesh.AddAutomaticMethod()
    sel_body = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
    sel_body.Ids = body_geo_ids
    method_ctrl.Location = sel_body
    method_used = "QuadDominant"
    if hasattr(MethodType, "QuadDominant"):
        method_ctrl.Method = MethodType.QuadDominant
    else:
        method_ctrl.Method = MethodType.Automatic

    # Set curvature & proximity capture
    set_attr_if_exists(mesh, ["UseAdaptiveSizing"], False)
    set_attr_if_exists(mesh, ["CaptureCurvature"], True)
    set_attr_if_exists(mesh, ["CurvatureMinSize", "MinimumSize"], Quantity("0.12 [mm]"))
    set_attr_if_exists(mesh, ["CurvatureNormalAngle"], Quantity("18 [deg]"))
    set_attr_if_exists(mesh, ["CaptureProximity"], True)
    set_attr_if_exists(mesh, ["ProximityMinSize"], Quantity("0.12 [mm]"))
    set_attr_if_exists(mesh, ["NumberOfCellsAcrossGap", "NumCellsAcrossGap"], 3)

    def q_val(x):
        return float(x.Value) if hasattr(x, "Value") else float(x)

    def read_mesh_metrics():
        mesh.MeshMetric = MeshMetricType.ElementQuality
        min_q = q_val(mesh.Minimum)
        avg_q = q_val(mesh.Average)
        mesh.MeshMetric = MeshMetricType.Skewness
        max_sk = q_val(mesh.Maximum)
        mesh.MeshMetric = MeshMetricType.AspectRatio
        max_ar = q_val(mesh.Maximum)
        mesh.MeshMetric = MeshMetricType.ElementQuality
        return min_q, avg_q, max_sk, max_ar

    # Adaptive sizing loop to stay safely within Ansys Student 128k node/element limit
    candidate_sizes = [0.28, 0.32, 0.36, 0.42]
    chosen_size_mm = candidate_sizes[0]
    nodes = 0
    elements = 0

    for sz in candidate_sizes:
        chosen_size_mm = sz
        mesh.ElementSize = Quantity("%.3f [mm]" % sz)
        mesh.GenerateMesh()
        nodes = int(mesh.Nodes)
        elements = int(mesh.Elements)
        log("Generated mesh at ElementSize=%.2f mm -> Nodes=%d, Elements=%d" % (sz, nodes, elements))
        if nodes > 0 and nodes <= STUDENT_CAP and elements <= STUDENT_CAP:
            break
        log("Nodes/Elements exceeds Student cap (%d); retrying coarser global size..." % STUDENT_CAP)

    min_q, avg_q, max_sk, max_ar = read_mesh_metrics()
    log("QuadDominant QA -> MinQ=%.4f, AvgQ=%.4f, MaxSkew=%.4f, MaxAR=%.4f" % (
        min_q, avg_q, max_sk, max_ar
    ))

    # Fallback to All Triangles ONLY if quad skewness exceeds target 0.75
    if max_sk >= 0.75 and hasattr(MethodType, "Triangles"):
        log("MaxSkew=%.4f >= 0.75; testing All Triangles fallback..." % max_sk)
        method_ctrl.Method = MethodType.Triangles
        mesh.GenerateMesh()
        t_nodes = int(mesh.Nodes)
        t_elems = int(mesh.Elements)
        t_min_q, t_avg_q, t_max_sk, t_max_ar = read_mesh_metrics()
        log("Triangles QA -> Nodes=%d, Elems=%d, MinQ=%.4f, AvgQ=%.4f, MaxSkew=%.4f, MaxAR=%.4f" % (
            t_nodes, t_elems, t_min_q, t_avg_q, t_max_sk, t_max_ar
        ))
        if t_max_sk < max_sk and t_nodes <= STUDENT_CAP:
            method_used = "Triangles"
            nodes, elements = t_nodes, t_elems
            min_q, avg_q, max_sk, max_ar = t_min_q, t_avg_q, t_max_sk, t_max_ar
        else:
            log("Keeping QuadDominant (Triangles did not improve skewness within cap).")
            method_ctrl.Method = MethodType.QuadDominant
            mesh.GenerateMesh()
            nodes = int(mesh.Nodes)
            elements = int(mesh.Elements)
            min_q, avg_q, max_sk, max_ar = read_mesh_metrics()

    # 6. Export High-Resolution Mesh Screenshots (Full + Zoomed Fillet Junction)
    if not os.path.exists(IMG_DIR):
        os.makedirs(IMG_DIR)

    full_png = os.path.join(IMG_DIR, "%s_full_mesh.png" % DESIGN_NAME)
    zoom_png = os.path.join(IMG_DIR, "%s_fillet_zoom.png" % DESIGN_NAME)

    try:
        mesh.Activate()
    except Exception:
        pass

    try:
        Graphics.ViewOptions.ShowMesh = True
        Graphics.ViewOptions.ShowLegend = False
        Graphics.ViewOptions.ShowTriad = True
        Graphics.ViewOptions.ShowRuler = True
        Graphics.ViewOptions.ShowThickShellsAndBeams = False
    except Exception as ex:
        log("ViewOptions note: %s" % str(ex))

    img_settings = MGraphics.GraphicsImageExportSettings()
    img_settings.CurrentGraphicsDisplay = False
    img_settings.Width = 1920
    img_settings.Height = 1280
    img_settings.Resolution = GraphicsResolutionType.HighResolution
    img_settings.Background = GraphicsBackgroundType.White

    cam = Graphics.Camera
    try:
        cam.CameraType = MGraphics.CameraType.Orthographic
    except Exception:
        pass
    cam.SetSpecificViewOrientation(ViewOrientationType.Front)
    cam.SetFit()
    Graphics.ExportImage(full_png, GraphicsImageExportFormat.PNG, img_settings)
    log("Exported full mesh PNG: %s (exists=%s)" % (full_png, str(os.path.exists(full_png))))

    # Pick zoom target coordinates (mm) for fillet / thin-strut verification
    zoom_x_mm, zoom_y_mm = 0.0, 18.0
    zoom_w_mm, zoom_h_mm = 4.2, 2.8

    if is_solid_control:
        zoom_x_mm, zoom_y_mm = min_x, 0.0
        zoom_w_mm, zoom_h_mm = 6.0, 4.0
    elif "04_Graded_Auxetic" in DESIGN_NAME:
        cand = [
            d for d in edge_info
            if 28.0 <= d["cy"] <= 35.0 and -12.0 <= d["cx"] <= 12.0 and 0.15 <= d["length"] <= 1.5
        ]
        if cand:
            best = min(cand, key=lambda d: math.hypot(d["cx"] - 0.0, d["cy"] - 31.5))
            zoom_x_mm, zoom_y_mm = best["cx"], best["cy"]
        else:
            zoom_x_mm, zoom_y_mm = 0.0, 31.5
        zoom_w_mm, zoom_h_mm = 3.6, 2.4
    else:
        cand = [
            d for d in edge_info
            if 12.0 <= d["cy"] <= 24.0 and -12.0 <= d["cx"] <= 12.0 and 0.15 <= d["length"] <= 1.5
        ]
        if cand:
            best = min(cand, key=lambda d: math.hypot(d["cx"] - 0.0, d["cy"] - 18.0))
            zoom_x_mm, zoom_y_mm = best["cx"], best["cy"]
        else:
            zoom_x_mm, zoom_y_mm = 0.0, 18.0
        zoom_w_mm, zoom_h_mm = 4.2, 2.8

    try:
        _Point = getattr(MGraphics, "Point", globals().get("Point"))
        _Vector3D = getattr(MGraphics, "Vector3D", globals().get("Vector3D"))
        cam.FocalPoint = _Point([zoom_x_mm, zoom_y_mm, 0.0], "mm")
        cam.ViewVector = _Vector3D(0.0, 0.0, -1.0)
        cam.UpVector = _Vector3D(0.0, 1.0, 0.0)
        cam.SceneWidth = Quantity("%.3f [mm]" % zoom_w_mm)
        cam.SceneHeight = Quantity("%.3f [mm]" % zoom_h_mm)
        Graphics.ExportImage(zoom_png, GraphicsImageExportFormat.PNG, img_settings)
        z_sz = os.path.getsize(zoom_png) if os.path.exists(zoom_png) else -1
        log("Exported fillet zoom PNG at (%.3f, %.3f) mm: %s (bytes=%d)" % (
            zoom_x_mm, zoom_y_mm, zoom_png, z_sz
        ))
    except Exception as exc:
        log("WARNING: Camera zoom failed (%s); falling back to fitted view." % str(exc))
        cam.SetFit()
        Graphics.ExportImage(zoom_png, GraphicsImageExportFormat.PNG, img_settings)

    # Restore clean fitted front view for saved project
    cam.SetSpecificViewOrientation(ViewOrientationType.Front)
    cam.SetFit()

    # 7. Save QA metrics JSON for Workbench aggregation
    result_data = {
        "Design": DESIGN_NAME,
        "2D_Area_mm2": round(total_area_mm2, 4),
        "Method": method_used,
        "Global_Size_mm": chosen_size_mm,
        "Nodes": nodes,
        "Elements": elements,
        "Min_Element_Quality": round(min_q, 4),
        "Avg_Element_Quality": round(avg_q, 4),
        "Max_Skewness": round(max_sk, 4),
        "Max_Aspect_Ratio": round(max_ar, 4),
        "Count_Bottom": c_bot,
        "Count_Top": c_top,
        "Count_LeftMid": c_lmid,
        "Count_RightMid": c_rmid,
        "Count_SelfContact": c_self,
        "LeftMid_X_mm": round(min_x, 4),
        "RightMid_X_mm": round(max_x, 4),
        "Zoom_Target_mm": [round(zoom_x_mm, 3), round(zoom_y_mm, 3)],
        "Full_PNG": full_png,
        "Zoom_PNG": zoom_png,
    }
    with open(OUT_JSON_PATH, "w") as fp:
        json.dump(result_data, fp, indent=2)
    log("DONE! Wrote %s" % OUT_JSON_PATH)


try:
    run_qa()
except Exception:
    err_txt = traceback.format_exc()
    log("FATAL EXCEPTION:\n" + err_txt)
    raise
