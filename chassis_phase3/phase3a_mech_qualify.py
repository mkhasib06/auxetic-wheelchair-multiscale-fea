# -*- coding: utf-8 -*-
"""
Phase 3A: Ansys Mechanical 26.1 IronPython Qualification Script
===============================================================
Expects globals injected from phase3a_workbench.wbjn:
    RESULTS_DIR   (str)
    IMAGES_DIR    (str)
    LOG_PATH      (str)
    SUMMARY_JSON  (str)

Performs:
  1. Assign Aluminum 6061-T6 to the single solid frame body & verify mass.
  2. Build programmatic coordinate-based Named Selections (NO hardcoded IDs).
  3. Configure realistic BCs across all 3 shared-model Static Structural analyses:
       - NS_Axle_Left : Cylindrical Support (Radial=Fixed, Axial=Fixed, Tangential=Free)
       - NS_Axle_Right: Cylindrical Support (Radial=Fixed, Axial=Free, Tangential=Free)
       - NS_Casters_Front & NS_Casters_Rear: Displacement (Uy=0, Ux=Free, Uz=Free)
  4. Configure Loads for Case A (2.5g Drop 60/40), Case B (1.0g Lateral Cut Remote Force),
     and Case C (1,500 N Frontal Bumper Collision + 785 N Rider Weight).
  5. Execute 3-Level Mesh Convergence Study on Load Case A (SOLID187 Quadratic Tets,
     Capture Curvature = Yes, local junction refinement, strictly <= 105,000 nodes).
  6. Solve Load Cases A, B, and C on the converged Fine mesh, verify reaction-force
     equilibrium, identify physical vs boundary stress hotspots, and export high-res
     isometric PNGs + CSVs + JSON summary.
"""

import csv
import json
import math
import os
import traceback

import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics

YIELD_MPA = 276.0
STUDENT_NODE_TARGET_MAX = 105000
STUDENT_HARD_CAP = 126000


def log(msg):
    line = "[P3A-MECH] %s" % msg
    print(line)
    try:
        with open(LOG_PATH, "a") as lf:
            lf.write(line + "\n")
    except Exception:
        pass


def q_val(x):
    return float(x.Value) if hasattr(x, "Value") else float(x)


def set_attr_safe(obj, attr_name, value):
    try:
        if hasattr(obj, attr_name):
            setattr(obj, attr_name, value)
            return True
    except Exception as ex:
        log("  Note setting %s.%s -> %s" % (type(obj).__name__, attr_name, str(ex)))
    return False


def disp_to_mm(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "m":
        return val * 1000.0
    return val


def stress_to_MPa(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "Pa":
        return val * 1e-6
    elif u == "kPa":
        return val * 1e-3
    elif u == "GPa":
        return val * 1e3
    return val


def force_to_N(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "kN":
        return val * 1000.0
    return val


def mass_to_kg(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u in ("t", "tonne", "tonnes"):
        return val * 1000.0
    elif u == "g":
        return val * 1e-3
    return val


def classify_structural_location(x, y, z):
    """Map 3D coordinate (mm) to human-readable structural frame region."""
    ax = abs(x)
    side = "Right (+X)" if x >= 15.0 else ("Left (-X)" if x <= -15.0 else "Center")

    # Check if directly on BC support boundary
    if ax >= 249.0 and math.hypot(y - 300.0, z + 30.0) <= 16.0:
        return "%s Axle Journal Support Edge (|X|=%.1f mm)" % (side, ax)
    if y <= 81.5 and z > 180.0:
        return "%s Front Caster Support Pad Edge" % side
    if y <= 81.5 and z < -180.0:
        return "%s Rear Anti-Tip Support Pad Edge" % side

    # Physical structural zones
    if ax >= 180.0 and math.hypot(y - 300.0, z + 30.0) <= 75.0:
        if y > 312.0 and z > -80.0 and z < 65.0:
            return "%s Axle-to-A-Frame Upper Gusset / Lug Junction" % side
        elif ax > 225.0:
            return "%s Axle Beam Cantilever (between Lug & Hub Shoulder)" % side
        return "%s Main Axle-to-Side-Frame Lug / Gusset Junction" % side
    if ax < 50.0 and math.hypot(y - 300.0, z + 30.0) <= 50.0:
        return "Center Axle K-Brace Lug Junction"
    if y >= 375.0 and abs(z - 140.0) <= 45.0:
        return "%s Front Seat-Rail Isolator Pad / Saddle Junction" % side
    if y >= 375.0 and abs(z + 140.0) <= 45.0:
        return "%s Rear Seat-Rail Isolator Pad / Saddle Junction" % side
    if y >= 375.0 and abs(z - 180.0) <= 25.0:
        return "Front Seat Cross-Brace / Rail Junction (%s)" % side
    if y >= 375.0 and abs(z + 180.0) <= 25.0:
        return "Rear Seat Cross-Brace / Rail Junction (%s)" % side
    if y >= 375.0:
        return "%s Horizontal Seat Rail Tube" % side
    if z >= 285.0 and y <= 155.0:
        return "Front Court Bumper Cross-Bar / Elbow (%s)" % side
    if z >= 200.0 and y <= 160.0:
        return "%s Front Caster Housing / Lower Strut Junction" % side
    if z >= 180.0 and y > 160.0:
        return "%s Front Down-Tube" % side
    if z <= -200.0 and y <= 150.0:
        return "%s Rear Anti-Tip Housing / Strut Junction" % side
    if y < 300.0 and z > 0.0:
        return "%s Lower Forward Truss Strut" % side
    if y < 300.0 and z < -50.0:
        return "%s Rear Anti-Tip Strut" % side
    if y >= 300.0 and y < 380.0 and ax < 180.0:
        return "%s Lateral Anti-Sway K-Brace Strut" % side
    if y >= 300.0 and y < 380.0 and z > -30.0:
        return "%s Front Side A-Frame Strut" % side
    if y >= 300.0 and y < 380.0 and z <= -30.0:
        return "%s Rear Side A-Frame Strut" % side
    return "%s Tubular Frame Member (%.1f, %.1f, %.1f mm)" % (side, x, y, z)


def is_support_boundary_node(x, y, z):
    """Return True if node lies directly on a BC support face/edge."""
    ax = abs(x)
    # Axle journals: |X| >= 249.5 mm around Y=300, Z=-30
    if ax >= 249.5 and math.hypot(y - 300.0, z + 30.0) <= 14.5:
        return True
    # Caster flat bottoms: Y <= 80.5 mm
    if y <= 80.5:
        return True
    return False


def inspect_stress_hotspots(analysis, res_vm_obj, tag="run"):
    """
    Use Mechanical ExportToTextFile (fast, exact match to Mechanical EQV) + MeshData
    to locate the exact (X, Y, Z) of:
      1) Global peak nodal Von Mises stress (MPa)
      2) Physical structural peak (excluding single-node BC edge singularities if any)
      3) Top 5 distinct spatial hotspots (> 30 mm apart)
    """
    mech_max_mpa = stress_to_MPa(res_vm_obj.Maximum)
    info = {
        "mech_max_vm_mpa": round(mech_max_mpa, 3),
        "global_peak_mpa": round(mech_max_mpa, 3),
        "global_peak_xyz_mm": [0.0, 0.0, 0.0],
        "global_peak_location": "Unknown",
        "global_on_bc_edge": False,
        "structural_peak_mpa": round(mech_max_mpa, 3),
        "structural_peak_xyz_mm": [0.0, 0.0, 0.0],
        "structural_peak_location": "Unknown",
        "top_hotspots": [],
    }
    try:
        mdata = analysis.MeshData
        nids_sample = list(mdata.NodeIds)[:50]
        sample_max = 0.0
        for nid in nids_sample:
            nd = mdata.NodeById(nid)
            sample_max = max(sample_max, abs(float(nd.X)), abs(float(nd.Y)), abs(float(nd.Z)))
        cscale = 1.0 if sample_max > 10.0 else 1000.0

        # Method 1: Fast native Mechanical ExportToTextFile (< 1s for 100k nodes!)
        node_stresses = []
        tmp_txt = os.path.join(RESULTS_DIR, "_tmp_vm_%s.txt" % tag)
        try:
            if os.path.exists(tmp_txt):
                os.remove(tmp_txt)
            res_vm_obj.ExportToTextFile(tmp_txt)
            if os.path.exists(tmp_txt):
                with open(tmp_txt, "r") as fp:
                    header = fp.readline()
                    for line in fp:
                        parts = line.strip().split("\t")
                        if len(parts) < 2:
                            parts = line.strip().split()
                        if len(parts) >= 2:
                            try:
                                nid = int(parts[0])
                                val = float(parts[-1])
                                node_stresses.append((val, nid))
                            except Exception:
                                pass
                try:
                    os.remove(tmp_txt)
                except Exception:
                    pass
        except Exception as ex_exp:
            log("  ExportToTextFile fallback note: " + str(ex_exp))

        # Method 2 Fallback: Compute Von Mises directly from 6 Cartesian stress components in file.rst
        if not node_stresses:
            rdr = analysis.GetResultsData()
            try:
                rdr.CurrentResultSet = 1
                s_res = rdr.GetResult("S")
                s_res.SelectComponents(["X", "Y", "Z", "XY", "YZ", "XZ"])
                for nid in mdata.NodeIds:
                    try:
                        c = s_res.GetNodeValues(nid)
                        sx, sy, sz, sxy, syz, sxz = float(c[0]), float(c[1]), float(c[2]), float(c[3]), float(c[4]), float(c[5])
                        vm = math.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2 + 6.0 * (sxy ** 2 + syz ** 2 + sxz ** 2)))
                        node_stresses.append((vm, nid))
                    except Exception:
                        pass
            finally:
                rdr.Dispose()

        if not node_stresses:
            return info

        node_stresses.sort(key=lambda t: t[0], reverse=True)
        raw_max = node_stresses[0][0]
        if raw_max > 0.0 and mech_max_mpa > 0.0:
            ratio = raw_max / mech_max_mpa
            if ratio > 1e4:
                s_scale = 1e-6
            elif ratio > 1e2:
                s_scale = 1e-3
            else:
                s_scale = 1.0
        else:
            s_scale = 1.0

        # Global peak
        g_val_raw, g_nid = node_stresses[0]
        g_nd = mdata.NodeById(g_nid)
        gx, gy, gz = float(g_nd.X) * cscale, float(g_nd.Y) * cscale, float(g_nd.Z) * cscale
        g_mpa = g_val_raw * s_scale
        info["global_peak_mpa"] = round(g_mpa, 3)
        info["global_peak_xyz_mm"] = [round(gx, 2), round(gy, 2), round(gz, 2)]
        info["global_peak_location"] = classify_structural_location(gx, gy, gz)
        info["global_on_bc_edge"] = is_support_boundary_node(gx, gy, gz)

        # Physical structural peak (away from BC boundary faces) & Top 5 distinct hotspots
        distinct = []
        phys_found = False
        for val_raw, nid in node_stresses[:5000]:
            nd = mdata.NodeById(nid)
            nx, ny, nz = float(nd.X) * cscale, float(nd.Y) * cscale, float(nd.Z) * cscale
            mpa = val_raw * s_scale
            on_bc = is_support_boundary_node(nx, ny, nz)
            if (not phys_found) and (not on_bc):
                info["structural_peak_mpa"] = round(mpa, 3)
                info["structural_peak_xyz_mm"] = [round(nx, 2), round(ny, 2), round(nz, 2)]
                info["structural_peak_location"] = classify_structural_location(nx, ny, nz)
                phys_found = True

            too_close = False
            for h in distinct:
                hx, hy, hz = h["xyz_mm"]
                if math.sqrt((nx - hx) ** 2 + (ny - hy) ** 2 + (nz - hz) ** 2) < 30.0:
                    too_close = True
                    break
            if not too_close:
                distinct.append({
                    "vm_mpa": round(mpa, 3),
                    "xyz_mm": [round(nx, 2), round(ny, 2), round(nz, 2)],
                    "on_bc_edge": on_bc,
                    "location": classify_structural_location(nx, ny, nz),
                })
                if len(distinct) >= 5 and phys_found:
                    break
        info["top_hotspots"] = distinct
    except Exception as ex:
        log("  Hotspot inspection note: " + str(ex))
    return info


def get_min_element_quality(mesh):
    """Query Mesh ElementQuality minimum cleanly across Ansys 26.1 API variants."""
    try:
        mesh.MeshMetric = MeshMetricType.ElementQuality
    except Exception as ex:
        log("  MeshMetric set note: " + str(ex))
    for attr in ("Minimum", "MeshMetricMin"):
        try:
            if hasattr(mesh, attr):
                v = q_val(getattr(mesh, attr))
                if 0.0 < v <= 1.0:
                    return round(v, 5)
        except Exception:
            pass
    try:
        prop = mesh.InternalObject.PropertyByName("MeshMetricMin")
        if prop is not None:
            v = float(prop.InternalValue)
            if 0.0 < v <= 1.0:
                return round(v, 5)
    except Exception:
        pass
    try:
        # Try reading via Mesh Controls / Metric property string
        for p in mesh.Properties:
            if "min" in str(p.Name).lower() and p.Value is not None:
                try:
                    v = float(p.Value)
                    if 0.0 < v <= 1.0:
                        return round(v, 5)
                except Exception:
                    pass
    except Exception:
        pass
    return -1.0


def configure_isometric_camera():
    """Set a crisp Y-up front-right-top isometric camera view."""
    cam = Graphics.Camera
    try:
        cam.CameraType = MGraphics.CameraType.Orthographic
    except Exception:
        pass
    try:
        _Point = getattr(MGraphics, "Point", globals().get("Point"))
        _Vector3D = getattr(MGraphics, "Vector3D", globals().get("Vector3D"))
        cam.FocalPoint = _Point([0.0, 245.0, 25.0], "mm")
        cam.ViewVector = _Vector3D(-0.58, -0.38, -0.72)
        cam.UpVector = _Vector3D(0.0, 1.0, 0.0)
        cam.SetFit()
        # Zoom out slightly (1.12x) so Max/Min callout flags never clip frame edges
        try:
            cam.SceneWidth = Quantity("%.2f [mm]" % (q_val(cam.SceneWidth) * 1.15))
            cam.SceneHeight = Quantity("%.2f [mm]" % (q_val(cam.SceneHeight) * 1.15))
        except Exception:
            pass
    except Exception as ex:
        log("  Camera explicit vector note: " + str(ex))
        cam.SetSpecificViewOrientation(ViewOrientationType.Iso)
        cam.SetFit()


def export_highres_png(target_obj, out_png, show_mesh=False, show_max_min=True):
    """Activate target tree object (Mesh or Result) and export 1920x1280 PNG."""
    try:
        target_obj.Activate()
    except Exception as ex:
        log("  Activate note: " + str(ex))

    try:
        Graphics.ViewOptions.ShowMesh = bool(show_mesh)
        Graphics.ViewOptions.ShowLegend = True
        Graphics.ViewOptions.ShowTriad = True
        Graphics.ViewOptions.ShowRuler = True
    except Exception:
        pass

    if show_max_min:
        try:
            Graphics.ResultPreference.ShowMaximum = True
            Graphics.ResultPreference.ShowMinimum = True
        except Exception:
            pass
        try:
            Graphics.ViewOptions.ResultPreference.ShowMaximum = True
            Graphics.ViewOptions.ResultPreference.ShowMinimum = True
        except Exception:
            pass
        try:
            # Mechanical 2024+ annotation flags
            ExtAPI.Graphics.ViewOptions.AnnotationPreferences.ShowMaxMin = True
        except Exception:
            pass

    configure_isometric_camera()

    img_settings = MGraphics.GraphicsImageExportSettings()
    img_settings.CurrentGraphicsDisplay = False
    img_settings.Width = 1920
    img_settings.Height = 1280
    img_settings.Resolution = GraphicsResolutionType.HighResolution
    img_settings.Background = GraphicsBackgroundType.White

    Graphics.ExportImage(out_png, GraphicsImageExportFormat.PNG, img_settings)
    sz = os.path.getsize(out_png) if os.path.exists(out_png) else -1
    log("Exported PNG -> %s (%d bytes)" % (out_png, sz))


def run_phase3a():
    log("=== Starting Phase 3A Mechanical Qualification ===")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    # ------------------------------------------------------------------
    # 1. Assign Aluminum 6061-T6 Material & Verify Geometry / Mass
    # ------------------------------------------------------------------
    bodies = list(Model.Geometry.GetChildren(DataModelObjectCategory.Body, True))
    if len(bodies) != 1:
        log("WARNING: Expected 1 solid body, found %d" % len(bodies))
    total_mass_kg = 0.0
    for b in bodies:
        b.Material = "Aluminum 6061-T6"
        m_kg = mass_to_kg(b.Mass)
        total_mass_kg += m_kg
        log("Body '%s': Material='%s', Mass=%.4f kg, Volume=%s" % (
            b.Name, str(b.Material), m_kg, str(b.Volume)
        ))

    # ------------------------------------------------------------------
    # 2. Coordinate-Based Named Selections (Zero Hardcoded IDs)
    # ------------------------------------------------------------------
    geo_data = ExtAPI.DataModel.GeoData
    geo_bodies = []
    all_faces = []
    for asm in geo_data.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                geo_bodies.append(gbody)
                for f in gbody.Faces:
                    all_faces.append(f)

    body_geo_ids = [gb.Id for gb in geo_bodies]
    sample_max = 0.0
    for f in all_faces[:30]:
        for v in f.Vertices:
            sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)), abs(float(v.Z)))
    len_scale = 1.0 if sample_max > 10.0 else 1000.0
    area_scale = len_scale * len_scale
    log("GeoData -> Bodies=%d, Faces=%d, len_scale=%.1f" % (len(geo_bodies), len(all_faces), len_scale))

    pad_fl_ids, pad_fr_ids, pad_rl_ids, pad_rr_ids = [], [], [], []
    axle_l_ids, axle_r_ids = [], []
    caster_f_ids, caster_r_ids = [], []
    bumper_ids = []
    junction_refine_ids = []

    for f in all_faces:
        stype = str(getattr(f, "SurfaceType", ""))
        area_mm2 = float(f.Area) * area_scale
        try:
            cen = f.Centroid
            cx, cy, cz = float(cen[0]) * len_scale, float(cen[1]) * len_scale, float(cen[2]) * len_scale
        except Exception:
            vs = list(f.Vertices)
            cx = sum(float(v.X) for v in vs) * len_scale / max(1, len(vs))
            cy = sum(float(v.Y) for v in vs) * len_scale / max(1, len(vs))
            cz = sum(float(v.Z) for v in vs) * len_scale / max(1, len(vs))

        # Bounding box of face vertices in mm
        xs = [float(v.X) * len_scale for v in f.Vertices]
        ys = [float(v.Y) * len_scale for v in f.Vertices]
        zs = [float(v.Z) * len_scale for v in f.Vertices]
        xmin, xmax = (min(xs), max(xs)) if xs else (cx, cx)
        ymin, ymax = (min(ys), max(ys)) if ys else (cy, cy)
        zmin, zmax = (min(zs), max(zs)) if zs else (cz, cz)

        is_plane = ("Plane" in stype)
        is_cyl = ("Cylinder" in stype)

        # A) Four 60x60 mm flat top seat-rail pads at Y = 410.0 mm
        if is_plane and abs(ymin - 410.0) < 0.2 and abs(ymax - 410.0) < 0.2 and area_mm2 > 2500.0:
            if cx < -100.0 and cz > 50.0:
                pad_fl_ids.append(f.Id)
            elif cx > 100.0 and cz > 50.0:
                pad_fr_ids.append(f.Id)
            elif cx < -100.0 and cz < -50.0:
                pad_rl_ids.append(f.Id)
            elif cx > 100.0 and cz < -50.0:
                pad_rr_ids.append(f.Id)

        # B) Axle Journals: outer cylindrical faces on |X| in [250, 275] mm, Y=300, Z=-30
        if is_cyl and abs(cy - 300.0) < 2.0 and abs(cz + 30.0) < 2.0:
            # Outer journal diameter is 25.4 mm -> area ~ 1994.9 mm^2 (vs inner bore R=10.7 which runs full 550 mm!)
            if xmin <= -249.5 and xmax <= -249.5 and area_mm2 > 1500.0 and area_mm2 < 2600.0:
                axle_l_ids.append(f.Id)
            elif xmin >= 249.5 and xmax >= 249.5 and area_mm2 > 1500.0 and area_mm2 < 2600.0:
                axle_r_ids.append(f.Id)

        # C) Front & Rear Caster Bottom Pads: flat bottom faces at Y = 80.0 mm
        if is_plane and abs(ymin - 80.0) < 0.2 and abs(ymax - 80.0) < 0.2 and area_mm2 > 400.0:
            if cz > 100.0:
                caster_f_ids.append(f.Id)
            elif cz < -100.0:
                caster_r_ids.append(f.Id)

        # D) Front Court Bumper Impact Band: OUTER straight cylinder at Z~+320, Y~120 (exclude inner bore!)
        if is_cyl and abs(cy - 120.0) < 3.0 and cz > 315.0 and area_mm2 > 18000.0:
            bumper_ids.append(f.Id)

        # E) Local Mesh Refinement Zone: Outer faces of Axle-to-side-frame gussets/lugs & seat-pad saddles
        # Focus specifically on the primary axle lugs, corner gussets, and pad saddles so 2-6 mm local
        # refinement concentrates mesh resolution at peak stress junctions within the 128k Student cap.
        near_axle_side = (abs(abs(cx) - 210.0) < 35.0 and math.hypot(cy - 300.0, cz + 30.0) < 55.0 and area_mm2 > 20.0)
        near_pad_top_or_saddle = (abs(abs(cx) - 210.0) < 32.0 and abs(abs(cz) - 140.0) < 32.0 and cy >= 398.0 and area_mm2 > 200.0)
        if near_axle_side or near_pad_top_or_saddle:
            junction_refine_ids.append(f.Id)

    pad_all_ids = pad_fl_ids + pad_fr_ids + pad_rl_ids + pad_rr_ids

    def create_ns(name, ids):
        if not ids:
            raise RuntimeError("Coordinate filter found 0 faces for Named Selection: %s" % name)
        ns = Model.AddNamedSelection()
        ns.Name = name
        sel = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
        sel.Ids = list(ids)
        ns.Location = sel
        log("  Created NS %-20s -> %d face(s)" % (name, len(ids)))
        return ns

    ns_pad_fl = create_ns("NS_SeatPad_FL", pad_fl_ids)
    ns_pad_fr = create_ns("NS_SeatPad_FR", pad_fr_ids)
    ns_pad_rl = create_ns("NS_SeatPad_RL", pad_rl_ids)
    ns_pad_rr = create_ns("NS_SeatPad_RR", pad_rr_ids)
    ns_pads_all = create_ns("NS_SeatPads_All", pad_all_ids)
    ns_axle_l = create_ns("NS_Axle_Left", axle_l_ids)
    ns_axle_r = create_ns("NS_Axle_Right", axle_r_ids)
    ns_casters_f = create_ns("NS_Casters_Front", caster_f_ids)
    ns_casters_r = create_ns("NS_Casters_Rear", caster_r_ids)
    ns_bumper = create_ns("NS_Front_Bumper", bumper_ids)
    ns_junctions = create_ns("NS_Junctions_Refine", junction_refine_ids)

    # ------------------------------------------------------------------
    # 3. Configure Realistic Boundary Conditions & Loads on All 3 Analyses
    # ------------------------------------------------------------------
    analyses = list(Model.Analyses)
    if len(analyses) < 3:
        raise RuntimeError("Expected 3 shared-model Static Structural analyses, found %d" % len(analyses))
    ana_A, ana_B, ana_C = analyses[0], analyses[1], analyses[2]
    log("Analyses linked: [0]='%s', [1]='%s', [2]='%s'" % (ana_A.Name, ana_B.Name, ana_C.Name))

    def setup_common_supports_and_results(ana, label):
        settings = ana.AnalysisSettings
        settings.NumberOfSteps = 1
        set_attr_safe(settings, "LargeDeflection", False)
        set_attr_safe(settings, "SolverType", SolverType.ProgramControlled)

        # Realistic Axle Cylindrical Supports (NO over-constrained fixed axles!)
        try:
            _FOF = FixedOrFree
        except NameError:
            from Ansys.Mechanical.DataModel.Enums import FixedOrFree as _FOF

        cs_l = ana.AddCylindricalSupport()
        cs_l.Name = "Axle_Left_CylSupport"
        cs_l.Location = ns_axle_l
        cs_l.Radial = _FOF.Fixed
        cs_l.Axial = _FOF.Fixed
        cs_l.Tangential = _FOF.Free

        cs_r = ana.AddCylindricalSupport()
        cs_r.Name = "Axle_Right_CylSupport"
        cs_r.Location = ns_axle_r
        cs_r.Radial = _FOF.Fixed
        cs_r.Axial = _FOF.Free
        cs_r.Tangential = _FOF.Free
        log("  [%s] Axle_L=(R:%s,A:%s,T:%s), Axle_R=(R:%s,A:%s,T:%s)" % (
            label, str(cs_l.Radial), str(cs_l.Axial), str(cs_l.Tangential),
            str(cs_r.Radial), str(cs_r.Axial), str(cs_r.Tangential)
        ))

        # Front & Rear Casters: Uy = 0, Ux = Free, Uz = Free
        disp_f = ana.AddDisplacement()
        disp_f.Name = "Casters_Front_Uy0"
        disp_f.Location = ns_casters_f
        disp_f.YComponent.Output.DiscreteValues = [Quantity("0 [mm]")]

        disp_r = ana.AddDisplacement()
        disp_r.Name = "Casters_Rear_Uy0"
        disp_r.Location = ns_casters_r
        disp_r.YComponent.Output.DiscreteValues = [Quantity("0 [mm]")]

        # Solution Results: Von Mises, Total Deformation, Safety Factor, & Reaction Probes
        sol = ana.Solution
        res_vm = sol.AddEquivalentStress()
        res_vm.Name = "%s_VonMises_Stress" % label

        res_def = sol.AddTotalDeformation()
        res_def.Name = "%s_Total_Deformation" % label

        reactions = []
        for rname, bc_obj in [
            ("RF_Axle_Left", cs_l),
            ("RF_Axle_Right", cs_r),
            ("RF_Casters_Front", disp_f),
            ("RF_Casters_Rear", disp_r),
        ]:
            rf = sol.AddForceReaction()
            rf.Name = rname
            rf.LocationMethod = LocationDefinitionMethod.BoundaryCondition
            rf.BoundaryConditionSelection = bc_obj
            reactions.append(rf)

        return res_vm, res_def, reactions

    resA_vm, resA_def, rxnA = setup_common_supports_and_results(ana_A, "CaseA")
    resB_vm, resB_def, rxnB = setup_common_supports_and_results(ana_B, "CaseB")
    resC_vm, resC_def, rxnC = setup_common_supports_and_results(ana_C, "CaseC")

    # --- Case A Loads: 2.5g Vertical Drop (60/40 Rear/Front Bias, Total 1,962.0 N -Y) ---
    for fname, ns_obj, fy_n in [
        ("Drop_Rear_Left_588p6N", ns_pad_rl, -588.6),
        ("Drop_Rear_Right_588p6N", ns_pad_rr, -588.6),
        ("Drop_Front_Left_392p4N", ns_pad_fl, -392.4),
        ("Drop_Front_Right_392p4N", ns_pad_fr, -392.4),
    ]:
        frc = ana_A.AddForce()
        frc.Name = fname
        frc.Location = ns_obj
        frc.DefineBy = LoadDefineBy.Components
        frc.XComponent.Output.DiscreteValues = [Quantity("0 [N]")]
        frc.YComponent.Output.DiscreteValues = [Quantity("%.2f [N]" % fy_n)]
        frc.ZComponent.Output.DiscreteValues = [Quantity("0 [N]")]
    log("Configured Case A loads: 2x(-588.6 N) rear + 2x(-392.4 N) front = -1962.0 N")

    # --- Case B Loads: 1.0g Lateral Court Cut Remote Force at Rider CG (0, 580, -20 mm) ---
    rf_B = ana_B.AddRemoteForce()
    rf_B.Name = "LateralCut_1g_RiderCG"
    rf_B.Location = ns_pads_all
    rf_B.DefineBy = LoadDefineBy.Components
    try:
        rf_B.CoordinateSystem = Model.CoordinateSystems.Children[0]
    except Exception as ex_cs:
        log("  RemoteForce CoordinateSystem note: " + str(ex_cs))
    rf_B.XCoordinate = Quantity("0 [mm]")
    rf_B.YCoordinate = Quantity("580 [mm]")
    rf_B.ZCoordinate = Quantity("-20 [mm]")
    rf_B.XComponent.Output.DiscreteValues = [Quantity("785 [N]")]
    rf_B.YComponent.Output.DiscreteValues = [Quantity("-785 [N]")]
    rf_B.ZComponent.Output.DiscreteValues = [Quantity("0 [N]")]
    try:
        rf_B.Behavior = LoadBehavior.Deformable
    except Exception as ex_beh:
        log("  RemoteForce Behavior fallback note: " + str(ex_beh))
        try:
            from Ansys.Mechanical.DataModel.Enums import LoadBehavior as LB
            rf_B.Behavior = LB.Deformable
        except Exception as ex_beh2:
            log("  RemoteForce Behavior note 2: " + str(ex_beh2))
    log("Configured Case B Remote Force at (%s, %s, %s): Fx=+785 N, Fy=-785 N, Behavior=%s" % (
        str(rf_B.XCoordinate), str(rf_B.YCoordinate), str(rf_B.ZCoordinate), str(rf_B.Behavior)
    ))

    # --- Case C Loads: 1,500 N Frontal Bumper Collision (-Z) + 785 N Rider Weight (-Y) ---
    frc_C_bump = ana_C.AddForce()
    frc_C_bump.Name = "Frontal_Bumper_Collision_1500N"
    frc_C_bump.Location = ns_bumper
    frc_C_bump.DefineBy = LoadDefineBy.Components
    frc_C_bump.XComponent.Output.DiscreteValues = [Quantity("0 [N]")]
    frc_C_bump.YComponent.Output.DiscreteValues = [Quantity("0 [N]")]
    frc_C_bump.ZComponent.Output.DiscreteValues = [Quantity("-1500 [N]")]

    frc_C_rider = ana_C.AddForce()
    frc_C_rider.Name = "Seated_Rider_Weight_785N"
    frc_C_rider.Location = ns_pads_all
    frc_C_rider.DefineBy = LoadDefineBy.Components
    frc_C_rider.XComponent.Output.DiscreteValues = [Quantity("0 [N]")]
    frc_C_rider.YComponent.Output.DiscreteValues = [Quantity("-785 [N]")]
    frc_C_rider.ZComponent.Output.DiscreteValues = [Quantity("0 [N]")]
    log("Configured Case C loads: -1500 N Z on NS_Front_Bumper + -785 N Y on NS_SeatPads_All")

    # ------------------------------------------------------------------
    # 4. Configure Quadratic Tetrahedron Mesh (SOLID187) + Local Junction Sizing
    # ------------------------------------------------------------------
    mesh = Model.Mesh
    mesh.ElementOrder = ElementOrder.Quadratic
    set_attr_safe(mesh, "UseAdaptiveSizing", False)
    set_attr_safe(mesh, "CaptureCurvature", True)
    set_attr_safe(mesh, "GrowthRate", 1.35)
    set_attr_safe(mesh, "UseAutomaticDefeaturing", True)
    set_attr_safe(mesh, "DefeatureSize", Quantity("1.0 [mm]"))

    tet_method = mesh.AddAutomaticMethod()
    sel_body = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
    sel_body.Ids = body_geo_ids
    tet_method.Location = sel_body
    if hasattr(MethodType, "AllTriAllTet"):
        tet_method.Method = MethodType.AllTriAllTet
    elif hasattr(MethodType, "Tetrahedrons"):
        tet_method.Method = MethodType.Tetrahedrons
    else:
        tet_method.Method = MethodType.Automatic
    log("Mesh Method set to: %s (Order=%s)" % (str(tet_method.Method), str(mesh.ElementOrder)))
    try:
        if hasattr(tet_method, "Algorithm") and hasattr(PatchConformingAlgorithm, "PatchConforming"):
            tet_method.Algorithm = PatchConformingAlgorithm.PatchConforming
    except Exception:
        pass

    junc_sizing = mesh.AddSizing()
    junc_sizing.Name = "Junction_Refinement_Sizing"
    junc_sizing.Location = ns_junctions
    try:
        set_attr_safe(junc_sizing, "Behavior", SizingBehavior.Soft)
    except Exception:
        pass

    def sum_reactions(rxn_list):
        rx, ry, rz = 0.0, 0.0, 0.0
        for r in rxn_list:
            rx += force_to_N(r.XAxis)
            ry += force_to_N(r.YAxis)
            rz += force_to_N(r.ZAxis)
        return round(rx, 2), round(ry, 2), round(rz, 2)

    def generate_mesh_within_cap(level_name, global_mm, junc_mm, curv_min_mm, curv_ang_deg, target_max_nodes, max_att=3):
        g_cur = global_mm
        j_cur = junc_mm
        c_cur = curv_min_mm
        a_cur = curv_ang_deg
        for attempt in range(max_att):
            mesh.ElementSize = Quantity("%.3f [mm]" % g_cur)
            junc_sizing.ElementSize = Quantity("%.3f [mm]" % j_cur)
            set_attr_safe(mesh, "CurvatureNormalAngle", Quantity("%.1f [deg]" % a_cur))
            for cname in ("CurvatureMinSize", "MinimumSize"):
                if hasattr(mesh, cname):
                    set_attr_safe(mesh, cname, Quantity("%.3f [mm]" % c_cur))
            mesh.GenerateMesh()
            n_nodes = int(mesh.Nodes)
            n_elems = int(mesh.Elements)
            min_q = get_min_element_quality(mesh)
            log("  [%s | att %d] Global=%.2f, Junc=%.2f, CurvMin=%.2f, Ang=%.1f deg -> Nodes=%d, Elems=%d, MinQual=%.4f" % (
                level_name, attempt + 1, g_cur, j_cur, c_cur, a_cur, n_nodes, n_elems, min_q
            ))
            if n_nodes <= target_max_nodes and n_elems <= STUDENT_HARD_CAP:
                return g_cur, j_cur, n_nodes, n_elems, min_q
            if attempt == max_att - 1:
                return g_cur, j_cur, n_nodes, n_elems, min_q
            ratio = float(n_nodes) / float(target_max_nodes * 0.94)
            scale = max(1.08, min(1.35, ratio ** 0.45))
            g_cur = round(g_cur * scale, 2)
            j_cur = round(j_cur * scale, 2)
            c_cur = round(c_cur * scale, 2)
            # Keep CurvatureNormalAngle strictly <= 48 deg (< 65.1 deg tube-wall chord-sagitta limit)
            a_cur = min(48.0, round(a_cur * (scale ** 0.5), 1))
        return g_cur, j_cur, int(mesh.Nodes), int(mesh.Elements), get_min_element_quality(mesh)

    # ------------------------------------------------------------------
    # 5. Run 3-Level Mesh Convergence Study on Load Case A
    # ------------------------------------------------------------------
    # Calibrated for 25.4x2.0 mm hollow tubing (0.845 m^2 inner+outer surface area)
    # with Quadratic SOLID187 tets strictly inside the 128,000 Student cap (Fine <= 105k)
    # and CurvatureNormalAngle <= 48 deg to preserve tube-wall element quality.
    log("=== Starting 3-Level Mesh Convergence Study (Case A: 2.5g Drop) ===")
    mesh_levels = [
        ("Coarse", 24.0, 11.0, 7.5, 48.0, 82000),
        ("Medium", 16.0,  7.0, 5.2, 42.0, 95000),
        ("Fine",   11.0,  3.8, 3.6, 35.0, STUDENT_NODE_TARGET_MAX),
    ]
    conv_rows = []

    for lvl_name, g_mm, j_mm, c_mm, a_deg, max_n in mesh_levels:
        g_used, j_used, n_nodes, n_elems, min_q = generate_mesh_within_cap(lvl_name, g_mm, j_mm, c_mm, a_deg, max_n, max_att=3)
        # Solve Case A on this mesh
        ana_A.Solution.ClearGeneratedData()
        ana_A.Solution.Solve(True)
        ana_A.Solution.EvaluateAllResults()

        rx, ry, rz = sum_reactions(rxnA)
        max_def_mm = disp_to_mm(resA_def.Maximum)
        hs = inspect_stress_hotspots(ana_A, resA_vm, tag="conv_%s" % lvl_name)
        # Use physical structural stress if global peak is on a single-node BC edge, while recording BOTH transparently
        vm_report = hs["global_peak_mpa"] if (not hs["global_on_bc_edge"]) else hs["structural_peak_mpa"]
        if vm_report <= 0.0:
            vm_report = hs["mech_max_vm_mpa"]
        fos_min = YIELD_MPA / vm_report if vm_report > 1e-6 else 999.0

        row = {
            "Mesh_Level": lvl_name,
            "Global_Size_mm": round(g_used, 2),
            "Junction_Size_mm": round(j_used, 2),
            "Nodes": n_nodes,
            "Elements": n_elems,
            "Min_Element_Quality": round(min_q, 5),
            "Mech_Max_VonMises_MPa": hs["mech_max_vm_mpa"],
            "Structural_Peak_VonMises_MPa": round(vm_report, 3),
            "Peak_On_BC_Edge": hs["global_on_bc_edge"],
            "Hotspot_Location": hs["structural_peak_location"] if hs["global_on_bc_edge"] else hs["global_peak_location"],
            "Hotspot_XYZ_mm": str(hs["structural_peak_xyz_mm"] if hs["global_on_bc_edge"] else hs["global_peak_xyz_mm"]),
            "Max_Deformation_mm": round(max_def_mm, 4),
            "Min_FOS": round(fos_min, 3),
            "Sum_Reaction_Y_N": ry,
        }
        conv_rows.append(row)
        log("  [%s DONE] Nodes=%d, Elems=%d, MechMax=%.2f MPa, StructPeak=%.2f MPa, Def=%.4f mm, FOS=%.2f, SumRy=%.1f N | Loc=%s" % (
            lvl_name, n_nodes, n_elems, hs["mech_max_vm_mpa"], vm_report, max_def_mm, fos_min, ry, row["Hotspot_Location"]
        ))

    # Compute exact Medium -> Fine convergence %
    med_vm = conv_rows[1]["Structural_Peak_VonMises_MPa"]
    fine_vm = conv_rows[2]["Structural_Peak_VonMises_MPa"]
    conv_pct_struct = 100.0 * abs(fine_vm - med_vm) / max(med_vm, 1e-6)
    med_mech = conv_rows[1]["Mech_Max_VonMises_MPa"]
    fine_mech = conv_rows[2]["Mech_Max_VonMises_MPa"]
    conv_pct_mech = 100.0 * abs(fine_mech - med_mech) / max(med_mech, 1e-6)
    log("Mesh Convergence (Medium -> Fine): Structural=%.2f%%, GlobalMech=%.2f%%" % (conv_pct_struct, conv_pct_mech))

    # Export Fine Mesh Isometric PNG
    export_highres_png(mesh, os.path.join(IMAGES_DIR, "frame_mesh_fine.png"), show_mesh=True, show_max_min=False)

    # ------------------------------------------------------------------
    # 6. Multi-Load-Case Qualification on Converged Fine Mesh (A, B, C)
    # ------------------------------------------------------------------
    log("=== Solving Case B (1.0g Lateral Cut) & Case C (1,500 N Frontal Collision) on Fine Mesh ===")
    ana_B.Solution.Solve(True)
    ana_B.Solution.EvaluateAllResults()

    ana_C.Solution.Solve(True)
    ana_C.Solution.EvaluateAllResults()

    case_specs = [
        ("Case_A_2p5g_Vertical_Drop", ana_A, resA_vm, resA_def, rxnA, (0.0, -1962.0, 0.0), "caseA_vonmises.png"),
        ("Case_B_1p0g_Lateral_Cut",   ana_B, resB_vm, resB_def, rxnB, (785.0, -785.0, 0.0), "caseB_vonmises.png"),
        ("Case_C_Frontal_Collision",  ana_C, resC_vm, resC_def, rxnC, (0.0, -785.0, -1500.0), "caseC_vonmises.png"),
    ]

    loadcase_rows = []
    detailed_hotspots = {}

    for cname, ana, rvm, rdef, rxns, app_f, png_name in case_specs:
        rx, ry, rz = sum_reactions(rxns)
        max_def_mm = disp_to_mm(rdef.Maximum)
        hs = inspect_stress_hotspots(ana, rvm, tag=cname)
        vm_peak = hs["mech_max_vm_mpa"]
        vm_struct = hs["structural_peak_mpa"] if hs["global_on_bc_edge"] else hs["global_peak_mpa"]
        if vm_struct <= 0.0:
            vm_struct = vm_peak
        fos_global = YIELD_MPA / vm_peak if vm_peak > 1e-6 else 999.0
        fos_struct = YIELD_MPA / vm_struct if vm_struct > 1e-6 else 999.0
        loc_str = hs["structural_peak_location"] if hs["global_on_bc_edge"] else hs["global_peak_location"]
        xyz_str = str(hs["structural_peak_xyz_mm"] if hs["global_on_bc_edge"] else hs["global_peak_xyz_mm"])

        # Equilibrium error check: R + F_applied == 0
        err_x = rx + app_f[0]
        err_y = ry + app_f[1]
        err_z = rz + app_f[2]
        app_mag = math.sqrt(app_f[0] ** 2 + app_f[1] ** 2 + app_f[2] ** 2)
        err_mag = math.sqrt(err_x ** 2 + err_y ** 2 + err_z ** 2)
        eq_err_pct = 100.0 * err_mag / max(app_mag, 1e-6)

        row = {
            "Load_Case": cname,
            "Peak_VonMises_MPa": round(vm_peak, 3),
            "Structural_Peak_VonMises_MPa": round(vm_struct, 3),
            "Peak_On_BC_Edge": hs["global_on_bc_edge"],
            "Hotspot_Location": loc_str,
            "Hotspot_XYZ_mm": xyz_str,
            "Min_FOS": round(min(fos_global, fos_struct), 3),
            "Structural_Min_FOS": round(fos_struct, 3),
            "Max_Deformation_mm": round(max_def_mm, 4),
            "Frame_Mass_kg": round(total_mass_kg, 4),
            "Applied_F_N": "(%.1f, %.1f, %.1f)" % app_f,
            "Reaction_F_N": "(%.1f, %.1f, %.1f)" % (rx, ry, rz),
            "Equilibrium_Err_pct": round(eq_err_pct, 4),
            "FOS_Pass_GE_2p0": (fos_struct >= 2.0),
        }
        loadcase_rows.append(row)
        detailed_hotspots[cname] = hs

        log("[%s] PeakVM=%.2f MPa (Struct=%.2f MPa), MinFOS=%.2f (StructFOS=%.2f), MaxDef=%.4f mm, EqErr=%.4f%% | Loc=%s" % (
            cname, vm_peak, vm_struct, row["Min_FOS"], fos_struct, max_def_mm, eq_err_pct, loc_str
        ))

        export_highres_png(rvm, os.path.join(IMAGES_DIR, png_name), show_mesh=False, show_max_min=True)

    # ------------------------------------------------------------------
    # 7. Export CSVs & Comprehensive JSON Summary
    # ------------------------------------------------------------------
    conv_csv = os.path.join(RESULTS_DIR, "phase3a_convergence.csv")
    conv_cols = [
        "Mesh_Level", "Global_Size_mm", "Junction_Size_mm", "Nodes", "Elements",
        "Min_Element_Quality", "Mech_Max_VonMises_MPa", "Structural_Peak_VonMises_MPa",
        "Peak_On_BC_Edge", "Hotspot_Location", "Hotspot_XYZ_mm",
        "Max_Deformation_mm", "Min_FOS", "Sum_Reaction_Y_N",
    ]
    with open(conv_csv, "w") as fp:
        w = csv.DictWriter(fp, fieldnames=conv_cols, lineterminator="\n")
        w.writeheader()
        for r in conv_rows:
            w.writerow(r)

    lc_csv = os.path.join(RESULTS_DIR, "phase3a_loadcase_summary.csv")
    lc_cols = [
        "Load_Case", "Peak_VonMises_MPa", "Structural_Peak_VonMises_MPa", "Peak_On_BC_Edge",
        "Hotspot_Location", "Hotspot_XYZ_mm", "Min_FOS", "Structural_Min_FOS",
        "Max_Deformation_mm", "Frame_Mass_kg", "Applied_F_N", "Reaction_F_N",
        "Equilibrium_Err_pct", "FOS_Pass_GE_2p0",
    ]
    with open(lc_csv, "w") as fp:
        w = csv.DictWriter(fp, fieldnames=lc_cols, lineterminator="\n")
        w.writeheader()
        for r in loadcase_rows:
            w.writerow(r)

    summary = {
        "frame_mass_kg": round(total_mass_kg, 4),
        "yield_strength_mpa": YIELD_MPA,
        "convergence_pct_medium_to_fine_structural": round(conv_pct_struct, 3),
        "convergence_pct_medium_to_fine_global": round(conv_pct_mech, 3),
        "convergence": conv_rows,
        "load_cases": loadcase_rows,
        "detailed_hotspots": detailed_hotspots,
        "named_selections": {
            "NS_SeatPad_FL": len(pad_fl_ids),
            "NS_SeatPad_FR": len(pad_fr_ids),
            "NS_SeatPad_RL": len(pad_rl_ids),
            "NS_SeatPad_RR": len(pad_rr_ids),
            "NS_SeatPads_All": len(pad_all_ids),
            "NS_Axle_Left": len(axle_l_ids),
            "NS_Axle_Right": len(axle_r_ids),
            "NS_Casters_Front": len(caster_f_ids),
            "NS_Casters_Rear": len(caster_r_ids),
            "NS_Front_Bumper": len(bumper_ids),
            "NS_Junctions_Refine": len(junction_refine_ids),
        },
    }
    with open(SUMMARY_JSON, "w") as fp:
        json.dump(summary, fp, indent=2)

    log("=== PHASE 3A MECHANICAL QUALIFICATION COMPLETE ===")


try:
    run_phase3a()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
