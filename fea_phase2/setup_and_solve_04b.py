# -*- coding: utf-8 -*-
"""
Phase 2D: Complete 2D Plane Strain Setup, Linear PLANE182 Meshing & 45% Densification Solve
for 04b_Gentle_Graded (0.93 / 1.00 / 1.07 t0)
===========================================================================================
Identical solver & contact settings to Phase 2C:
  - 2D Plane Strain, Thickness = 60 mm (depth_scale=60.0 verified dynamically), StandardNMM
  - TPU_95A_Hyperelastic (C10=4.0, C01=1.0, D1=0.008 MPa^-1, rho=1210 kg/m^3)
  - Linear PLANE182, Quad Dominant, Global 0.20 mm, Curv Min 0.09 mm, 4 cells across gap
  - Primary APDL: keyopt,matid,1,2 (Enhanced Strain) + keyopt,matid,6,1 (Mixed u-P)
  - Fallback APDL (ONLY if < 35% strain): keyopt,matid,1,0 (B-bar) + keyopt,matid,6,1
  - Corner-safe straight-wall self-contact (NS_Self_Contact_Walls >= 1.2 mm, 0.45 mm buffer
    at Y=0/36, Pinball=0.35 mm, mu=0.20, FKN=0.05, FTOLN=0.25, Symmetric, Augmented Lagrange,
    Nodal-Normal-To-Target, Update Stiffness Each Iteration, Trim Contact = Off)
  - BCs: Fixed NS_Bottom_Edge; NS_Top_Edge ramped to Ux=0, Uy=-16.2 mm (45% strain)
  - NROPT=Unsymmetric, Auto Time Stepping (80 / 40 / 3000), Stab=Constant, Energy, 5e-4
"""

import csv
import json
import math
import os
import traceback

import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics

DESIGN_NAME = "04b_Gentle_Graded"
MAX_STROKE_MM = 16.2
CORE_HEIGHT_MM = 36.0
MAX_STRAIN_PCT = 45.0
TARGET_MIN_TIME_FOR_35PCT = (0.35 * CORE_HEIGHT_MM) / MAX_STROKE_MM  # 0.777778 s


def log(msg):
    line = "[P2D | %s] %s" % (DESIGN_NAME, msg)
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


def energy_to_mJ(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u in ("mJ", "N mm", "N*mm"):
        return val
    elif u == "J":
        return val * 1000.0
    elif u in ("uJ", "µJ"):
        return val * 1e-3
    return val


def force_to_N(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    return val * 1000.0 if u == "kN" else val


def disp_to_mm(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    return val * 1000.0 if u == "m" else val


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


def select_extraction_times(all_times, max_points=120):
    n = len(all_times)
    if n <= max_points:
        return list(all_times)
    chosen = set()
    for i in range(min(10, n)):
        chosen.add(i)
    for i in range(max(0, n - 5), n):
        chosen.add(i)
    for strain_target in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45):
        target_t = (strain_target * CORE_HEIGHT_MM) / MAX_STROKE_MM
        idx = min(range(n), key=lambda k: abs(all_times[k] - target_t))
        chosen.add(idx)
    step = float(n - 1) / float(max_points - 1)
    for k in range(max_points):
        chosen.add(int(round(k * step)))
    return [all_times[i] for i in sorted(chosen)]


def run_04b():
    log("Starting Phase 2D complete setup, Linear PLANE182 meshing & 45% solve...")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    # 1. 2D Plane Strain, Thickness = 60 mm, Material = TPU_95A_Hyperelastic
    geom = Model.Geometry
    set_attr_safe(geom, "Model2DBehavior", Model2DBehavior.PlaneStrain)
    log("Model2DBehavior = %s" % str(getattr(geom, "Model2DBehavior", "N/A")))

    bodies = list(geom.GetChildren(DataModelObjectCategory.Body, True))
    if not bodies:
        raise RuntimeError("No bodies found in Geometry!")
    depth_scale = 60.0
    body_cmds = []
    for b in bodies:
        try:
            b.Thickness = Quantity("60 [mm]")
        except Exception as ex:
            log("  Thickness note (PlaneStrain uses unit depth -> scale=60): " + str(ex))
        b.Material = "TPU_95A_Hyperelastic"
        thk_val = q_val(b.Thickness) if hasattr(b, "Thickness") else 0.0
        if abs(thk_val) > 1e-6:
            depth_scale = 1.0
        cmd = b.AddCommandSnippet()
        cmd.Name = "PLANE182_Hyperelastic_Formulation"
        body_cmds.append(cmd)
    log("Assigned TPU_95A_Hyperelastic to %d body(ies), depth_scale=%.1f" % (len(bodies), depth_scale))

    def set_plane182_keyopts(k1_val, label):
        snippet = (
            "keyopt,matid,1,%d   ! %s\n"
            "keyopt,matid,6,1   ! Mixed u-P formulation (eliminates volumetric locking in Mooney-Rivlin)"
        ) % (k1_val, label)
        for cmd in body_cmds:
            cmd.Input = snippet
        log("Configured Body APDL Snippet: KEYOPT(1)=%d (%s), KEYOPT(6)=1" % (k1_val, label))

    # 2. Coordinate-Based Named Selections (Zero Hardcoded Entity IDs)
    geo_data = ExtAPI.DataModel.GeoData
    geo_bodies = []
    all_edges = []
    raw_area_sum = 0.0
    for asm in geo_data.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                geo_bodies.append(gbody)
                for face in gbody.Faces:
                    raw_area_sum += float(face.Area)
                for edge in gbody.Edges:
                    all_edges.append(edge)

    body_geo_ids = [gb.Id for gb in geo_bodies]
    sample_max = 0.0
    for e in all_edges[:20]:
        for v in e.Vertices:
            sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)))
    len_scale = 1.0 if sample_max > 1.0 else 1000.0
    area_2d_mm2 = raw_area_sum * (len_scale * len_scale)
    log("GeoData -> Bodies=%d, Edges=%d, len_scale=%.1f, 2D_Area=%.4f mm^2" % (
        len(geo_bodies), len(all_edges), len_scale, area_2d_mm2
    ))

    edge_info = []
    for e in all_edges:
        pts = []
        try:
            raw_pts = list(e.Points)
            for idx in range(0, len(raw_pts) - 2, 3):
                pts.append((float(raw_pts[idx]) * len_scale, float(raw_pts[idx + 1]) * len_scale))
        except Exception:
            pass
        if not pts:
            for v in e.Vertices:
                pts.append((float(v.X) * len_scale, float(v.Y) * len_scale))
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        verts = [(float(v.X) * len_scale, float(v.Y) * len_scale) for v in e.Vertices]
        elen_mm = float(e.Length) * len_scale
        ctype_str = str(getattr(e, "CurveType", ""))
        is_arc = ("Circle" in ctype_str) or ("Arc" in ctype_str) or ("Ellipse" in ctype_str)
        try:
            cx = float(e.Centroid[0]) * len_scale
            cy = float(e.Centroid[1]) * len_scale
        except Exception:
            cx = 0.5 * (min(xs) + max(xs))
            cy = 0.5 * (min(ys) + max(ys))
        edge_info.append({
            "id": e.Id, "xmin": min(xs), "xmax": max(xs),
            "ymin": min(ys), "ymax": max(ys), "cx": cx, "cy": cy,
            "len_mm": elen_mm, "is_arc": is_arc, "verts": verts,
        })

    ns_bottom_ids = [d["id"] for d in edge_info if d["ymin"] >= -2.05 and d["ymax"] <= -1.95]
    ns_top_ids = [d["id"] for d in edge_info if d["ymin"] >= 37.95 and d["ymax"] <= 38.05]

    band_edges = [d for d in edge_info if d["cy"] >= 12.0 and d["cy"] <= 24.0]
    min_x = min(d["xmin"] for d in band_edges)
    max_x = max(d["xmax"] for d in band_edges)
    ns_left_ids = [d["id"] for d in band_edges if d["xmin"] <= min_x + 0.05 and d["xmax"] <= min_x + 0.05]
    if not ns_left_ids:
        ns_left_ids = [d["id"] for d in band_edges if d["xmin"] <= min_x + 0.05]
    ns_right_ids = [d["id"] for d in band_edges if d["xmax"] >= max_x - 0.05 and d["xmin"] >= max_x - 0.05]
    if not ns_right_ids:
        ns_right_ids = [d["id"] for d in band_edges if d["xmax"] >= max_x - 0.05]

    excluded_ids = set(ns_bottom_ids) | set(ns_top_ids)
    ns_self_ids = []
    ns_walls_info = []
    for d in edge_info:
        if d["id"] in excluded_ids:
            continue
        if d["ymin"] >= -0.05 and d["ymax"] <= 36.05:
            is_fp_end = (
                (abs(d["xmin"]) >= 29.95 and abs(d["xmax"]) >= 29.95)
                and (d["ymax"] <= 0.05 or d["ymin"] >= 35.95)
            )
            if not is_fp_end:
                ns_self_ids.append(d["id"])
                if (not d["is_arc"]) and d["len_mm"] >= 1.2:
                    ns_walls_info.append(d)

    ns_wall_ids = [d["id"] for d in ns_walls_info]
    vert_counts = {}
    for d in ns_walls_info:
        for (vx, vy) in d["verts"]:
            key = (round(vx, 2), round(vy, 2))
            vert_counts[key] = vert_counts.get(key, 0) + 1
    sharp_fp_corners = [
        (vx, vy) for (vx, vy), cnt in vert_counts.items()
        if cnt >= 2 and (abs(vy) <= 0.15 or abs(vy - 36.0) <= 0.15)
    ]

    def add_edge_ns(name, ids):
        ns = Model.AddNamedSelection()
        ns.Name = name
        sel = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
        sel.Ids = list(ids)
        ns.Location = sel
        return ns

    ns_bottom = add_edge_ns("NS_Bottom_Edge", ns_bottom_ids)
    ns_top = add_edge_ns("NS_Top_Edge", ns_top_ids)
    ns_left_mid = add_edge_ns("NS_Left_Mid_Monitor", ns_left_ids)
    ns_right_mid = add_edge_ns("NS_Right_Mid_Monitor", ns_right_ids)
    ns_self = add_edge_ns("NS_Self_Contact", ns_self_ids)
    ns_walls = add_edge_ns("NS_Self_Contact_Walls", ns_wall_ids)

    left_xs = [d["cx"] for d in edge_info if d["id"] in set(ns_left_ids)]
    right_xs = [d["cx"] for d in edge_info if d["id"] in set(ns_right_ids)]
    w0_mm = abs((sum(right_xs) / len(right_xs)) - (sum(left_xs) / len(left_xs)))
    log("Named Selections -> Bot=%d, Top=%d, LMid=%d, RMid=%d (W0=%.4f mm), Self=%d, Walls=%d, SharpY0/36=%d" % (
        len(ns_bottom_ids), len(ns_top_ids), len(ns_left_ids), len(ns_right_ids),
        w0_mm, len(ns_self_ids), len(ns_wall_ids), len(sharp_fp_corners)
    ))

    # 3. Linear PLANE182 Meshing (0.20 mm global, 0.09 mm curvature min, 4 cells across gap, Quad Dominant)
    mesh = Model.Mesh
    mesh.ElementOrder = ElementOrder.Linear
    method_ctrl = mesh.AddAutomaticMethod()
    sel_body = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
    sel_body.Ids = body_geo_ids
    method_ctrl.Location = sel_body
    if hasattr(MethodType, "QuadDominant"):
        method_ctrl.Method = MethodType.QuadDominant
    else:
        method_ctrl.Method = MethodType.Automatic

    set_attr_safe(mesh, "UseAdaptiveSizing", False)
    mesh.ElementSize = Quantity("0.20 [mm]")
    set_attr_safe(mesh, "CaptureCurvature", True)
    for cname in ("CurvatureMinSize", "MinimumSize"):
        if hasattr(mesh, cname):
            set_attr_safe(mesh, cname, Quantity("0.09 [mm]"))
    set_attr_safe(mesh, "CurvatureNormalAngle", Quantity("18 [deg]"))
    set_attr_safe(mesh, "CaptureProximity", True)
    set_attr_safe(mesh, "ProximityMinSize", Quantity("0.09 [mm]"))
    for gname in ("NumberOfCellsAcrossGap", "NumCellsAcrossGap"):
        if hasattr(mesh, gname):
            set_attr_safe(mesh, gname, 4)

    mesh.GenerateMesh()
    n_nodes = int(mesh.Nodes)
    n_elems = int(mesh.Elements)
    global_size_used = 0.20
    if n_nodes > 115000 or n_elems > 115000:
        global_size_used = 0.23
        mesh.ElementSize = Quantity("0.23 [mm]")
        mesh.GenerateMesh()
        n_nodes = int(mesh.Nodes)
        n_elems = int(mesh.Elements)

    mesh.MeshMetric = MeshMetricType.ElementQuality
    min_q = q_val(mesh.Minimum)
    avg_q = q_val(mesh.Average)
    mesh.MeshMetric = MeshMetricType.Skewness
    max_skew = q_val(mesh.Maximum)
    mesh.MeshMetric = MeshMetricType.AspectRatio
    max_ar = q_val(mesh.Maximum)
    mesh.MeshMetric = MeshMetricType.None
    log("Linear PLANE182 Mesh QA -> Size=%.2f mm, Nodes=%d, Elems=%d, MinQ=%.4f, AvgQ=%.4f, MaxSkew=%.4f, MaxAR=%.3f" % (
        global_size_used, n_nodes, n_elems, min_q, avg_q, max_skew, max_ar
    ))

    # Export zoomed top-strut mesh QA PNG (to verify >= 4 quad layers across 0.9587 mm top strut)
    if not os.path.exists(IMAGES_DIR):
        os.makedirs(IMAGES_DIR)
    img_settings = MGraphics.GraphicsImageExportSettings()
    img_settings.CurrentGraphicsDisplay = False
    img_settings.Width = 1920
    img_settings.Height = 1280
    img_settings.Resolution = GraphicsResolutionType.HighResolution
    img_settings.Background = GraphicsBackgroundType.White

    try:
        mesh.Activate()
        Graphics.ViewOptions.ShowMesh = True
        cam = Graphics.Camera
        cam.CameraType = MGraphics.CameraType.Orthographic
        _Point = getattr(MGraphics, "Point", globals().get("Point"))
        _Vector3D = getattr(MGraphics, "Vector3D", globals().get("Vector3D"))
        cam.FocalPoint = _Point([0.0, 29.0, 0.0], "mm")
        cam.ViewVector = _Vector3D(0.0, 0.0, -1.0)
        cam.UpVector = _Vector3D(0.0, 1.0, 0.0)
        cam.SceneWidth = Quantity("10.0 [mm]")
        cam.SceneHeight = Quantity("6.67 [mm]")
        mesh_zoom_png = os.path.join(IMAGES_DIR, "04b_Gentle_Graded_top_strut_mesh_zoom.png")
        Graphics.ExportImage(mesh_zoom_png, GraphicsImageExportFormat.PNG, img_settings)
        log("Exported top-strut mesh zoom QA PNG: " + mesh_zoom_png)
    except Exception as ex:
        log("  Mesh zoom PNG note: " + str(ex))

    # 4. Corner-Safe Self-Contact (Identical to Phase 2C)
    conns = Model.Connections
    if conns is None:
        conns = Model.AddConnections()
    contact = conns.AddContactRegion()
    contact.Name = "Self_Contact_TPU"
    try:
        contact.SourceLocation = ns_walls
        contact.TargetLocation = ns_walls
    except Exception:
        contact.SourceLocation = ns_walls.Location
        contact.TargetLocation = ns_walls.Location

    contact.ContactType = ContactType.Frictional
    contact.FrictionCoefficient = 0.20
    contact.Behavior = ContactBehavior.Symmetric
    contact.ContactFormulation = ContactFormulation.AugmentedLagrange
    contact.DetectionMethod = ContactDetectionPoint.NodalNormalToTarget

    if hasattr(contact, "NormalStiffnessValueType"):
        try:
            contact.NormalStiffnessValueType = ElementControlsNormalStiffnessType.Factor
        except Exception:
            try:
                from Ansys.Mechanical.DataModel.Enums import ElementControlsNormalStiffnessType as ECNST
                contact.NormalStiffnessValueType = ECNST.Factor
            except Exception:
                pass
    set_attr_safe(contact, "NormalStiffnessFactor", 0.05)

    if hasattr(contact, "UpdateStiffness"):
        try:
            contact.UpdateStiffness = UpdateContactStiffness.EachIteration
        except Exception:
            try:
                from Ansys.Mechanical.DataModel.Enums import UpdateContactStiffness as UCS
                contact.UpdateStiffness = UCS.EachIteration
            except Exception:
                pass

    if hasattr(contact, "InterfaceTreatment"):
        try:
            contact.InterfaceTreatment = ContactInitialEffect.AddOffsetNoRamping
        except Exception:
            try:
                from Ansys.Mechanical.DataModel.Enums import ContactInitialEffect as CIE
                contact.InterfaceTreatment = CIE.AddOffsetNoRamping
            except Exception:
                pass
    set_attr_safe(contact, "Offset", Quantity("0 [mm]"))

    if hasattr(contact, "PinballRegion"):
        try:
            contact.PinballRegion = ContactPinballType.Radius
        except Exception:
            try:
                from Ansys.Mechanical.DataModel.Enums import ContactPinballType as CPT
                contact.PinballRegion = CPT.Radius
            except Exception:
                pass
    set_attr_safe(contact, "PinballRadius", Quantity("0.35 [mm]"))

    for enum_name in ("ContactTrimType", "ContactTrim"):
        if hasattr(contact, "TrimContact"):
            try:
                en = globals().get(enum_name)
                if en is None:
                    import Ansys.Mechanical.DataModel.Enums as Enums
                    en = getattr(Enums, enum_name, None)
                if en is not None and hasattr(en, "Off"):
                    contact.TrimContact = en.Off
                    break
            except Exception:
                pass

    ccmd = contact.AddCommandSnippet()
    ccmd.Name = "Corner_Safe_SelfContact_FTOLN"
    apdl_lines = [
        "rmod,cid,4,0.25",
        "cmsel,none",
        "esel,s,type,,cid",
        "esel,a,type,,tid",
        "cm,_sc_all,elem",
    ]
    for (cx, cy) in sharp_fp_corners:
        apdl_lines.append("nsel,s,loc,x,%.4f,%.4f" % (cx - 0.45, cx + 0.45))
        apdl_lines.append("nsel,r,loc,y,%.4f,%.4f" % (cy - 0.45, cy + 0.45))
        apdl_lines.append("esln,s,0")
        apdl_lines.append("cmsel,r,_sc_all")
        apdl_lines.append("*get,_nsc,elem,0,count")
        apdl_lines.append("*if,_nsc,gt,0,then")
        apdl_lines.append("  edele,all")
        apdl_lines.append("*endif")
    apdl_lines.extend(["allsel,all", "cmdele,_sc_all"])
    ccmd.Input = "\n".join(apdl_lines)

    # 5. Analysis Settings & Boundary Conditions
    analysis = Model.Analyses[0]
    settings = analysis.AnalysisSettings
    sol = analysis.Solution

    settings.NumberOfSteps = 1
    try:
        settings.SetStepEndTime(1, Quantity("1.0 [s]"))
    except Exception:
        set_attr_safe(settings, "StepEndTime", Quantity("1.0 [s]"))

    settings.LargeDeflection = True
    settings.SolverType = SolverType.Direct
    try:
        settings.NewtonRaphsonOption = NewtonRaphsonType.Unsymmetric
    except Exception:
        try:
            from Ansys.Mechanical.DataModel.Enums import NewtonRaphsonType as NRT
            settings.NewtonRaphsonOption = NRT.Unsymmetric
        except Exception:
            pass

    settings.AutomaticTimeStepping = AutomaticTimeStepping.On
    settings.DefineBy = TimeStepDefineByType.Substeps
    settings.InitialSubsteps = 80
    settings.MinimumSubsteps = 40
    settings.MaximumSubsteps = 3000
    settings.StoreResultsAt = TimePointsOptions.AllTimePoints

    settings.Stabilization = StabilizationType.Constant
    try:
        settings.StabilizationMethod = StabilizationMethod.Energy
    except Exception:
        set_attr_safe(settings, "Method", StabilizationMethod.Energy)
    set_attr_safe(settings, "ActivationForFirstSubstep", False)
    for pname in ("EnergyDissipationRatio", "StabilizationEnergyDissipationRatio", "DissipationRatio"):
        if hasattr(settings, pname):
            set_attr_safe(settings, pname, 5.0e-4)
    for mname in ("SetEnergyDissipationRatio", "SetStabilizationEnergyDissipationRatio"):
        if hasattr(settings, mname):
            try:
                getattr(settings, mname)(1, 5.0e-4)
            except Exception:
                pass

    stab_cmd = analysis.AddCommandSnippet()
    stab_cmd.Name = "Exact_Stabilization_Control"
    stab_cmd.Input = "stabilize,constant,energy,0.0005,no,0.2\nneqit,40"

    fixed = analysis.AddFixedSupport()
    fixed.Name = "Fixed_Bottom_Faceplate"
    fixed.Location = ns_bottom

    disp = analysis.AddDisplacement()
    disp.Name = "Compression_Top_Faceplate"
    disp.Location = ns_top
    disp.XComponent.Output.DiscreteValues = [Quantity("0 [mm]")]
    disp.YComponent.Inputs[0].DiscreteValues = [Quantity("0 [s]"), Quantity("1.0 [s]")]
    disp.YComponent.Output.DiscreteValues = [Quantity("0 [mm]"), Quantity("-16.2 [mm]")]

    # Result Objects
    res_force = sol.AddForceReaction()
    res_force.Name = "Reaction_Force_Bottom"
    res_force.LocationMethod = LocationDefinitionMethod.BoundaryCondition
    res_force.BoundaryConditionSelection = fixed

    res_top_uy = sol.AddDirectionalDeformation()
    res_top_uy.Name = "Top_Edge_Uy"
    res_top_uy.NormalOrientation = NormalOrientationType.YAxis
    res_top_uy.Location = ns_top

    res_left_ux = sol.AddDirectionalDeformation()
    res_left_ux.Name = "Left_Mid_Ux"
    res_left_ux.NormalOrientation = NormalOrientationType.XAxis
    res_left_ux.Location = ns_left_mid

    res_right_ux = sol.AddDirectionalDeformation()
    res_right_ux.Name = "Right_Mid_Ux"
    res_right_ux.NormalOrientation = NormalOrientationType.XAxis
    res_right_ux.Location = ns_right_mid

    res_eq_strain = sol.AddEquivalentElasticStrain()
    res_eq_strain.Name = "Eq_Elastic_Strain"

    res_vm = sol.AddEquivalentStress()
    res_vm.Name = "VonMises_Stress"

    res_se = sol.AddStructuralStrainEnergy()
    res_se.Name = "Total_Strain_Energy"

    res_stab = sol.AddStabilizationEnergy()
    res_stab.Name = "Stabilization_Energy"

    def inspect_convergence():
        has_999999 = False
        try:
            sout = os.path.join(analysis.WorkingDir, "solve.out")
            if os.path.exists(sout):
                with open(sout, "r") as sfp:
                    for line in sfp:
                        if "substep 999999" in line.lower():
                            has_999999 = True
        except Exception:
            pass
        rst_times = []
        try:
            rdr = analysis.GetResultsData()
            rst_times = [float(t) for t in rdr.ListTimeFreq if float(t) > 0.0]
            rdr.Dispose()
        except Exception:
            pass
        if has_999999 and rst_times and abs(rst_times[-1] - 1.0) < 1e-6:
            rst_times = rst_times[:-1]
        tlist = sorted(rst_times)
        max_t = max(tlist) if tlist else 0.0
        fully = (str(sol.Status) == "Done") and (not has_999999) and (max_t >= 0.999)
        return tlist, max_t, fully

    def verify_ds_dat():
        try:
            ds_dat = os.path.join(analysis.WorkingDir, "ds.dat")
            if os.path.exists(ds_dat):
                with open(ds_dat, "r") as dfp:
                    for line in dfp:
                        s = line.strip().lower()
                        if s.startswith(("et,1,", "keyopt,matid,", "nropt,", "stabilize,")):
                            log("  ds.dat verified: " + line.strip())
        except Exception:
            pass

    # 6. Primary Solve: Enhanced Strain (K1=2) + Mixed u-P (K6=1)
    formulation_used = "PLANE182_EnhStrain_uP (K1=2,K6=1)"
    set_plane182_keyopts(2, "Enhanced Strain formulation")
    sol.ClearGeneratedData()
    log("Launching Attempt 1: PLANE182 KEYOPT(1)=2 (Enhanced Strain) + KEYOPT(6)=1 (Mixed u-P)...")
    sol.Solve(True)
    verify_ds_dat()

    time_sets, max_time, fully_converged = inspect_convergence()
    max_strain_att1 = max_time * MAX_STRAIN_PCT
    log("Attempt 1 (K1=2, K6=1) complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), Status=%s, FullyConv=%s" % (
        len(time_sets), max_time, max_strain_att1, str(sol.Status), str(fully_converged)
    ))

    used_fallback = False
    if max_time < TARGET_MIN_TIME_FOR_35PCT:
        log("Attempt 1 reached %.2f%% (< 35%%). Retrying with B-bar (KEYOPT(1)=0) + Mixed u-P (KEYOPT(6)=1)..." % max_strain_att1)
        used_fallback = True
        formulation_used = "PLANE182_Bbar_uP (K1=0,K6=1)"
        set_plane182_keyopts(0, "Full Integration / B-bar fallback")
        sol.ClearGeneratedData()
        sol.Solve(True)
        verify_ds_dat()
        time_sets, max_time, fully_converged = inspect_convergence()
        log("Attempt 2 (K1=0, K6=1 B-bar) complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), Status=%s, FullyConv=%s" % (
            len(time_sets), max_time, max_time * MAX_STRAIN_PCT, str(sol.Status), str(fully_converged)
        ))

    if not time_sets:
        raise RuntimeError("No converged substeps available for 04b_Gentle_Graded!")

    # 7. Extract Substep Time History
    extract_times = select_extraction_times(time_sets, max_points=120)
    log("Extracting %d of %d converged substeps (depth_scale=%.1f)..." % (
        len(extract_times), len(time_sets), depth_scale
    ))

    result_objs = [res_force, res_top_uy, res_left_ux, res_right_ux, res_eq_strain, res_vm, res_se, res_stab]
    history = [{
        "Time_s": 0.0, "Disp_Y_mm": 0.0, "Eng_Strain": 0.0, "Force_Y_N": 0.0,
        "Nominal_Stress_MPa": 0.0, "Ux_Left_mm": 0.0, "Ux_Right_mm": 0.0,
        "Lat_Strain": 0.0, "Eff_Poisson_nu21": "", "Max_Eq_Elastic_Strain": 0.0,
        "Max_VonMises_MPa": 0.0, "Total_Strain_Energy_mJ": 0.0,
        "Mech_Strain_Energy_mJ": 0.0, "Stab_Energy_mJ": 0.0,
    }]

    cum_energy_mJ = 0.0
    prev_disp = 0.0
    prev_force = 0.0
    max_stab_ratio_pct = 0.0

    for idx_t, t_val in enumerate(extract_times):
        t_qty = Quantity("%.8f [s]" % t_val)
        for ro in result_objs:
            ro.DisplayTime = t_qty
        sol.EvaluateAllResults()

        disp_y = abs(disp_to_mm(res_top_uy.Average))
        eng_strain = disp_y / CORE_HEIGHT_MM
        force_y = abs(force_to_N(res_force.YAxis)) * depth_scale
        nom_stress = force_y / 3600.0
        ux_left = disp_to_mm(res_left_ux.Average)
        ux_right = disp_to_mm(res_right_ux.Average)
        lat_strain = (ux_right - ux_left) / w0_mm
        nu21 = (lat_strain / eng_strain) if eng_strain > 1e-8 else 0.0
        max_eq_strain = q_val(res_eq_strain.Maximum)
        max_vm = stress_to_MPa(res_vm.Maximum)
        mech_se = energy_to_mJ(res_se.Total) * depth_scale
        stab_e = energy_to_mJ(res_stab.Total) * depth_scale

        cum_energy_mJ += 0.5 * (prev_force + force_y) * (disp_y - prev_disp)
        prev_disp = disp_y
        prev_force = force_y

        denom = mech_se if mech_se > 1e-6 else cum_energy_mJ
        if denom > 1e-6:
            max_stab_ratio_pct = max(max_stab_ratio_pct, 100.0 * abs(stab_e) / denom)

        if idx_t == 0:
            log("  Substep 1 (t=%.5f): disp=%.4f mm, F=%.2f N, nu21=%+.4f" % (t_val, disp_y, force_y, nu21))

        history.append({
            "Time_s": round(t_val, 6), "Disp_Y_mm": round(disp_y, 6),
            "Eng_Strain": round(eng_strain, 6), "Force_Y_N": round(force_y, 4),
            "Nominal_Stress_MPa": round(nom_stress, 6), "Ux_Left_mm": round(ux_left, 6),
            "Ux_Right_mm": round(ux_right, 6), "Lat_Strain": round(lat_strain, 6),
            "Eff_Poisson_nu21": round(nu21, 6), "Max_Eq_Elastic_Strain": round(max_eq_strain, 6),
            "Max_VonMises_MPa": round(max_vm, 4), "Total_Strain_Energy_mJ": round(cum_energy_mJ, 4),
            "Mech_Strain_Energy_mJ": round(mech_se, 4), "Stab_Energy_mJ": round(stab_e, 4),
        })

    if not os.path.exists(RESULTS_DIR):
        os.makedirs(RESULTS_DIR)
    csv_path = os.path.join(RESULTS_DIR, "04b_Gentle_Graded_history.csv")
    cols = list(history[0].keys())
    with open(csv_path, "w") as fp:
        w = csv.DictWriter(fp, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for row in history:
            w.writerow({k: row[k] for k in cols})

    last_row = history[-1]
    final_stab_ratio_pct = (100.0 * abs(last_row["Stab_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]) if last_row["Mech_Strain_Energy_mJ"] > 1e-6 else 0.0
    se_diff_pct = (100.0 * (last_row["Total_Strain_Energy_mJ"] - last_row["Mech_Strain_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]) if last_row["Mech_Strain_Energy_mJ"] > 1e-6 else 0.0
    # Also compute elastic-regime work-vs-SE agreement (at ~10% strain prior to frictional self-contact)
    r10 = min(history[1:], key=lambda r: abs(r["Eng_Strain"] - 0.10))
    se_diff_10pct = (100.0 * (r10["Total_Strain_Energy_mJ"] - r10["Mech_Strain_Energy_mJ"]) / r10["Mech_Strain_Energy_mJ"]) if r10["Mech_Strain_Energy_mJ"] > 1e-6 else 0.0

    log("Exported %s (%d rows) | Form=%s | Final Strain=%.2f%%, F=%.2f N | Work vs SE: @10%%=%+.2f%%, @end=%+.2f%% | E_stab/E_strain: final=%.3f%%, max=%.3f%%" % (
        csv_path, len(history), formulation_used, last_row["Eng_Strain"] * 100.0, last_row["Force_Y_N"],
        se_diff_10pct, se_diff_pct, final_stab_ratio_pct, max_stab_ratio_pct
    ))

    # 8. Export 3 True-Scale 1.0x Equivalent Elastic Strain Contours (~20%, ~30%, max/~45%)
    t_20 = min(time_sets, key=lambda t: abs(t - (20.0 / MAX_STRAIN_PCT)))
    t_30 = min(time_sets, key=lambda t: abs(t - (30.0 / MAX_STRAIN_PCT)))
    t_max = time_sets[-1]

    def export_strain_contour(t_target, out_png):
        res_eq_strain.DisplayTime = Quantity("%.8f [s]" % t_target)
        res_eq_strain.EvaluateAllResults()
        try:
            res_eq_strain.Activate()
        except Exception:
            pass
        try:
            Graphics.ViewOptions.ShowMesh = False
            Graphics.ViewOptions.ShowLegend = True
            Graphics.ViewOptions.ShowTriad = True
            Graphics.ViewOptions.ShowRuler = True
        except Exception:
            pass
        cam = Graphics.Camera
        try:
            cam.CameraType = MGraphics.CameraType.Orthographic
            _Point = getattr(MGraphics, "Point", globals().get("Point"))
            _Vector3D = getattr(MGraphics, "Vector3D", globals().get("Vector3D"))
            cam.FocalPoint = _Point([0.0, 15.0, 0.0], "mm")
            cam.ViewVector = _Vector3D(0.0, 0.0, -1.0)
            cam.UpVector = _Vector3D(0.0, 1.0, 0.0)
            cam.SceneWidth = Quantity("78.0 [mm]")
            cam.SceneHeight = Quantity("52.0 [mm]")
        except Exception:
            cam.SetSpecificViewOrientation(ViewOrientationType.Front)
            cam.SetFit()
        Graphics.ExportImage(out_png, GraphicsImageExportFormat.PNG, img_settings)
        log("Exported contour PNG @ t=%.4f s (%.1f%% strain) -> %s" % (t_target, t_target * MAX_STRAIN_PCT, out_png))

    png_20 = os.path.join(IMAGES_DIR, "04b_Gentle_Graded_strain_20pct.png")
    png_30 = os.path.join(IMAGES_DIR, "04b_Gentle_Graded_strain_30pct.png")
    png_max = os.path.join(IMAGES_DIR, "04b_Gentle_Graded_strain_max.png")
    export_strain_contour(t_20, png_20)
    export_strain_contour(t_30, png_30)
    export_strain_contour(t_max, png_max)

    meta = {
        "Design": DESIGN_NAME,
        "Element_Order": "Linear (PLANE182)",
        "Global_Size_mm": global_size_used,
        "Nodes": n_nodes,
        "Elements": n_elems,
        "2D_Area_mm2": round(area_2d_mm2, 4),
        "Min_Element_Quality": round(min_q, 4),
        "Avg_Element_Quality": round(avg_q, 4),
        "Max_Skewness": round(max_skew, 4),
        "Max_Aspect_Ratio": round(max_ar, 4),
        "Formulation": formulation_used,
        "Used_Bbar_Fallback": used_fallback,
        "Attempt1_Strain_pct": round(max_strain_att1, 3),
        "W0_mm": round(w0_mm, 4),
        "Max_Stroke_mm": MAX_STROKE_MM,
        "Converged_Substeps_Total": len(time_sets),
        "Extracted_Rows": len(history),
        "Max_Time_s": round(max_time, 6),
        "Converged_Strain_pct": round(last_row["Eng_Strain"] * 100.0, 3),
        "Fully_Converged_45pct": fully_converged,
        "Stabilized": True,
        "Stab_Ratio_Setting": 5.0e-4,
        "Final_Stab_Energy_Ratio_pct": round(final_stab_ratio_pct, 4),
        "Max_Stab_Ratio_pct": round(max_stab_ratio_pct, 4),
        "Final_Force_N": last_row["Force_Y_N"],
        "Final_Work_mJ": last_row["Total_Strain_Energy_mJ"],
        "Final_Mech_SE_mJ": last_row["Mech_Strain_Energy_mJ"],
        "SE_Diff_10pct_Elastic_pct": round(se_diff_10pct, 3),
        "SE_Diff_Final_pct": round(se_diff_pct, 3),
        "History_CSV": csv_path,
        "PNG_20pct": png_20,
        "PNG_30pct": png_30,
        "PNG_Max": png_max,
    }
    with open(META_JSON, "w") as fp:
        json.dump(meta, fp, indent=2)
    log("DONE! Saved metadata to %s" % META_JSON)


try:
    run_04b()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
