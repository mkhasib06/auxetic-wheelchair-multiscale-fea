# -*- coding: utf-8 -*-
"""
Phase 2C: Full 40-45% Densification Solve Using Linear PLANE182
(Mixed u-P + Enhanced Strain w/ B-bar Fallback)
================================================================
Executed inside systems 02_Conventional_Hex, 03_Uniform_Auxetic, 04_Graded_Auxetic
by phase2c_plane182_densification.wbjn.

Expects globals injected before exec:
    DESIGN_NAME   (str)  e.g. "02_Conventional_Hex"
    RESULTS_DIR   (str)  phase2_solve/results_phase2c
    IMAGES_DIR    (str)  phase2_solve/images_phase2c
    LOG_PATH      (str)  per-design solve log path
    META_JSON     (str)  per-design solve metadata JSON path
"""

import csv
import json
import math
import os
import traceback

import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics

MAX_STROKE_MM = 16.2     # 45.0% engineering strain across 36.0 mm active core
CORE_HEIGHT_MM = 36.0
MAX_STRAIN_PCT = 100.0 * MAX_STROKE_MM / CORE_HEIGHT_MM  # 45.0%
TARGET_MIN_TIME_FOR_35PCT = (0.35 * CORE_HEIGHT_MM) / MAX_STROKE_MM  # 0.777778 s


def log(msg):
    line = "[P2C-P182 | %s] %s" % (DESIGN_NAME, msg)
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


def find_ns(name):
    for ns in Model.NamedSelections.GetChildren(DataModelObjectCategory.NamedSelection, True):
        if ns.Name == name:
            return ns
    return None


def get_geo_len_scale():
    geo_data = ExtAPI.DataModel.GeoData
    sample_max = 0.0
    for asm in geo_data.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                for e in list(gbody.Edges)[:10]:
                    for v in e.Vertices:
                        sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)))
    return 1.0 if sample_max > 1.0 else 1000.0


def get_ns_mean_x_mm(ns, len_scale):
    if ns is None or ns.Location is None:
        return None
    geo_data = ExtAPI.DataModel.GeoData
    xs = []
    for eid in ns.Location.Ids:
        ent = geo_data.GeoEntityById(eid)
        if ent is not None:
            try:
                cen = ent.Centroid
                xs.append(float(cen[0]) * len_scale)
            except Exception:
                for v in ent.Vertices:
                    xs.append(float(v.X) * len_scale)
    return (sum(xs) / float(len(xs))) if xs else None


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
    if u == "kN":
        return val * 1000.0
    return val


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


def select_extraction_times(all_times, max_points=120):
    """
    Preserve all substeps if count <= max_points; otherwise keep dense coverage
    of initial small-strain substeps, key strain milestones (10%, 20%, 30%, 35%, 40%, 45%),
    and final substeps so curves and COMBIN39 tables retain full fidelity.
    """
    n = len(all_times)
    if n <= max_points:
        return list(all_times)

    chosen = set()
    for i in range(min(10, n)):
        chosen.add(i)
    for i in range(max(0, n - 5), n):
        chosen.add(i)
    # Key strain milestones on 0..45% stroke
    for strain_target in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45):
        target_t = (strain_target * CORE_HEIGHT_MM) / MAX_STROKE_MM
        idx = min(range(n), key=lambda k: abs(all_times[k] - target_t))
        chosen.add(idx)
    step = float(n - 1) / float(max_points - 1)
    for k in range(max_points):
        chosen.add(int(round(k * step)))

    return [all_times[i] for i in sorted(chosen)]


def run_plane182_solve():
    log("Starting Phase 2C Linear PLANE182 (45% stroke = 16.2 mm) upgrade...")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM
    len_scale = get_geo_len_scale()

    # 1. Upgrade Mesh to Linear PLANE182 (0.20 mm global, 0.09 mm curvature min, 4 cells across gap)
    mesh = Model.Mesh
    mesh.ElementOrder = ElementOrder.Linear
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
    log("Generated Linear PLANE182 mesh @ 0.20 mm: Nodes=%d, Elements=%d" % (n_nodes, n_elems))

    # Student license safety guard (128k limit in Ansys Student 2026 R1)
    if n_nodes > 115000 or n_elems > 115000:
        global_size_used = 0.23
        mesh.ElementSize = Quantity("0.23 [mm]")
        mesh.GenerateMesh()
        n_nodes = int(mesh.Nodes)
        n_elems = int(mesh.Elements)
        log("Adjusted global size to 0.23 mm for Student license headroom: Nodes=%d, Elements=%d" % (n_nodes, n_elems))

    min_q = float("nan")
    avg_q = float("nan")
    max_skew = float("nan")
    try:
        mesh.MeshMetric = MeshMetricType.ElementQuality
        min_q = q_val(mesh.Minimum)
        avg_q = q_val(mesh.Average)
        mesh.MeshMetric = MeshMetricType.Skewness
        max_skew = q_val(mesh.Maximum)
        mesh.MeshMetric = MeshMetricType.None
        log("Mesh QA: MinQuality=%.4f, AvgQuality=%.4f, MaxSkewness=%.4f" % (min_q, avg_q, max_skew))
    except Exception as ex:
        log("  Mesh metric note: " + str(ex))

    # 2. Body Material & PLANE182 APDL Command Snippet (Primary: Enhanced Strain + Mixed u-P)
    bodies = list(Model.Geometry.GetChildren(DataModelObjectCategory.Body, True))
    if not bodies:
        raise RuntimeError("No bodies found in Geometry!")
    depth_scale = 60.0
    body_cmds = []
    for b in bodies:
        b.Material = "TPU_95A_Hyperelastic"
        thk_val = q_val(b.Thickness) if hasattr(b, "Thickness") else 0.0
        if abs(thk_val) > 1e-6:
            depth_scale = 1.0
        for old_cmd in list(b.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
            try:
                old_cmd.Delete()
            except Exception:
                pass
        cmd = b.AddCommandSnippet()
        cmd.Name = "PLANE182_Hyperelastic_Formulation"
        body_cmds.append(cmd)

    def set_plane182_keyopts(k1_val, label):
        snippet = (
            "keyopt,matid,1,%d   ! %s\n"
            "keyopt,matid,6,1   ! Mixed u-P formulation (eliminates volumetric locking in Mooney-Rivlin)"
        ) % (k1_val, label)
        for cmd in body_cmds:
            cmd.Input = snippet
        log("Configured Body APDL Snippet: KEYOPT(1)=%d (%s), KEYOPT(6)=1 (Mixed u-P), depth_scale=%.1f" % (
            k1_val, label, depth_scale
        ))

    ns_bottom = find_ns("NS_Bottom_Edge")
    ns_top = find_ns("NS_Top_Edge")
    ns_left_mid = find_ns("NS_Left_Mid_Monitor")
    ns_right_mid = find_ns("NS_Right_Mid_Monitor")
    ns_self = find_ns("NS_Self_Contact")

    if not all([ns_bottom, ns_top, ns_left_mid, ns_right_mid, ns_self]):
        raise RuntimeError("Missing required Named Selections!")

    x_left_0 = get_ns_mean_x_mm(ns_left_mid, len_scale)
    x_right_0 = get_ns_mean_x_mm(ns_right_mid, len_scale)
    w0_mm = abs(x_right_0 - x_left_0)
    log("Monitor span: X_left=%.4f mm, X_right=%.4f mm -> W0=%.4f mm" % (x_left_0, x_right_0, w0_mm))

    # 3. Preserve Clean Phase 2B Straight-Wall Self-Contact (NS_Self_Contact_Walls + 0.45 mm Y=0/36 buffer)
    geo_data = ExtAPI.DataModel.GeoData
    wall_edge_ids = []
    skipped_arc_or_short = 0
    edge_endpoints = []
    for eid in ns_self.Location.Ids:
        ent = geo_data.GeoEntityById(eid)
        if ent is None:
            continue
        elen_mm = float(ent.Length) * len_scale
        ctype_str = str(getattr(ent, "CurveType", ""))
        is_arc = ("Circle" in ctype_str) or ("Arc" in ctype_str) or ("Ellipse" in ctype_str)
        if is_arc or elen_mm < 1.2:
            skipped_arc_or_short += 1
            continue
        wall_edge_ids.append(eid)
        verts = [(float(v.X) * len_scale, float(v.Y) * len_scale) for v in ent.Vertices]
        edge_endpoints.append((eid, elen_mm, verts))

    vert_counts = {}
    for eid, elen_mm, verts in edge_endpoints:
        for (vx, vy) in verts:
            key = (round(vx, 2), round(vy, 2))
            vert_counts[key] = vert_counts.get(key, 0) + 1
    sharp_fp_corners = [
        (vx, vy) for (vx, vy), cnt in vert_counts.items()
        if cnt >= 2 and (abs(vy) <= 0.15 or abs(vy - 36.0) <= 0.15)
    ]

    ns_walls = find_ns("NS_Self_Contact_Walls")
    if ns_walls is not None:
        try:
            ns_walls.Delete()
        except Exception:
            pass
    ns_walls = Model.AddNamedSelection()
    ns_walls.Name = "NS_Self_Contact_Walls"
    sel_walls = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
    sel_walls.Ids = wall_edge_ids
    ns_walls.Location = sel_walls
    log("NS_Self_Contact_Walls: kept=%d straight wall edges (>=1.2 mm), excluded=%d arcs/stubs, sharp Y=0/36 corners=%d" % (
        len(wall_edge_ids), skipped_arc_or_short, len(sharp_fp_corners)
    ))

    conns = Model.Connections
    if conns is None:
        conns = Model.AddConnections()
    contacts = list(conns.GetChildren(DataModelObjectCategory.ContactRegion, True))
    if contacts:
        contact = contacts[0]
        for extra in contacts[1:]:
            try:
                extra.Delete()
            except Exception:
                pass
    else:
        contact = conns.AddContactRegion()
        contact.Name = "Self_Contact_TPU"

    try:
        contact.SourceLocation = ns_walls
        contact.TargetLocation = ns_walls
    except Exception:
        contact.SourceLocation = ns_walls.Location
        contact.TargetLocation = ns_walls.Location

    for old_ccmd in list(contact.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
        try:
            old_ccmd.Delete()
        except Exception:
            pass
    ccmd = contact.AddCommandSnippet()
    ccmd.Name = "Corner_Safe_SelfContact_FTOLN"
    apdl_lines = [
        "! Match FTOLN=0.25 to soft FKN=0.05",
        "rmod,cid,4,0.25",
        "! Remove CONTA172/TARGE169 elements within 0.45 mm of un-filleted sharp Y=0/36 corners",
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
    apdl_lines.extend([
        "allsel,all",
        "cmdele,_sc_all",
    ])
    ccmd.Input = "\n".join(apdl_lines)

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

    trim_set = False
    for enum_name in ("ContactTrimType", "ContactTrim"):
        if hasattr(contact, "TrimContact"):
            try:
                en = globals().get(enum_name)
                if en is None:
                    import Ansys.Mechanical.DataModel.Enums as Enums
                    en = getattr(Enums, enum_name, None)
                if en is not None and hasattr(en, "Off"):
                    contact.TrimContact = en.Off
                    trim_set = True
                    break
            except Exception:
                pass
    log("Self-Contact verified: Pinball=0.35 mm, FKN=0.05, FTOLN=0.25, mu=0.20, TrimOff=%s" % str(trim_set))

    # 4. Analysis Settings & 45% Compression Stroke (Uy = -16.2 mm)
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

    nr_set = False
    try:
        settings.NewtonRaphsonOption = NewtonRaphsonType.Unsymmetric
        nr_set = True
    except Exception:
        try:
            from Ansys.Mechanical.DataModel.Enums import NewtonRaphsonType as NRT
            settings.NewtonRaphsonOption = NRT.Unsymmetric
            nr_set = True
        except Exception as ex:
            log("  NewtonRaphsonOption note: " + str(ex))

    settings.AutomaticTimeStepping = AutomaticTimeStepping.On
    settings.DefineBy = TimeStepDefineByType.Substeps
    settings.InitialSubsteps = 80
    settings.MinimumSubsteps = 40
    settings.MaximumSubsteps = 3000
    settings.StoreResultsAt = TimePointsOptions.AllTimePoints

    # Stabilization: Constant, Energy, 5e-4, Activate For First Substep = No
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

    for old_acmd in list(analysis.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
        try:
            old_acmd.Delete()
        except Exception:
            pass
    stab_cmd = analysis.AddCommandSnippet()
    stab_cmd.Name = "Exact_Stabilization_Control"
    stab_cmd.Input = "stabilize,constant,energy,0.0005,no,0.2\nneqit,40"
    log("Analysis Settings: Unsymmetric=%s, Substeps=80/40/3000, Stab=5e-4, NEQIT=40" % str(nr_set))

    # Fixed Support & Updated 45% Top Displacement (-16.2 mm)
    fixed_list = list(analysis.GetChildren(DataModelObjectCategory.FixedSupport, True))
    fixed = fixed_list[0] if fixed_list else None
    if fixed is None:
        fixed = analysis.AddFixedSupport()
        fixed.Name = "Fixed_Bottom_Faceplate"
        fixed.Location = ns_bottom

    disp_list = list(analysis.GetChildren(DataModelObjectCategory.Displacement, True))
    disp = disp_list[0] if disp_list else None
    if disp is None:
        disp = analysis.AddDisplacement()
        disp.Name = "Compression_Top_Faceplate"
        disp.Location = ns_top
    disp.XComponent.Output.DiscreteValues = [Quantity("0 [mm]")]
    disp.YComponent.Inputs[0].DiscreteValues = [Quantity("0 [s]"), Quantity("1.0 [s]")]
    disp.YComponent.Output.DiscreteValues = [Quantity("0 [mm]"), Quantity("-16.2 [mm]")]
    log("Updated NS_Top_Edge Displacement ramp: 0 -> -16.2 mm (45.0% core strain)")

    # Rebuild clean Solution result objects
    for old_res in list(sol.Children):
        try:
            if old_res.DataModelObjectCategory != DataModelObjectCategory.SolutionInformation:
                old_res.Delete()
        except Exception:
            pass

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
        solve_out_times = []
        try:
            sout = os.path.join(analysis.WorkingDir, "solve.out")
            if os.path.exists(sout):
                with open(sout, "r") as sfp:
                    for line in sfp:
                        if "substep 999999" in line.lower():
                            has_999999 = True
                        elif "*** TIME =" in line:
                            parts = line.split("=")
                            if len(parts) >= 2:
                                try:
                                    t_parsed = float(parts[1].strip().split()[0])
                                    if t_parsed > 0.0:
                                        solve_out_times.append(t_parsed)
                                except Exception:
                                    pass
        except Exception as ex:
            log("  solve.out parse note: " + str(ex))

        rst_times = []
        try:
            rdr = analysis.GetResultsData()
            rst_times = [float(t) for t in rdr.ListTimeFreq if float(t) > 0.0]
            rdr.Dispose()
        except Exception as ex:
            log("  GetResultsData note: " + str(ex))

        if has_999999 and rst_times and abs(rst_times[-1] - 1.0) < 1e-6:
            rst_times = rst_times[:-1]

        tlist = sorted(rst_times) if rst_times else sorted(set(solve_out_times))
        max_t = max(tlist) if tlist else 0.0
        status_done = (str(sol.Status) == "Done")
        fully_conv = status_done and (not has_999999) and (max_t >= 0.999)
        return tlist, max_t, fully_conv, has_999999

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

    # 5. Primary Solve: PLANE182 Enhanced Strain (KEYOPT(1)=2) + Mixed u-P (KEYOPT(6)=1)
    formulation_used = "PLANE182_EnhStrain_uP (K1=2,K6=1)"
    set_plane182_keyopts(2, "Enhanced Strain formulation")
    sol.ClearGeneratedData()
    log("Launching Attempt 1: PLANE182 KEYOPT(1)=2 (Enhanced Strain) + KEYOPT(6)=1 (Mixed u-P)...")
    sol.Solve(True)
    verify_ds_dat()

    time_sets, max_time, fully_converged, has_999999 = inspect_convergence()
    max_strain_att1 = max_time * MAX_STRAIN_PCT
    log("Attempt 1 (K1=2, K6=1) complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), Status=%s, FullyConv=%s" % (
        len(time_sets), max_time, max_strain_att1, str(sol.Status), str(fully_converged)
    ))

    # Convergence Fallback: if stalled below 35% strain (t < 0.7778), retry with B-bar (KEYOPT(1)=0) + Mixed u-P (KEYOPT(6)=1)
    used_fallback = False
    if max_time < TARGET_MIN_TIME_FOR_35PCT:
        log("Attempt 1 reached %.2f%% (< 35%% target). Retrying with PLANE182 Full Integration / B-bar (KEYOPT(1)=0) + Mixed u-P (KEYOPT(6)=1)..." % max_strain_att1)
        used_fallback = True
        formulation_used = "PLANE182_Bbar_uP (K1=0,K6=1)"
        set_plane182_keyopts(0, "Full Integration / B-bar fallback")
        sol.ClearGeneratedData()
        sol.Solve(True)
        verify_ds_dat()

        time_sets, max_time, fully_converged, has_999999 = inspect_convergence()
        log("Attempt 2 (K1=0, K6=1 B-bar) complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), Status=%s, FullyConv=%s" % (
            len(time_sets), max_time, max_time * MAX_STRAIN_PCT, str(sol.Status), str(fully_converged)
        ))

    if not time_sets:
        raise RuntimeError("No converged substeps available for %s!" % DESIGN_NAME)

    # 6. Extract Substep Time History
    extract_times = select_extraction_times(time_sets, max_points=120)
    log("Extracting %d of %d converged substeps (depth_scale=%.1f)..." % (
        len(extract_times), len(time_sets), depth_scale
    ))

    result_objs = [res_force, res_top_uy, res_left_ux, res_right_ux, res_eq_strain, res_vm, res_se, res_stab]

    history = [{
        "Time_s": 0.0,
        "Disp_Y_mm": 0.0,
        "Eng_Strain": 0.0,
        "Force_Y_N": 0.0,
        "Nominal_Stress_MPa": 0.0,
        "Ux_Left_mm": 0.0,
        "Ux_Right_mm": 0.0,
        "Lat_Strain": 0.0,
        "Eff_Poisson_nu21": "",
        "Max_Eq_Elastic_Strain": 0.0,
        "Max_VonMises_MPa": 0.0,
        "Total_Strain_Energy_mJ": 0.0,
        "Mech_Strain_Energy_mJ": 0.0,
        "Stab_Energy_mJ": 0.0,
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
        # Signed compression convention: inward contraction (Lat_Strain < 0) gives nu21 < 0 for auxetics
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
            "Time_s": round(t_val, 6),
            "Disp_Y_mm": round(disp_y, 6),
            "Eng_Strain": round(eng_strain, 6),
            "Force_Y_N": round(force_y, 4),
            "Nominal_Stress_MPa": round(nom_stress, 6),
            "Ux_Left_mm": round(ux_left, 6),
            "Ux_Right_mm": round(ux_right, 6),
            "Lat_Strain": round(lat_strain, 6),
            "Eff_Poisson_nu21": round(nu21, 6),
            "Max_Eq_Elastic_Strain": round(max_eq_strain, 6),
            "Max_VonMises_MPa": round(max_vm, 4),
            "Total_Strain_Energy_mJ": round(cum_energy_mJ, 4),
            "Mech_Strain_Energy_mJ": round(mech_se, 4),
            "Stab_Energy_mJ": round(stab_e, 4),
        })

    if not os.path.exists(RESULTS_DIR):
        os.makedirs(RESULTS_DIR)
    csv_path = os.path.join(RESULTS_DIR, "%s_history_p2c.csv" % DESIGN_NAME)
    cols = [
        "Time_s", "Disp_Y_mm", "Eng_Strain", "Force_Y_N", "Nominal_Stress_MPa",
        "Ux_Left_mm", "Ux_Right_mm", "Lat_Strain", "Eff_Poisson_nu21",
        "Max_Eq_Elastic_Strain", "Max_VonMises_MPa",
        "Total_Strain_Energy_mJ", "Mech_Strain_Energy_mJ", "Stab_Energy_mJ",
    ]
    with open(csv_path, "w") as fp:
        w = csv.DictWriter(fp, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for row in history:
            w.writerow({k: row[k] for k in cols})

    last_row = history[-1]
    final_stab_ratio_pct = 0.0
    if last_row["Mech_Strain_Energy_mJ"] > 1e-6:
        final_stab_ratio_pct = 100.0 * abs(last_row["Stab_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]
    se_diff_pct = 0.0
    if last_row["Mech_Strain_Energy_mJ"] > 1e-6:
        se_diff_pct = 100.0 * (last_row["Total_Strain_Energy_mJ"] - last_row["Mech_Strain_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]

    log("Exported %s (%d rows) | Form=%s | Final Strain=%.2f%%, F=%.2f N, Work=%.1f mJ vs Mech_SE=%.1f mJ (%+.2f%%), E_stab/E_strain: final=%.3f%%, max=%.3f%%" % (
        csv_path, len(history), formulation_used, last_row["Eng_Strain"] * 100.0, last_row["Force_Y_N"],
        last_row["Total_Strain_Energy_mJ"], last_row["Mech_Strain_Energy_mJ"], se_diff_pct,
        final_stab_ratio_pct, max_stab_ratio_pct
    ))

    # 7. Export 3 True-Scale (1.0x) Deformed Equivalent Elastic Strain PNGs (~20%, ~30%, max/~40-45%)
    if not os.path.exists(IMAGES_DIR):
        os.makedirs(IMAGES_DIR)

    t_20 = min(time_sets, key=lambda t: abs(t - (20.0 / MAX_STRAIN_PCT)))
    t_30 = min(time_sets, key=lambda t: abs(t - (30.0 / MAX_STRAIN_PCT)))
    t_max = time_sets[-1]

    img_settings = MGraphics.GraphicsImageExportSettings()
    img_settings.CurrentGraphicsDisplay = False
    img_settings.Width = 1920
    img_settings.Height = 1280
    img_settings.Resolution = GraphicsResolutionType.HighResolution
    img_settings.Background = GraphicsBackgroundType.White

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
        except Exception:
            pass
        try:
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
        sz = os.path.getsize(out_png) if os.path.exists(out_png) else -1
        log("Exported contour PNG @ t=%.4f s (%.1f%% strain) -> %s (bytes=%d)" % (
            t_target, t_target * MAX_STRAIN_PCT, out_png, sz
        ))

    png_20 = os.path.join(IMAGES_DIR, "%s_p2c_strain_20pct.png" % DESIGN_NAME)
    png_30 = os.path.join(IMAGES_DIR, "%s_p2c_strain_30pct.png" % DESIGN_NAME)
    png_max = os.path.join(IMAGES_DIR, "%s_p2c_strain_max.png" % DESIGN_NAME)
    export_strain_contour(t_20, png_20)
    export_strain_contour(t_30, png_30)
    export_strain_contour(t_max, png_max)

    meta = {
        "Design": DESIGN_NAME,
        "Element_Order": "Linear (PLANE182)",
        "Global_Size_mm": global_size_used,
        "Nodes": n_nodes,
        "Elements": n_elems,
        "Min_Element_Quality": round(min_q, 4) if not math.isnan(min_q) else None,
        "Avg_Element_Quality": round(avg_q, 4) if not math.isnan(avg_q) else None,
        "Max_Skewness": round(max_skew, 4) if not math.isnan(max_skew) else None,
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
        "SE_Diff_pct": round(se_diff_pct, 3),
        "History_CSV": csv_path,
        "PNG_20pct": png_20,
        "PNG_30pct": png_30,
        "PNG_Max": png_max,
        "T_20_s": round(t_20, 4),
        "T_30_s": round(t_30, 4),
        "T_Max_s": round(t_max, 4),
    }
    with open(META_JSON, "w") as fp:
        json.dump(meta, fp, indent=2)
    log("DONE! Saved metadata to %s" % META_JSON)


try:
    run_plane182_solve()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
