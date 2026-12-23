# -*- coding: utf-8 -*-
"""
Phase 2 - Script 2B: Deep-Strain 40% Convergence Upgrade (Mixed u-P + Unsymmetric NR
+ 5e-4/1e-3 Energy Stabilization + Soft Self-Contact FKN=0.05, TrimContact=Off)
===================================================================================
Executed inside systems 02_Conventional_Hex, 03_Uniform_Auxetic, 04_Graded_Auxetic
by phase2b_deep_strain.wbjn.

Expects globals injected before exec:
    DESIGN_NAME   (str)  e.g. "02_Conventional_Hex"
    RESULTS_DIR   (str)  phase2_solve/results_40pct
    IMAGES_DIR    (str)  phase2_solve/images_40pct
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


def log(msg):
    line = "[DEEP40 | %s] %s" % (DESIGN_NAME, msg)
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


def get_ns_mean_x_mm(ns):
    if ns is None or ns.Location is None:
        return None
    geo_data = ExtAPI.DataModel.GeoData
    sample_max = 0.0
    for asm in geo_data.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                for e in list(gbody.Edges)[:10]:
                    for v in e.Vertices:
                        sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)))
    len_scale = 1.0 if sample_max > 1.0 else 1000.0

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


def select_extraction_times(all_times, max_points=90):
    """
    Preserve all substeps if count <= max_points; otherwise retain dense uniform
    coverage plus initial substeps, transition points around 20%/30%/35%, and final point
    so extraction completes quickly while preserving full curve fidelity.
    """
    n = len(all_times)
    if n <= max_points:
        return list(all_times)

    chosen = set()
    # Always keep first 8 substeps and last 4 substeps
    for i in range(min(8, n)):
        chosen.add(i)
    for i in range(max(0, n - 4), n):
        chosen.add(i)
    # Keep closest points to key strain milestones (10%, 20%, 30%, 35%, 40%)
    for target_t in (0.25, 0.50, 0.75, 0.875, 1.0):
        idx = min(range(n), key=lambda k: abs(all_times[k] - target_t))
        chosen.add(idx)
    # Fill remaining budget evenly by time
    step = float(n - 1) / float(max_points - 1)
    for k in range(max_points):
        chosen.add(int(round(k * step)))

    return [all_times[i] for i in sorted(chosen)]


def run_deep_solve():
    log("Starting Phase 2B Deep-Strain 40% upgrade...")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    # 1. Mixed u-P Element Formulation (KEYOPT(6)=1 on PLANE183) under Surface Body
    bodies = list(Model.Geometry.GetChildren(DataModelObjectCategory.Body, True))
    if not bodies:
        raise RuntimeError("No bodies found in Geometry!")
    depth_scale = 60.0
    for b in bodies:
        b.Material = "TPU_95A_Hyperelastic"
        thk_val = q_val(b.Thickness) if hasattr(b, "Thickness") else 0.0
        if abs(thk_val) > 1e-6:
            depth_scale = 1.0
        # Remove any prior APDL command snippets on this body to avoid duplicates
        for old_cmd in list(b.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
            try:
                old_cmd.Delete()
            except Exception:
                pass
        cmd = b.AddCommandSnippet()
        cmd.Name = "Mixed_uP_PLANE183"
        cmd.Input = "keyopt,matid,6,1"
        log("Added APDL Command Snippet on '%s': keyopt,matid,6,1 (depth_scale=%.1f)" % (b.Name, depth_scale))

    ns_bottom = find_ns("NS_Bottom_Edge")
    ns_top = find_ns("NS_Top_Edge")
    ns_left_mid = find_ns("NS_Left_Mid_Monitor")
    ns_right_mid = find_ns("NS_Right_Mid_Monitor")
    ns_self = find_ns("NS_Self_Contact")

    if not all([ns_bottom, ns_top, ns_left_mid, ns_right_mid, ns_self]):
        raise RuntimeError("Missing required Named Selections!")

    x_left_0 = get_ns_mean_x_mm(ns_left_mid)
    x_right_0 = get_ns_mean_x_mm(ns_right_mid)
    w0_mm = abs(x_right_0 - x_left_0)
    log("Monitor span: X_left=%.4f mm, X_right=%.4f mm -> W0=%.4f mm" % (x_left_0, x_right_0, w0_mm))

    # 2. Build Corner-Safe Self-Contact Scoping (NS_Self_Contact_Walls)
    # Exclude r=0.40 mm concave fillet arcs (len <= 0.78 mm) and tiny corner trim stubs (< 1.2 mm)
    # so adjacent flanks of a folding concave fillet never trigger spurious self-penetration,
    # while 100% of straight cell walls and faceplate ceilings remain active for real densification contact.
    geo_data = ExtAPI.DataModel.GeoData
    sample_max = 0.0
    for asm in geo_data.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                for e in list(gbody.Edges)[:10]:
                    for v in e.Vertices:
                        sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)))
    len_scale = 1.0 if sample_max > 1.0 else 1000.0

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

    # Detect un-filleted sharp concave corners at Y=0 and Y=36 faceplate-strut junctions
    # (vertices shared by >= 2 kept straight edges where at least one lies on Y=0 or Y=36)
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
    log("Built NS_Self_Contact_Walls: kept=%d straight wall edges (>=1.2 mm), excluded=%d fillet arcs/stubs, sharp Y=0/36 corners=%d" % (
        len(wall_edge_ids), skipped_arc_or_short, len(sharp_fp_corners)
    ))

    # Self-Contact Refinement (Pinball=0.35 mm, FKN=0.05, TrimContact=Off, scoped to NS_Self_Contact_Walls)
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

    # Remove any prior contact command snippets, then add corner-trim + FTOLN snippet
    for old_ccmd in list(contact.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
        try:
            old_ccmd.Delete()
        except Exception:
            pass
    ccmd = contact.AddCommandSnippet()
    ccmd.Name = "Corner_Safe_SelfContact_FTOLN"
    apdl_lines = [
        "! Match FTOLN=0.25 to soft FKN=0.05 so soft contact ramp does not false-trigger penetration bisection",
        "rmod,cid,4,0.25",
        "! Remove only CONTA172/TARGE169 elements within 0.45 mm of un-filleted sharp Y=0/36 corners",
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
    log("Added Contact APDL Snippet: FTOLN=0.25 + 0.45 mm buffer around %d sharp Y=0/36 corners" % len(sharp_fp_corners))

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

    # Set Trim Contact = Off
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
    log("Updated Self-Contact: Pinball=0.35 mm, FKN=0.05, TrimContact=Off (set=%s)" % str(trim_set))

    # 3. Nonlinear Analysis Settings (Unsymmetric NR, Substeps 60/30/2000, Stab Energy 5e-4)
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

    # Unsymmetric Newton-Raphson for frictional self-contact & negative-slope buckling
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
    log("NewtonRaphsonOption = Unsymmetric (set=%s)" % str(nr_set))

    settings.AutomaticTimeStepping = AutomaticTimeStepping.On
    settings.DefineBy = TimeStepDefineByType.Substeps
    settings.InitialSubsteps = 60
    settings.MinimumSubsteps = 30
    settings.MaximumSubsteps = 2000
    settings.StoreResultsAt = TimePointsOptions.AllTimePoints

    # Add an explicit Analysis-level APDL snippet to guarantee exact MAPDL STABILIZE ratio
    # (Mechanical ACT hides EnergyDissipationRatio behind a per-step setter in some builds).
    for old_acmd in list(analysis.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
        try:
            old_acmd.Delete()
        except Exception:
            pass
    stab_cmd = analysis.AddCommandSnippet()
    stab_cmd.Name = "Exact_Stabilization_Control"

    def configure_stabilization(ratio):
        settings.Stabilization = StabilizationType.Constant
        try:
            settings.StabilizationMethod = StabilizationMethod.Energy
        except Exception:
            set_attr_safe(settings, "Method", StabilizationMethod.Energy)
        set_attr_safe(settings, "ActivationForFirstSubstep", False)
        # Try every Mechanical ACT property/setter name for Energy Dissipation Ratio
        for pname in ("EnergyDissipationRatio", "StabilizationEnergyDissipationRatio", "DissipationRatio"):
            if hasattr(settings, pname):
                set_attr_safe(settings, pname, ratio)
        for mname in ("SetEnergyDissipationRatio", "SetStabilizationEnergyDissipationRatio"):
            if hasattr(settings, mname):
                try:
                    getattr(settings, mname)(1, ratio)
                except Exception:
                    pass
        # Authoritative MAPDL override right before SOLVE:
        stab_cmd.Input = "stabilize,constant,energy,%.6g,no,0.2\nneqit,40" % ratio
        log("Configured Stabilization: stabilize,constant,energy,%.6g,no,0.2 + neqit,40" % ratio)

    # Ensure Fixed Support & Displacement exist cleanly (already present from Script 2)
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
        disp.YComponent.Output.DiscreteValues = [Quantity("0 [mm]"), Quantity("-14.4 [mm]")]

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

    # 4. Run Attempt 1: Stabilization Energy Dissipation Ratio = 5e-4
    stab_ratio_used = 5.0e-4
    configure_stabilization(stab_ratio_used)
    sol.ClearGeneratedData()
    log("Launching Deep-Strain Solve (Attempt 1: keyopt(6)=1, Unsymmetric NR, Stab=5e-4, Substeps=60/30/2000)...")
    sol.Solve(True)

    # Confirm keyopt, nropt, stabilize in ds.dat
    try:
        ds_dat = os.path.join(analysis.WorkingDir, "ds.dat")
        if os.path.exists(ds_dat):
            with open(ds_dat, "r") as dfp:
                for line in dfp:
                    lo = line.lower()
                    if ("keyopt" in lo and ",6,1" in lo) or "nropt" in lo or "stabilize," in lo:
                        log("  ds.dat verified: " + line.strip())
    except Exception:
        pass

    time_sets, max_time, fully_converged, has_999999 = inspect_convergence()
    log("Attempt 1 (Stab=5e-4) complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), Status=%s, FullyConv=%s" % (
        len(time_sets), max_time, max_time * 40.0, str(sol.Status), str(fully_converged)
    ))

    # Retry ONCE at 1e-3 ONLY if stalled before 35% strain (t < 0.875)
    if max_time < 0.875:
        log("Stalled before 35%% strain (%.2f%%). Retrying ONCE with Stabilization Energy Ratio = 1e-3..." % (max_time * 40.0))
        stab_ratio_used = 1.0e-3
        configure_stabilization(stab_ratio_used)
        sol.ClearGeneratedData()
        sol.Solve(True)
        time_sets, max_time, fully_converged, has_999999 = inspect_convergence()
        log("Attempt 2 (Stab=1e-3) complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), Status=%s, FullyConv=%s" % (
            len(time_sets), max_time, max_time * 40.0, str(sol.Status), str(fully_converged)
        ))

    if not time_sets:
        raise RuntimeError("No converged substeps available for %s!" % DESIGN_NAME)

    # 5. Extract Substep Time History
    extract_times = select_extraction_times(time_sets, max_points=90)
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
        eng_strain = disp_y / 36.0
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
    csv_path = os.path.join(RESULTS_DIR, "%s_history.csv" % DESIGN_NAME)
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

    log("Exported %s (%d rows) | Final Strain=%.2f%%, F=%.2f N, Work=%.1f mJ vs Mech_SE=%.1f mJ (%+.2f%%), E_stab/E_strain: final=%.3f%%, max=%.3f%%" % (
        csv_path, len(history), last_row["Eng_Strain"] * 100.0, last_row["Force_Y_N"],
        last_row["Total_Strain_Energy_mJ"], last_row["Mech_Strain_Energy_mJ"], se_diff_pct,
        final_stab_ratio_pct, max_stab_ratio_pct
    ))

    # 6. Export 3 True-Scale (1.0x) Deformed Equivalent Elastic Strain PNGs (~20%, ~30%, max/~40%)
    if not os.path.exists(IMAGES_DIR):
        os.makedirs(IMAGES_DIR)

    t_20 = min(time_sets, key=lambda t: abs(t - 0.50))
    t_30 = min(time_sets, key=lambda t: abs(t - 0.75))
    t_40 = time_sets[-1]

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
            cam.FocalPoint = _Point([0.0, 16.0, 0.0], "mm")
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
            t_target, t_target * 40.0, out_png, sz
        ))

    png_20 = os.path.join(IMAGES_DIR, "%s_strain_20pct.png" % DESIGN_NAME)
    png_30 = os.path.join(IMAGES_DIR, "%s_strain_30pct.png" % DESIGN_NAME)
    png_40 = os.path.join(IMAGES_DIR, "%s_strain_40pct.png" % DESIGN_NAME)
    export_strain_contour(t_20, png_20)
    export_strain_contour(t_30, png_30)
    export_strain_contour(t_40, png_40)

    meta = {
        "Design": DESIGN_NAME,
        "W0_mm": round(w0_mm, 4),
        "Converged_Substeps_Total": len(time_sets),
        "Extracted_Rows": len(history),
        "Max_Time_s": round(max_time, 6),
        "Converged_Strain_pct": round(last_row["Eng_Strain"] * 100.0, 3),
        "Fully_Converged_40pct": fully_converged,
        "Stabilized": True,
        "Stab_Ratio_Setting": stab_ratio_used,
        "Final_Stab_Energy_Ratio_pct": round(final_stab_ratio_pct, 4),
        "Max_Stab_Ratio_pct": round(max_stab_ratio_pct, 4),
        "Final_Force_N": last_row["Force_Y_N"],
        "Final_Work_mJ": last_row["Total_Strain_Energy_mJ"],
        "Final_Mech_SE_mJ": last_row["Mech_Strain_Energy_mJ"],
        "SE_Diff_pct": round(se_diff_pct, 3),
        "History_CSV": csv_path,
        "PNG_20pct": png_20,
        "PNG_30pct": png_30,
        "PNG_40pct": png_40,
        "T_20_s": round(t_20, 4),
        "T_30_s": round(t_30, 4),
        "T_40_s": round(t_40, 4),
    }
    with open(META_JSON, "w") as fp:
        json.dump(meta, fp, indent=2)
    log("DONE! Saved metadata to %s" % META_JSON)


try:
    run_deep_solve()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
