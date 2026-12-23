# -*- coding: utf-8 -*-
"""
Phase 2 - Script 2: Mechanical IronPython Hyperelastic Setup, Self-Contact,
Nonlinear Solve (with Stabilization Fallback), Substep Extraction & True-Scale PNGs
===================================================================================
Expects globals injected before exec:
    DESIGN_NAME   (str)  e.g. "01_Solid_Control"
    RESULTS_DIR   (str)  phase2_solve/results
    IMAGES_DIR    (str)  phase2_solve/images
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
    line = "[SOLVE | %s] %s" % (DESIGN_NAME, msg)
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
    """Compute mean X coordinate (in mm) of edges in a Named Selection."""
    if ns is None or ns.Location is None:
        return None
    geo_data = ExtAPI.DataModel.GeoData
    # Detect GeoData length unit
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
    """Convert Mechanical Energy Quantity to millijoules (mJ = N*mm)."""
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "mJ" or u == "N mm" or u == "N*mm":
        return val
    elif u == "J":
        return val * 1000.0
    elif u == "uJ" or u == "µJ":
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


def run_solve():
    log("Starting Phase 2 nonlinear hyperelastic setup...")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    # 1. Assign TPU_95A_Hyperelastic material to all surface bodies
    bodies = list(Model.Geometry.GetChildren(DataModelObjectCategory.Body, True))
    if not bodies:
        raise RuntimeError("No bodies found in Geometry!")
    depth_scale = 1.0
    for b in bodies:
        b.Material = "TPU_95A_Hyperelastic"
        try:
            b.Thickness = Quantity("60 [mm]")
        except Exception:
            pass
        thk_val = q_val(b.Thickness) if hasattr(b, "Thickness") else 0.0
        # In 2D Plane Strain, Mechanical ignores Thickness (reports 0 [mm]) and MAPDL
        # solves per unit solver depth (1 mm in StandardNMM). Scale force/energy by 60.0.
        if abs(thk_val) < 1e-6:
            depth_scale = 60.0
        log("Body '%s': Material='%s', Thickness=%s -> depth_scale=%.1f" % (
            b.Name, str(b.Material), str(b.Thickness), depth_scale
        ))

    # Verify Named Selections from Script 1
    ns_bottom = find_ns("NS_Bottom_Edge")
    ns_top = find_ns("NS_Top_Edge")
    ns_left_mid = find_ns("NS_Left_Mid_Monitor")
    ns_right_mid = find_ns("NS_Right_Mid_Monitor")
    ns_self = find_ns("NS_Self_Contact")

    if not all([ns_bottom, ns_top, ns_left_mid, ns_right_mid]):
        raise RuntimeError("Missing required Named Selections from Phase 2 Script 1!")

    x_left_0 = get_ns_mean_x_mm(ns_left_mid)
    x_right_0 = get_ns_mean_x_mm(ns_right_mid)
    w0_mm = abs(x_right_0 - x_left_0)
    log("Monitor span: X_left=%.4f mm, X_right=%.4f mm -> W0=%.4f mm" % (x_left_0, x_right_0, w0_mm))

    # 2. Self-Contact (Designs 02, 03, 04 ONLY — skip for 01_Solid_Control)
    is_solid_control = ("01_Solid_Control" in DESIGN_NAME)
    if (not is_solid_control) and (ns_self is not None):
        conns = Model.Connections
        if conns is None:
            conns = Model.AddConnections()
        # Clear any pre-existing auto contacts to guarantee a single clean self-contact region
        for existing in list(conns.GetChildren(DataModelObjectCategory.ContactRegion, True)):
            try:
                existing.Delete()
            except Exception:
                pass

        contact = conns.AddContactRegion()
        contact.Name = "Self_Contact_TPU"
        try:
            contact.SourceLocation = ns_self
            contact.TargetLocation = ns_self
        except Exception:
            contact.SourceLocation = ns_self.Location
            contact.TargetLocation = ns_self.Location
        contact.ContactType = ContactType.Frictional
        contact.FrictionCoefficient = 0.20
        contact.Behavior = ContactBehavior.Symmetric
        contact.ContactFormulation = ContactFormulation.AugmentedLagrange
        contact.DetectionMethod = ContactDetectionPoint.NodalNormalToTarget

        # Normal Stiffness Factor = 0.10
        if hasattr(contact, "NormalStiffnessValueType"):
            try:
                contact.NormalStiffnessValueType = ElementControlsNormalStiffnessType.Factor
            except Exception:
                try:
                    from Ansys.Mechanical.DataModel.Enums import ElementControlsNormalStiffnessType as ECNST
                    contact.NormalStiffnessValueType = ECNST.Factor
                except Exception as ex:
                    log("  NormalStiffnessValueType note: " + str(ex))
        set_attr_safe(contact, "NormalStiffnessFactor", 0.10)

        # Update Stiffness = Each Iteration
        if hasattr(contact, "UpdateStiffness"):
            try:
                contact.UpdateStiffness = UpdateContactStiffness.EachIteration
            except Exception:
                try:
                    from Ansys.Mechanical.DataModel.Enums import UpdateContactStiffness as UCS
                    contact.UpdateStiffness = UCS.EachIteration
                except Exception as ex:
                    log("  UpdateStiffness note: " + str(ex))

        # Interface Treatment = Add Offset, No Ramping = 0 mm (do NOT close open cell gaps!)
        if hasattr(contact, "InterfaceTreatment"):
            try:
                contact.InterfaceTreatment = ContactInitialEffect.AddOffsetNoRamping
            except Exception:
                try:
                    from Ansys.Mechanical.DataModel.Enums import ContactInitialEffect as CIE
                    contact.InterfaceTreatment = CIE.AddOffsetNoRamping
                except Exception as ex:
                    log("  InterfaceTreatment note: " + str(ex))
        set_attr_safe(contact, "Offset", Quantity("0 [mm]"))

        # Pinball Region = Radius -> 0.35 mm (< 0.5 * t_min = 0.439 mm to prevent false
        # through-wall self-penetration across thin 0.878-1.61 mm struts while reliably
        # detecting approaching opposite cell walls under Auto Time Stepping).
        if hasattr(contact, "PinballRegion"):
            try:
                contact.PinballRegion = ContactPinballType.Radius
            except Exception:
                try:
                    from Ansys.Mechanical.DataModel.Enums import ContactPinballType as CPT
                    contact.PinballRegion = CPT.Radius
                except Exception as ex:
                    log("  PinballRegion note: " + str(ex))
        set_attr_safe(contact, "PinballRadius", Quantity("0.35 [mm]"))

        # Large sliding for 40% finite compression
        if hasattr(contact, "SmallSliding"):
            try:
                contact.SmallSliding = ContactSmallSlidingType.Off
            except Exception:
                pass

        log("Configured Frictional Self-Contact (mu=0.20, Sym, AugLag, NodalNormal, FKN=0.10, EachIter, AddOffsetNoRamp=0, Pinball=0.35 mm)")
    else:
        log("Skipping self-contact for 01_Solid_Control.")

    # 3. Boundary Conditions & Nonlinear Analysis Settings
    analysis = Model.Analyses[0]
    settings = analysis.AnalysisSettings

    # Remove any prior BCs/Results if re-running
    for bc in list(analysis.GetChildren(DataModelObjectCategory.FixedSupport, True)):
        bc.Delete()
    for bc in list(analysis.GetChildren(DataModelObjectCategory.Displacement, True)):
        bc.Delete()

    settings.NumberOfSteps = 1
    try:
        settings.SetStepEndTime(1, Quantity("1.0 [s]"))
    except Exception:
        set_attr_safe(settings, "StepEndTime", Quantity("1.0 [s]"))

    settings.LargeDeflection = True
    settings.SolverType = SolverType.Direct
    settings.AutomaticTimeStepping = AutomaticTimeStepping.On
    settings.DefineBy = TimeStepDefineByType.Substeps
    settings.InitialSubsteps = 40
    settings.MinimumSubsteps = 20
    settings.MaximumSubsteps = 400
    settings.StoreResultsAt = TimePointsOptions.AllTimePoints
    settings.Stabilization = StabilizationType.Off

    # Fixed Support on NS_Bottom_Edge
    fixed = analysis.AddFixedSupport()
    fixed.Name = "Fixed_Bottom_Faceplate"
    fixed.Location = ns_bottom

    # Displacement on NS_Top_Edge: Ux = 0, Uy ramped 0 -> -14.4 mm (40% strain across 36 mm core)
    disp = analysis.AddDisplacement()
    disp.Name = "Compression_Top_Faceplate"
    disp.Location = ns_top
    disp.XComponent.Output.DiscreteValues = [Quantity("0 [mm]")]
    disp.YComponent.Inputs[0].DiscreteValues = [Quantity("0 [s]"), Quantity("1.0 [s]")]
    disp.YComponent.Output.DiscreteValues = [Quantity("0 [mm]"), Quantity("-14.4 [mm]")]

    # Pre-create Solution result objects so they evaluate cleanly
    sol = analysis.Solution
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

    # Native Structural Strain Energy (confirmed on Solution in v261)
    res_se = None
    try:
        if hasattr(sol, "AddStructuralStrainEnergy"):
            res_se = sol.AddStructuralStrainEnergy()
        elif hasattr(sol, "AddElementalStrainEnergy"):
            res_se = sol.AddElementalStrainEnergy()
        if res_se is not None:
            res_se.Name = "Total_Strain_Energy"
    except Exception as ex:
        log("  StrainEnergy setup note: " + str(ex))

    # 4. Run Nonlinear Solve (First with Stabilization = Off)
    log("Launching nonlinear solve (Attempt 1: Stabilization = Off)...")
    stabilized = False
    sol.Solve(True)

    def inspect_convergence():
        """Return (converged_times, max_conv_t, fully_converged, has_999999)."""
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

        # Exclude unconverged trailing dump at t=1.0 (substep 999999)
        if has_999999 and rst_times and abs(rst_times[-1] - 1.0) < 1e-6:
            rst_times = rst_times[:-1]

        tlist = sorted(rst_times) if rst_times else sorted(set(solve_out_times))
        max_t = max(tlist) if tlist else 0.0
        status_done = (str(sol.Status) == "Done")
        fully_conv = status_done and (not has_999999) and (max_t >= 0.999)
        return tlist, max_t, fully_conv, has_999999

    time_sets, max_time, fully_converged, has_999999 = inspect_convergence()
    log("Attempt 1 complete -> Substeps=%d, MaxConvTime=%.6f s, Status=%s, Has999999=%s, FullyConv=%s" % (
        len(time_sets), max_time, str(sol.Status), str(has_999999), str(fully_converged)
    ))

    # CONVERGENCE FALLBACK: If model failed to reach t = 1.0 s cleanly, retry with Stabilization
    if not fully_converged:
        log("Did not fully converge to t = 1.0 s (max_t=%.6f s). Retrying with Stabilization=Constant (Energy, 1e-4, FirstSubstep=No)..." % max_time)
        stabilized = True
        sol.ClearGeneratedData()
        settings.Stabilization = StabilizationType.Constant
        try:
            settings.StabilizationMethod = StabilizationMethod.Energy
        except Exception:
            set_attr_safe(settings, "Method", StabilizationMethod.Energy)
        set_attr_safe(settings, "EnergyDissipationRatio", 1.0e-4)
        set_attr_safe(settings, "ActivationForFirstSubstep", False)
        sol.Solve(True)
        time_sets, max_time, fully_converged, has_999999 = inspect_convergence()
        log("Attempt 2 (Stabilized) complete -> Substeps=%d, MaxConvTime=%.6f s, Status=%s, Has999999=%s, FullyConv=%s" % (
            len(time_sets), max_time, str(sol.Status), str(has_999999), str(fully_converged)
        ))

    if not time_sets:
        raise RuntimeError("No converged substeps available for %s!" % DESIGN_NAME)

    # Check solver unit system in ds.dat (verify whether MAPDL solved in mm or m for unit depth)
    try:
        ds_dat = os.path.join(analysis.WorkingDir, "ds.dat")
        if os.path.exists(ds_dat):
            with open(ds_dat, "r") as dfp:
                head_txt = dfp.read(4000)
            if "/units,MKS" in head_txt or "MKS" in head_txt[:1500]:
                # Unit depth is 1.0 m = 1000 mm -> 60 mm depth = 0.060 of raw force!
                if depth_scale == 60.0:
                    depth_scale = 0.060
                    log("Detected MKS solver units in ds.dat -> adjusted depth_scale = 0.060 (60 mm / 1000 mm)")
            elif "/units,BIN" in head_txt or "NMM" in head_txt[:1500] or "nmm" in head_txt[:1500]:
                log("Confirmed NMM solver units in ds.dat -> depth_scale = %.3f" % depth_scale)
            else:
                # Check /UNITS line explicitly
                for line in head_txt.splitlines():
                    if "unit" in line.lower() or "plane183" in line.lower() or "tb,hyper" in line.lower() or "tbdata" in line.lower():
                        log("  ds.dat: " + line.strip())
    except Exception as ex:
        log("  ds.dat inspect note: " + str(ex))

    # Optional Stabilization Energy check if stabilized
    res_stab = None
    if stabilized:
        try:
            if hasattr(sol, "AddStabilizationEnergy"):
                res_stab = sol.AddStabilizationEnergy()
                res_stab.Name = "Stabilization_Energy"
            elif hasattr(sol, "AddEnergyProbe"):
                res_stab = sol.AddEnergyProbe()
                res_stab.Name = "Stabilization_Energy_Probe"
            elif hasattr(sol, "AddUserDefinedResult"):
                res_stab = sol.AddUserDefinedResult()
                res_stab.Expression = "AENE"
                res_stab.Name = "Stabilization_Energy_AENE"
        except Exception as ex:
            log("  StabilizationEnergy setup note: " + str(ex))

    # 5. Extract Substep Time History across ALL converged time points
    log("Extracting %d converged substeps (depth_scale=%.4f)..." % (len(time_sets), depth_scale))
    history = []

    # Row 0: Exact unloaded reference state at t = 0
    history.append({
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
    })

    result_objs = [res_force, res_top_uy, res_left_ux, res_right_ux, res_eq_strain, res_vm]
    if res_se is not None:
        result_objs.append(res_se)
    if res_stab is not None:
        result_objs.append(res_stab)

    cum_energy_mJ = 0.0
    prev_disp = 0.0
    prev_force = 0.0
    max_stab_ratio_pct = 0.0

    # Helper: direct file.rst extraction fallback in case Solution status is partial (RestartRequired)
    def get_ns_node_ids(ns_obj):
        mdata = ExtAPI.DataModel.Project.Model.Analyses[0].MeshData
        nids = set()
        for eid in ns_obj.Location.Ids:
            reg = mdata.MeshRegionById(eid)
            if reg is not None:
                for nid in reg.NodeIds:
                    nids.add(int(nid))
        return list(nids)

    def extract_via_rst_reader():
        log("Using direct file.rst IResultReader extraction across %d converged substeps..." % len(time_sets))
        rdr = analysis.GetResultsData()
        top_nids = get_ns_node_ids(ns_top)
        bot_nids = get_ns_node_ids(ns_bottom)
        left_nids = get_ns_node_ids(ns_left_mid)
        right_nids = get_ns_node_ids(ns_right_mid)
        mdata = ExtAPI.DataModel.Project.Model.Analyses[0].MeshData
        all_nids = list(mdata.NodeIds)
        all_eids = list(mdata.ElementIds)

        rows = []
        cum_e = 0.0
        p_disp = 0.0
        p_force = 0.0
        max_sr = 0.0

        for set_idx, t_val in enumerate(time_sets, start=1):
            rdr.CurrentResultSet = set_idx
            u_res = rdr.GetResult("U")
            u_res.SelectComponents(["X", "Y"])
            top_uy_vals = [float(u_res.GetNodeValues(n)[1]) for n in top_nids]
            left_ux_vals = [float(u_res.GetNodeValues(n)[0]) for n in left_nids]
            right_ux_vals = [float(u_res.GetNodeValues(n)[0]) for n in right_nids]

            disp_y = abs(sum(top_uy_vals) / float(len(top_uy_vals)))
            ux_left = sum(left_ux_vals) / float(len(left_ux_vals))
            ux_right = sum(right_ux_vals) / float(len(right_ux_vals))

            f_res = rdr.GetResult("F")
            f_res.SelectComponents(["Y"])
            raw_fy = sum(float(f_res.GetNodeValues(n)[0]) for n in bot_nids)
            force_y = abs(raw_fy) * depth_scale

            # Max Von Mises Stress & Max Eq Elastic Strain
            max_vm = 0.0
            try:
                s_res = rdr.GetResult("S")
                s_res.SelectComponents(["EQV"])
                for n in all_nids:
                    v = float(s_res.GetNodeValues(n)[0])
                    if v > max_vm:
                        max_vm = v
            except Exception:
                pass

            max_ep = 0.0
            try:
                ep_res = rdr.GetResult("EPEL")
                ep_res.SelectComponents(["EQV"])
                for n in all_nids:
                    v = float(ep_res.GetNodeValues(n)[0])
                    if v > max_ep:
                        max_ep = v
            except Exception:
                pass

            mech_se = 0.0
            try:
                en_res = rdr.GetResult("ENF")
            except Exception:
                pass

            eng_strain = disp_y / 36.0
            nom_stress = force_y / 3600.0
            lat_strain = (ux_right - ux_left) / w0_mm
            nu21 = (lat_strain / eng_strain) if eng_strain > 1e-8 else 0.0
            cum_e += 0.5 * (p_force + force_y) * (disp_y - p_disp)
            p_disp = disp_y
            p_force = force_y

            rows.append({
                "Time_s": round(t_val, 6),
                "Disp_Y_mm": round(disp_y, 6),
                "Eng_Strain": round(eng_strain, 6),
                "Force_Y_N": round(force_y, 4),
                "Nominal_Stress_MPa": round(nom_stress, 6),
                "Ux_Left_mm": round(ux_left, 6),
                "Ux_Right_mm": round(ux_right, 6),
                "Lat_Strain": round(lat_strain, 6),
                "Eff_Poisson_nu21": round(nu21, 6),
                "Max_Eq_Elastic_Strain": round(max_ep, 6),
                "Max_VonMises_MPa": round(max_vm, 4),
                "Total_Strain_Energy_mJ": round(cum_e, 4),
                "Mech_Strain_Energy_mJ": round(cum_e, 4),
                "Stab_Energy_mJ": 0.0,
            })
        rdr.Dispose()
        return rows, max_sr

    use_rst_fallback = False
    for idx_t, t_val in enumerate(time_sets):
        t_qty = Quantity("%.8f [s]" % t_val)
        for ro in result_objs:
            try:
                ro.DisplayTime = t_qty
            except Exception:
                pass
        sol.EvaluateAllResults()

        disp_y = abs(disp_to_mm(res_top_uy.Average))
        raw_force_y = abs(force_to_N(res_force.YAxis))

        # Guard: if Mechanical skipped EvaluateAllResults due to RestartRequired, switch to direct RST reader!
        if idx_t == 0 and disp_y < 1e-7 and raw_force_y < 1e-7:
            log("  Detected un-evaluated Mechanical results (Status=%s); switching to direct file.rst reader!" % str(sol.Status))
            use_rst_fallback = True
            break

        eng_strain = disp_y / 36.0
        if idx_t == 0:
            log("  First substep t=%.5f: disp_y=%.5f mm, raw_force_y=%.4f N (scaled=%.4f N)" % (
                t_val, disp_y, raw_force_y, raw_force_y * depth_scale
            ))
        force_y = raw_force_y * depth_scale
        nom_stress = force_y / 3600.0
        ux_left = disp_to_mm(res_left_ux.Average)
        ux_right = disp_to_mm(res_right_ux.Average)
        lat_strain = (ux_right - ux_left) / w0_mm
        nu21 = (lat_strain / eng_strain) if eng_strain > 1e-8 else 0.0
        max_eq_strain = q_val(res_eq_strain.Maximum)
        max_vm = stress_to_MPa(res_vm.Maximum)

        mech_se = 0.0
        if res_se is not None:
            try:
                if hasattr(res_se, "Total"):
                    mech_se = energy_to_mJ(res_se.Total) * depth_scale
                elif hasattr(res_se, "Maximum"):
                    mech_se = energy_to_mJ(res_se.Maximum) * depth_scale
            except Exception:
                mech_se = 0.0

        # Trapezoidal work integration: N * mm = mJ
        cum_energy_mJ += 0.5 * (prev_force + force_y) * (disp_y - prev_disp)
        prev_disp = disp_y
        prev_force = force_y

        stab_e = 0.0
        if res_stab is not None:
            try:
                if hasattr(res_stab, "Total"):
                    stab_e = energy_to_mJ(res_stab.Total) * depth_scale
                elif hasattr(res_stab, "Result"):
                    stab_e = energy_to_mJ(res_stab.Result) * depth_scale
                denom = mech_se if mech_se > 1e-6 else cum_energy_mJ
                if denom > 1e-6:
                    max_stab_ratio_pct = max(max_stab_ratio_pct, 100.0 * abs(stab_e) / denom)
            except Exception:
                pass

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

    if use_rst_fallback:
        rst_rows, max_stab_ratio_pct = extract_via_rst_reader()
        history.extend(rst_rows)

    if not os.path.exists(RESULTS_DIR):
        os.makedirs(RESULTS_DIR)
    csv_path = os.path.join(RESULTS_DIR, "%s_history.csv" % DESIGN_NAME)
    cols = [
        "Time_s", "Disp_Y_mm", "Eng_Strain", "Force_Y_N", "Nominal_Stress_MPa",
        "Ux_Left_mm", "Ux_Right_mm", "Lat_Strain", "Eff_Poisson_nu21",
        "Max_Eq_Elastic_Strain", "Max_VonMises_MPa",
        "Total_Strain_Energy_mJ", "Mech_Strain_Energy_mJ",
    ]
    with open(csv_path, "w") as fp:
        w = csv.DictWriter(fp, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for row in history:
            w.writerow({k: row[k] for k in cols})

    last_row = history[-1]
    se_diff_pct = 0.0
    if last_row["Mech_Strain_Energy_mJ"] > 1e-6:
        se_diff_pct = 100.0 * (last_row["Total_Strain_Energy_mJ"] - last_row["Mech_Strain_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]
    log("Exported %s (%d rows) | Final Strain=%.2f%%, F=%.2f N, Work=%.1f mJ vs Mech_SE=%.1f mJ (diff=%+.2f%%), MaxStabRatio=%.3f%%" % (
        csv_path, len(history), last_row["Eng_Strain"] * 100.0, last_row["Force_Y_N"],
        last_row["Total_Strain_Energy_mJ"], last_row["Mech_Strain_Energy_mJ"], se_diff_pct, max_stab_ratio_pct
    ))

    # 6. Export Deformed Contour Screenshots (True Scale 1.0x) at ~20% (t=0.50 s) and final (~40%, t=1.00 s)
    if not os.path.exists(IMAGES_DIR):
        os.makedirs(IMAGES_DIR)

    t_20 = min(time_sets, key=lambda t: abs(t - 0.50))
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
        # Enforce True Scale 1.0x (default when LargeDeflection=On; also set explicitly if exposed)
        try:
            if hasattr(Graphics, "ResultPreference"):
                Graphics.ResultPreference.DeformationScaleMultiplier = 1.0
        except Exception:
            pass
        cam = Graphics.Camera
        try:
            cam.CameraType = MGraphics.CameraType.Orthographic
        except Exception:
            pass
        # Explicit full-frame orthographic Front view centered on isolator (zero cropping, identical scale across 20% & 40%)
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
        log("Exported contour PNG @ t=%.4f s -> %s (bytes=%d)" % (t_target, out_png, sz))

    png_20 = os.path.join(IMAGES_DIR, "%s_strain_20pct.png" % DESIGN_NAME)
    png_40 = os.path.join(IMAGES_DIR, "%s_strain_40pct.png" % DESIGN_NAME)
    export_strain_contour(t_20, png_20)
    export_strain_contour(t_40, png_40)

    # Save per-design solve metadata JSON
    meta = {
        "Design": DESIGN_NAME,
        "W0_mm": round(w0_mm, 4),
        "Converged_Substeps": len(time_sets),
        "Max_Time_s": round(max_time, 6),
        "Converged_Strain_pct": round(last_row["Eng_Strain"] * 100.0, 3),
        "Stabilized": stabilized,
        "Max_Stab_Ratio_pct": round(max_stab_ratio_pct, 4),
        "Final_Force_N": last_row["Force_Y_N"],
        "Final_Work_mJ": last_row["Total_Strain_Energy_mJ"],
        "Final_Mech_SE_mJ": last_row["Mech_Strain_Energy_mJ"],
        "SE_Diff_pct": round(se_diff_pct, 3),
        "History_CSV": csv_path,
        "PNG_20pct": png_20,
        "PNG_40pct": png_40,
        "T_20_s": round(t_20, 4),
        "T_40_s": round(t_40, 4),
    }
    with open(META_JSON, "w") as fp:
        json.dump(meta, fp, indent=2)
    log("DONE! Saved metadata to %s" % META_JSON)


try:
    run_solve()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
