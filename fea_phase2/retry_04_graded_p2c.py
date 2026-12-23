# -*- coding: utf-8 -*-
"""
Targeted Phase 2C Retry for 04_Graded_Auxetic ONLY:
Damps the t=0.3585 Stage-1 -> Stage-2 snap-through jump while keeping E_stab/E_strain < 2%.
"""

import csv
import json
import math
import os
import traceback

import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics

DESIGN_NAME = "04_Graded_Auxetic"
MAX_STROKE_MM = 16.2
CORE_HEIGHT_MM = 36.0
MAX_STRAIN_PCT = 45.0
TARGET_MIN_TIME_FOR_35PCT = 12.6 / 16.2  # 0.777778


def log(msg):
    line = "[P2C-04-RETRY] %s" % msg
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
    except Exception:
        pass
    return False


def find_ns(name):
    for ns in Model.NamedSelections.GetChildren(DataModelObjectCategory.NamedSelection, True):
        if ns.Name == name:
            return ns
    return None


def get_ns_mean_x_mm(ns):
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
                xs.append(float(ent.Centroid[0]) * len_scale)
            except Exception:
                for v in ent.Vertices:
                    xs.append(float(v.X) * len_scale)
    return sum(xs) / float(len(xs))


def energy_to_mJ(qty):
    val = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "J":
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


def run_retry():
    log("Starting targeted snap-through-damped retry for 04_Graded_Auxetic...")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    mesh = Model.Mesh
    n_nodes = int(mesh.Nodes)
    n_elems = int(mesh.Elements)
    log("Existing Linear PLANE182 mesh: Nodes=%d, Elements=%d" % (n_nodes, n_elems))

    bodies = list(Model.Geometry.GetChildren(DataModelObjectCategory.Body, True))
    depth_scale = 60.0
    body_cmds = []
    for b in bodies:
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

    def set_k1(k1_val, lbl):
        txt = (
            "keyopt,matid,1,%d   ! %s\n"
            "keyopt,matid,6,1   ! Mixed u-P formulation"
        ) % (k1_val, lbl)
        for cmd in body_cmds:
            cmd.Input = txt
        log("Set body KEYOPT(1)=%d (%s), KEYOPT(6)=1" % (k1_val, lbl))

    # Keep Contact KEYOPT(7)=0 (No Prediction) so dt stays large prior to contact; keep FTOLN=0.25
    conns = Model.Connections
    contact = list(conns.GetChildren(DataModelObjectCategory.ContactRegion, True))[0]
    for ccmd in list(contact.GetChildren(DataModelObjectCategory.CommandSnippet, True)):
        if "keyopt,cid,7,2" in ccmd.Input:
            ccmd.Input = ccmd.Input.replace("keyopt,cid,7,2   ! Reasonable time/load increment on contact status change\n", "")
            log("Removed keyopt,cid,7,2 (restored KEYOPT(7)=0).")

    analysis = Model.Analyses[0]
    settings = analysis.AnalysisSettings
    sol = analysis.Solution
    settings.InitialSubsteps = 80
    settings.MinimumSubsteps = 40
    settings.MaximumSubsteps = 3000

    # Locate Analysis-level APDL snippet and set snap-through damping + line search + neqit
    acmds = list(analysis.GetChildren(DataModelObjectCategory.CommandSnippet, True))
    stab_cmd = acmds[0] if acmds else analysis.AddCommandSnippet()
    stab_cmd.Name = "Exact_Stabilization_Control"

    def set_stab(ratio):
        for pname in ("EnergyDissipationRatio", "StabilizationEnergyDissipationRatio", "DissipationRatio"):
            if hasattr(settings, pname):
                set_attr_safe(settings, pname, ratio)
        for mname in ("SetEnergyDissipationRatio", "SetStabilizationEnergyDissipationRatio"):
            if hasattr(settings, mname):
                try:
                    getattr(settings, mname)(1, ratio)
                except Exception:
                    pass
        stab_cmd.Input = (
            "stabilize,constant,energy,%.6g,no,0.2\n"
            "neqit,40\n"
            "! Microscopic symmetry-breaking buckling imperfection (0.12 N total across 60 mm depth)\n"
            "nsel,s,loc,y,24.0,30.0\n"
            "nsel,r,loc,x,-1.0,1.0\n"
            "*get,_nimp,node,0,count\n"
            "*if,_nimp,gt,0,then\n"
            "  _n0 = ndnext(0)\n"
            "  f,_n0,fx,0.002\n"
            "*endif\n"
            "allsel,all"
        ) % ratio
        log("Configured stabilization=%.6g + neqit,40 + 0.12 N lateral buckling imperfection seed" % ratio)

    def inspect_conv():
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

    # Attempt A: Enhanced Strain (K1=2, K6=1) + Stab=5e-4 + 0.12 N symmetry-breaking imperfection seed
    stab_used = 5.0e-4
    form_used = "PLANE182_EnhStrain_uP (K1=2,K6=1)"
    set_k1(2, "Enhanced Strain formulation")
    set_stab(stab_used)
    sol.ClearGeneratedData()
    log("Launching Attempt A (K1=2, K6=1, Stab=5e-4, 0.12 N lateral buckling imperfection)...")
    sol.Solve(True)
    time_sets, max_time, fully_conv = inspect_conv()
    log("Attempt A complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), FullyConv=%s" % (
        len(time_sets), max_time, max_time * MAX_STRAIN_PCT, str(fully_conv)
    ))

    # Attempt B fallback ONLY if < 35% strain: B-bar (K1=0, K6=1) + Stab=1e-3 + 0.12 N imperfection
    if max_time < TARGET_MIN_TIME_FOR_35PCT:
        log("Attempt A reached %.2f%% (< 35%%). Launching Attempt B (B-bar K1=0, K6=1, Stab=1e-3)..." % (max_time * MAX_STRAIN_PCT))
        stab_used = 1.0e-3
        form_used = "PLANE182_Bbar_uP (K1=0,K6=1)"
        set_k1(0, "Full Integration / B-bar fallback")
        set_stab(stab_used)
        sol.ClearGeneratedData()
        sol.Solve(True)
        time_sets, max_time, fully_conv = inspect_conv()
        log("Attempt B complete -> Substeps=%d, MaxConvTime=%.6f s (%.2f%% strain), FullyConv=%s" % (
            len(time_sets), max_time, max_time * MAX_STRAIN_PCT, str(fully_conv)
        ))

    if not time_sets:
        raise RuntimeError("No converged substeps for 04_Graded_Auxetic!")

    # Re-fetch result objects by name
    res_map = {r.Name: r for r in sol.Children}
    res_force = res_map["Reaction_Force_Bottom"]
    res_top_uy = res_map["Top_Edge_Uy"]
    res_left_ux = res_map["Left_Mid_Ux"]
    res_right_ux = res_map["Right_Mid_Ux"]
    res_eq_strain = res_map["Eq_Elastic_Strain"]
    res_vm = res_map["VonMises_Stress"]
    res_se = res_map["Total_Strain_Energy"]
    res_stab = res_map["Stabilization_Energy"]
    result_objs = [res_force, res_top_uy, res_left_ux, res_right_ux, res_eq_strain, res_vm, res_se, res_stab]

    ns_left_mid = find_ns("NS_Left_Mid_Monitor")
    ns_right_mid = find_ns("NS_Right_Mid_Monitor")
    w0_mm = abs(get_ns_mean_x_mm(ns_right_mid) - get_ns_mean_x_mm(ns_left_mid))

    extract_times = select_extraction_times(time_sets, max_points=120)
    log("Extracting %d of %d converged substeps..." % (len(extract_times), len(time_sets)))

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

    for t_val in extract_times:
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

        history.append({
            "Time_s": round(t_val, 6), "Disp_Y_mm": round(disp_y, 6),
            "Eng_Strain": round(eng_strain, 6), "Force_Y_N": round(force_y, 4),
            "Nominal_Stress_MPa": round(nom_stress, 6), "Ux_Left_mm": round(ux_left, 6),
            "Ux_Right_mm": round(ux_right, 6), "Lat_Strain": round(lat_strain, 6),
            "Eff_Poisson_nu21": round(nu21, 6), "Max_Eq_Elastic_Strain": round(max_eq_strain, 6),
            "Max_VonMises_MPa": round(max_vm, 4), "Total_Strain_Energy_mJ": round(cum_energy_mJ, 4),
            "Mech_Strain_Energy_mJ": round(mech_se, 4), "Stab_Energy_mJ": round(stab_e, 4),
        })

    csv_path = os.path.join(RESULTS_DIR, "04_Graded_Auxetic_history_p2c.csv")
    cols = list(history[0].keys())
    with open(csv_path, "w") as fp:
        w = csv.DictWriter(fp, fieldnames=cols, lineterminator="\n")
        w.writeheader()
        for row in history:
            w.writerow({k: row[k] for k in cols})

    last_row = history[-1]
    final_stab_ratio_pct = (100.0 * abs(last_row["Stab_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]) if last_row["Mech_Strain_Energy_mJ"] > 1e-6 else 0.0
    se_diff_pct = (100.0 * (last_row["Total_Strain_Energy_mJ"] - last_row["Mech_Strain_Energy_mJ"]) / last_row["Mech_Strain_Energy_mJ"]) if last_row["Mech_Strain_Energy_mJ"] > 1e-6 else 0.0
    log("Exported %s (%d rows) | Form=%s | Final Strain=%.2f%%, F=%.2f N, Work=%.1f mJ vs Mech_SE=%.1f mJ (%+.2f%%), E_stab/E_strain: final=%.3f%%, max=%.3f%%" % (
        csv_path, len(history), form_used, last_row["Eng_Strain"] * 100.0, last_row["Force_Y_N"],
        last_row["Total_Strain_Energy_mJ"], last_row["Mech_Strain_Energy_mJ"], se_diff_pct,
        final_stab_ratio_pct, max_stab_ratio_pct
    ))

    # Export 20%, 30%, and max strain True-Scale 1.0x contours
    t_20 = min(time_sets, key=lambda t: abs(t - (20.0 / MAX_STRAIN_PCT)))
    t_30 = min(time_sets, key=lambda t: abs(t - (30.0 / MAX_STRAIN_PCT)))
    t_max = time_sets[-1]

    img_settings = MGraphics.GraphicsImageExportSettings()
    img_settings.CurrentGraphicsDisplay = False
    img_settings.Width = 1920
    img_settings.Height = 1280
    img_settings.Resolution = GraphicsResolutionType.HighResolution
    img_settings.Background = GraphicsBackgroundType.White

    def export_png(t_target, out_png):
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
        log("Exported PNG @ t=%.4f s (%.1f%%) -> %s" % (t_target, t_target * MAX_STRAIN_PCT, out_png))

    png_20 = os.path.join(IMAGES_DIR, "04_Graded_Auxetic_p2c_strain_20pct.png")
    png_30 = os.path.join(IMAGES_DIR, "04_Graded_Auxetic_p2c_strain_30pct.png")
    png_max = os.path.join(IMAGES_DIR, "04_Graded_Auxetic_p2c_strain_max.png")
    export_png(t_20, png_20)
    export_png(t_30, png_30)
    export_png(t_max, png_max)

    meta = {
        "Design": DESIGN_NAME,
        "Element_Order": "Linear (PLANE182)",
        "Global_Size_mm": 0.20,
        "Nodes": n_nodes,
        "Elements": n_elems,
        "Formulation": form_used,
        "W0_mm": round(w0_mm, 4),
        "Max_Stroke_mm": MAX_STROKE_MM,
        "Converged_Substeps_Total": len(time_sets),
        "Extracted_Rows": len(history),
        "Max_Time_s": round(max_time, 6),
        "Converged_Strain_pct": round(last_row["Eng_Strain"] * 100.0, 3),
        "Fully_Converged_45pct": fully_conv,
        "Stabilized": True,
        "Stab_Ratio_Setting": stab_used,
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
    }
    with open(META_JSON, "w") as fp:
        json.dump(meta, fp, indent=2)
    log("DONE! Saved updated metadata to %s" % META_JSON)


try:
    run_retry()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
