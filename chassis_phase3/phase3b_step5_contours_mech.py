# -*- coding: utf-8 -*-
"""
Phase 3B - Step 5: Mechanical Peak-Impact Shared-Scale Frame Von Mises Renders
==============================================================================
Configures and solves the 4 peak-impact systems inside Phase3B_Coupled_Dynamics.wbpj
using the exact MAPDL transient peak-force 4-pad loads + frame d'Alembert body
acceleration from `phase3b_all_results.json`, and exports 1920x1280 isometric PNGs
on an IDENTICAL SHARED 0.0 - 45.0 MPa color scale!
"""
import json
import os
import traceback

import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics


def log(msg):
    line = "[P3B-PNG] %s" % msg
    print(line)
    try:
        with open(LOG_PATH, "a") as lf:
            lf.write(line + "\n")
    except Exception:
        pass


def q_val(x):
    return float(x.Value) if hasattr(x, "Value") else float(x)


def stress_to_MPa(qty):
    v = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "Pa":
        return v * 1e-6
    if u == "kPa":
        return v * 1e-3
    if u == "GPa":
        return v * 1e3
    return v


def force_to_N(qty):
    v = q_val(qty)
    return v * 1000.0 if str(getattr(qty, "Unit", "")).strip() == "kN" else v


def find_ns(name):
    for ns in Model.NamedSelections.GetChildren(DataModelObjectCategory.NamedSelection, True):
        if ns.Name == name:
            return ns
    raise RuntimeError("Named Selection not found: " + name)


def configure_isometric_camera():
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
        try:
            cam.SceneWidth = Quantity("%.2f [mm]" % (q_val(cam.SceneWidth) * 1.15))
            cam.SceneHeight = Quantity("%.2f [mm]" % (q_val(cam.SceneHeight) * 1.15))
        except Exception:
            pass
    except Exception:
        cam.SetSpecificViewOrientation(ViewOrientationType.Iso)
        cam.SetFit()


def apply_shared_legend_0_45_mpa():
    """Lock legend bounds identically to 0.0 - 45.0 MPa across all 4 renders."""
    try:
        leg = MGraphics.Tools.CurrentLegendSettings()
        leg.Reset()
        leg.NumberOfBands = 9
        leg.SemiTransparency = False
        # 9 bands from 0 to 45 MPa (5 MPa/band): band 0 = top (40..45), band 8 = bottom (0..5)
        for i in range(9):
            hi = 45.0 - 5.0 * i
            leg.SetUpperBound(i, Quantity("%.1f [MPa]" % hi))
        leg.SetLowerBound(8, Quantity("0.0 [MPa]"))
        log("  Applied shared legend scale: 0.0 - 45.0 MPa (9 bands x 5 MPa)")
    except Exception as ex:
        log("  LegendSettings note: " + str(ex))


def run_step5():
    log("=== Starting Phase 3B Step 5 Shared-Scale Frame Stress Renders ===")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    with open(os.path.join(RESULTS_DIR, "phase3b_all_results.json"), "r") as fp:
        all_res = json.load(fp)
    by_cfg = dict((r["Config"], r) for r in all_res["transient_summary"])

    ns_fl = find_ns("NS_SeatPad_FL")
    ns_fr = find_ns("NS_SeatPad_FR")
    ns_rl = find_ns("NS_SeatPad_RL")
    ns_rr = find_ns("NS_SeatPad_RR")
    ns_al = find_ns("NS_Axle_Left")
    ns_ar = find_ns("NS_Axle_Right")
    ns_cf = find_ns("NS_Casters_Front")
    ns_cr = find_ns("NS_Casters_Rear")

    try:
        _FOF = FixedOrFree
    except NameError:
        from Ansys.Mechanical.DataModel.Enums import FixedOrFree as _FOF

    analyses = list(Model.Analyses)
    log("Found %d shared-model analyses in Phase3B_Coupled_Dynamics" % len(analyses))

    targets = [
        (1, "00_Rigid_Mount",      "frame_peak_stress_00_Rigid.png"),
        (2, "02_Conventional_Hex", "frame_peak_stress_02_Hex.png"),
        (3, "03_Uniform_Auxetic",  "frame_peak_stress_03_UniformAux.png"),
        (4, "04b_Gentle_Graded",   "frame_peak_stress_04b_Graded.png"),
    ]

    img_settings = MGraphics.GraphicsImageExportSettings()
    img_settings.CurrentGraphicsDisplay = False
    img_settings.Width = 1920
    img_settings.Height = 1280
    img_settings.Resolution = GraphicsResolutionType.HighResolution
    img_settings.Background = GraphicsBackgroundType.White

    wb_check = {}
    for ana_idx, cfg_name, png_name in targets:
        ana = analyses[ana_idx]
        rec = by_cfg[cfg_name]
        f4 = rec["Peak_4Pad_Forces_N"]
        a_body_mm_s2 = rec["Frame_Body_Accel_At_Peak_mm_s2"]

        # Exact Phase 3A realistic supports
        cs_l = ana.AddCylindricalSupport()
        cs_l.Location = ns_al
        cs_l.Radial = _FOF.Fixed
        cs_l.Axial = _FOF.Fixed
        cs_l.Tangential = _FOF.Free

        cs_r = ana.AddCylindricalSupport()
        cs_r.Location = ns_ar
        cs_r.Radial = _FOF.Fixed
        cs_r.Axial = _FOF.Free
        cs_r.Tangential = _FOF.Free

        df = ana.AddDisplacement()
        df.Location = ns_cf
        df.YComponent.Output.DiscreteValues = [Quantity("0 [mm]")]

        dr = ana.AddDisplacement()
        dr.Location = ns_cr
        dr.YComponent.Output.DiscreteValues = [Quantity("0 [mm]")]

        # Exact peak-impact 4-pad transmitted forces
        for pname, ns_p, fval in [
            ("Pad_FL", ns_fl, -f4["FL"]),
            ("Pad_FR", ns_fr, -f4["FR"]),
            ("Pad_RL", ns_rl, -f4["RL"]),
            ("Pad_RR", ns_rr, -f4["RR"]),
        ]:
            frc = ana.AddForce()
            frc.Name = pname
            frc.Location = ns_p
            frc.DefineBy = LoadDefineBy.Components
            frc.XComponent.Output.DiscreteValues = [Quantity("0 [N]")]
            frc.YComponent.Output.DiscreteValues = [Quantity("%.3f [N]" % fval)]
            frc.ZComponent.Output.DiscreteValues = [Quantity("0 [N]")]

        # Exact frame d'Alembert vertical body acceleration at t_peak
        acc = ana.AddAcceleration()
        acc.Name = "Frame_Inertial_Accel_Peak"
        acc.DefineBy = LoadDefineBy.Components
        acc.XComponent.Output.DiscreteValues = [Quantity("0 [mm s^-2]")]
        acc.YComponent.Output.DiscreteValues = [Quantity("%.2f [mm s^-2]" % a_body_mm_s2)]
        acc.ZComponent.Output.DiscreteValues = [Quantity("0 [mm s^-2]")]

        sol = ana.Solution
        rvm = sol.AddEquivalentStress()
        rvm.Name = "PeakImpact_VonMises_%s" % cfg_name
        rxns = []
        for bc in (cs_l, cs_r, df, dr):
            rr = sol.AddForceReaction()
            rr.LocationMethod = LocationDefinitionMethod.BoundaryCondition
            rr.BoundaryConditionSelection = bc
            rxns.append(rr)

        sol.Solve(True)
        sol.EvaluateAllResults()

        wb_vm = stress_to_MPa(rvm.Maximum)
        sum_ry = sum(force_to_N(r.YAxis) for r in rxns)
        wb_check[cfg_name] = {"wb_peak_vm_mpa": round(wb_vm, 3), "sum_reaction_y_N": round(sum_ry, 2)}
        log("[%s] WB PeakVM=%.3f MPa (MAPDL=%.3f MPa) | SumRy=%.1f N" % (
            cfg_name, wb_vm, rec["Peak_Frame_VonMises_MPa"], sum_ry
        ))

        # Activate result, lock SHARED 0-45 MPa scale, set True Scale 1.0x + Max/Min flags & export PNG
        rvm.Activate()
        try:
            Graphics.ViewOptions.ShowMesh = False
            Graphics.ViewOptions.ShowLegend = True
            Graphics.ViewOptions.ShowTriad = True
            Graphics.ViewOptions.ShowRuler = True
        except Exception:
            pass
        try:
            Graphics.ResultPreference.DeformationScaleMultiplier = 1.0
            Graphics.ResultPreference.ShowMaximum = True
            Graphics.ResultPreference.ShowMinimum = True
        except Exception:
            pass
        try:
            ExtAPI.Graphics.ViewOptions.AnnotationPreferences.ShowMaxMin = True
        except Exception:
            pass

        apply_shared_legend_0_45_mpa()
        configure_isometric_camera()

        out_png = os.path.join(IMAGES_DIR, png_name)
        Graphics.ExportImage(out_png, GraphicsImageExportFormat.PNG, img_settings)
        log("  Exported %s (%d bytes)" % (out_png, os.path.getsize(out_png) if os.path.exists(out_png) else -1))

    with open(os.path.join(RESULTS_DIR, "wb_peak_contours_check.json"), "w") as fp:
        json.dump(wb_check, fp, indent=2)
    log("=== PHASE 3B STEP 5 COMPLETE ===")


try:
    run_step5()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
