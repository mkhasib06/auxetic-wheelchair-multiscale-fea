# -*- coding: utf-8 -*-
import os
import clr
clr.AddReference("Ans.UI.Toolkit")
import Ansys.Mechanical.Graphics as MGraphics

ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

def q_val(x):
    return float(x.Value) if hasattr(x, "Value") else float(x)

def configure_isometric_camera():
    cam = Graphics.Camera
    try:
        cam.CameraType = MGraphics.CameraType.Orthographic
    except Exception:
        pass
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

def apply_shared_legend_0_45_mpa():
    leg = MGraphics.Tools.CurrentLegendSettings()
    leg.Reset()
    leg.NumberOfBands = 9
    leg.SemiTransparency = False
    # Band 0 = bottom (0..5 MPa, BLUE) -> Band 8 = top (40..45 MPa, RED)
    # Set from top (8) down to bottom (0) OR set lower bound first, then upper bounds ascending!
    leg.SetLowerBound(0, Quantity("0.0 [MPa]"))
    for i in range(8, -1, -1):
        leg.SetUpperBound(i, Quantity("%.1f [MPa]" % (5.0 * (i + 1))))

img_settings = MGraphics.GraphicsImageExportSettings()
img_settings.CurrentGraphicsDisplay = False
img_settings.Width = 1920
img_settings.Height = 1280
img_settings.Resolution = GraphicsResolutionType.HighResolution
img_settings.Background = GraphicsBackgroundType.White

analyses = list(Model.Analyses)
targets = [
    (1, "frame_peak_stress_00_Rigid.png"),
    (2, "frame_peak_stress_02_Hex.png"),
    (3, "frame_peak_stress_03_UniformAux.png"),
    (4, "frame_peak_stress_04b_Graded.png"),
]

for ana_idx, png_name in targets:
    ana = analyses[ana_idx]
    vms = list(ana.Solution.GetChildren(DataModelObjectCategory.EquivalentStress, True))
    rvm = vms[0]
    rvm.Activate()
    Graphics.ViewOptions.ShowMesh = False
    Graphics.ViewOptions.ShowLegend = True
    Graphics.ViewOptions.ShowTriad = True
    Graphics.ViewOptions.ShowRuler = True
    try:
        Graphics.ResultPreference.DeformationScaleMultiplier = 1.0
        Graphics.ResultPreference.ShowMaximum = True
        Graphics.ResultPreference.ShowMinimum = True
    except Exception:
        pass
    apply_shared_legend_0_45_mpa()
    configure_isometric_camera()
    out_png = os.path.join(IMAGES_DIR, png_name)
    Graphics.ExportImage(out_png, GraphicsImageExportFormat.PNG, img_settings)
