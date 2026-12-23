"""
Phase 2D — Step 1: Generate 04b_Gentle_Graded (0.93 / 1.00 / 1.07 t0) 2D & 3D STEP
===================================================================================
Reuses the exact Phase 1B re-entrant auxetic core generator (theta = -20 deg,
h/l = 1.6, 6x3 grid inside 60x36 mm core, r = 0.40 mm internal fillets),
with gentle functional grading:
    Top row    = 0.93 * t0
    Middle row = 1.00 * t0
    Bottom row = 1.07 * t0

Solves t0 via scipy.optimize.brentq for exact 2D cross-section area parity:
    Core area      = 648.3333 mm^2  (38,900 mm^3 at 60 mm depth)
    Faceplates     = 240.0000 mm^2  (two 60 x 2 mm plates: Y in [-2, 0] and [36, 38])
    Total 2D area  = 888.3333 mm^2  (+/- 0.1%, 53,300 mm^3 -> 64.493 g at 1210 kg/m^3)

Exports into phase2d_graded_opt/cad/:
    - 04b_Gentle_Graded_2D.step   (single planar Z = 0 face, +Z normal, AP214 mm)
    - 04b_Gentle_Graded_3D.step   (60 mm Z-extrusion solid, AP214 mm)
    - 04b_Gentle_Graded_core.dxf  (closed R2010 DXF core profile)
    - 04b_geometry_meta.json      (exact t0, row thicknesses, area, volume, mass, B-Rep checks)
"""

from __future__ import annotations
import os

import json
import math
import sys
from pathlib import Path

WORK_DIR = Path(os.environ.get("WHEELCHAIR_WORK_DIR", str(Path(__file__).resolve().parents[1])))
if str(WORK_DIR) not in sys.path:
    sys.path.insert(0, str(WORK_DIR))

from scipy.optimize import brentq
import cadquery as cq
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
from OCP.GC import GC_MakeArcOfCircle
from OCP.GProp import GProp_GProps
from OCP.Interface import Interface_Static
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pnt, gp_Vec

import generate_phase1b_models as p1b

OUT_CAD_DIR = WORK_DIR / "phase2d_graded_opt" / "cad"
OUT_CAD_DIR.mkdir(parents=True, exist_ok=True)

TARGET_CORE_AREA = p1b.TARGET_CORE_AREA_MM2         # 648.333333 mm^2
TARGET_TOTAL_AREA = TARGET_CORE_AREA + 240.0        # 888.333333 mm^2
DEPTH_MM = 60.0
DENSITY_KG_M3 = 1210.0


def build_04b_profile(t0: float):
    # t_rows = (t_bottom, t_middle, t_top) = (1.07*t0, 1.00*t0, 0.93*t0)
    return p1b._build_reentrant_core((1.07 * t0, 1.00 * t0, 0.93 * t0))


def loop_to_occ_wire(verts):
    """Convert FilletedLoop [(x, y, bulge), ...] into an exact OpenCASCADE TopoDS_Wire on Z = 0."""
    wb = BRepBuilderAPI_MakeWire()
    n = len(verts)
    for i in range(n):
        x1, y1, bulge = verts[i]
        x2, y2, _ = verts[(i + 1) % n]
        dist = math.hypot(x2 - x1, y2 - y1)
        if dist < 1e-7:
            continue
        p1 = gp_Pnt(x1, y1, 0.0)
        p2 = gp_Pnt(x2, y2, 0.0)
        if abs(bulge) < 1e-9:
            edge = BRepBuilderAPI_MakeEdge(p1, p2).Edge()
        else:
            # Exact midpoint on circular arc from DXF bulge = tan(theta/4)
            # Perpendicular vector to chord p1->p2 pointing left: (-dy, dx)/dist
            # Sagitta s = bulge * (dist / 2) along right-hand normal for negative bulge:
            # Standard DXF convention: bulge > 0 is CCW arc (midpoint displaced RIGHT of chord by |s|),
            # bulge < 0 is CW arc (midpoint displaced LEFT of chord by |s|).
            mx = 0.5 * (x1 + x2)
            my = 0.5 * (y1 + y2)
            ux = (x2 - x1) / dist
            uy = (y2 - y1) / dist
            # Right-hand unit normal is (uy, -ux); CCW arc bows toward right-hand side of chord
            sag = bulge * 0.5 * dist
            pm = gp_Pnt(mx + sag * uy, my - sag * ux, 0.0)
            arc = GC_MakeArcOfCircle(p1, pm, p2).Value()
            edge = BRepBuilderAPI_MakeEdge(arc).Edge()
        wb.Add(edge)
    if not wb.IsDone():
        raise RuntimeError("Failed to build closed OCC wire from filleted loop!")
    return wb.Wire()


def rect_face_z0(xmin, ymin, xmax, ymax):
    pts = [
        gp_Pnt(xmin, ymin, 0.0),
        gp_Pnt(xmax, ymin, 0.0),
        gp_Pnt(xmax, ymax, 0.0),
        gp_Pnt(xmin, ymax, 0.0),
    ]
    wb = BRepBuilderAPI_MakeWire()
    for i in range(4):
        wb.Add(BRepBuilderAPI_MakeEdge(pts[i], pts[(i + 1) % 4]).Edge())
    return BRepBuilderAPI_MakeFace(wb.Wire(), True).Face()


def shape_area(shape) -> float:
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, props)
    return float(props.Mass())


def shape_volume(shape) -> float:
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    return float(props.Mass())


def count_topo(shape, top_abs) -> int:
    exp = TopExp_Explorer(shape, top_abs)
    n = 0
    while exp.More():
        n += 1
        exp.Next()
    return n


def export_step(shape, path: Path) -> None:
    Interface_Static.SetCVal_s("write.step.unit", "MM")
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    writer = STEPControl_Writer()
    writer.Transfer(shape, STEPControl_AsIs)
    status = writer.Write(str(path))
    if int(status) != 1:
        raise RuntimeError(f"STEP export failed for {path} (status={status})")


# 1. Solve t0 for exact core area parity (648.3333 mm^2 -> 888.3333 mm^2 with faceplates)
def area_residual(t0: float) -> float:
    prof, _ = build_04b_profile(t0)
    return prof.analytical_area_mm2 - TARGET_CORE_AREA


t0_solved = float(brentq(area_residual, 0.70, 1.40, xtol=1e-7, rtol=1e-7))
profile, core_meta = build_04b_profile(t0_solved)

# Export closed DXF core profile as well
dxf_path = OUT_CAD_DIR / "04b_Gentle_Graded_core.dxf"
dxf_area, n_dxf_loops = p1b.export_profile_dxf(profile, dxf_path, "04b_Gentle_Graded")

# 2. Build exact OpenCASCADE 2D planar face on Z = 0 (core + 2 mm bottom & top faceplates)
outer_loops = [lp for lp in profile.loops if not lp.is_hole]
hole_loops = [lp for lp in profile.loops if lp.is_hole]
if len(outer_loops) != 1:
    raise RuntimeError(f"Expected 1 outer loop, got {len(outer_loops)}")

outer_wire = loop_to_occ_wire(outer_loops[0].vertices)
mf = BRepBuilderAPI_MakeFace(outer_wire, True)
for hlp in hole_loops:
    hw = loop_to_occ_wire(hlp.vertices)
    mf.Add(hw)
if not mf.IsDone():
    raise RuntimeError("Failed to create 2D core face with interior holes!")
core_face = mf.Face()
core_occ_area = shape_area(core_face)

# Fuse with 2 mm solid bottom (Y in [-2, 0]) and top (Y in [36, 38]) faceplates
bot_fp = rect_face_z0(-30.0, -2.0, 30.0, 0.0)
top_fp = rect_face_z0(-30.0, 36.0, 30.0, 38.0)

f1 = BRepAlgoAPI_Fuse(core_face, bot_fp)
f1.Build()
if not f1.IsDone():
    raise RuntimeError("Failed to fuse core with bottom faceplate!")
f2 = BRepAlgoAPI_Fuse(f1.Shape(), top_fp)
f2.Build()
if not f2.IsDone():
    raise RuntimeError("Failed to fuse core with top faceplate!")

unifier = ShapeUpgrade_UnifySameDomain(f2.Shape(), True, True, True)
unifier.Build()
face_2d = unifier.Shape()

# Ensure +Z normal for Ansys 2D Plane Strain
f_exp = TopExp_Explorer(face_2d, TopAbs_FACE)
if f_exp.More():
    f0 = TopoDS.Face_s(f_exp.Current())
    nz = BRepAdaptor_Surface(f0, True).Plane().Axis().Direction().Z()
    if f0.Orientation() == TopAbs_REVERSED:
        nz = -nz
    if nz < 0:
        face_2d = face_2d.Reversed()

valid_2d = bool(BRepCheck_Analyzer(face_2d).IsValid())
area_2d = shape_area(face_2d)
area_err_pct = 100.0 * (area_2d - TARGET_TOTAL_AREA) / TARGET_TOTAL_AREA
n_faces_2d = count_topo(face_2d, TopAbs_FACE)
n_edges_2d = count_topo(face_2d, TopAbs_EDGE)
bb_2d = cq.Shape(face_2d).BoundingBox()

# 3. Extrude 60 mm along +Z for 3D solid
solid_3d = BRepPrimAPI_MakePrism(face_2d, gp_Vec(0.0, 0.0, DEPTH_MM)).Shape()
valid_3d = bool(BRepCheck_Analyzer(solid_3d).IsValid())
vol_3d = shape_volume(solid_3d)
mass_g = vol_3d * (DENSITY_KG_M3 * 1e-6)
bb_3d = cq.Shape(solid_3d).BoundingBox()

# 4. Export 2D and 3D STEP files
step_2d_path = OUT_CAD_DIR / "04b_Gentle_Graded_2D.step"
step_3d_path = OUT_CAD_DIR / "04b_Gentle_Graded_3D.step"
export_step(face_2d, step_2d_path)
export_step(solid_3d, step_3d_path)

meta = {
    "design": "04b_Gentle_Graded",
    "grading_factors": {"top": 0.93, "middle": 1.00, "bottom": 1.07},
    "t0_mm": round(t0_solved, 6),
    "t_top_mm": round(0.93 * t0_solved, 6),
    "t_mid_mm": round(1.00 * t0_solved, 6),
    "t_bot_mm": round(1.07 * t0_solved, 6),
    "fillet_radius_mm": 0.40,
    "total_fillets": profile.total_fillets,
    "clamped_fillets": profile.clamped_fillets,
    "core_analytical_area_mm2": round(profile.analytical_area_mm2, 4),
    "core_dxf_area_mm2": round(dxf_area, 4),
    "core_occ_area_mm2": round(core_occ_area, 4),
    "total_2d_area_mm2": round(area_2d, 4),
    "target_2d_area_mm2": round(TARGET_TOTAL_AREA, 4),
    "area_error_pct": round(area_err_pct, 5),
    "area_parity_pass": abs(area_err_pct) <= 0.1,
    "vol_3d_mm3": round(vol_3d, 3),
    "mass_g": round(mass_g, 4),
    "faces_2d": n_faces_2d,
    "edges_2d": n_edges_2d,
    "valid_2d": valid_2d,
    "valid_3d": valid_3d,
    "bbox_2d_mm": {
        "x": [round(bb_2d.xmin, 4), round(bb_2d.xmax, 4)],
        "y": [round(bb_2d.ymin, 4), round(bb_2d.ymax, 4)],
        "z": [round(bb_2d.zmin, 6), round(bb_2d.zmax, 6)],
    },
    "bbox_3d_mm": {
        "x": [round(bb_3d.xmin, 4), round(bb_3d.xmax, 4)],
        "y": [round(bb_3d.ymin, 4), round(bb_3d.ymax, 4)],
        "z": [round(bb_3d.zmin, 4), round(bb_3d.zmax, 4)],
    },
    "step_2d": str(step_2d_path),
    "step_3d": str(step_3d_path),
    "dxf_core": str(dxf_path),
}
meta_path = OUT_CAD_DIR / "04b_geometry_meta.json"
meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

print("=" * 95)
print("04b_Gentle_Graded (0.93 / 1.00 / 1.07 t0) EQUAL-MASS CAD GENERATION SUMMARY")
print("=" * 95)
print(f"Solved t0         = {t0_solved:.5f} mm  (Top: {0.93*t0_solved:.4f} mm | Mid: {1.00*t0_solved:.4f} mm | Bot: {1.07*t0_solved:.4f} mm)")
print(f"Fillets           = {profile.total_fillets} internal r=0.40 mm fillets ({profile.clamped_fillets} clamped)")
print(f"Core 2D Area      = {core_occ_area:.4f} mm^2 (analytical={profile.analytical_area_mm2:.4f}, target={TARGET_CORE_AREA:.4f})")
print(f"Total 2D Area     = {area_2d:.4f} mm^2 (target={TARGET_TOTAL_AREA:.4f}, err={area_err_pct:+.5f}% -> {'PASS' if abs(area_err_pct) <= 0.1 else 'WARN'})")
print(f"3D Volume / Mass  = {vol_3d:,.2f} mm^3 / {mass_g:.4f} g (@ 1210 kg/m^3)")
print(f"2D Topology/Valid = {n_faces_2d} face, {n_edges_2d} edges, Valid2D={valid_2d}, Valid3D={valid_3d}")
print(f"2D BBox (mm)      = X=[{bb_2d.xmin:.3f}, {bb_2d.xmax:.3f}], Y=[{bb_2d.ymin:.3f}, {bb_2d.ymax:.3f}], Z=[{bb_2d.zmin:.6f}, {bb_2d.zmax:.6f}]")
print(f"Exported 2D STEP  : {step_2d_path}")
print(f"Exported 3D STEP  : {step_3d_path}")
print("=" * 95)

# Expose 3D solid to CadQuery MCP runner for optional preview/audit
result = cq.Workplane("XY").newObject([cq.Shape(solid_3d)])
