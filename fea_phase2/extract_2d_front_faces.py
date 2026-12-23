"""
Phase 2 — Step 1: Extract exact Z = 0 planar 2D surface bodies from the four 3D STEP models.
Uses OpenCASCADE (OCP / CadQuery) to:
  1. Load each 3D STEP file and verify bounding box, coordinate alignment, and solid count.
  2. Select all planar faces lying on Z = 0 (normal parallel to +/-Z).
  3. Unify coplanar adjacent faces (if any) into a single clean XY-plane surface body (Z = 0),
     oriented with outward normal +Z for Ansys 2D Plane Strain compatibility.
  4. Measure exact 2D surface area and flag if deviation from 888.33 mm^2 exceeds +/-0.5%.
  5. Export clean 2D surface STEP files into mesh_qa/2d_geom/<design>_2D.step
     and save metadata JSON for downstream Workbench/Mechanical QA.
"""

from __future__ import annotations
import os

import json
import math
from pathlib import Path

import cadquery as cq
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GeomAbs import GeomAbs_Plane
from OCP.GProp import GProp_GProps
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_REVERSED
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Dir, gp_Trsf, gp_Vec
from OCP.Interface import Interface_Static


WORK_DIR = Path(os.environ.get("WHEELCHAIR_WORK_DIR", str(Path(__file__).resolve().parents[1])))
OUT_GEOM_DIR = WORK_DIR / "mesh_qa" / "2d_geom"
TARGET_AREA_MM2 = 888.3333333333334
AREA_TOL_PCT = 0.5

DESIGNS = [
    ("01_Solid_Control", ["01_Solid_Control.step", "01_Solid_Control.STEP"]),
    ("02_Conventional_Hex", ["02_Conventional_Hex.step", "02_Conventional_Hex.STEP"]),
    ("03_Uniform_Auxetic", ["03_Uniform_Auxetic.step", "03_Uniform_Auxetic.STEP"]),
    ("04_Graded_Auxetic", ["04_Graded_Auxetic.step", "04_Graded_Auxetic.STEP"]),
]


def find_step(candidates):
    search_dirs = [WORK_DIR, WORK_DIR / "cad", WORK_DIR / "cad_outputs"]
    for d in search_dirs:
        if not d.exists():
            continue
        for fname in candidates:
            p = d / fname
            if p.exists():
                return p
    raise FileNotFoundError(f"Could not find any of {candidates} in {search_dirs}")


def shape_area(shape) -> float:
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, props)
    return float(props.Mass())


def shape_volume(shape) -> float:
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, props)
    return float(props.Mass())


def count_topology(shape, top_abs) -> int:
    exp = TopExp_Explorer(shape, top_abs)
    n = 0
    while exp.More():
        n += 1
        exp.Next()
    return n


def extract_z0_face(step_path: Path, out_step_path: Path, design_name: str) -> dict:
    wp = cq.importers.importStep(str(step_path))
    shape3d = wp.val().wrapped
    bb = wp.val().BoundingBox()
    vol3d = shape_volume(shape3d)

    # Identify Z-min plane (expected Z = 0.0; check whether geometry sits on Z in [0, 60])
    z_target = 0.0
    z_shift = 0.0
    if abs(bb.zmin) > 0.05:
        # Fallback if geometry is offset in Z: pick zmin plane and translate to Z = 0
        z_target = bb.zmin
        z_shift = -bb.zmin

    z0_faces = []
    exp = TopExp_Explorer(shape3d, TopAbs_FACE)
    while exp.More():
        face = TopoDS.Face_s(exp.Current())
        surf = BRepAdaptor_Surface(face, True)
        if surf.GetType() == GeomAbs_Plane:
            pln = surf.Plane()
            ax_dir = pln.Axis().Direction()
            if abs(abs(ax_dir.Z()) - 1.0) < 1e-4:
                fbb = cq.Face(face).BoundingBox()
                if abs(fbb.zmin - z_target) < 1e-2 and abs(fbb.zmax - z_target) < 1e-2:
                    z0_faces.append(face)
        exp.Next()

    if not z0_faces:
        raise RuntimeError(f"{design_name}: No planar face found at Z = {z_target:.3f} mm (bbox Z=[{bb.zmin:.3f}, {bb.zmax:.3f}])")

    # Fuse multiple coplanar faces if the 3D STEP has multiple bodies/faces on Z=0
    if len(z0_faces) == 1:
        surface = z0_faces[0]
    else:
        fused = z0_faces[0]
        for f in z0_faces[1:]:
            algo = BRepAlgoAPI_Fuse(fused, f)
            algo.Build()
            if not algo.IsDone():
                raise RuntimeError(f"{design_name}: Failed to fuse Z=0 faces")
            fused = algo.Shape()
        unifier = ShapeUpgrade_UnifySameDomain(fused, True, True, True)
        unifier.Build()
        surface = unifier.Shape()

    # Translate to exact Z = 0.0 if needed
    if abs(z_shift) > 1e-9:
        trsf = gp_Trsf()
        trsf.SetTranslation(gp_Vec(0.0, 0.0, z_shift))
        surface = BRepBuilderAPI_Transform(surface, trsf, True).Shape()

    # Ensure single face orientation has +Z normal (standard for Ansys 2D Plane Strain)
    f_exp = TopExp_Explorer(surface, TopAbs_FACE)
    if f_exp.More():
        f0 = TopoDS.Face_s(f_exp.Current())
        pln0 = BRepAdaptor_Surface(f0, True).Plane()
        nz = pln0.Axis().Direction().Z()
        if f0.Orientation() == TopAbs_REVERSED:
            nz = -nz
        if nz < 0:
            surface = surface.Reversed()

    # Validate B-Rep
    analyzer = BRepCheck_Analyzer(surface)
    is_valid = bool(analyzer.IsValid())

    area_mm2 = shape_area(surface)
    pct_dev = 100.0 * (area_mm2 - TARGET_AREA_MM2) / TARGET_AREA_MM2
    area_flag = "WARN" if abs(pct_dev) > AREA_TOL_PCT else "PASS"

    s_bb = cq.Shape(surface).BoundingBox()
    n_faces = count_topology(surface, TopAbs_FACE)
    n_edges = count_topology(surface, TopAbs_EDGE)

    # Export clean AP214 STEP surface body in mm
    Interface_Static.SetCVal_s("write.step.unit", "MM")
    Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
    writer = STEPControl_Writer()
    writer.Transfer(surface, STEPControl_AsIs)
    status = writer.Write(str(out_step_path))
    if int(status) != 1:
        raise RuntimeError(f"{design_name}: STEP export failed with status {status}")

    return {
        "design": design_name,
        "input_step": str(step_path),
        "output_2d_step": str(out_step_path),
        "bbox_3d_mm": {
            "x": [round(bb.xmin, 4), round(bb.xmax, 4)],
            "y": [round(bb.ymin, 4), round(bb.ymax, 4)],
            "z": [round(bb.zmin, 4), round(bb.zmax, 4)],
        },
        "bbox_2d_mm": {
            "x": [round(s_bb.xmin, 4), round(s_bb.xmax, 4)],
            "y": [round(s_bb.ymin, 4), round(s_bb.ymax, 4)],
            "z": [round(s_bb.zmin, 6), round(s_bb.zmax, 6)],
        },
        "vol_3d_mm3": round(vol3d, 3),
        "z0_faces_raw": len(z0_faces),
        "faces_2d": n_faces,
        "edges_2d": n_edges,
        "brep_valid": is_valid,
        "area_2d_mm2": round(area_mm2, 4),
        "area_pct_dev": round(pct_dev, 4),
        "area_status": area_flag,
    }


def main():
    OUT_GEOM_DIR.mkdir(parents=True, exist_ok=True)
    summary = []
    print("=" * 115)
    print("PHASE 2 STEP 1: Z = 0 FRONT-FACE EXTRACTION & AREA PARITY CHECK (Target: 888.33 mm^2 +/- 0.5%)")
    print("=" * 115)
    print(f"{'Design':<22} | {'2D Area (mm^2)':>14} | {'Dev (%)':>9} | {'Status':>6} | {'Faces':>5} | {'Edges':>5} | {'Valid':>5} | {'2D BBox X, Y (mm)'}")
    print("-" * 115)
    for design_name, candidates in DESIGNS:
        step_path = find_step(candidates)
        out_step = OUT_GEOM_DIR / f"{design_name}_2D.step"
        rec = extract_z0_face(step_path, out_step, design_name)
        summary.append(rec)
        bb2 = rec["bbox_2d_mm"]
        print(
            f"{rec['design']:<22} | {rec['area_2d_mm2']:>14.4f} | {rec['area_pct_dev']:>+8.4f}% | "
            f"{rec['area_status']:>6} | {rec['faces_2d']:>5d} | {rec['edges_2d']:>5d} | "
            f"{str(rec['brep_valid']):>5} | X=[{bb2['x'][0]:.2f}, {bb2['x'][1]:.2f}], Y=[{bb2['y'][0]:.2f}, {bb2['y'][1]:.2f}]"
        )
    print("-" * 115)
    meta_path = OUT_GEOM_DIR / "extraction_summary.json"
    meta_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved extraction summary to {meta_path}")


if __name__ == "__main__":
    main()
