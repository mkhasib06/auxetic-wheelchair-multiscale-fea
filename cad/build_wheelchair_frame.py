# -*- coding: utf-8 -*-
"""
Phase 3A - Parametric Al 6061-T6 Athletic Court Wheelchair Frame CAD (CadQuery)
================================================================================
Coordinate System (Y-up, matching Phase 2):
  X : Lateral width (symmetric about X = 0)
  Y : Vertical height (Y = 0 = court floor plane)
  Z : Fore-aft length (+Z = front bumper, -Z = rear anti-tip)

Streamlined FEA-Ready Competition Tubular Architecture (~2.7-2.9 kg):
  - Primary Structural Tubing: 25.4 mm OD x 2.0 mm wall (21.4 mm ID) hollow Al 6061-T6.
  - 4 Seat-Rail Isolator Mounting Pads: 60 x 60 x 4 mm horizontal plates centered
    at (X, Z) = (+/-210, +/-140) mm with pristine flat TOP faces at Y = 410.0 mm.
  - Main Drive-Wheel Axle Beam: Y = 300.0 mm, Z = -30.0 mm, X in [-275, +275] mm,
    with isolated 25.4 mm OD cylindrical axle-journal faces on |X| in [250, 275] mm.
  - Triangulated Side A-Frames + Lower Forward Truss + Lateral Anti-Sway V-Brace
    + 4 mm welded triangular corner gusset plates at the axle-to-side-frame junctions.
  - Front Court Bumper: 25.4 mm OD transverse impact bar at Y = 120.0 mm, Z = +320.0 mm,
    width 320 mm (X in [-160, +160] mm centerline).
  - Front Caster Pads: flat bottom faces at Y = 80.0 mm, centered at (X, Z) = (+/-150, +240) mm.
  - Rear Anti-Tip Pads: flat bottom faces at Y = 80.0 mm, centered at (X, Z) = (+/-140, -250) mm.
"""

import json
import math
import os
import cadquery as cq
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_Plane, GeomAbs_Cylinder

# ---------------------------------------------------------------------------
# 1. PARAMETRIC DIMENSIONS (mm)
# ---------------------------------------------------------------------------
RHO_AL6061_KG_MM3 = 2700.0 * 1e-9  # 2700 kg/m^3

# Primary tubing: 25.4 mm OD x 2.0 mm wall (21.4 mm ID)
OD_PRI = 25.4
WALL = 2.0
ID_PRI = OD_PRI - 2.0 * WALL  # 21.4 mm
RO_PRI = OD_PRI / 2.0         # 12.7 mm
RI_PRI = ID_PRI / 2.0         # 10.7 mm

# Secondary cross-braces & anti-tip tubes: 22.2 mm OD x 2.0 mm wall (18.2 mm ID)
OD_SEC = 22.2
ID_SEC = OD_SEC - 2.0 * WALL  # 18.2 mm
RO_SEC = OD_SEC / 2.0         # 11.1 mm
RI_SEC = ID_SEC / 2.0         # 9.1 mm

# Lateral anti-sway V-brace & upper anti-tip diagonals: 19.0 mm OD x 2.0 mm wall (15.0 mm ID)
OD_TER = 19.0
ID_TER = OD_TER - 2.0 * WALL  # 15.0 mm
RO_TER = OD_TER / 2.0         # 9.5 mm
RI_TER = ID_TER / 2.0         # 7.5 mm

# Seat rails & 4 isolator pads
SEAT_X = 210.0
PAD_TOP_Y = 410.0
PAD_THK = 4.0
PAD_BOT_Y = PAD_TOP_Y - PAD_THK  # 406.0 mm
PAD_W = 60.0
PAD_L = 60.0
PAD_Z = 140.0
# Seat rail centerline: 395.3 mm (2.0 mm saddle embedment below Y=410.0 so tube
# outer crown at 408.0 mm meets pad cleanly without zero-angle tangent cusps)
SEAT_Y = 395.3
SEAT_Z_MIN = -200.0
CROSS_Z = 180.0

# Main drive-wheel axle beam & journals
AXLE_Y = 300.0
AXLE_Z = -30.0
AXLE_HALF_SPAN = 275.0
AXLE_JOURNAL_START = 250.0
AXLE_SHOULDER_WIDTH = 4.0
AXLE_SHOULDER_OD = 29.4
AXLE_LUG_OD = 31.4
AXLE_LUG_LEN = 36.0

# Front bumper & caster mounts
BUMPER_Y = 120.0
BUMPER_Z = 320.0
BUMPER_HALF_W = 160.0
FCASTER_X = 150.0
FCASTER_Y_BOT = 80.0
FCASTER_Z = 240.0
FCASTER_DIA = 40.0

# Rear anti-tip caster mounts
RCASTER_X = 140.0
RCASTER_Y_BOT = 80.0
RCASTER_Z = -250.0
RCASTER_DIA = 36.0
RCASTER_NODE_Y = 102.0

# Gusset plates
GUSSET_THK = 4.0


# ---------------------------------------------------------------------------
# 2. GEOMETRY HELPERS
# ---------------------------------------------------------------------------
def vec_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def vec_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def vec_scale(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def vec_norm(a):
    return math.sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])


def vec_unit(a):
    n = vec_norm(a)
    if n < 1e-12:
        raise ValueError("Zero-length vector")
    return (a[0] / n, a[1] / n, a[2] / n)


def vec_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def make_cylinder_between(p1, p2, radius, trim_start=0.0, trim_end=0.0):
    d = vec_sub(p2, p1)
    L = vec_norm(d)
    u = vec_unit(d)
    eff_L = L - trim_start - trim_end
    if eff_L <= 0.5:
        raise ValueError("Cylinder too short after trimming: L=%.2f, eff_L=%.2f" % (L, eff_L))
    origin = vec_add(p1, vec_scale(u, trim_start))
    ref = (1.0, 0.0, 0.0) if abs(u[0]) < 0.9 else (0.0, 1.0, 0.0)
    xdir = vec_unit(vec_sub(ref, vec_scale(u, vec_dot(u, ref))))
    pln = cq.Plane(origin=cq.Vector(*origin), xDir=cq.Vector(*xdir), normal=cq.Vector(*u))
    return cq.Workplane(pln).circle(radius).extrude(eff_L).val()


def make_filleted_3d_wire(points, radii):
    n = len(points)
    assert len(radii) == n - 2
    edges = []
    curr_start = points[0]
    for i in range(1, n - 1):
        p_prev, p_curr, p_next = points[i - 1], points[i], points[i + 1]
        R = radii[i - 1]
        u_in = vec_unit(vec_sub(p_prev, p_curr))
        u_out = vec_unit(vec_sub(p_next, p_curr))
        cos_theta = max(-0.9999, min(0.9999, vec_dot(u_in, u_out)))
        theta = math.acos(cos_theta)
        d_setback = R / math.tan(0.5 * theta)
        t_in = vec_add(p_curr, vec_scale(u_in, d_setback))
        t_out = vec_add(p_curr, vec_scale(u_out, d_setback))
        if vec_norm(vec_sub(t_in, curr_start)) > 1e-4:
            edges.append(cq.Edge.makeLine(cq.Vector(*curr_start), cq.Vector(*t_in)))
        bisector = vec_unit(vec_add(u_in, u_out))
        dist_mid = R * (1.0 / math.sin(0.5 * theta) - 1.0)
        arc_mid = vec_add(p_curr, vec_scale(bisector, dist_mid))
        edges.append(cq.Edge.makeThreePointArc(
            cq.Vector(*t_in), cq.Vector(*arc_mid), cq.Vector(*t_out)
        ))
        curr_start = t_out
    if vec_norm(vec_sub(points[-1], curr_start)) > 1e-4:
        edges.append(cq.Edge.makeLine(cq.Vector(*curr_start), cq.Vector(*points[-1])))
    return cq.Wire.assembleEdges(edges)


def sweep_circle_along_wire(wire, start_pt, start_tangent, radius):
    u = vec_unit(start_tangent)
    ref = (1.0, 0.0, 0.0) if abs(u[0]) < 0.9 else (0.0, 1.0, 0.0)
    xdir = vec_unit(vec_sub(ref, vec_scale(u, vec_dot(u, ref))))
    pln = cq.Plane(origin=cq.Vector(*start_pt), xDir=cq.Vector(*xdir), normal=cq.Vector(*u))
    prof = cq.Workplane(pln).circle(radius)
    return prof.sweep(cq.Workplane("XY").newObject([wire]), isFrenet=False, transition="round").val()


def make_extruded_polygon_in_yz(x_center, yz_pts, thickness_x):
    pln = cq.Plane(
        origin=cq.Vector(x_center - 0.5 * thickness_x, 0.0, 0.0),
        xDir=cq.Vector(0.0, 1.0, 0.0),
        normal=cq.Vector(1.0, 0.0, 0.0),
    )
    return cq.Workplane(pln).polyline(yz_pts).close().extrude(thickness_x).val()


def make_extruded_polygon_in_xy(z_center, xy_pts, thickness_z):
    pln = cq.Plane(
        origin=cq.Vector(0.0, 0.0, z_center - 0.5 * thickness_z),
        xDir=cq.Vector(1.0, 0.0, 0.0),
        normal=cq.Vector(0.0, 0.0, 1.0),
    )
    return cq.Workplane(pln).polyline(xy_pts).close().extrude(thickness_z).val()


def make_box_centered(cx, cy, cz, dx, dy, dz):
    return (
        cq.Workplane("XY")
        .center(cx, cy)
        .workplane(offset=cz - 0.5 * dz)
        .rect(dx, dy)
        .extrude(dz)
        .val()
    )


# ---------------------------------------------------------------------------
# 3. BUILD STREAMLINED, ULTRA-CLEAN WATER-TIGHT FRAME SOLID
# ---------------------------------------------------------------------------
def build_wheelchair_frame():
    outer_solids = []
    bore_solids = []

    # A) Continuous Mandrel-Bent Primary U-Loop (Seat Rails + Front Down-Tubes + Front Bumper)
    u_pts = [
        (-SEAT_X, SEAT_Y, SEAT_Z_MIN),
        (-SEAT_X, SEAT_Y, 222.0),
        (-FCASTER_X, BUMPER_Y, FCASTER_Z),
        (-BUMPER_HALF_W, BUMPER_Y, BUMPER_Z),
        (BUMPER_HALF_W, BUMPER_Y, BUMPER_Z),
        (FCASTER_X, BUMPER_Y, FCASTER_Z),
        (SEAT_X, SEAT_Y, 222.0),
        (SEAT_X, SEAT_Y, SEAT_Z_MIN),
    ]
    u_radii = [28.0, 28.0, 32.0, 32.0, 28.0, 28.0]
    u_wire = make_filleted_3d_wire(u_pts, u_radii)
    outer_solids.append(sweep_circle_along_wire(u_wire, u_pts[0], (0.0, 0.0, 1.0), RO_PRI))

    u_pts_bore = list(u_pts)
    u_pts_bore[0] = (-SEAT_X, SEAT_Y, SEAT_Z_MIN - 5.0)
    u_pts_bore[-1] = (SEAT_X, SEAT_Y, SEAT_Z_MIN - 5.0)
    u_wire_bore = make_filleted_3d_wire(u_pts_bore, u_radii)
    bore_solids.append(sweep_circle_along_wire(u_wire_bore, u_pts_bore[0], (0.0, 0.0, 1.0), RI_PRI))

    # B) Four 60 x 60 x 4 mm Seat-Rail Isolator Mounting Pads (TOP at Y = 410.0 mm) + Clean Saddle Lugs
    for sx in (-1.0, 1.0):
        px = sx * SEAT_X
        for sz in (-1.0, 1.0):
            pz = sz * PAD_Z
            outer_solids.append(make_box_centered(px, PAD_BOT_Y + 0.5 * PAD_THK, pz, PAD_W, PAD_THK, PAD_L))
            outer_solids.append(make_box_centered(px, 396.25, pz, 30.0, 20.5, 52.0))

    # C) Seat Rail Front & Rear Cross-Braces (22.2 mm OD x 2.0 mm wall at Z = +/-180 mm)
    for cz in (-CROSS_Z, CROSS_Z):
        p1 = (-SEAT_X, SEAT_Y, cz)
        p2 = (SEAT_X, SEAT_Y, cz)
        outer_solids.append(make_cylinder_between(p1, p2, RO_SEC))
        bore_solids.append(make_cylinder_between(p1, p2, RI_SEC, trim_start=15.0, trim_end=15.0))

    # D) Main Drive-Wheel Axle Beam (25.4 mm OD, Y=300, Z=-30, X=-275..+275) + Shoulders + Lugs
    outer_solids.append(make_cylinder_between((-AXLE_HALF_SPAN, AXLE_Y, AXLE_Z), (AXLE_HALF_SPAN, AXLE_Y, AXLE_Z), RO_PRI))
    bore_solids.append(make_cylinder_between(
        (-AXLE_HALF_SPAN - 5.0, AXLE_Y, AXLE_Z), (AXLE_HALF_SPAN + 5.0, AXLE_Y, AXLE_Z), RI_PRI
    ))
    for sx in (-1.0, 1.0):
        x_in = sx * (AXLE_JOURNAL_START - AXLE_SHOULDER_WIDTH)
        x_out = sx * AXLE_JOURNAL_START
        outer_solids.append(make_cylinder_between(
            (min(x_in, x_out), AXLE_Y, AXLE_Z), (max(x_in, x_out), AXLE_Y, AXLE_Z), AXLE_SHOULDER_OD / 2.0
        ))
        outer_solids.append(make_cylinder_between(
            (sx * SEAT_X - 0.5 * AXLE_LUG_LEN, AXLE_Y, AXLE_Z),
            (sx * SEAT_X + 0.5 * AXLE_LUG_LEN, AXLE_Y, AXLE_Z),
            AXLE_LUG_OD / 2.0,
        ))
    # Center axle collar for lateral V-brace
    outer_solids.append(make_cylinder_between((-20.0, AXLE_Y, AXLE_Z), (20.0, AXLE_Y, AXLE_Z), AXLE_LUG_OD / 2.0))

    # E) Front Caster Housings (Flat bottom at Y = 80 mm, centered at X=+/-150, Z=+240)
    for sx in (-1.0, 1.0):
        outer_solids.append(make_cylinder_between(
            (sx * FCASTER_X, FCASTER_Y_BOT, FCASTER_Z),
            (sx * FCASTER_X, BUMPER_Y + RO_PRI + 1.5, FCASTER_Z),
            FCASTER_DIA / 2.0,
        ))

    # F) Rear Anti-Tip Caster Housings (Flat bottom at Y = 80 mm, centered at X=+/-140, Z=-250)
    for sx in (-1.0, 1.0):
        outer_solids.append(make_cylinder_between(
            (sx * RCASTER_X, RCASTER_Y_BOT, RCASTER_Z),
            (sx * RCASTER_X, RCASTER_NODE_Y + 14.0, RCASTER_Z),
            RCASTER_DIA / 2.0,
        ))

    # G) Triangulated Side A-Frames, Lower Truss, Anti-Tip, Lateral V-Brace & 4 mm Gusset Plates
    for sx in (-1.0, 1.0):
        p_axle = (sx * SEAT_X, AXLE_Y, AXLE_Z)
        p_pad_f = (sx * SEAT_X, SEAT_Y, PAD_Z)
        p_pad_r = (sx * SEAT_X, SEAT_Y, -PAD_Z)
        p_fc = (sx * FCASTER_X, BUMPER_Y, FCASTER_Z)
        p_rc = (sx * RCASTER_X, RCASTER_NODE_Y, RCASTER_Z)
        p_axle_c = (0.0, AXLE_Y, AXLE_Z)

        # 1. Front A-Frame Diagonal Strut (25.4 mm OD x 2.0 mm wall)
        outer_solids.append(make_cylinder_between(p_pad_f, p_axle, RO_PRI))
        bore_solids.append(make_cylinder_between(p_pad_f, p_axle, RI_PRI, trim_start=24.0, trim_end=20.0))

        # 2. Rear A-Frame Diagonal Strut (25.4 mm OD x 2.0 mm wall)
        outer_solids.append(make_cylinder_between(p_pad_r, p_axle, RO_PRI))
        bore_solids.append(make_cylinder_between(p_pad_r, p_axle, RI_PRI, trim_start=24.0, trim_end=20.0))

        # 3. Lower Forward Truss Strut (25.4 mm OD x 2.0 mm wall): Axle -> Front Caster Housing
        outer_solids.append(make_cylinder_between(p_axle, p_fc, RO_PRI))
        bore_solids.append(make_cylinder_between(p_axle, p_fc, RI_PRI, trim_start=20.0, trim_end=24.0))

        # 4. Lower Rear Anti-Tip Strut (22.2 mm OD x 2.0 mm wall): Axle -> Rear Anti-Tip Housing
        outer_solids.append(make_cylinder_between(p_axle, p_rc, RO_SEC))
        bore_solids.append(make_cylinder_between(p_axle, p_rc, RI_SEC, trim_start=20.0, trim_end=22.0))

        # 5. Upper Rear Anti-Tip Brace (19.0 mm OD x 2.0 mm wall): Rear Pad Saddle -> Rear Anti-Tip Housing
        outer_solids.append(make_cylinder_between(p_pad_r, p_rc, RO_TER))
        bore_solids.append(make_cylinder_between(p_pad_r, p_rc, RI_TER, trim_start=24.0, trim_end=22.0))

        # 6. Lateral Anti-Sway V-Brace (19.0 mm OD x 2.0 mm wall): Center Axle Lug -> Rear Pad Saddles
        outer_solids.append(make_cylinder_between(p_axle_c, p_pad_r, RO_TER))
        bore_solids.append(make_cylinder_between(p_axle_c, p_pad_r, RI_TER, trim_start=22.0, trim_end=24.0))

        # H) Welded Triangular Corner Gusset Plates (4.0 mm thick) at Main Axle-to-Side-Frame Junctions
        # Gusset 1 (Y-Z plane at X=+/-210): Upper V-web between Front & Rear A-Frame legs above axle
        g1_pts = [
            (AXLE_Y, AXLE_Z),
            (AXLE_Y + 60.0, AXLE_Z + 107.0),
            (AXLE_Y + 60.0, AXLE_Z - 69.0),
        ]
        outer_solids.append(make_extruded_polygon_in_yz(sx * SEAT_X, g1_pts, GUSSET_THK))

        # Gusset 2 (X-Y plane at Z=-30): Inboard lateral corner gusset between axle beam & side A-frame
        g2_pts = [
            (sx * SEAT_X, AXLE_Y),
            (sx * (SEAT_X - 62.0), AXLE_Y),
            (sx * SEAT_X, AXLE_Y + 56.0),
        ]
        outer_solids.append(make_extruded_polygon_in_xy(AXLE_Z, g2_pts, GUSSET_THK))

    outer_fused = outer_solids[0].fuse(*outer_solids[1:]).clean()
    frame_solid = outer_fused.cut(*bore_solids).clean()
    return cq.Workplane("XY").newObject([frame_solid])


# ---------------------------------------------------------------------------
# 4. BUILD, AUDIT & SAVE METADATA
# ---------------------------------------------------------------------------
result = build_wheelchair_frame()

shape = result.val().wrapped
is_valid = bool(BRepCheck_Analyzer(shape).IsValid())

n_solids = 0
exp_s = TopExp_Explorer(shape, TopAbs_SOLID)
while exp_s.More():
    n_solids += 1
    exp_s.Next()

n_faces = 0
min_face_area = 1e18
sliver_faces = 0
seat_pad_faces, axle_journal_faces, front_caster_faces, rear_caster_faces, bumper_faces = [], [], [], [], []

exp_f = TopExp_Explorer(shape, TopAbs_FACE)
while exp_f.More():
    f = TopoDS.Face_s(exp_f.Current())
    n_faces += 1
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(f, props)
    area = float(props.Mass())
    c = props.CentreOfMass()
    cx, cy, cz = float(c.X()), float(c.Y()), float(c.Z())
    if area < min_face_area:
        min_face_area = area
    if area < 0.25:
        sliver_faces += 1

    surf = BRepAdaptor_Surface(f)
    stype = surf.GetType()
    if stype == GeomAbs_Plane:
        if abs(cy - PAD_TOP_Y) < 0.05 and area > 3000.0:
            seat_pad_faces.append({"cx": round(cx, 2), "cy": round(cy, 2), "cz": round(cz, 2), "area_mm2": round(area, 2)})
        elif abs(cy - FCASTER_Y_BOT) < 0.05 and cz > 100.0 and area > 500.0:
            front_caster_faces.append({"cx": round(cx, 2), "cy": round(cy, 2), "cz": round(cz, 2), "area_mm2": round(area, 2)})
        elif abs(cy - RCASTER_Y_BOT) < 0.05 and cz < -100.0 and area > 500.0:
            rear_caster_faces.append({"cx": round(cx, 2), "cy": round(cy, 2), "cz": round(cz, 2), "area_mm2": round(area, 2)})
    elif stype == GeomAbs_Cylinder:
        rad = float(surf.Cylinder().Radius())
        if abs(cy - AXLE_Y) < 0.5 and abs(cz - AXLE_Z) < 0.5 and abs(cx) > 255.0 and abs(rad - RO_PRI) < 0.2:
            axle_journal_faces.append({"cx": round(cx, 2), "cy": round(cy, 2), "cz": round(cz, 2), "r_mm": round(rad, 2), "area_mm2": round(area, 2)})
        elif abs(cy - BUMPER_Y) < 1.0 and cz > 315.0 and abs(rad - RO_PRI) < 0.2:
            bumper_faces.append({"cx": round(cx, 2), "cy": round(cy, 2), "cz": round(cz, 2), "r_mm": round(rad, 2), "area_mm2": round(area, 2)})
    exp_f.Next()

n_edges = 0
min_edge_len = 1e18
exp_e = TopExp_Explorer(shape, TopAbs_EDGE)
while exp_e.More():
    e = TopoDS.Edge_s(exp_e.Current())
    n_edges += 1
    eprops = GProp_GProps()
    BRepGProp.LinearProperties_s(e, eprops)
    elen = float(eprops.Mass())
    if elen > 1e-9 and elen < min_edge_len:
        min_edge_len = elen
    exp_e.Next()

vprops = GProp_GProps()
BRepGProp.VolumeProperties_s(shape, vprops)
vol_mm3 = float(vprops.Mass())
mass_kg = vol_mm3 * RHO_AL6061_KG_MM3
cg = vprops.CentreOfMass()
bb = result.val().BoundingBox()

qa_summary = {
    "is_valid": is_valid,
    "n_solids": n_solids,
    "n_faces": n_faces,
    "n_edges": n_edges,
    "sliver_faces_lt_0_25mm2": sliver_faces,
    "min_face_area_mm2": round(min_face_area, 4),
    "min_edge_len_mm": round(min_edge_len, 4),
    "volume_mm3": round(vol_mm3, 2),
    "mass_kg": round(mass_kg, 4),
    "cg_mm": [round(float(cg.X()), 2), round(float(cg.Y()), 2), round(float(cg.Z()), 2)],
    "bbox_mm": {
        "xmin": round(bb.xmin, 2), "xmax": round(bb.xmax, 2),
        "ymin": round(bb.ymin, 2), "ymax": round(bb.ymax, 2),
        "zmin": round(bb.zmin, 2), "zmax": round(bb.zmax, 2),
    },
    "seat_pad_faces": seat_pad_faces,
    "axle_journal_faces": axle_journal_faces,
    "front_caster_faces": front_caster_faces,
    "rear_caster_faces": rear_caster_faces,
    "bumper_faces": bumper_faces,
}

OUT_DIR = os.path.join(os.environ.get("WHEELCHAIR_WORK_DIR", os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))), "phase3_wheelchair", "cad")
if not os.path.exists(OUT_DIR):
    os.makedirs(OUT_DIR)
with open(os.path.join(OUT_DIR, "frame_cad_qa.json"), "w") as fp:
    json.dump(qa_summary, fp, indent=2)

print("=== PHASE 3A FRAME CAD QA ===")
print(json.dumps(qa_summary, indent=2))
