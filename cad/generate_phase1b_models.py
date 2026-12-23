"""
Phase 1B Athletic Wheelchair Isolator Study — Equal-Mass Benchmark 2D CAD Generator
==================================================================================
Generates 4 equal-mass cellular/control core cross-sections (60 mm W x 36 mm H core
envelope, 60 mm Z-extrusion depth, 2 mm top & bottom solid faceplates -> 60x60x40 mm
total envelope) targeting exact core volume parity of 38,900 mm^3 +/- 0.1%
(target 2D cross-sectional area = 648.3333 mm^2; total part volume = 53,300 mm^3).

Outputs (in ./cad_outputs/):
  - 01_Solid_Control_EqualMass.dxf
  - 02_Conventional_Hex.dxf
  - 03_Uniform_Auxetic.dxf
  - 04_Graded_Auxetic.dxf
  - phase1b_cad_verification.png (2x2 annotated verification figure)
  - mass_parity_report.csv

All DXF files are written in millimeters (R2010 / AC1024) as closed LWPOLYLINE loops
with exact circular-arc bulges for all r = 0.40 mm internal vertex fillets, ready for
direct import + 60 mm extrusion in SolidWorks and Ansys SpaceClaim.
"""

from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import List, Sequence, Tuple

import ezdxf
from ezdxf import path as ezdxf_path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MplPath
import numpy as np
from scipy.optimize import brentq
from shapely.geometry import LineString, Polygon, MultiPolygon, box
from shapely.geometry.polygon import orient
from shapely.ops import unary_union


# ---------------------------------------------------------------------------
# Global Benchmark Specifications
# ---------------------------------------------------------------------------
WIDTH_MM = 60.0                  # Outer X width (mm)
DEPTH_MM = 60.0                  # Extrusion depth along Z (mm)
CORE_HEIGHT_MM = 36.0            # Active cellular core Y height (mm)
FACEPLATE_THICK_MM = 2.0         # Top & bottom solid faceplate thickness (mm)
TOTAL_HEIGHT_MM = CORE_HEIGHT_MM + 2.0 * FACEPLATE_THICK_MM  # 40.0 mm

TARGET_CORE_VOL_MM3 = 38_900.0
FACEPLATE_VOL_MM3 = 2.0 * WIDTH_MM * DEPTH_MM * FACEPLATE_THICK_MM  # 14,400.0 mm^3
TARGET_TOTAL_VOL_MM3 = TARGET_CORE_VOL_MM3 + FACEPLATE_VOL_MM3      # 53,300.0 mm^3
TARGET_CORE_AREA_MM2 = TARGET_CORE_VOL_MM3 / DEPTH_MM               # 648.333333... mm^2

FILLET_RADIUS_MM = 0.40          # Internal vertex fillet radius (mm)
DENSITY_KG_M3 = 1210.0           # Elastomer density (kg/m^3) -> 1.21e-3 g/mm^3
DENSITY_G_MM3 = DENSITY_KG_M3 * 1e-6

CORE_ENVELOPE = box(-WIDTH_MM / 2.0, 0.0, WIDTH_MM / 2.0, CORE_HEIGHT_MM)

OUTPUT_DIR = Path(__file__).resolve().parent / "cad_outputs"


# ---------------------------------------------------------------------------
# Exact Analytical 2D Internal Vertex Filleting + DXF Bulge Representation
# ---------------------------------------------------------------------------
@dataclass
class FilletedLoop:
    """Closed 2D loop represented as LWPOLYLINE vertices (x, y, bulge)."""
    vertices: List[Tuple[float, float, float]]  # (x, y, bulge)
    is_hole: bool
    n_fillets: int
    n_clamped: int
    delta_area_mm2: float


@dataclass
class FilletedProfile:
    """Complete 2D core profile with exact arc fillets and verified area."""
    raw_polygon: Polygon
    loops: List[FilletedLoop]
    analytical_area_mm2: float
    total_fillets: int
    clamped_fillets: int


def _clean_ring_coords(coords: Sequence[Tuple[float, float]], tol: float = 1e-6) -> List[Tuple[float, float]]:
    """Remove duplicate closing vertex, near-duplicate consecutive vertices, and collinear vertices."""
    pts = list(coords)
    if len(pts) >= 2 and math.hypot(pts[0][0] - pts[-1][0], pts[0][1] - pts[-1][1]) < tol:
        pts.pop()

    # Deduplicate consecutive points
    dedup: List[Tuple[float, float]] = []
    for p in pts:
        if not dedup or math.hypot(p[0] - dedup[-1][0], p[1] - dedup[-1][1]) > tol:
            dedup.append((float(p[0]), float(p[1])))
    if len(dedup) >= 2 and math.hypot(dedup[0][0] - dedup[-1][0], dedup[0][1] - dedup[-1][1]) < tol:
        dedup.pop()

    # Iteratively drop collinear vertices
    changed = True
    while changed and len(dedup) >= 3:
        changed = False
        kept: List[Tuple[float, float]] = []
        n = len(dedup)
        for i in range(n):
            p_prev = dedup[(i - 1) % n]
            p_curr = dedup[i]
            p_next = dedup[(i + 1) % n]
            v1x, v1y = p_curr[0] - p_prev[0], p_curr[1] - p_prev[1]
            v2x, v2y = p_next[0] - p_curr[0], p_next[1] - p_curr[1]
            l1 = math.hypot(v1x, v1y)
            l2 = math.hypot(v2x, v2y)
            if l1 < tol or l2 < tol:
                changed = True
                continue
            cross = (v1x * v2y - v1y * v2x) / (l1 * l2)
            dot = (v1x * v2x + v1y * v2y) / (l1 * l2)
            if abs(cross) < 1e-6 and dot > 0.0:
                changed = True
                continue
            kept.append(p_curr)
        dedup = kept
    return dedup


def fillet_ring_concave(
    coords: Sequence[Tuple[float, float]],
    radius: float,
    is_hole: bool,
    fillet_boundary_y: bool = False,
) -> FilletedLoop:
    """
    Apply exact circular-arc fillets of `radius` to every internal (concave)
    vertex of an oriented ring (CCW exterior or CW hole, solid on the LEFT).

    At a concave vertex (cross(u1, u2) < 0, i.e., right turn around a void),
    the arc sweeps CW by delta_phi = pi - alpha, giving DXF bulge = -tan(delta_phi / 4)
    and exact solid area addition delta_A = r^2 * (1/tan(alpha/2) - (pi - alpha)/2).
    """
    pts = _clean_ring_coords(coords)
    n = len(pts)
    if n < 3 or radius <= 0.0:
        return FilletedLoop([(p[0], p[1], 0.0) for p in pts], is_hole, 0, 0, 0.0)

    # First pass: compute desired fillet setback at every vertex
    edge_len = [
        math.hypot(pts[(i + 1) % n][0] - pts[i][0], pts[(i + 1) % n][1] - pts[i][1])
        for i in range(n)
    ]
    unit_dir = [
        (
            (pts[(i + 1) % n][0] - pts[i][0]) / edge_len[i],
            (pts[(i + 1) % n][1] - pts[i][1]) / edge_len[i],
        )
        for i in range(n)
    ]

    desired_d = [0.0] * n
    desired_r = [0.0] * n
    alpha_arr = [math.pi] * n
    is_concave = [False] * n

    for i in range(n):
        u1 = unit_dir[(i - 1) % n]
        u2 = unit_dir[i]
        cross = u1[0] * u2[1] - u1[1] * u2[0]
        dot = max(-1.0, min(1.0, u1[0] * u2[0] + u1[1] * u2[1]))

        # Solid is on the LEFT -> cross < 0 is a concave (internal) corner of solid
        if cross < -1e-6:
            # Skip vertices lying right on the flat faceplate interface y=0 or y=36
            # unless explicitly requested (they are flat-plate boundary corners).
            py = pts[i][1]
            if (not fillet_boundary_y) and (abs(py) < 1e-4 or abs(py - CORE_HEIGHT_MM) < 1e-4):
                continue
            alpha = math.acos(max(-1.0, min(1.0, -dot)))  # interior void angle in (0, pi)
            if alpha < 1e-4 or alpha > math.pi - 1e-4:
                continue
            d = radius / math.tan(alpha / 2.0)
            desired_d[i] = d
            desired_r[i] = radius
            alpha_arr[i] = alpha
            is_concave[i] = True

    # Second pass: ensure adjacent fillets on the same edge never overlap
    actual_d = list(desired_d)
    actual_r = list(desired_r)
    n_clamped = 0
    for i in range(n):
        j = (i + 1) % n
        sum_d = actual_d[i] + actual_d[j]
        max_allow = 0.96 * edge_len[i]
        if sum_d > max_allow and sum_d > 0.0:
            scale = max_allow / sum_d
            actual_d[i] *= scale
            actual_r[i] *= scale
            actual_d[j] *= scale
            actual_r[j] *= scale

    for i in range(n):
        if is_concave[i] and actual_r[i] < desired_r[i] - 1e-6:
            n_clamped += 1

    # Third pass: emit LWPOLYLINE vertices (x, y, bulge)
    verts: List[Tuple[float, float, float]] = []
    delta_area = 0.0
    n_fillets = 0

    for i in range(n):
        if is_concave[i] and actual_d[i] > 1e-6:
            u1 = unit_dir[(i - 1) % n]
            u2 = unit_dir[i]
            d = actual_d[i]
            r_eff = actual_r[i]
            alpha = alpha_arr[i]
            sweep = math.pi - alpha  # positive angle in (0, pi)

            t1 = (pts[i][0] - d * u1[0], pts[i][1] - d * u1[1])
            t2 = (pts[i][0] + d * u2[0], pts[i][1] + d * u2[1])
            bulge = -math.tan(sweep / 4.0)  # CW arc rounds concave solid corner

            verts.append((t1[0], t1[1], bulge))
            verts.append((t2[0], t2[1], 0.0))

            delta_area += (r_eff ** 2) * (1.0 / math.tan(alpha / 2.0) - sweep / 2.0)
            n_fillets += 1
        else:
            verts.append((pts[i][0], pts[i][1], 0.0))

    # Merge any coincidental consecutive straight vertices (where t2 == next t1)
    cleaned: List[Tuple[float, float, float]] = []
    for v in verts:
        if cleaned and abs(cleaned[-1][2]) < 1e-12 and math.hypot(v[0] - cleaned[-1][0], v[1] - cleaned[-1][1]) < 1e-7:
            cleaned[-1] = (cleaned[-1][0], cleaned[-1][1], v[2])
        else:
            cleaned.append(v)
    if (
        len(cleaned) >= 2
        and abs(cleaned[-1][2]) < 1e-12
        and math.hypot(cleaned[0][0] - cleaned[-1][0], cleaned[0][1] - cleaned[-1][1]) < 1e-7
    ):
        cleaned.pop()

    return FilletedLoop(cleaned, is_hole, n_fillets, n_clamped, delta_area)


def build_filleted_profile(raw_geom: Polygon | MultiPolygon, radius: float) -> FilletedProfile:
    """Validate single-body connectivity and apply exact r = 0.40 mm internal fillets."""
    if isinstance(raw_geom, MultiPolygon):
        # Keep only significant pieces; raise if genuinely disconnected
        sig = [g for g in raw_geom.geoms if g.area > 1e-4]
        if len(sig) != 1:
            raise ValueError(f"Disconnected solid geometry ({len(sig)} components)!")
        poly = sig[0]
    else:
        poly = raw_geom

    if not poly.is_valid:
        poly = poly.buffer(0)
    poly = orient(poly, sign=1.0)

    loops: List[FilletedLoop] = []
    total_delta_area = 0.0
    total_fillets = 0
    clamped_fillets = 0

    ext_loop = fillet_ring_concave(poly.exterior.coords, radius, is_hole=False)
    loops.append(ext_loop)
    total_delta_area += ext_loop.delta_area_mm2
    total_fillets += ext_loop.n_fillets
    clamped_fillets += ext_loop.n_clamped

    for interior in poly.interiors:
        hole_loop = fillet_ring_concave(interior.coords, radius, is_hole=True)
        loops.append(hole_loop)
        total_delta_area += hole_loop.delta_area_mm2
        total_fillets += hole_loop.n_fillets
        clamped_fillets += hole_loop.n_clamped

    return FilletedProfile(
        raw_polygon=poly,
        loops=loops,
        analytical_area_mm2=poly.area + total_delta_area,
        total_fillets=total_fillets,
        clamped_fillets=clamped_fillets,
    )


def _strut_polygon(p1: Tuple[float, float], p2: Tuple[float, float], t1: float, t2: float | None = None) -> Polygon:
    """
    Create a crisp flat-capped strut polygon (uniform or linearly tapered thickness)
    with slight end-cap overlap via mitering/square extension at nodes so degree-3
    junctions fuse cleanly without notches.
    """
    if t2 is None:
        t2 = t1
    dx, dy = p2[0] - p1[0], p2[1] - p1[1]
    L = math.hypot(dx, dy)
    if L < 1e-9:
        raise ValueError("Zero-length strut")
    ux, uy = dx / L, dy / L
    nx, ny = -uy, ux

    # Small square extension at node endpoints ensures clean union across angled joints
    ext1 = 0.5 * t1
    ext2 = 0.5 * t2
    q1 = (p1[0] - ext1 * ux, p1[1] - ext1 * uy)
    q2 = (p2[0] + ext2 * ux, p2[1] + ext2 * uy)

    w1 = 0.5 * t1
    w2 = 0.5 * t2
    return Polygon([
        (q1[0] + w1 * nx, q1[1] + w1 * ny),
        (q2[0] + w2 * nx, q2[1] + w2 * ny),
        (q2[0] - w2 * nx, q2[1] - w2 * ny),
        (q1[0] - w1 * nx, q1[1] - w1 * ny),
    ])


def _mitered_hex_strut(p1: Tuple[float, float], p2: Tuple[float, float], t: float) -> Polygon:
    """Uniform-width strut with octagonal/mitered node caps for clean degree-3 honeycomb junctions."""
    return LineString([p1, p2]).buffer(t / 2.0, cap_style="square", join_style="mitre")


# ---------------------------------------------------------------------------
# Model Builders (Each returns a FilletedProfile for a candidate thickness t)
# ---------------------------------------------------------------------------

def build_model_01_solid_control(width_t: float) -> FilletedProfile:
    """
    Model 1: 01_Solid_Control_EqualMass
    Central solid elastomer core block of solved width `width_t` x 36 mm H (x 60 mm Z).
    """
    core = box(-width_t / 2.0, 0.0, width_t / 2.0, CORE_HEIGHT_MM)
    return build_filleted_profile(core, radius=0.0)


def build_model_02_conventional_hex(t: float) -> FilletedProfile:
    """
    Model 2: 02_Conventional_Hex
    Positive regular honeycomb (theta = +30 deg, h/l = 1.0), 6 cells across 60 mm width,
    flush outer envelope 60 x 36 mm, perpendicular vertical wall junctions at y=0 and y=36,
    with r = 0.40 mm internal vertex fillets.
    """
    theta = math.radians(30.0)
    # Size cell pitch so 6 full columns sit flush inside [-30, +30] with full wall thickness t
    n_cols = 6
    w_cell = (WIDTH_MM - t) / n_cols
    l = w_cell / (2.0 * math.cos(theta))
    h = 1.0 * l  # h/l = 1.0
    dy_row = h + l * math.sin(theta)  # 1.5 * l

    half_w = w_cell / 2.0
    y_mid = CORE_HEIGHT_MM / 2.0  # 18.0 mm

    struts: List[Polygon] = []

    def add_hex_cell(cx: float, cy: float) -> None:
        # 6 vertices of a pointy-top regular hexagon with vertical walls of length h
        pts = [
            (cx, cy + h / 2.0 + l * math.sin(theta)),
            (cx + half_w, cy + h / 2.0),
            (cx + half_w, cy - h / 2.0),
            (cx, cy - h / 2.0 - l * math.sin(theta)),
            (cx - half_w, cy - h / 2.0),
            (cx - half_w, cy + h / 2.0),
        ]
        for k in range(6):
            struts.append(_strut_polygon(pts[k], pts[(k + 1) % 6], t))

    # Row indices r in {-2, -1, 0, +1, +2} centered at y = 18 mm
    # Even rows (r = -2, 0, +2): 6 cells spanning full width [-30 + t/2, +30 - t/2]
    # Odd rows (r = -1, +1): 5 staggered interlocking cells (zero dangling side stubs!)
    for r in (-2, -1, 0, 1, 2):
        cy = y_mid + r * dy_row
        if r % 2 == 0:
            for c in range(n_cols):
                cx = -WIDTH_MM / 2.0 + t / 2.0 + (c + 0.5) * w_cell
                add_hex_cell(cx, cy)
        else:
            for c in range(n_cols - 1):
                cx = -WIDTH_MM / 2.0 + t / 2.0 + (c + 1.0) * w_cell
                add_hex_cell(cx, cy)

    solid = unary_union(struts).intersection(CORE_ENVELOPE)
    return build_filleted_profile(solid, radius=FILLET_RADIUS_MM)


def _build_reentrant_core(
    t_rows: Tuple[float, float, float],
    w_cell_fixed: float | None = None,
) -> Tuple[FilletedProfile, dict]:
    """
    Build the 6 x 3 re-entrant auxetic honeycomb core (theta = -20 deg, h/l = 1.6)
    with row thicknesses t_rows = (t_bottom, t_middle, t_top).

    Geometry:
      - 6 horizontal columns across 60 mm width (full outer vertical walls flush at x = +/-30)
      - 3 vertical repeating primary bow-tie rows (Row 0 = Bottom, Row 1 = Middle, Row 2 = Top)
        joined by 2 interlocking staggered vertical connector rows (tapered smoothly between
        adjacent row thicknesses in the graded case).
      - Exact theta = -20 deg and exact h/l = 1.6.
      - Bottom & top vertical column feet extend flush to y = 0.0 and y = 36.0 mm.
    """
    t_bot, t_mid, t_top = t_rows
    t_max = max(t_rows)
    theta_abs = math.radians(20.0)
    n_cols = 6

    w_cell = w_cell_fixed if w_cell_fixed is not None else (WIDTH_MM - t_max) / n_cols
    l = w_cell / (2.0 * math.cos(theta_abs))
    h = 1.6 * l
    dip = l * math.sin(theta_abs)
    dy_stag = h - dip          # staggered half-period
    dy_full = 2.0 * dy_stag    # full repeating row pitch
    half_w = w_cell / 2.0

    cos_t = math.cos(theta_abs)
    sin_t = math.sin(theta_abs)

    # Shift graded core slightly so outer faces of bottom (1.15*t0) and top (0.85*t0)
    # rows have symmetric clearance to y=0 and y=36 (zero clamped arch fillets).
    y_shift = 0.25 * (t_bot - t_top) / cos_t
    y_centers = [
        CORE_HEIGHT_MM / 2.0 + y_shift - dy_full,  # Row 0: Bottom
        CORE_HEIGHT_MM / 2.0 + y_shift,            # Row 1: Middle
        CORE_HEIGHT_MM / 2.0 + y_shift + dy_full,  # Row 2: Top
    ]
    x_centers = [(-(n_cols - 1) / 2.0 + c) * w_cell for c in range(n_cols)]
    x_walls = [(-n_cols / 2.0 + i) * w_cell for i in range(n_cols + 1)]

    struts: List[Polygon] = []

    # 1. Three primary bow-tie rows (Row 0 = Bottom, Row 1 = Middle, Row 2 = Top)
    # Use exact vertical-cut parallelograms for inclined struts and exact miter caps
    # on vertical walls so every degree-3 node is razor-clean with zero protruding teeth.
    def _inclined_parallelogram(x1: float, y1: float, x2: float, y2: float, t_val: float) -> Polygon:
        ty = t_val / cos_t
        return Polygon([
            (x1, y1 - 0.5 * ty),
            (x2, y2 - 0.5 * ty),
            (x2, y2 + 0.5 * ty),
            (x1, y1 + 0.5 * ty),
        ])

    for row_idx, (yc, t_r) in enumerate(zip(y_centers, t_rows)):
        y_v_bot = yc - h / 2.0
        y_v_top = yc + h / 2.0
        y_apex_bot = y_v_bot + dip
        y_apex_top = y_v_top - dip

        # Exact miter cap height so vertical wall edges meet sloped strut outer edges flush
        dy_cap = 0.5 * t_r * (1.0 - sin_t) / cos_t
        v_bot_ext = 0.0 if row_idx == 0 else (y_v_bot - dy_cap)
        v_top_ext = CORE_HEIGHT_MM if row_idx == 2 else (y_v_top + dy_cap)
        for xw in x_walls:
            struts.append(box(xw - 0.5 * t_r, v_bot_ext, xw + 0.5 * t_r, v_top_ext))

        # 6 cells: bottom re-entrant V-chevron and top re-entrant V-chevron
        # Extrapolate outermost left/right inclined edges by 0.5*t_r to the outer wall face
        # so zero concave step occurs on the left/right boundaries.
        tan_t = sin_t / cos_t
        for c_idx, xc in enumerate(x_centers):
            xl = xc - half_w
            xr = xc + half_w
            dx_l = 0.5 * t_r if c_idx == 0 else 0.0
            dx_r = 0.5 * t_r if c_idx == (n_cols - 1) else 0.0

            # Bottom V-chevron (left leg slopes UP-RIGHT +tan_t, right leg slopes DOWN-RIGHT -tan_t)
            struts.append(_inclined_parallelogram(xl - dx_l, y_v_bot - dx_l * tan_t, xc, y_apex_bot, t_r))
            struts.append(_inclined_parallelogram(xc, y_apex_bot, xr + dx_r, y_v_bot - dx_r * tan_t, t_r))
            # Top V-chevron (left leg slopes DOWN-RIGHT -tan_t, right leg slopes UP-RIGHT +tan_t)
            struts.append(_inclined_parallelogram(xl - dx_l, y_v_top + dx_l * tan_t, xc, y_apex_top, t_r))
            struts.append(_inclined_parallelogram(xc, y_apex_top, xr + dx_r, y_v_top + dx_r * tan_t, t_r))

    # 2. Two interlocking staggered vertical connector rows between Row 0<->1 and Row 1<->2
    # Linearly tapered between adjacent row thicknesses, terminating cleanly inside the V-apexes.
    for k in (0, 1):
        y_start = y_centers[k] + h / 2.0 - dip
        y_end = y_centers[k + 1] - h / 2.0 + dip
        t_start = t_rows[k]
        t_end = t_rows[k + 1]
        for xc in x_centers:
            struts.append(Polygon([
                (xc - 0.5 * t_start, y_start),
                (xc + 0.5 * t_start, y_start),
                (xc + 0.5 * t_end, y_end),
                (xc - 0.5 * t_end, y_end),
            ]))

    solid = unary_union(struts).intersection(CORE_ENVELOPE)
    profile = build_filleted_profile(solid, radius=FILLET_RADIUS_MM)
    meta = {
        "w_cell": w_cell,
        "l": l,
        "h": h,
        "dy_stag": dy_stag,
        "dy_full": dy_full,
        "y_centers": y_centers,
    }
    return profile, meta


def build_model_03_uniform_auxetic(t0: float) -> FilletedProfile:
    """Model 3: 03_Uniform_Auxetic (theta = -20 deg, h/l = 1.6, 6 x 3 grid)."""
    profile, _ = _build_reentrant_core((t0, t0, t0))
    return profile


def build_model_04_graded_auxetic(t0: float) -> FilletedProfile:
    """
    Model 4: 04_Graded_Auxetic (theta = -20 deg, h/l = 1.6, 6 x 3 grid)
    Functionally graded: 0.85 * t0 (top), 1.00 * t0 (middle), 1.15 * t0 (bottom).
    """
    profile, _ = _build_reentrant_core((1.15 * t0, 1.00 * t0, 0.85 * t0))
    return profile


# ---------------------------------------------------------------------------
# DXF Export & Round-Trip Verification
# ---------------------------------------------------------------------------

def export_profile_dxf(profile: FilletedProfile, dxf_path: Path, model_name: str) -> Tuple[float, int]:
    """
    Export closed 2D LWPOLYLINE loops (with exact circular-arc bulges) to R2010 DXF
    in millimeters, then reload and verify closedness and exact enclosed area.
    """
    doc = ezdxf.new("R2010")
    doc.units = ezdxf.units.MM
    doc.header["$INSUNITS"] = 4     # Millimeters
    doc.header["$MEASUREMENT"] = 1  # Metric
    doc.header["$LUNITS"] = 2       # Decimal

    msp = doc.modelspace()
    doc.layers.add("CORE_OUTER", color=7)
    doc.layers.add("CORE_VOIDS", color=4)

    for loop in profile.loops:
        layer = "CORE_VOIDS" if loop.is_hole else "CORE_OUTER"
        # ezdxf LWPOLYLINE format: (x, y, start_width, end_width, bulge)
        pts_5 = [(x, y, 0.0, 0.0, bulge) for (x, y, bulge) in loop.vertices]
        msp.add_lwpolyline(pts_5, format="xyseb", close=True, dxfattribs={"layer": layer})

    doc.saveas(dxf_path)

    # Round-trip verification: read back DXF, flatten arcs to 0.0005 mm chord error,
    # confirm every loop is closed and verify total solid area matches analytical area.
    vdoc = ezdxf.readfile(dxf_path)
    vmsp = vdoc.modelspace()
    outer_polys: List[Polygon] = []
    hole_polys: List[Polygon] = []

    for ent in vmsp.query("LWPOLYLINE"):
        if not ent.closed:
            raise RuntimeError(f"{dxf_path.name}: found open LWPOLYLINE!")
        p = ezdxf_path.make_path(ent)
        pts = [(v.x, v.y) for v in p.flattening(distance=0.0005)]
        poly = Polygon(pts)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if ent.dxf.layer == "CORE_OUTER":
            outer_polys.append(poly)
        else:
            hole_polys.append(poly)

    if len(outer_polys) != 1:
        raise RuntimeError(f"{dxf_path.name}: expected 1 outer loop, got {len(outer_polys)}")

    reconstructed = outer_polys[0]
    if hole_polys:
        reconstructed = reconstructed.difference(unary_union(hole_polys))

    return reconstructed.area, len(outer_polys) + len(hole_polys)


# ---------------------------------------------------------------------------
# High-Resolution 2x2 Annotated Verification Plot
# ---------------------------------------------------------------------------

def _polygon_to_mpl_patch(dxf_path: Path, facecolor: str, edgecolor: str, lw: float = 0.85) -> PathPatch:
    """Build a crisp matplotlib PathPatch directly from the exported DXF file."""
    doc = ezdxf.readfile(dxf_path)
    msp = doc.modelspace()
    vertices: List[Tuple[float, float]] = []
    codes: List[int] = []

    for ent in msp.query("LWPOLYLINE"):
        p = ezdxf_path.make_path(ent)
        pts = [(v.x, v.y) for v in p.flattening(distance=0.002)]
        if len(pts) < 3:
            continue
        # Ensure proper winding for matplotlib compound Path (CCW outer, CW holes)
        poly = Polygon(pts)
        want_ccw = (ent.dxf.layer == "CORE_OUTER")
        is_ccw = poly.exterior.is_ccw
        if is_ccw != want_ccw:
            pts = list(reversed(pts))
        if math.hypot(pts[0][0] - pts[-1][0], pts[0][1] - pts[-1][1]) > 1e-6:
            pts.append(pts[0])
        vertices.extend(pts)
        codes.append(MplPath.MOVETO)
        codes.extend([MplPath.LINETO] * (len(pts) - 2))
        codes.append(MplPath.CLOSEPOLY)

    return PathPatch(MplPath(vertices, codes), facecolor=facecolor, edgecolor=edgecolor, linewidth=lw, zorder=3)


def _draw_dim_arrow(
    ax: plt.Axes,
    p1: Tuple[float, float],
    p2: Tuple[float, float],
    text: str,
    text_offset: Tuple[float, float] = (0.0, 0.0),
    rotation: float = 0.0,
    color: str = "#1f2937",
    fontsize: float = 8.0,
) -> None:
    ax.annotate(
        "",
        xy=p2,
        xytext=p1,
        arrowprops=dict(arrowstyle="<->", color=color, lw=0.9, shrinkA=0, shrinkB=0),
        zorder=6,
    )
    mx = 0.5 * (p1[0] + p2[0]) + text_offset[0]
    my = 0.5 * (p1[1] + p2[1]) + text_offset[1]
    ax.text(
        mx,
        my,
        text,
        ha="center",
        va="center",
        rotation=rotation,
        fontsize=fontsize,
        color=color,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85),
        zorder=7,
    )


def render_verification_figure(results: List[dict], png_path: Path) -> None:
    """Render a publication-quality 2x2 annotated verification plot directly from the DXFs."""
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 11.2), dpi=300)
    fig.patch.set_facecolor("#f8fafc")

    palette = [
        ("#2563eb", "#1e3a8a"),  # 01 Solid Control
        ("#0d9488", "#134e4a"),  # 02 Conventional Hex
        ("#7c3aed", "#4c1d95"),  # 03 Uniform Auxetic
        ("#ea580c", "#7c2d12"),  # 04 Graded Auxetic
    ]

    for idx, (ax, rec) in enumerate(zip(axes.flat, results)):
        fc, ec = palette[idx]
        ax.set_facecolor("white")

        # 1. Draw 2 mm solid top & bottom faceplates (for full 60 x 40 mm assembly context)
        bot_fp = Rectangle(
            (-WIDTH_MM / 2.0, -FACEPLATE_THICK_MM),
            WIDTH_MM,
            FACEPLATE_THICK_MM,
            facecolor="#cbd5e1",
            edgecolor="#475569",
            linewidth=0.9,
            hatch="///",
            zorder=2,
        )
        top_fp = Rectangle(
            (-WIDTH_MM / 2.0, CORE_HEIGHT_MM),
            WIDTH_MM,
            FACEPLATE_THICK_MM,
            facecolor="#cbd5e1",
            edgecolor="#475569",
            linewidth=0.9,
            hatch="///",
            zorder=2,
        )
        ax.add_patch(bot_fp)
        ax.add_patch(top_fp)

        # 2. Core bounding envelope dashed outline (60 x 36 mm)
        env_rect = Rectangle(
            (-WIDTH_MM / 2.0, 0.0),
            WIDTH_MM,
            CORE_HEIGHT_MM,
            facecolor="none",
            edgecolor="#94a3b8",
            linewidth=0.9,
            linestyle="--",
            zorder=2,
        )
        ax.add_patch(env_rect)

        # 3. Actual DXF core profile
        patch = _polygon_to_mpl_patch(rec["dxf_path"], facecolor=fc, edgecolor=ec, lw=0.8)
        patch.set_alpha(0.85)
        ax.add_patch(patch)

        # 4. Dimension annotations
        # Width = 60.0 mm (below bottom faceplate)
        _draw_dim_arrow(ax, (-30.0, -5.8), (30.0, -5.8), "W = 60.0 mm  (Z-depth = 60.0 mm)", (0.0, -2.0))
        ax.plot([-30.0, -30.0], [-2.0, -6.5], color="#64748b", lw=0.6, ls=":")
        ax.plot([30.0, 30.0], [-2.0, -6.5], color="#64748b", lw=0.6, ls=":")

        # Core Height = 36.0 mm (left side)
        _draw_dim_arrow(ax, (-34.8, 0.0), (-34.8, 36.0), "Core H = 36.0 mm", (-2.6, 0.0), rotation=90)
        ax.plot([-30.0, -35.6], [0.0, 0.0], color="#64748b", lw=0.6, ls=":")
        ax.plot([-30.0, -35.6], [36.0, 36.0], color="#64748b", lw=0.6, ls=":")

        # Total Height = 40.0 mm (right side)
        _draw_dim_arrow(ax, (34.8, -2.0), (34.8, 38.0), "Total H = 40.0 mm", (2.6, 0.0), rotation=90)
        ax.plot([30.0, 35.6], [-2.0, -2.0], color="#64748b", lw=0.6, ls=":")
        ax.plot([30.0, 35.6], [38.0, 38.0], color="#64748b", lw=0.6, ls=":")

        # Faceplate callout (top-right, clear of top-left metrics badge)
        ax.annotate(
            "2.0 mm\nfaceplate",
            xy=(27.0, 37.2),
            xytext=(36.2, 43.5),
            fontsize=7.2,
            fontweight="bold",
            color="#334155",
            ha="center",
            va="center",
            arrowprops=dict(arrowstyle="->", color="#475569", lw=0.8, connectionstyle="arc3,rad=-0.15"),
            zorder=8,
        )

        # Graded row labels on Model 4 (placed neatly along the left/inside with crisp contrast)
        if rec["name"] == "04_Graded_Auxetic":
            t0 = rec["t_mm"]
            for y_lbl, lbl in [
                (31.1, f"Top: 0.85 t0 = {0.85*t0:.3f} mm"),
                (18.0, f"Mid: 1.00 t0 = {1.00*t0:.3f} mm"),
                (4.9,  f"Bot: 1.15 t0 = {1.15*t0:.3f} mm"),
            ]:
                ax.text(
                    0.0,
                    y_lbl,
                    lbl,
                    fontsize=7.1,
                    fontweight="bold",
                    color="#7c2d12",
                    va="center",
                    ha="center",
                    bbox=dict(boxstyle="round,pad=0.20", facecolor="#fff7ed", edgecolor="#f97316", lw=0.75, alpha=0.94),
                    zorder=8,
                )

        # Model 1 width callout
        if rec["name"] == "01_Solid_Control_EqualMass":
            w_c = rec["t_mm"]
            _draw_dim_arrow(ax, (-w_c / 2.0, 18.0), (w_c / 2.0, 18.0), f"w = {w_c:.3f} mm", (0.0, 2.8), color="#1e3a8a")

        # Metrics summary badge cleanly in the upper band above top faceplate
        t_label = (
            f"Core width w = {rec['t_mm']:.4f} mm"
            if rec["name"] == "01_Solid_Control_EqualMass"
            else (
                f"t0 = {rec['t_mm']:.4f} mm (0.85/1.00/1.15 t0)"
                if rec["name"] == "04_Graded_Auxetic"
                else f"Wall t = {rec['t_mm']:.4f} mm"
            )
        )
        fillet_str = (
            "No internal voids"
            if rec["fillets"] == 0
            else f"r = {FILLET_RADIUS_MM:.2f} mm ({rec['fillets']} fillets, {rec['clamped']} clamped)"
        )
        badge = (
            f"{t_label}  |  {fillet_str}\n"
            f"A_core = {rec['dxf_area_mm2']:.2f} mm^2  |  V_core = {rec['core_vol_mm3']:,.1f} mm^3 ({rec['pct_err']:+.4f}%)\n"
            f"V_total = {rec['total_vol_mm3']:,.1f} mm^3  |  Mass = {rec['total_mass_g']:.3f} g (@ 1210 kg/m^3)"
        )
        ax.text(
            0.02,
            0.985,
            badge,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=7.3,
            family="monospace",
            color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#f1f5f9", edgecolor="#cbd5e1", alpha=0.96),
            zorder=9,
        )

        # Title & axes styling
        ax.set_title(rec["title"], fontsize=10.8, fontweight="bold", color="#0f172a", pad=8)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(-42.5, 42.5)
        ax.set_ylim(-11.0, 52.5)
        ax.set_xlabel("X Width (mm)", fontsize=8.5, color="#334155")
        ax.set_ylabel("Y Height (mm)", fontsize=8.5, color="#334155")
        ax.tick_params(labelsize=8.0, colors="#475569")
        ax.grid(True, linestyle=":", linewidth=0.45, color="#cbd5e1", alpha=0.7, zorder=0)

    fig.suptitle(
        "Phase 1B Athletic Wheelchair Isolator — Equal-Mass Benchmark 2D CAD Profiles\n"
        "Target Core Volume: 38,900 mm^3 (+/-0.1%) @ 60 mm Z-Extrusion  |  Total Volume w/ Faceplates: 53,300 mm^3  |  r = 0.40 mm Internal Fillets",
        fontsize=12.5,
        fontweight="bold",
        color="#0f172a",
        y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94], h_pad=2.2, w_pad=1.8)
    fig.savefig(png_path, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main Solver & Export Pipeline
# ---------------------------------------------------------------------------

def solve_and_export() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    specs = [
        {
            "name": "01_Solid_Control_EqualMass",
            "title": "01: Solid Control (Equal-Mass Benchmark)",
            "builder": build_model_01_solid_control,
            "bracket": (5.0, 35.0),
            "notes": "Central solid elastomer core (60x36x60 mm envelope)",
        },
        {
            "name": "02_Conventional_Hex",
            "title": "02: Conventional Hex (theta = +30 deg, h/l = 1.0)",
            "builder": build_model_02_conventional_hex,
            "bracket": (0.60, 2.80),
            "notes": "Positive regular honeycomb, ~6 cells x 4 rows, r=0.40 mm",
        },
        {
            "name": "03_Uniform_Auxetic",
            "title": "03: Uniform Auxetic (theta = -20 deg, h/l = 1.6, 6x3)",
            "builder": build_model_03_uniform_auxetic,
            "bracket": (0.45, 2.20),
            "notes": "Re-entrant honeycomb 6x3 grid, uniform t0, r=0.40 mm",
        },
        {
            "name": "04_Graded_Auxetic",
            "title": "04: Graded Auxetic (theta = -20 deg, h/l = 1.6, 0.85/1.00/1.15 t0)",
            "builder": build_model_04_graded_auxetic,
            "bracket": (0.45, 2.00),
            "notes": "Re-entrant 6x3 grid, graded 0.85/1.00/1.15*t0, r=0.40 mm",
        },
    ]

    results: List[dict] = []

    print("=" * 108)
    print("PHASE 1B ATHLETIC WHEELCHAIR ISOLATOR — EQUAL-MASS BENCHMARK SOLVER (scipy.optimize.brentq)")
    print(f"Target Core Area: {TARGET_CORE_AREA_MM2:.4f} mm^2  |  Target Core Vol: {TARGET_CORE_VOL_MM3:,.1f} mm^3 (+/-0.1%)  |  Extrusion Depth: {DEPTH_MM:.1f} mm")
    print("=" * 108)

    for spec in specs:
        name = spec["name"]
        builder = spec["builder"]
        t_lo, t_hi = spec["bracket"]

        def residual(t_val: float) -> float:
            prof = builder(t_val)
            return prof.analytical_area_mm2 * DEPTH_MM - TARGET_CORE_VOL_MM3

        t_solved = brentq(residual, t_lo, t_hi, xtol=1e-7, rtol=1e-9, maxiter=100)
        profile = builder(t_solved)

        dxf_path = OUTPUT_DIR / f"{name}.dxf"
        dxf_area_mm2, n_loops = export_profile_dxf(profile, dxf_path, name)

        # Use round-trip verified DXF area for final reported volumes & mass
        core_vol_mm3 = dxf_area_mm2 * DEPTH_MM
        total_vol_mm3 = core_vol_mm3 + FACEPLATE_VOL_MM3
        core_mass_g = core_vol_mm3 * DENSITY_G_MM3
        total_mass_g = total_vol_mm3 * DENSITY_G_MM3
        pct_err = 100.0 * (core_vol_mm3 - TARGET_CORE_VOL_MM3) / TARGET_CORE_VOL_MM3
        analytical_vs_dxf_pct = 100.0 * (dxf_area_mm2 - profile.analytical_area_mm2) / profile.analytical_area_mm2

        if abs(pct_err) > 0.1:
            raise RuntimeError(f"{name} exceeded +/-0.1% mass parity tolerance ({pct_err:+.4f}%)!")

        results.append(
            {
                "name": name,
                "title": spec["title"],
                "t_mm": t_solved,
                "dxf_area_mm2": dxf_area_mm2,
                "analytical_area_mm2": profile.analytical_area_mm2,
                "core_vol_mm3": core_vol_mm3,
                "total_vol_mm3": total_vol_mm3,
                "core_mass_g": core_mass_g,
                "total_mass_g": total_mass_g,
                "pct_err": pct_err,
                "fillets": profile.total_fillets,
                "clamped": profile.clamped_fillets,
                "n_loops": n_loops,
                "dxf_path": dxf_path,
                "analytical_vs_dxf_pct": analytical_vs_dxf_pct,
                "notes": spec["notes"],
            }
        )

    # Write mass_parity_report.csv
    csv_path = OUTPUT_DIR / "mass_parity_report.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "Model",
            "Final_t_or_t0_mm",
            "Graded_Row_Thicknesses_mm",
            "Core_Area_mm2",
            "Core_Volume_mm3",
            "Total_Volume_mm3",
            "Core_Mass_g",
            "Total_Mass_g_at_1210_kg_m3",
            "Percent_Error_from_38900_mm3",
            "Internal_Fillets_r040",
            "Clamped_Fillets",
            "Closed_DXF_Loops",
            "DXF_File",
        ])
        for rec in results:
            if rec["name"] == "04_Graded_Auxetic":
                t0 = rec["t_mm"]
                graded_str = f"top={0.85*t0:.4f}; mid={1.00*t0:.4f}; bot={1.15*t0:.4f}"
            else:
                graded_str = f"uniform={rec['t_mm']:.4f}"
            writer.writerow([
                rec["name"],
                f"{rec['t_mm']:.6f}",
                graded_str,
                f"{rec['dxf_area_mm2']:.4f}",
                f"{rec['core_vol_mm3']:.2f}",
                f"{rec['total_vol_mm3']:.2f}",
                f"{rec['core_mass_g']:.4f}",
                f"{rec['total_mass_g']:.4f}",
                f"{rec['pct_err']:+.6f}",
                rec["fillets"],
                rec["clamped"],
                rec["n_loops"],
                rec["dxf_path"].name,
            ])

    # Render 2x2 verification PNG
    png_path = OUTPUT_DIR / "phase1b_cad_verification.png"
    render_verification_figure(results, png_path)

    # Print clean summary table to terminal
    header = (
        f"{'Model':<28} | {'t / t0 (mm)':>11} | {'Core Vol (mm3)':>14} | "
        f"{'Total Vol (mm3)':>15} | {'Mass (g)':>9} | {'% Err':>9} | {'Fillets':>7} | {'Loops':>5}"
    )
    print(header)
    print("-" * len(header))
    for rec in results:
        print(
            f"{rec['name']:<28} | {rec['t_mm']:>11.5f} | {rec['core_vol_mm3']:>14.2f} | "
            f"{rec['total_vol_mm3']:>15.2f} | {rec['total_mass_g']:>9.4f} | "
            f"{rec['pct_err']:>+8.5f}% | {rec['fillets']:>7d} | {rec['n_loops']:>5d}"
        )
    print("-" * len(header))
    print(f"Graded Auxetic row thicknesses: Top (0.85*t0) = {0.85*results[3]['t_mm']:.5f} mm, "
          f"Mid (1.00*t0) = {1.00*results[3]['t_mm']:.5f} mm, "
          f"Bot (1.15*t0) = {1.15*results[3]['t_mm']:.5f} mm")
    print(f"Clamped fillets across all models: {sum(r['clamped'] for r in results)}")
    print(f"Outputs written to: {OUTPUT_DIR}")
    print(f"  - Verification image: {png_path.name}")
    print(f"  - Mass parity report: {csv_path.name}")


if __name__ == "__main__":
    solve_and_export()
