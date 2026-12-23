"""
Phase 2D — 04b_Gentle_Graded Post-Processing, 5-Design Comparison &
Energy-Conserving Phase 3 COMBIN39 Lookup Table Generator
====================================================================
Reads (read-only):
  - phase2_solve/results_phase2c/{01,02,03,04}_*_history_p2c.csv & _meta_p2c.json
  - phase2d_graded_opt/results/04b_Gentle_Graded_history.csv & _meta.json

Outputs (strictly inside phase2d_graded_opt/):
  - phase2d_graded_opt/results/phase2d_5design_comparison.csv
  - phase2d_graded_opt/results/Phase3_COMBIN39_Curves_Verified.csv
  - phase2d_graded_opt/results/combin39_energy_verification.csv
  - phase2d_graded_opt/images/Phase2D_Graded_Optimization.png
  - phase2d_graded_opt/images/COMBIN39_Energy_Verification.png
"""

from __future__ import annotations
import os

import csv
import json
import math
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq


WORK_DIR = Path(os.environ.get("WHEELCHAIR_WORK_DIR", str(Path(__file__).resolve().parents[1])))
P2C_DIR = WORK_DIR / "phase2_solve" / "results_phase2c"
P2D_DIR = WORK_DIR / "phase2d_graded_opt"
RES_DIR = P2D_DIR / "results"
IMG_DIR = P2D_DIR / "images"

CORE_HEIGHT_MM = 36.0
MOUNT_MASS_KG = 0.06449
SUSPENDED_MASS_KG = 20.75
DROP_FORCE_CAP_N = 500.0
PLATEAU_SLOPE_N_MM = 0.05

ALL_FIVE = [
    ("01_Solid_Control",    "01: Solid Control",          P2C_DIR / "01_Solid_Control_history_p2c.csv",    P2C_DIR / "01_Solid_Control_meta_p2c.json",    "#2563eb", "-"),
    ("02_Conventional_Hex", "02: Conventional Hex",       P2C_DIR / "02_Conventional_Hex_history_p2c.csv", P2C_DIR / "02_Conventional_Hex_meta_p2c.json", "#0d9488", "--"),
    ("03_Uniform_Auxetic",  "03: Uniform Auxetic (1.00)", P2C_DIR / "03_Uniform_Auxetic_history_p2c.csv",  P2C_DIR / "03_Uniform_Auxetic_meta_p2c.json",  "#7c3aed", "-."),
    ("04_Graded_Auxetic",   "04: Steep Graded (0.85/1.15)", P2C_DIR / "04_Graded_Auxetic_history_p2c.csv", P2C_DIR / "04_Graded_Auxetic_meta_p2c.json",   "#dc2626", ":"),
    ("04b_Gentle_Graded",   "04b: Gentle Graded (0.93/1.07)", RES_DIR / "04b_Gentle_Graded_history.csv",   RES_DIR / "04b_Gentle_Graded_meta.json",       "#ea580c", "-"),
]


def load_history(csv_path: Path) -> Dict[str, np.ndarray]:
    cols: Dict[str, List[float]] = {}
    with csv_path.open("r", encoding="utf-8") as fp:
        reader = csv.DictReader(fp)
        for name in reader.fieldnames or []:
            cols[name] = []
        for row in reader:
            for name, val in row.items():
                cols[name].append(float("nan") if (val == "" or val is None) else float(val))
    return {k: np.array(v, dtype=float) for k, v in cols.items()}


def interp_at_x(x: np.ndarray, y: np.ndarray, x_target: float) -> float:
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[mask], y[mask]
    if len(xv) < 2 or x_target < xv[0] or x_target > xv[-1]:
        return float("nan")
    return float(np.interp(x_target, xv, yv))


def first_crossing_x(x: np.ndarray, f: np.ndarray, f_target: float) -> float:
    for i in range(len(f) - 1):
        if f[i] <= f_target <= f[i + 1] and f[i + 1] > f[i]:
            frac = (f_target - f[i]) / (f[i + 1] - f[i])
            return float(x[i] + frac * (x[i + 1] - x[i]))
    return float("nan")


def compute_initial_k0(disp: np.ndarray, strain: np.ndarray, force: np.ndarray) -> float:
    small_idx = np.where((strain > 1e-5) & (strain <= 0.025))[0]
    if len(small_idx) >= 2:
        d_s, f_s = disp[small_idx], force[small_idx]
        return float(np.dot(d_s, f_s) / np.dot(d_s, d_s))
    idx1 = int(np.where(disp > 1e-6)[0][0])
    return float(force[idx1] / disp[idx1])


def compute_tangent_stiffness(disp: np.ndarray, force: np.ndarray) -> np.ndarray:
    """Compute clean tangent stiffness dF/d(delta) after filtering micro-bisected substeps (< 0.03 mm)."""
    _, uniq = np.unique(disp, return_index=True)
    d_raw, f_raw = disp[uniq], force[uniq]
    keep = [0]
    for i in range(1, len(d_raw) - 1):
        if d_raw[i] - d_raw[keep[-1]] >= 0.04:
            keep.append(i)
    if len(d_raw) > 1 and d_raw[-1] - d_raw[keep[-1]] >= 0.02:
        keep.append(len(d_raw) - 1)
    elif len(d_raw) > 1 and len(keep) == 1:
        keep.append(len(d_raw) - 1)
    d, f = d_raw[keep], f_raw[keep]
    return np.interp(disp, d, np.gradient(f, d))


def integrate_energy_to_cap(disp: np.ndarray, force: np.ndarray, f_cap: float = 500.0) -> Tuple[float, float, bool]:
    """Exact trapezoidal integral U (J) from 0 up to first crossing of f_cap (or end of curve if < f_cap)."""
    d_cap = first_crossing_x(disp, force, f_cap)
    cum_mJ = 0.0
    if math.isfinite(d_cap):
        for i in range(len(disp) - 1):
            if disp[i + 1] < d_cap:
                cum_mJ += 0.5 * (force[i] + force[i + 1]) * (disp[i + 1] - disp[i])
            else:
                cum_mJ += 0.5 * (force[i] + f_cap) * (d_cap - disp[i])
                break
        return d_cap, cum_mJ * 1e-3, True
    else:
        for i in range(len(disp) - 1):
            cum_mJ += 0.5 * (force[i] + force[i + 1]) * (disp[i + 1] - disp[i])
        return float(disp[-1]), cum_mJ * 1e-3, False


def find_first_buckling_peak(disp: np.ndarray, force: np.ndarray) -> Tuple[float, float, bool]:
    """
    Return (d_peak, f_peak, has_softening_dip) where f_peak is the first local maximum
    followed by a force drop of > 2.0 N; otherwise return max force and False.
    """
    for i in range(1, len(force) - 1):
        if force[i] > force[i - 1] and force[i] >= force[i + 1]:
            # Confirm genuine drop downstream (> 2.0 N)
            if float(np.min(force[i + 1:])) < force[i] - 2.0:
                return float(disp[i]), float(force[i]), True
    idx_max = int(np.argmax(force))
    return float(disp[idx_max]), float(force[idx_max]), False


def build_safe_sea_vs_peak_force(disp: np.ndarray, force: np.ndarray, work_mJ: np.ndarray, f_max_grid: float = 1000.0):
    f_peak_cum = np.maximum.accumulate(force)
    sea_cum = (work_mJ * 1e-3) / MOUNT_MASS_KG
    pts_f, pts_s = [0.0], [0.0]
    for i in range(1, len(force)):
        fp_prev, fp_curr = f_peak_cum[i - 1], f_peak_cum[i]
        if fp_curr > f_max_grid:
            if fp_prev < f_max_grid and force[i] > force[i - 1]:
                frac = (f_max_grid - force[i - 1]) / (force[i] - force[i - 1])
                d_cross = disp[i - 1] + frac * (disp[i] - disp[i - 1])
                e_cross = work_mJ[i - 1] + 0.5 * (force[i - 1] + f_max_grid) * (d_cross - disp[i - 1])
                pts_f.append(f_max_grid)
                pts_s.append((e_cross * 1e-3) / MOUNT_MASS_KG)
            break
        pts_f.append(float(fp_curr))
        pts_s.append(float(sea_cum[i]))
    return np.array(pts_f), np.array(pts_s)


def build_energy_matched_combin39(
    disp: np.ndarray, force: np.ndarray, grid_disp: np.ndarray, f_cap: float = 500.0
) -> Tuple[np.ndarray, dict]:
    """
    Build a strictly monotonic non-decreasing COMBIN39 curve on `grid_disp` whose
    integrated energy up to `f_cap` (500 N) matches the true raw FEA U_500N within +/- 1.0%.
    """
    _, uniq = np.unique(disp, return_index=True)
    d = disp[uniq]
    f = force[uniq]
    d_max = float(d[-1])

    d500_true, u500_true_J, crossed_500 = integrate_energy_to_cap(d, f, f_cap)
    d_pk, f_pk, has_dip = find_first_buckling_peak(d, f)

    # Tail positive tangent stiffness if extending past d_max (e.g., 01_Solid_Control or 02_Conventional_Hex)
    tail_mask = d >= max(d_max * 0.88, d_max - 1.5)
    if np.sum(tail_mask) >= 2:
        k_tail = (f[tail_mask][-1] - f[tail_mask][0]) / max(d[tail_mask][-1] - d[tail_mask][0], 1e-6)
    else:
        k_tail = (f[-1] - f[-2]) / max(d[-1] - d[-2], 1e-6)
    k_tail = max(float(k_tail), 25.0)

    def eval_raw_ext(dg: float) -> float:
        if dg <= 0.0:
            return 0.0
        if dg <= d_max:
            return float(np.interp(dg, d, f))
        return float(f[-1] + k_tail * (dg - d_max))

    if not has_dip:
        f_grid = np.array([eval_raw_ext(dg) for dg in grid_disp], dtype=float)
        for i in range(1, len(f_grid)):
            if f_grid[i] <= f_grid[i - 1]:
                f_grid[i] = f_grid[i - 1] + PLATEAU_SLOPE_N_MM * (grid_disp[i] - grid_disp[i - 1])
        d500_c39, u500_c39_J, _ = integrate_energy_to_cap(grid_disp, f_grid, f_cap)
        err_pct = 100.0 * (u500_c39_J - u500_true_J) / u500_true_J
        return f_grid, {
            "method": "Direct Monotonic FEA",
            "F_plat_N": float("nan"),
            "delta_a_mm": float("nan"),
            "delta_b_mm": float("nan"),
            "d500_true_mm": d500_true,
            "d500_c39_mm": d500_c39,
            "U500_true_J": u500_true_J,
            "U500_c39_J": u500_c39_J,
            "Energy_Err_pct": err_pct,
            "d_conv_mm": d_max,
        }

    # Has a post-buckling force dip -> solve for energy-conserving plateau level F_plat!
    idx_pk = int(np.searchsorted(d, d_pk))
    idx_min_after = idx_pk + int(np.argmin(f[idx_pk:]))
    d_min = float(d[idx_min_after])
    f_min = float(f[idx_min_after])

    def build_candidate(f_plat: float) -> Tuple[np.ndarray, float, float]:
        # 1. Upward crossing delta_a on pre-buckling rise [0, d_pk]
        d_a = first_crossing_x(d[:idx_pk + 1], f[:idx_pk + 1], f_plat)
        if not math.isfinite(d_a):
            d_a = d_pk

        # 2. Upward crossing delta_b on post-dip densification rise [d_min, end]
        #    where raw FEA curve rises back to meet f_plat + s * (d - d_a)
        d_b = d_max
        for i in range(idx_min_after, len(d) - 1):
            p_i = f_plat + PLATEAU_SLOPE_N_MM * (d[i] - d_a)
            p_ip1 = f_plat + PLATEAU_SLOPE_N_MM * (d[i + 1] - d_a)
            g_i = f[i] - p_i
            g_ip1 = f[i + 1] - p_ip1
            if g_i <= 0.0 <= g_ip1 and (g_ip1 - g_i) > 1e-12:
                frac = -g_i / (g_ip1 - g_i)
                d_b = float(d[i] + frac * (d[i + 1] - d[i]))
                break

        f_out = np.zeros_like(grid_disp)
        for k, dg in enumerate(grid_disp):
            if dg <= 0.0:
                f_out[k] = 0.0
            elif dg <= d_a:
                f_out[k] = eval_raw_ext(dg)
            elif dg < d_b:
                f_out[k] = f_plat + PLATEAU_SLOPE_N_MM * (dg - d_a)
            else:
                # Rejoin exact densification rise cleanly (never drop below plateau)
                f_plat_here = f_plat + PLATEAU_SLOPE_N_MM * (dg - d_a)
                f_out[k] = max(eval_raw_ext(dg), f_plat_here)

        # Enforce strict monotonic non-decreasing behavior across full table
        for k in range(1, len(f_out)):
            min_next = f_out[k - 1] + 0.01 * (grid_disp[k] - grid_disp[k - 1])
            if f_out[k] < min_next:
                f_out[k] = min_next
        return f_out, d_a, d_b

    def integrate_to_dmax(g_d: np.ndarray, g_f: np.ndarray, d_limit: float) -> float:
        """Exact trapezoidal integral (J) of piecewise-linear (g_d, g_f) from 0 to d_limit."""
        cum_mJ = 0.0
        for i in range(len(g_d) - 1):
            if g_d[i + 1] <= d_limit:
                cum_mJ += 0.5 * (g_f[i] + g_f[i + 1]) * (g_d[i + 1] - g_d[i])
            elif g_d[i] < d_limit:
                f_end = float(np.interp(d_limit, g_d, g_f))
                cum_mJ += 0.5 * (g_f[i] + f_end) * (d_limit - g_d[i])
                break
        return cum_mJ * 1e-3

    def energy_residual(f_plat: float) -> float:
        f_cand, _, _ = build_candidate(f_plat)
        if crossed_500:
            _, u_cand_J, _ = integrate_energy_to_cap(grid_disp, f_cand, f_cap)
        else:
            # Match exact energy up to converged displacement d_max (including partial final grid segment!)
            u_cand_J = integrate_to_dmax(grid_disp, f_cand, d_max)
        return u_cand_J - u500_true_J

    lo = max(f_min * 0.55, 40.0)
    hi = min(f_pk * 0.999, f_cap - 10.0)
    r_lo, r_hi = energy_residual(lo), energy_residual(hi)
    if r_lo * r_hi <= 0.0:
        f_plat_opt = float(brentq(energy_residual, lo, hi, xtol=1e-4, rtol=1e-6))
    else:
        lo2, hi2 = 20.0, f_cap - 5.0
        f_plat_opt = float(brentq(energy_residual, lo2, hi2, xtol=1e-4, rtol=1e-6))

    f_grid, d_a_opt, d_b_opt = build_candidate(f_plat_opt)
    if crossed_500:
        d500_c39, u500_c39_J, _ = integrate_energy_to_cap(grid_disp, f_grid, f_cap)
    else:
        u500_c39_J = integrate_to_dmax(grid_disp, f_grid, d_max)
        d500_c39 = d_max
    err_pct = 100.0 * (u500_c39_J - u500_true_J) / u500_true_J
    return f_grid, {
        "method": "Energy-Matched Plateau (brentq)",
        "F_plat_N": f_plat_opt,
        "delta_a_mm": d_a_opt,
        "delta_b_mm": d_b_opt,
        "d500_true_mm": d500_true,
        "d500_c39_mm": d500_c39,
        "U500_true_J": u500_true_J,
        "U500_c39_J": u500_c39_J,
        "Energy_Err_pct": err_pct,
        "d_conv_mm": d_max,
    }


def main() -> None:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    datasets = {}
    comp_rows = []

    for design, label, hist_path, meta_path, color, ls in ALL_FIVE:
        if not hist_path.exists():
            raise FileNotFoundError(f"Missing history CSV: {hist_path}")
        data = load_history(hist_path)
        meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.exists() else {}

        disp = data["Disp_Y_mm"]
        strain = data["Eng_Strain"]
        strain_pct = strain * 100.0
        force = data["Force_Y_N"]
        lat_strain = data["Lat_Strain"]
        with np.errstate(divide="ignore", invalid="ignore"):
            nu21 = np.where(strain > 1e-8, lat_strain / strain, np.nan)
        eq_strain = data["Max_Eq_Elastic_Strain"]
        work_mJ = data["Total_Strain_Energy_mJ"]

        k_tan = compute_tangent_stiffness(disp, force)
        k0 = compute_initial_k0(disp, strain, force)

        sag_200 = first_crossing_x(disp, force, 200.0)
        k_tan_200 = interp_at_x(disp, k_tan, sag_200) if math.isfinite(sag_200) else float("nan")
        fn_200 = (
            (1.0 / (2.0 * math.pi)) * math.sqrt((k_tan_200 * 1000.0) / SUSPENDED_MASS_KG)
            if (math.isfinite(k_tan_200) and k_tan_200 > 0.0)
            else float("nan")
        )

        d_pk, f_pk, has_dip = find_first_buckling_peak(disp, force)
        d500, u500_J, crossed_500 = integrate_energy_to_cap(disp, force, DROP_FORCE_CAP_N)
        sea500 = u500_J / MOUNT_MASS_KG
        nu10 = interp_at_x(strain_pct, nu21, 10.0)
        max_eq = float(np.nanmax(eq_strain))
        max_stab_pct = float(meta.get("Max_Stab_Ratio_pct", 0.0))

        comp_rows.append({
            "Design": design,
            "Conv_Strain_pct": round(float(strain_pct[-1]), 2),
            "k0_N_mm": round(k0, 2),
            "Sag_200N_mm": round(sag_200, 3) if math.isfinite(sag_200) else float("nan"),
            "fn_200N_Hz": round(fn_200, 2) if math.isfinite(fn_200) else float("nan"),
            "First_Peak_N": round(f_pk, 2),
            "delta_500N_mm": round(d500, 3),
            "Crossed_500N": crossed_500,
            "U_500N_J": round(u500_J, 4),
            "Safe_SEA_500N_J_kg": round(sea500, 2),
            "nu21_10pct": round(nu10, 4) if math.isfinite(nu10) else float("nan"),
            "Max_Local_Strain": round(max_eq, 4),
            "Max_Estab_Pct": round(max_stab_pct, 4),
            "Formulation": meta.get("Formulation", "PLANE183_Baseline" if design == "01_Solid_Control" else "PLANE182"),
        })

        f_curve, sea_f_curve = build_safe_sea_vs_peak_force(disp, force, work_mJ, f_max_grid=1000.0)
        datasets[design] = {
            "label": label, "color": color, "ls": ls,
            "disp": disp, "strain_pct": strain_pct, "force": force,
            "k_tan": k_tan, "nu21": nu21, "work_mJ": work_mJ,
            "sag_200": sag_200, "k_tan_200": k_tan_200, "fn_200": fn_200,
            "d500": d500, "u500_J": u500_J, "sea500": sea500, "crossed_500": crossed_500,
            "f_pk": f_pk, "d_pk": d_pk, "has_dip": has_dip,
            "f_curve": f_curve, "sea_f_curve": sea_f_curve,
        }

    # 1. Save & Print 5-Design Comparison Table
    comp_csv = RES_DIR / "phase2d_5design_comparison.csv"
    with comp_csv.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(comp_rows[0].keys()))
        w.writeheader()
        w.writerows(comp_rows)

    print("=" * 165)
    print("PHASE 2D — 5-DESIGN COMPARISON TABLE (01 SOLID, 02 HEX, 03 UNIFORM, 04 STEEP GRADED, 04b GENTLE GRADED)")
    print("=" * 165)
    hdr = (
        f"{'Design':<20} | {'Conv%':>6} | {'k0':>7} | {'Sag200':>6} | {'fn200':>6} | "
        f"{'1stPk(N)':>8} | {'d@500N':>7} | {'U@500(J)':>8} | {'SEA@500':>8} | "
        f"{'nu@10%':>7} | {'MaxEps':>7} | {'Estab%':>7} | {'Formulation'}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in comp_rows:
        d500_s = f"{r['delta_500N_mm']:.2f}" + ("" if r["Crossed_500N"] else "*")
        print(
            f"{r['Design']:<20} | {r['Conv_Strain_pct']:>6.2f} | {r['k0_N_mm']:>7.1f} | "
            f"{r['Sag_200N_mm']:>6.2f} | {r['fn_200N_Hz']:>6.2f} | "
            f"{r['First_Peak_N']:>8.1f} | {d500_s:>7} | {r['U_500N_J']:>8.3f} | {r['Safe_SEA_500N_J_kg']:>8.2f} | "
            f"{r['nu21_10pct']:>+7.4f} | {r['Max_Local_Strain']:>7.4f} | {r['Max_Estab_Pct']:>6.3f}% | {r['Formulation']}"
        )
    print("-" * len(hdr))
    print(f"Saved 5-design comparison CSV: {comp_csv}\n")

    # 2. Plot 2x2 Phase 2D Graded Optimization Comparison (overlaying 03, 04, 04b + 02 reference)
    plot_designs = ["02_Conventional_Hex", "03_Uniform_Auxetic", "04_Graded_Auxetic", "04b_Gentle_Graded"]
    fig, axes = plt.subplots(2, 2, figsize=(16.0, 11.2), dpi=300)
    fig.patch.set_facecolor("#f8fafc")

    # Subplot 1: Force vs Compression Displacement
    ax1 = axes[0, 0]
    ax1.set_facecolor("white")
    for dname in plot_designs:
        ds = datasets[dname]
        lw = 2.6 if dname == "04b_Gentle_Graded" else 2.0
        ax1.plot(ds["disp"], ds["force"], label=ds["label"], color=ds["color"], ls=ds["ls"], lw=lw)
    ax1.axhline(200.0, color="#16a34a", ls=":", lw=1.3, label="200 N (1g Static)")
    ax1.axhline(500.0, color="#dc2626", ls="--", lw=1.4, label="500 N (2.5g Drop Cap)")
    ax1.set_xlim(0.0, 16.5)
    ax1.set_ylim(0.0, 1100.0)
    ax1.set_title("Force vs. Compression Displacement (Graded Stability Comparison)", fontsize=10.8, fontweight="bold")
    ax1.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax1.set_ylabel("Vertical Reaction Force F (N)", fontsize=9.5)
    ax1.grid(True, ls=":", alpha=0.65)
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.93)

    # Subplot 2: Dynamic Tangent Stiffness k_tan
    ax2 = axes[0, 1]
    ax2.set_facecolor("white")
    for dname in plot_designs:
        ds = datasets[dname]
        lw = 2.5 if dname == "04b_Gentle_Graded" else 1.9
        ax2.plot(ds["disp"], ds["k_tan"], label=ds["label"], color=ds["color"], ls=ds["ls"], lw=lw)
        if math.isfinite(ds["sag_200"]) and math.isfinite(ds["k_tan_200"]):
            ax2.scatter([ds["sag_200"]], [ds["k_tan_200"]], color=ds["color"], edgecolor="black", s=52, zorder=6)
            oy = 12 if dname in ("02_Conventional_Hex", "03_Uniform_Auxetic") else (-28 if dname == "04_Graded_Auxetic" else -34)
            ox = 8 if dname != "04b_Gentle_Graded" else 10
            ax2.annotate(
                f"{ds['fn_200']:.1f} Hz",
                xy=(ds["sag_200"], ds["k_tan_200"]), xytext=(ox, oy), textcoords="offset points",
                fontsize=7.3, fontweight="bold", color=ds["color"],
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=ds["color"], alpha=0.92),
            )
    ax2.axhline(0.0, color="#64748b", ls=":", lw=1.0)
    ax2.set_xlim(0.0, 16.5)
    ax2.set_ylim(-80.0, 320.0)
    ax2.set_title("Dynamic Tangent Stiffness k_tan & 200 N Natural Frequency", fontsize=10.8, fontweight="bold")
    ax2.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax2.set_ylabel("Tangent Stiffness k_tan (N/mm)", fontsize=9.5)
    ax2.grid(True, ls=":", alpha=0.65)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.93)

    # Subplot 3: Effective Poisson's Ratio nu*21
    ax3 = axes[1, 0]
    ax3.set_facecolor("white")
    for dname in plot_designs:
        ds = datasets[dname]
        mask = np.isfinite(ds["nu21"]) & (ds["strain_pct"] >= 0.5)
        lw = 2.5 if dname == "04b_Gentle_Graded" else 2.0
        ax3.plot(ds["strain_pct"][mask], ds["nu21"][mask], label=ds["label"], color=ds["color"], ls=ds["ls"], lw=lw)
    ax3.axhline(0.0, color="#0f172a", ls="--", lw=1.3, label="nu = 0 (Auxetic Threshold)")
    ax3.axhspan(-0.7, 0.0, color="#ede9fe", alpha=0.35, zorder=0)
    ax3.set_xlim(0.0, 45.8)
    ax3.set_ylim(-0.55, 0.95)
    ax3.set_title("Effective Poisson's Ratio nu*21 vs. Engineering Strain", fontsize=10.8, fontweight="bold")
    ax3.set_xlabel("Compressive Engineering Strain (%)", fontsize=9.5)
    ax3.set_ylabel("Effective Poisson's Ratio nu*21 (-)", fontsize=9.5)
    ax3.grid(True, ls=":", alpha=0.65)
    ax3.legend(loc="upper right", fontsize=8.0, framealpha=0.93)

    # Subplot 4: Force-Capped Safe SEA vs Peak Transmitted Force
    ax4 = axes[1, 1]
    ax4.set_facecolor("white")
    ax4.axvspan(0.0, 500.0, color="#dcfce7", alpha=0.28, zorder=0)
    for dname in plot_designs:
        ds = datasets[dname]
        lw = 2.6 if dname == "04b_Gentle_Graded" else 2.1
        ax4.plot(ds["f_curve"], ds["sea_f_curve"], label=ds["label"], color=ds["color"], ls=ds["ls"], lw=lw)
        f_mark = 500.0 if ds["crossed_500"] else float(ds["f_curve"][-1])
        s_mark = ds["sea500"]
        ax4.scatter([f_mark], [s_mark], color=ds["color"], edgecolor="black", s=55, zorder=6)
        lbl_txt = f"{s_mark:.1f} J/kg @500N" if ds["crossed_500"] else f"{s_mark:.1f} J/kg @ {f_mark:.0f}N"
        oy = 10 if dname == "03_Uniform_Auxetic" else (-18 if dname == "04b_Gentle_Graded" else (-10 if dname == "02_Conventional_Hex" else 8))
        ox = 10 if f_mark <= 520.0 else -95
        ax4.annotate(
            lbl_txt, xy=(f_mark, s_mark), xytext=(ox, oy), textcoords="offset points",
            fontsize=7.3, fontweight="bold", color=ds["color"],
            bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ds["color"], alpha=0.93),
        )
    ax4.axvline(500.0, color="#dc2626", ls="--", lw=1.5, label="500 N Drop Cap (2.5g)")
    max_s = max(float(np.nanmax(datasets[d]["sea_f_curve"])) for d in plot_designs)
    ax4.set_xlim(0.0, 1020.0)
    ax4.set_ylim(0.0, max(max_s * 1.18, 60.0))
    ax4.text(250.0, ax4.get_ylim()[1] * 0.96, "Safe Impact Zone (< 500 N)", ha="center", va="top",
             fontsize=8.3, fontweight="bold", color="#166534")
    ax4.set_title("Force-Capped Shock Absorption: Safe SEA vs. Peak Force", fontsize=10.8, fontweight="bold")
    ax4.set_xlabel("Peak Transmitted Reaction Force F_peak (N)", fontsize=9.5)
    ax4.set_ylabel("Force-Capped Safe SEA (J/kg)", fontsize=9.5)
    ax4.grid(True, ls=":", alpha=0.65)
    ax4.legend(loc="lower right", fontsize=7.9, framealpha=0.93)

    fig.suptitle(
        "Phase 2D Graded Auxetic Optimization — 04b Gentle Graded (0.93/1.00/1.07 t0) vs. 03 Uniform & 04 Steep Graded\n"
        "Linear PLANE182 (Mixed u-P)  |  Equal-Mass 64.49 g  |  TPU 95A Mooney-Rivlin  |  Self-Contact mu = 0.20",
        fontsize=12.0, fontweight="bold", color="#0f172a", y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94], h_pad=2.2, w_pad=1.8)
    opt_png = IMG_DIR / "Phase2D_Graded_Optimization.png"
    fig.savefig(opt_png, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Saved Phase 2D Comparison Figure: {opt_png}\n")

    # 3. Energy-Conserving Phase 3 COMBIN39 Export (01, 02, 03, 04b — excluding unstable 04)
    grid_disp = np.concatenate([np.arange(0.0, 16.01, 0.25), np.array([16.20])])
    phase3_models = [
        ("01_Solid_Control",    "F_Solid_N"),
        ("02_Conventional_Hex", "F_Hex_N"),
        ("03_Uniform_Auxetic",  "F_UniformAux_N"),
        ("04b_Gentle_Graded",   "F_GentleGraded_N"),
    ]

    c39_curves = {}
    c39_naive = {}
    ver_rows = []
    for dname, col_name in phase3_models:
        ds = datasets[dname]
        f_c39, info = build_energy_matched_combin39(ds["disp"], ds["force"], grid_disp, DROP_FORCE_CAP_N)
        c39_curves[dname] = f_c39

        # Also compute naive running-max for diagnostic comparison
        f_raw_grid = np.interp(np.minimum(grid_disp, ds["disp"][-1]), ds["disp"], ds["force"])
        c39_naive[dname] = np.maximum.accumulate(f_raw_grid)

        status = "PASS" if abs(info["Energy_Err_pct"]) <= 1.0 else "WARN"
        ver_rows.append({
            "Design": dname,
            "COMBIN39_Col": col_name,
            "Method": info["method"],
            "F_plat_N": round(info["F_plat_N"], 2) if math.isfinite(info["F_plat_N"]) else "",
            "delta_a_mm": round(info["delta_a_mm"], 2) if math.isfinite(info["delta_a_mm"]) else "",
            "delta_b_mm": round(info["delta_b_mm"], 2) if math.isfinite(info["delta_b_mm"]) else "",
            "True_FEA_U_500N_J": round(info["U500_true_J"], 4),
            "COMBIN39_U_500N_J": round(info["U500_c39_J"], 4),
            "Energy_Error_pct": round(info["Energy_Err_pct"], 3),
            "Status": status,
        })

    # Write Phase3_COMBIN39_Curves_Verified.csv
    c39_csv = RES_DIR / "Phase3_COMBIN39_Curves_Verified.csv"
    with c39_csv.open("w", newline="", encoding="utf-8") as fp:
        w = csv.writer(fp)
        w.writerow(["Disp_mm", "F_Solid_N", "F_Hex_N", "F_UniformAux_N", "F_GentleGraded_N"])
        for i, dg in enumerate(grid_disp):
            w.writerow([
                f"{dg:.2f}",
                f"{c39_curves['01_Solid_Control'][i]:.3f}",
                f"{c39_curves['02_Conventional_Hex'][i]:.3f}",
                f"{c39_curves['03_Uniform_Auxetic'][i]:.3f}",
                f"{c39_curves['04b_Gentle_Graded'][i]:.3f}",
            ])

    ver_csv = RES_DIR / "combin39_energy_verification.csv"
    with ver_csv.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(ver_rows[0].keys()))
        w.writeheader()
        w.writerows(ver_rows)

    print("=" * 145)
    print("PHASE 3 ENERGY-CONSERVING COMBIN39 VERIFICATION TABLE (TARGET: +/- 1.0% ENERGY MATCH AT 500 N)")
    print("=" * 145)
    vhdr = (
        f"{'Design':<20} | {'Method':<31} | {'F_plat(N)':>9} | {'[da, db] mm':>13} | "
        f"{'True_U500(J)':>12} | {'C39_U500(J)':>11} | {'Err_%':>8} | {'Status'}"
    )
    print(vhdr)
    print("-" * len(vhdr))
    for r in ver_rows:
        fp_s = f"{r['F_plat_N']:.2f}" if r["F_plat_N"] != "" else "—"
        win_s = f"[{r['delta_a_mm']:.2f}, {r['delta_b_mm']:.2f}]" if r["delta_a_mm"] != "" else "—"
        print(
            f"{r['Design']:<20} | {r['Method']:<31} | {fp_s:>9} | {win_s:>13} | "
            f"{r['True_FEA_U_500N_J']:>12.4f} | {r['COMBIN39_U_500N_J']:>11.4f} | {r['Energy_Error_pct']:>+7.3f}% | {r['Status']}"
        )
    print("-" * len(vhdr))
    print(f"Saved Verified Phase 3 COMBIN39 Table: {c39_csv} ({len(grid_disp)} rows)")
    print(f"Saved COMBIN39 Energy Verification CSV: {ver_csv}\n")

    # 4. Plot COMBIN39 Energy Verification Diagnostic Figure (2x2 across all 4 Phase 3 models)
    fig2, axes2 = plt.subplots(2, 2, figsize=(15.5, 10.8), dpi=300)
    fig2.patch.set_facecolor("#f8fafc")

    for ax, (dname, _), vrow in zip(axes2.flat, phase3_models, ver_rows):
        ds = datasets[dname]
        f_c39 = c39_curves[dname]
        ax.set_facecolor("white")

        # Raw FEA curve
        ax.plot(ds["disp"], ds["force"], color="#1e293b", lw=2.2, label="Raw Nonlinear FEA", zorder=4)
        # Show naive running-max only if there was a post-buckling dip
        if ds["has_dip"]:
            in_conv = grid_disp <= ds["disp"][-1] + 0.01
            ax.plot(grid_disp[in_conv], c39_naive[dname][in_conv], color="#94a3b8", ls=":", lw=1.8,
                    label="Naive Running-Max (Inflated Energy)", zorder=3)
        # Energy-matched COMBIN39 curve
        ax.plot(grid_disp, f_c39, color=ds["color"], ls="--", lw=2.4,
                label="Energy-Matched COMBIN39 (0.25 mm grid)", zorder=5)
        ax.axhline(500.0, color="#dc2626", ls="--", lw=1.2, alpha=0.8, label="500 N Drop Cap")

        # Shade equal-energy area up to d500
        d_lim = ds["d500"]
        mask_fill = grid_disp <= d_lim
        if np.any(mask_fill):
            ax.fill_between(grid_disp[mask_fill], 0.0, f_c39[mask_fill], color=ds["color"], alpha=0.14, zorder=1)

        if dname == "01_Solid_Control":
            ax.set_xlim(0.0, 2.5)
            ax.set_ylim(0.0, 2600.0)
        elif dname == "02_Conventional_Hex":
            ax.set_xlim(0.0, 14.0)
            ax.set_ylim(0.0, 1900.0)
        else:
            ax.set_xlim(0.0, 16.5)
            y_hi = max(float(np.nanmax(ds["force"])) * 1.18, 650.0)
            ax.set_ylim(0.0, y_hi)

        badge = (
            f"True FEA U_500N = {vrow['True_FEA_U_500N_J']:.4f} J\n"
            f"COMBIN39 U_500N = {vrow['COMBIN39_U_500N_J']:.4f} J\n"
            f"Energy Error    = {vrow['Energy_Error_pct']:+.3f}% ({vrow['Status']})"
        )
        if vrow["F_plat_N"] != "":
            badge += f"\nSolved F_plat   = {vrow['F_plat_N']:.2f} N (+0.05 N/mm)"
        ax.text(
            0.03, 0.96, badge, transform=ax.transAxes, ha="left", va="top",
            fontsize=7.6, family="monospace", color="#0f172a",
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#f8fafc", edgecolor=ds["color"], lw=1.1, alpha=0.95),
            zorder=8,
        )

        ax.set_title(ds["label"], fontsize=10.6, fontweight="bold")
        ax.set_xlabel("Compression Displacement delta (mm)", fontsize=9.3)
        ax.set_ylabel("Force F (N)", fontsize=9.3)
        ax.grid(True, ls=":", alpha=0.65)
        ax.legend(loc="lower right", fontsize=7.6, framealpha=0.93)

    fig2.suptitle(
        "Phase 3 COMBIN39 Energy-Conserving Curve Verification — Raw FEA vs. Monotonic Lookup Table\n"
        "Strict Non-Decreasing Monotonicity  |  Exact Pre-Buckling & Densification Fidelity  |  < 1.0% Energy Error at 500 N",
        fontsize=12.0, fontweight="bold", color="#0f172a", y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94], h_pad=2.2, w_pad=1.8)
    ver_png = IMG_DIR / "COMBIN39_Energy_Verification.png"
    fig2.savefig(ver_png, dpi=300, facecolor=fig2.get_facecolor())
    plt.close(fig2)
    print(f"Saved COMBIN39 Energy Verification Plot: {ver_png}")


if __name__ == "__main__":
    main()
