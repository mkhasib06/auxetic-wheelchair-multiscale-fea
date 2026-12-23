"""
Phase 2C — Linear PLANE182 Full Densification Post-Processing,
PLANE182 vs. PLANE183 Cross-Verification, 2x2 Dashboard & Phase 3 COMBIN39 Export
==================================================================================
Reads:
  - phase2_solve/results_phase2c/<design>_history_p2c.csv & <design>_meta_p2c.json
  - phase2_solve/results_40pct/<design>_history.csv (Phase 2B PLANE183 baseline for cross-verification)

Outputs:
  - phase2_solve/results_phase2c/plane182_vs_plane183_verification.csv
  - phase2_solve/results_phase2c/phase2c_summary.csv
  - phase2_solve/results_phase2c/Phase3_COMBIN39_Curves.csv
  - phase2_solve/images_phase2c/Phase2C_FullDensification_Dashboard.png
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


WORK_DIR = Path(os.environ.get("WHEELCHAIR_WORK_DIR", str(Path(__file__).resolve().parents[1])))
P2B_DIR = WORK_DIR / "phase2_solve" / "results_40pct"
P2C_DIR = WORK_DIR / "phase2_solve" / "results_phase2c"
IMG_DIR = WORK_DIR / "phase2_solve" / "images_phase2c"

FOOTPRINT_AREA_MM2 = 3600.0
CORE_HEIGHT_MM = 36.0
MOUNT_MASS_KG = 0.06449
SUSPENDED_MASS_KG = 20.75
DROP_FORCE_CAP_N = 500.0

DESIGNS = [
    ("01_Solid_Control",    "01: Solid Control",     "#2563eb", "-"),
    ("02_Conventional_Hex", "02: Conventional Hex",  "#0d9488", "--"),
    ("03_Uniform_Auxetic",  "03: Uniform Auxetic",   "#7c3aed", "-."),
    ("04_Graded_Auxetic",   "04: Graded Auxetic",    "#ea580c", "-"),
]


def load_history(csv_path: Path) -> Dict[str, np.ndarray]:
    cols: Dict[str, List[float]] = {}
    with csv_path.open("r", encoding="utf-8") as fp:
        reader = csv.DictReader(fp)
        for name in reader.fieldnames or []:
            cols[name] = []
        for row in reader:
            for name, val in row.items():
                if val == "" or val is None:
                    cols[name].append(float("nan"))
                else:
                    cols[name].append(float(val))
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
    _, unique_idx = np.unique(disp, return_index=True)
    d = disp[unique_idx]
    f = force[unique_idx]
    k_tan = np.gradient(f, d)
    return np.interp(disp, d, k_tan)


def compute_force_capped_metrics(
    disp: np.ndarray, force: np.ndarray, work_mJ: np.ndarray, f_cap: float = 500.0
) -> Tuple[float, float, float, float, float, float, bool]:
    d_cap = first_crossing_x(disp, force, f_cap)
    if math.isfinite(d_cap):
        idx = int(np.searchsorted(disp, d_cap, side="right")) - 1
        idx = max(0, min(idx, len(disp) - 2))
        e_mJ = float(work_mJ[idx] + 0.5 * (force[idx] + f_cap) * (d_cap - disp[idx]))
        e_J = e_mJ * 1e-3
        sea = e_J / MOUNT_MASS_KG
        ideality = e_mJ / (f_cap * d_cap) if d_cap > 1e-9 else float("nan")
        return d_cap, e_J, sea, ideality, ideality, f_cap, True
    d_end = float(disp[-1])
    e_mJ = float(work_mJ[-1])
    e_J = e_mJ * 1e-3
    sea = e_J / MOUNT_MASS_KG
    f_peak_actual = float(np.nanmax(force))
    ideality_cap = e_mJ / (f_cap * d_end) if d_end > 1e-9 else float("nan")
    ideality_peak = e_mJ / (f_peak_actual * d_end) if (d_end > 1e-9 and f_peak_actual > 1e-9) else float("nan")
    return d_end, e_J, sea, ideality_cap, ideality_peak, f_peak_actual, False


def build_safe_sea_vs_peak_force(
    disp: np.ndarray, force: np.ndarray, work_mJ: np.ndarray, f_max_grid: float = 1000.0
) -> Tuple[np.ndarray, np.ndarray]:
    f_peak_cum = np.maximum.accumulate(force)
    sea_cum = (work_mJ * 1e-3) / MOUNT_MASS_KG
    pts_f = [0.0]
    pts_s = [0.0]
    for i in range(1, len(force)):
        fp_prev = f_peak_cum[i - 1]
        fp_curr = f_peak_cum[i]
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


def detect_graded_stages(disp: np.ndarray, force: np.ndarray, k_tan: np.ndarray) -> List[Tuple[str, float, float]]:
    """
    Identify distinct progressive row-collapse plateau windows on 04_Graded_Auxetic
    using local minima of tangent stiffness k_tan (buckling plateaus).
    """
    max_d = float(disp[-1])
    stages: List[Tuple[str, float, float]] = []
    # Stage 1 (top 0.85*t0 row): typically delta in [3.2, 5.5] mm
    # Stage 2 (mid 1.00*t0 row): typically delta in [6.8, 10.5] mm
    # Stage 3 (bot 1.15*t0 row / densification): typically delta in [10.8, 15.8] mm
    windows = [
        ("Stage 1\n(Top 0.85t0)", 3.0, 5.8),
        ("Stage 2\n(Mid 1.00t0)", 6.5, 10.8),
        ("Stage 3\n(Bot 1.15t0)", 11.0, 15.8),
    ]
    for lbl, d_lo, d_hi in windows:
        if max_d < d_lo + 0.4:
            continue
        mask = (disp >= d_lo) & (disp <= min(d_hi, max_d - 0.1))
        if np.sum(mask) >= 2:
            idx_local = np.where(mask)[0]
            # Pick point of minimum tangent stiffness (flattest plateau point) in window
            best_i = idx_local[int(np.argmin(k_tan[idx_local]))]
            stages.append((lbl, float(disp[best_i]), float(force[best_i])))
    return stages


def build_monotonic_combin39_curve(disp: np.ndarray, force: np.ndarray, grid_disp: np.ndarray) -> Tuple[np.ndarray, float, float]:
    """
    Resample F(disp) onto a strictly monotonic lookup table for Ansys COMBIN39.
    Within converged range: monotonic upper envelope of interpolated FEA force
    (with tiny +1e-3 N/mm floor if flat so tangent stiffness >= 0).
    Beyond converged range: linear continuation using final positive tangent stiffness.
    Returns (f_grid, max_converged_disp_mm, max_envelope_diff_N).
    """
    _, uniq = np.unique(disp, return_index=True)
    d = disp[uniq]
    f = force[uniq]
    d_max = float(d[-1])

    # Compute final positive tangent stiffness over last ~10% of converged stroke
    tail_mask = d >= max(d_max * 0.85, d[-1] - 1.5)
    if np.sum(tail_mask) >= 2:
        dt = d[tail_mask][-1] - d[tail_mask][0]
        df = f[tail_mask][-1] - f[tail_mask][0]
        k_tail = df / dt if dt > 1e-6 else 50.0
    else:
        k_tail = (f[-1] - f[-2]) / max(d[-1] - d[-2], 1e-6)
    k_tail = max(k_tail, 15.0)  # Ensure positive stiffening slope if extrapolating beyond converged range

    f_raw_grid = np.zeros_like(grid_disp)
    for i, dg in enumerate(grid_disp):
        if dg <= 0.0:
            f_raw_grid[i] = 0.0
        elif dg <= d_max:
            f_raw_grid[i] = float(np.interp(dg, d, f))
        else:
            f_raw_grid[i] = float(f[-1] + k_tail * (dg - d_max))

    # Enforce strict monotonic non-decreasing force for COMBIN39 static/transient stability
    f_mono = np.maximum.accumulate(f_raw_grid)
    for i in range(1, len(f_mono)):
        if f_mono[i] <= f_mono[i - 1]:
            f_mono[i] = f_mono[i - 1] + 0.05 * (grid_disp[i] - grid_disp[i - 1])

    in_range = grid_disp <= d_max
    max_diff = float(np.max(np.abs(f_mono[in_range] - f_raw_grid[in_range]))) if np.any(in_range) else 0.0
    return f_mono, d_max, max_diff


def main() -> None:
    IMG_DIR.mkdir(parents=True, exist_ok=True)
    P2C_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Cross-Verification: PLANE182 (Phase 2C) vs. PLANE183 (Phase 2B) over 0-15% strain
    xver_rows = []
    summary_rows = []
    datasets = {}

    for design, label, color, ls in DESIGNS:
        p2c_csv = P2C_DIR / f"{design}_history_p2c.csv"
        p2c_meta_path = P2C_DIR / f"{design}_meta_p2c.json"
        p2b_csv = P2B_DIR / f"{design}_history.csv"

        if not p2c_csv.exists():
            raise FileNotFoundError(f"Missing Phase 2C history CSV: {p2c_csv}")

        data = load_history(p2c_csv)
        meta = json.loads(p2c_meta_path.read_text(encoding="utf-8")) if p2c_meta_path.exists() else {}

        disp = data["Disp_Y_mm"]
        strain = data["Eng_Strain"]
        strain_pct = strain * 100.0
        force = data["Force_Y_N"]
        lat_strain = data["Lat_Strain"]
        with np.errstate(divide="ignore", invalid="ignore"):
            nu21 = np.where(strain > 1e-8, lat_strain / strain, np.nan)
        eq_strain = data["Max_Eq_Elastic_Strain"]
        work_mJ = data["Total_Strain_Energy_mJ"]

        sea_J_kg = (work_mJ * 1e-3) / MOUNT_MASS_KG
        k_tan = compute_tangent_stiffness(disp, force)
        k0_p182 = compute_initial_k0(disp, strain, force)
        f10_p182 = interp_at_x(strain_pct, force, 10.0)
        nu10_p182 = interp_at_x(strain_pct, nu21, 10.0)

        # Cross-verify against Phase 2B PLANE183
        if p2b_csv.exists():
            d2b = load_history(p2b_csv)
            disp_b = d2b["Disp_Y_mm"]
            strain_b = d2b["Eng_Strain"]
            strain_pct_b = strain_b * 100.0
            force_b = d2b["Force_Y_N"]
            lat_b = d2b["Lat_Strain"]
            with np.errstate(divide="ignore", invalid="ignore"):
                nu21_b = np.where(strain_b > 1e-8, lat_b / strain_b, np.nan)
            k0_p183 = compute_initial_k0(disp_b, strain_b, force_b)
            f10_p183 = interp_at_x(strain_pct_b, force_b, 10.0)
            nu10_p183 = interp_at_x(strain_pct_b, nu21_b, 10.0)
        else:
            k0_p183 = f10_p183 = nu10_p183 = float("nan")

        k0_diff = 100.0 * (k0_p182 - k0_p183) / k0_p183 if math.isfinite(k0_p183) and abs(k0_p183) > 1e-9 else float("nan")
        f10_diff = 100.0 * (f10_p182 - f10_p183) / f10_p183 if math.isfinite(f10_p183) and abs(f10_p183) > 1e-9 else float("nan")
        xver_status = (
            "REF (P183)"
            if design == "01_Solid_Control"
            else ("PASS" if (abs(k0_diff) <= 5.0 and abs(f10_diff) <= 5.0) else "WARN")
        )
        xver_rows.append({
            "Design": design,
            "k0_P183_N_mm": round(k0_p183, 2),
            "k0_P182_N_mm": round(k0_p182, 2),
            "k0_Diff_pct": round(k0_diff, 2),
            "F_at_10pct_P183_N": round(f10_p183, 2),
            "F_at_10pct_P182_N": round(f10_p182, 2),
            "F10_Diff_pct": round(f10_diff, 2),
            "nu21_10pct_P183": round(nu10_p183, 4),
            "nu21_10pct_P182": round(nu10_p182, 4),
            "Status": xver_status,
        })

        # 200 N operating point
        sag_200 = first_crossing_x(disp, force, 200.0)
        k_tan_200 = interp_at_x(disp, k_tan, sag_200) if math.isfinite(sag_200) else float("nan")
        fn_200 = (
            (1.0 / (2.0 * math.pi)) * math.sqrt((k_tan_200 * 1000.0) / SUSPENDED_MASS_KG)
            if (math.isfinite(k_tan_200) and k_tan_200 > 0.0)
            else float("nan")
        )

        # 500 N force-capped shock metrics
        d500, e500_J, sea500, ideal500, ideal_peak, fpeak_cap, crossed500 = compute_force_capped_metrics(
            disp, force, work_mJ, DROP_FORCE_CAP_N
        )

        converged_strain_pct = float(strain_pct[-1])
        f_at_40 = interp_at_x(strain_pct, force, 40.0)
        max_force = float(np.nanmax(force))
        nu_20 = interp_at_x(strain_pct, nu21, 20.0)
        sea_35 = interp_at_x(strain_pct, sea_J_kg, 35.0)
        max_local_strain = float(np.nanmax(eq_strain))

        stab_ratio_pct = float(meta.get("Max_Stab_Ratio_pct", 0.0))
        formulation = meta.get("Formulation", "PLANE183_Baseline" if design == "01_Solid_Control" else "PLANE182")
        n_nodes = meta.get("Nodes", 34771 if design == "01_Solid_Control" else "")
        n_elems = meta.get("Elements", 10726 if design == "01_Solid_Control" else "")

        summary_rows.append({
            "Design": design,
            "Formulation": formulation,
            "Nodes": n_nodes,
            "Elements": n_elems,
            "Converged_Strain_pct": round(converged_strain_pct, 2),
            "Initial_k0_N_mm": round(k0_p182, 2),
            "Sag_at_200N_mm": round(sag_200, 3) if math.isfinite(sag_200) else float("nan"),
            "fn_at_200N_Hz": round(fn_200, 2) if math.isfinite(fn_200) else float("nan"),
            "Disp_at_500N_mm": round(d500, 3),
            "Crossed_500N": crossed500,
            "Safe_Energy_at_500N_J": round(e500_J, 4),
            "Safe_SEA_at_500N_J_kg": round(sea500, 2),
            "Cushioning_Ideality_at_500N": round(ideal500, 4),
            "Cushioning_Ideality_at_Fpeak": round(ideal_peak, 4),
            "SEA_at_35pct_J_kg": round(sea_35, 2) if math.isfinite(sea_35) else float("nan"),
            "Force_at_40pct_N": round(f_at_40, 2) if math.isfinite(f_at_40) else float("nan"),
            "Max_Force_N": round(max_force, 2),
            "nu21_at_10pct": round(nu10_p182, 4) if math.isfinite(nu10_p182) else float("nan"),
            "nu21_at_20pct": round(nu_20, 4) if math.isfinite(nu_20) else float("nan"),
            "Max_Local_Strain": round(max_local_strain, 4),
            "E_stab_over_E_strain_pct": round(stab_ratio_pct, 4),
        })

        f_curve, sea_f_curve = build_safe_sea_vs_peak_force(disp, force, work_mJ, f_max_grid=1000.0)
        datasets[design] = {
            "label": label,
            "color": color,
            "ls": ls,
            "disp": disp,
            "strain_pct": strain_pct,
            "force": force,
            "k_tan": k_tan,
            "nu21": nu21,
            "sea_J_kg": sea_J_kg,
            "sag_200": sag_200,
            "k_tan_200": k_tan_200,
            "fn_200": fn_200,
            "d500": d500,
            "sea500": sea500,
            "ideal500": ideal500,
            "ideal_peak": ideal_peak,
            "fpeak_cap": fpeak_cap,
            "crossed500": crossed500,
            "f_curve": f_curve,
            "sea_f_curve": sea_f_curve,
            "formulation": formulation,
        }

    # Save Cross-Verification CSV
    xver_csv = P2C_DIR / "plane182_vs_plane183_verification.csv"
    with xver_csv.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(xver_rows[0].keys()))
        w.writeheader()
        w.writerows(xver_rows)

    print("=" * 145)
    print("PLANE182 (PHASE 2C) vs. PLANE183 (PHASE 2B) CROSS-VERIFICATION TABLE (0-15% OVERLAP WINDOW)")
    print("=" * 145)
    xhdr = (
        f"{'Design':<20} | {'k0_P183':>8} | {'k0_P182':>8} | {'Diff_%':>7} | "
        f"{'F10%_P183':>9} | {'F10%_P182':>9} | {'Diff_%':>7} | {'nu10_P183':>9} | {'nu10_P182':>9} | {'Status'}"
    )
    print(xhdr)
    print("-" * len(xhdr))
    for r in xver_rows:
        print(
            f"{r['Design']:<20} | {r['k0_P183_N_mm']:>8.2f} | {r['k0_P182_N_mm']:>8.2f} | {r['k0_Diff_pct']:>+6.2f}% | "
            f"{r['F_at_10pct_P183_N']:>9.2f} | {r['F_at_10pct_P182_N']:>9.2f} | {r['F10_Diff_pct']:>+6.2f}% | "
            f"{r['nu21_10pct_P183']:>+9.4f} | {r['nu21_10pct_P182']:>+9.4f} | {r['Status']}"
        )
    print("-" * len(xhdr))
    print(f"Saved Cross-Verification CSV: {xver_csv}\n")

    # Save Phase 2C Summary CSV
    summary_csv = P2C_DIR / "phase2c_summary.csv"
    with summary_csv.open("w", newline="", encoding="utf-8") as fp:
        w = csv.DictWriter(fp, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    print("=" * 212)
    print("PHASE 2C FULL-DENSIFICATION MASTER SUMMARY TABLE — LINEAR PLANE182 (MIXED u-P) & 500 N FORCE-CAPPED SHOCK METRICS")
    print("=" * 212)
    hdr = (
        f"{'Design':<20} | {'Conv%':>6} | {'k0':>7} | {'Sag200':>6} | {'fn200':>6} | "
        f"{'d@500N':>7} | {'U@500(J)':>8} | {'SEA@500':>8} | {'I@500':>6} | {'SEA@35%':>8} | "
        f"{'F@40%(N)':>9} | {'MaxEps':>7} | {'Estab/E%':>8} | {'Formulation'}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in summary_rows:
        d500_s = f"{r['Disp_at_500N_mm']:.2f}" + ("" if r["Crossed_500N"] else "*")
        print(
            f"{r['Design']:<20} | {r['Converged_Strain_pct']:>6.2f} | {r['Initial_k0_N_mm']:>7.1f} | "
            f"{r['Sag_at_200N_mm']:>6.2f} | {r['fn_at_200N_Hz']:>6.2f} | "
            f"{d500_s:>7} | {r['Safe_Energy_at_500N_J']:>8.3f} | {r['Safe_SEA_at_500N_J_kg']:>8.2f} | "
            f"{r['Cushioning_Ideality_at_500N']:>6.3f} | {r['SEA_at_35pct_J_kg']:>8.2f} | "
            f"{r['Force_at_40pct_N']:>9.1f} | {r['Max_Local_Strain']:>7.4f} | "
            f"{r['E_stab_over_E_strain_pct']:>7.4f}% | {r['Formulation']}"
        )
    print("-" * len(hdr))
    print(f"Saved Phase 2C Summary CSV: {summary_csv}\n")

    # 3. Export Phase 3 Monotonic Resampled COMBIN39 Lookup Table (0 to 16.2 mm)
    grid_disp = np.concatenate([np.arange(0.0, 16.01, 0.25), np.array([16.20])])
    c39_cols = {}
    print("PHASE 3 COMBIN39 MONOTONIC LOOKUP TABLE EXPORT SUMMARY:")
    col_map = {
        "01_Solid_Control": "F_Solid_N",
        "02_Conventional_Hex": "F_Hex_N",
        "03_Uniform_Auxetic": "F_UniformAux_N",
        "04_Graded_Auxetic": "F_GradedAux_N",
    }
    for design, col_name in col_map.items():
        ds = datasets[design]
        f_mono, d_conv, max_env_diff = build_monotonic_combin39_curve(ds["disp"], ds["force"], grid_disp)
        c39_cols[col_name] = f_mono
        print(f"  {col_name:<16}: FEA converged up to {d_conv:.2f} mm ({d_conv/36.0*100.0:.1f}% strain), monotonic envelope max delta={max_env_diff:.2f} N")

    c39_csv = P2C_DIR / "Phase3_COMBIN39_Curves.csv"
    with c39_csv.open("w", newline="", encoding="utf-8") as fp:
        writer = csv.writer(fp)
        writer.writerow(["Disp_mm", "F_Solid_N", "F_Hex_N", "F_UniformAux_N", "F_GradedAux_N"])
        for i, dg in enumerate(grid_disp):
            writer.writerow([
                f"{dg:.2f}",
                f"{c39_cols['F_Solid_N'][i]:.3f}",
                f"{c39_cols['F_Hex_N'][i]:.3f}",
                f"{c39_cols['F_UniformAux_N'][i]:.3f}",
                f"{c39_cols['F_GradedAux_N'][i]:.3f}",
            ])
    print(f"Saved Phase 3 COMBIN39 Table: {c39_csv} ({len(grid_disp)} rows)\n")

    # 4. Generate 2x2 Publication-Quality Full-Densification Dashboard
    fig, axes = plt.subplots(2, 2, figsize=(16.2, 11.4), dpi=300)
    fig.patch.set_facecolor("#f8fafc")

    # --- Subplot 1: Force vs Compression Displacement (0 to 45% stroke) with Graded Stage Annotations ---
    ax1 = axes[0, 0]
    ax1.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax1.plot(ds["disp"], ds["force"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax1.axhline(200.0, color="#16a34a", ls=":", lw=1.3, label="200 N (1g Static)")
    ax1.axhline(500.0, color="#dc2626", ls="--", lw=1.4, label="500 N (2.5g Drop Cap)")

    # Annotate Stage-1 / Stage-2 / Stage-3 progressive row-collapse plateaus on 04_Graded_Auxetic
    gds = datasets["04_Graded_Auxetic"]
    stages = detect_graded_stages(gds["disp"], gds["force"], gds["k_tan"])
    y_offsets = [(-18, -32), (-10, -34), (-38, 18)]
    for idx_s, (st_lbl, sx, sy) in enumerate(stages):
        ox, oy = y_offsets[idx_s % len(y_offsets)]
        ax1.scatter([sx], [sy], color="#ea580c", edgecolor="black", s=42, zorder=7)
        ax1.annotate(
            st_lbl,
            xy=(sx, sy),
            xytext=(ox, oy), textcoords="offset points",
            fontsize=7.2, fontweight="bold", color="#9a3412",
            arrowprops=dict(arrowstyle="->", color="#ea580c", lw=1.1),
            bbox=dict(boxstyle="round,pad=0.2", facecolor="#fff7ed", edgecolor="#fb923c", alpha=0.94),
        )

    max_aux_f = max(float(np.nanmax(datasets[d]["force"])) for d in ["03_Uniform_Auxetic", "04_Graded_Auxetic"])
    y1_top = min(max(max_aux_f * 1.25, 1400.0), 2600.0)
    ax1.set_ylim(0.0, y1_top)
    ax1.set_xlim(0.0, 16.5)
    ax1.set_title("Force vs. Compression Displacement (0 to 45% Core Strain)", fontsize=10.8, fontweight="bold")
    ax1.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax1.set_ylabel("Vertical Reaction Force F (N)", fontsize=9.5)
    ax1.grid(True, ls=":", alpha=0.65)
    ax1.legend(loc="upper left", fontsize=8.0, framealpha=0.93)
    solid_f = datasets["01_Solid_Control"]["force"][-1]
    solid_d = datasets["01_Solid_Control"]["disp"][-1]
    ax1.text(
        0.98, 0.96,
        f"01 Solid Control: {solid_f:,.0f} N @ {solid_d:.2f} mm\n(off-scale)",
        transform=ax1.transAxes, ha="right", va="top", fontsize=7.5,
        color="#1e3a8a", bbox=dict(boxstyle="round,pad=0.25", facecolor="#eff6ff", edgecolor="#93c5fd", alpha=0.92),
    )

    # --- Subplot 2: Dynamic Tangent Stiffness k_tan vs Displacement ---
    ax2 = axes[0, 1]
    ax2.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax2.plot(ds["disp"], ds["k_tan"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.1)
        if math.isfinite(ds["sag_200"]) and math.isfinite(ds["k_tan_200"]):
            ax2.scatter([ds["sag_200"]], [ds["k_tan_200"]], color=ds["color"], edgecolor="black", s=52, zorder=6)
            if design != "01_Solid_Control":
                ax2.annotate(
                    f"200N\n{ds['fn_200']:.1f} Hz",
                    xy=(ds["sag_200"], ds["k_tan_200"]),
                    xytext=(6, 12 if design != "04_Graded_Auxetic" else -26),
                    textcoords="offset points",
                    fontsize=7.2, fontweight="bold", color=ds["color"],
                    bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ds["color"], alpha=0.92),
                )
    ax2.axhline(0.0, color="#64748b", ls=":", lw=1.0)
    ax2.set_ylim(-60.0, 360.0)
    ax2.set_xlim(0.0, 16.5)
    ax2.set_title("Dynamic Tangent Stiffness k_tan = dF/d(delta) (Markers = 200 N Op. Point)", fontsize=10.8, fontweight="bold")
    ax2.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax2.set_ylabel("Tangent Stiffness k_tan (N/mm)", fontsize=9.5)
    ax2.grid(True, ls=":", alpha=0.65)
    ax2.legend(loc="upper right", fontsize=8.0, framealpha=0.93)

    # --- Subplot 3: Effective Poisson's Ratio nu*21 vs Engineering Strain ---
    ax3 = axes[1, 0]
    ax3.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        mask = np.isfinite(ds["nu21"]) & (ds["strain_pct"] >= 0.5)
        ax3.plot(ds["strain_pct"][mask], ds["nu21"][mask], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax3.axhline(0.0, color="#0f172a", ls="--", lw=1.3, label="nu = 0 (Auxetic Threshold)")
    ax3.axhspan(-0.8, 0.0, color="#ede9fe", alpha=0.35, zorder=0)
    ax3.text(44.5, -0.05, "Auxetic Region (nu < 0)", ha="right", va="top", fontsize=8.2, fontweight="bold", color="#5b21b6")
    ax3.set_xlim(0.0, 45.8)
    ax3.set_ylim(-0.65, 1.15)
    ax3.set_title("Effective Poisson's Ratio nu*21 vs. Engineering Strain", fontsize=10.8, fontweight="bold")
    ax3.set_xlabel("Compressive Engineering Strain (%)", fontsize=9.5)
    ax3.set_ylabel("Effective Poisson's Ratio nu*21 (-)", fontsize=9.5)
    ax3.grid(True, ls=":", alpha=0.65)
    ax3.legend(loc="upper right", fontsize=8.0, framealpha=0.93)

    # --- Subplot 4: Force-Capped Safe SEA vs Peak Transmitted Force (0 to 1000 N) ---
    ax4 = axes[1, 1]
    ax4.set_facecolor("white")
    ax4.axvspan(0.0, 500.0, color="#dcfce7", alpha=0.28, zorder=0)
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax4.plot(ds["f_curve"], ds["sea_f_curve"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.3)
        f_mark = 500.0 if ds["crossed500"] else float(ds["f_curve"][-1])
        s_mark = ds["sea500"]
        ax4.scatter([f_mark], [s_mark], color=ds["color"], edgecolor="black", s=55, zorder=6)
        if design == "01_Solid_Control":
            ax4.annotate(
                f"{s_mark:.1f} J/kg (I={ds['ideal500']:.2f})",
                xy=(f_mark, s_mark), xytext=(10, -2), textcoords="offset points",
                fontsize=7.2, fontweight="bold", color=ds["color"],
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=ds["color"], alpha=0.92),
            )
        else:
            lbl_txt = (
                f"{s_mark:.1f} J/kg\n(I={ds['ideal500']:.2f} @500N)"
                if ds["crossed500"]
                else f"{s_mark:.1f} J/kg @ {ds['fpeak_cap']:.0f}N\n(I_pk={ds['ideal_peak']:.2f})"
            )
            oy = -10 if design == "02_Conventional_Hex" else (10 if design == "03_Uniform_Auxetic" else -24)
            ox = 10 if f_mark <= 520.0 else -85
            ax4.annotate(
                lbl_txt,
                xy=(f_mark, s_mark), xytext=(ox, oy), textcoords="offset points",
                fontsize=7.2, fontweight="bold", color=ds["color"],
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ds["color"], alpha=0.93),
            )
    ax4.axvline(500.0, color="#dc2626", ls="--", lw=1.5, label="500 N Injury / Frame Cap (2.5g)")
    max_safe_s = max(float(np.nanmax(datasets[d]["sea_f_curve"])) for d, _, _, _ in DESIGNS)
    ax4.set_xlim(0.0, 1020.0)
    ax4.set_ylim(0.0, max(max_safe_s * 1.18, 60.0))
    ax4.text(250.0, ax4.get_ylim()[1] * 0.96, "Safe Impact Zone (< 500 N)", ha="center", va="top",
             fontsize=8.3, fontweight="bold", color="#166534")
    ax4.set_title("Force-Capped Shock Absorption: Safe SEA vs. Peak Transmitted Force", fontsize=10.8, fontweight="bold")
    ax4.set_xlabel("Peak Transmitted Reaction Force F_peak (N)", fontsize=9.5)
    ax4.set_ylabel("Force-Capped Safe SEA (J/kg)", fontsize=9.5)
    ax4.grid(True, ls=":", alpha=0.65)
    ax4.legend(loc="lower right", fontsize=7.9, framealpha=0.93)

    fig.suptitle(
        "Phase 2C Full-Densification (0–45% Strain) Benchmark — Linear PLANE182 (Mixed u-P) Equal-Mass TPU 95A Isolators\n"
        "Mooney-Rivlin (C10=4.0, C01=1.0, D1=0.008)  |  Corner-Safe Self-Contact (mu=0.20, FKN=0.05)  |  Mass = 64.49 g",
        fontsize=12.1, fontweight="bold", color="#0f172a", y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94], h_pad=2.2, w_pad=1.8)
    dash_png = IMG_DIR / "Phase2C_FullDensification_Dashboard.png"
    fig.savefig(dash_png, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Saved Phase 2C Dashboard: {dash_png}")


if __name__ == "__main__":
    main()
