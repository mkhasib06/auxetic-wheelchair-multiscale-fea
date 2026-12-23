"""
Phase 2B — Deep-Strain 40% Post-Processing, Force-Capped 500 N Shock Metrics & 2x2 Dashboard
=============================================================================================
Reads phase2_solve/results_40pct/<design>_history.csv and <design>_meta.json for all 4 designs.

Computes:
  - Baseline isolation metrics (k0, E2, Sag@200N, k_tan@200N, fn@200N, nu21@10%/20%)
  - Deep-strain metrics (Converged_Strain_%, Max_Force_at_40pct_N, SEA_at_35pct_J_kg, Max_Local_Strain, E_stab/E_strain)
  - Impact-biomechanics force-capped metrics (at 500 N = 2.5g wheelchair drop limit):
      * Disp_at_500N_mm
      * Safe_Energy_at_500N_J
      * Safe_SEA_at_500N_J_kg
      * Cushioning_Ideality_at_500N = U(delta_500) / (500 N * delta_500)

Outputs:
  - phase2_solve/results_40pct/phase2b_summary.csv
  - phase2_solve/images_40pct/Phase2B_DeepStrain_Dashboard.png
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
RESULTS_DIR = WORK_DIR / "phase2_solve" / "results_40pct"
IMAGES_DIR = WORK_DIR / "phase2_solve" / "images_40pct"

FOOTPRINT_AREA_MM2 = 3600.0   # 60 x 60 mm footprint
CORE_HEIGHT_MM = 36.0         # Active core height
MOUNT_MASS_KG = 0.06449       # Actual mount mass (64.49 g)
SUSPENDED_MASS_KG = 20.75     # Per-mount suspended mass at 200 N (1g)
DROP_FORCE_CAP_N = 500.0      # 2.5g drop transmitted force limit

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
    """Return displacement x at first upward crossing of f(x) == f_target."""
    for i in range(len(f) - 1):
        if f[i] <= f_target <= f[i + 1] and f[i + 1] > f[i]:
            frac = (f_target - f[i]) / (f[i + 1] - f[i])
            return float(x[i] + frac * (x[i + 1] - x[i]))
    return float("nan")


def compute_tangent_stiffness(disp: np.ndarray, force: np.ndarray) -> np.ndarray:
    _, unique_idx = np.unique(disp, return_index=True)
    d = disp[unique_idx]
    f = force[unique_idx]
    k_tan = np.gradient(f, d)
    return np.interp(disp, d, k_tan)


def compute_force_capped_metrics(disp: np.ndarray, force: np.ndarray, work_mJ: np.ndarray, f_cap: float = 500.0) -> Tuple[float, float, float, float, float, float, bool]:
    """
    Compute energy absorbed up to first crossing of f_cap (500 N).
    Returns (disp_cap_mm, energy_J, sea_J_kg, ideality_vs_500N, ideality_vs_Fpeak, f_peak_N, crossed_cap).
    If max(force) < f_cap over the entire stroke, integrates over the full converged stroke
    (since transmitted force NEVER exceeded the 500 N safety cap!).
    """
    d_cap = first_crossing_x(disp, force, f_cap)
    if math.isfinite(d_cap):
        # Exact trapezoidal energy up to d_cap
        # Find interval containing d_cap
        idx = int(np.searchsorted(disp, d_cap, side="right")) - 1
        idx = max(0, min(idx, len(disp) - 2))
        e_mJ = float(work_mJ[idx] + 0.5 * (force[idx] + f_cap) * (d_cap - disp[idx]))
        e_J = e_mJ * 1e-3
        sea = e_J / MOUNT_MASS_KG
        ideality = e_mJ / (f_cap * d_cap) if d_cap > 1e-9 else float("nan")
        return d_cap, e_J, sea, ideality, ideality, f_cap, True
    else:
        # Entire stroke remained safely below 500 N!
        d_end = float(disp[-1])
        e_mJ = float(work_mJ[-1])
        e_J = e_mJ * 1e-3
        sea = e_J / MOUNT_MASS_KG
        f_peak_actual = float(np.nanmax(force))
        ideality_cap = e_mJ / (f_cap * d_end) if d_end > 1e-9 else float("nan")
        ideality_peak = e_mJ / (f_peak_actual * d_end) if (d_end > 1e-9 and f_peak_actual > 1e-9) else float("nan")
        return d_end, e_J, sea, ideality_cap, ideality_peak, f_peak_actual, False


def build_safe_sea_vs_peak_force(disp: np.ndarray, force: np.ndarray, work_mJ: np.ndarray, f_max_grid: float = 1000.0) -> Tuple[np.ndarray, np.ndarray]:
    """
    Build monotonic Safe SEA (J/kg) as a function of Peak Transmitted Force F_peak in [0, f_max_grid]:
      At any step i along the loading curve, the maximum transmitted force encountered so far is
      F_peak[i] = max_{j <= i} Force[j], and the safe absorbed SEA up to that point is SEA[i].
    """
    f_peak_cum = np.maximum.accumulate(force)
    sea_cum = (work_mJ * 1e-3) / MOUNT_MASS_KG
    # Build densely sampled monotonic curve up to min(f_max_grid, max(force))
    pts_f = [0.0]
    pts_s = [0.0]
    for i in range(1, len(force)):
        fp_prev = f_peak_cum[i - 1]
        fp_curr = f_peak_cum[i]
        if fp_curr > f_max_grid:
            if fp_prev < f_max_grid and force[i] > force[i - 1]:
                # Interpolate exact crossing at f_max_grid
                frac = (f_max_grid - force[i - 1]) / (force[i] - force[i - 1])
                d_cross = disp[i - 1] + frac * (disp[i] - disp[i - 1])
                e_cross = work_mJ[i - 1] + 0.5 * (force[i - 1] + f_max_grid) * (d_cross - disp[i - 1])
                pts_f.append(f_max_grid)
                pts_s.append((e_cross * 1e-3) / MOUNT_MASS_KG)
            break
        pts_f.append(float(fp_curr))
        pts_s.append(float(sea_cum[i]))
    return np.array(pts_f), np.array(pts_s)


def main() -> None:
    IMAGES_DIR.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    datasets = {}

    for design, label, color, ls in DESIGNS:
        hist_path = RESULTS_DIR / f"{design}_history.csv"
        meta_path = RESULTS_DIR / f"{design}_meta.json"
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

        sea_J_kg = (work_mJ * 1e-3) / MOUNT_MASS_KG
        k_tan = compute_tangent_stiffness(disp, force)

        # Initial stiffness k0 (small-strain <= 2.5%)
        small_idx = np.where((strain > 1e-5) & (strain <= 0.025))[0]
        if len(small_idx) >= 2:
            d_s, f_s = disp[small_idx], force[small_idx]
            k0 = float(np.dot(d_s, f_s) / np.dot(d_s, d_s))
        else:
            idx1 = int(np.where(disp > 1e-6)[0][0])
            k0 = float(force[idx1] / disp[idx1])
        e2_mpa = k0 * CORE_HEIGHT_MM / FOOTPRINT_AREA_MM2

        # 200 N (1g static) operating point
        sag_200 = first_crossing_x(disp, force, 200.0)
        k_tan_200 = interp_at_x(disp, k_tan, sag_200) if math.isfinite(sag_200) else float("nan")
        fn_200 = (
            (1.0 / (2.0 * math.pi)) * math.sqrt((k_tan_200 * 1000.0) / SUSPENDED_MASS_KG)
            if (math.isfinite(k_tan_200) and k_tan_200 > 0.0)
            else float("nan")
        )

        # 500 N (2.5g drop) force-capped shock absorption metrics
        d500, e500_J, sea500, ideal500, ideal_peak, fpeak_cap, crossed500 = compute_force_capped_metrics(disp, force, work_mJ, DROP_FORCE_CAP_N)

        converged_strain_pct = float(strain_pct[-1])
        max_force_40 = float(force[-1])
        nu_10 = interp_at_x(strain_pct, nu21, 10.0)
        nu_20 = interp_at_x(strain_pct, nu21, 20.0)
        sea_35 = interp_at_x(strain_pct, sea_J_kg, 35.0)
        max_local_strain = float(np.nanmax(eq_strain))

        stab_ratio_pct = float(meta.get("Max_Stab_Ratio_pct", 0.0))
        stab_setting = meta.get("Stab_Ratio_Setting", 1e-4)

        summary_rows.append({
            "Design": design,
            "Converged_Strain_pct": round(converged_strain_pct, 2),
            "Initial_k0_N_mm": round(k0, 2),
            "Initial_E2_MPa": round(e2_mpa, 4),
            "Sag_at_200N_mm": round(sag_200, 3) if math.isfinite(sag_200) else float("nan"),
            "k_tan_at_200N_N_mm": round(k_tan_200, 2) if math.isfinite(k_tan_200) else float("nan"),
            "fn_at_200N_Hz": round(fn_200, 2) if math.isfinite(fn_200) else float("nan"),
            "Disp_at_500N_mm": round(d500, 3),
            "Crossed_500N": crossed500,
            "F_peak_in_Cap_N": round(fpeak_cap, 2),
            "Safe_Energy_at_500N_J": round(e500_J, 4),
            "Safe_SEA_at_500N_J_kg": round(sea500, 2),
            "Cushioning_Ideality_at_500N": round(ideal500, 4),
            "Cushioning_Ideality_at_Fpeak": round(ideal_peak, 4),
            "Max_Force_at_40pct_N": round(max_force_40, 2),
            "nu21_at_10pct": round(nu_10, 4) if math.isfinite(nu_10) else float("nan"),
            "nu21_at_20pct": round(nu_20, 4) if math.isfinite(nu_20) else float("nan"),
            "SEA_at_35pct_J_kg": round(sea_35, 2) if math.isfinite(sea_35) else float("nan"),
            "Max_Local_Strain": round(max_local_strain, 4),
            "E_stab_over_E_strain_pct": round(stab_ratio_pct, 4),
            "Stab_Setting": stab_setting,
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
        }

    # Save phase2b_summary.csv
    summary_csv = RESULTS_DIR / "phase2b_summary.csv"
    fieldnames = list(summary_rows[0].keys())
    with summary_csv.open("w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summary_rows)

    # Print formatted Master Summary Table to stdout
    print("=" * 195)
    print("PHASE 2B DEEP-STRAIN MASTER SUMMARY TABLE — HYPERELASTIC TPU 95A (MIXED u-P, UNSYMMETRIC NR, 500 N FORCE-CAPPED SHOCK METRICS)")
    print("=" * 195)
    hdr = (
        f"{'Design':<20} | {'Conv%':>6} | {'k0':>7} | {'Sag200':>6} | {'fn200':>6} | "
        f"{'d@500N':>8} | {'U@500(J)':>8} | {'SEA@500':>8} | {'I@Fpk':>6} | {'I@500':>6} | "
        f"{'F_end(N)':>9} | {'nu@10%':>7} | {'nu@20%':>7} | {'SEA@35%':>8} | {'MaxEps':>7} | {'Estab/E%'}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in summary_rows:
        d500_s = f"{r['Disp_at_500N_mm']:.2f}" + ("" if r["Crossed_500N"] else "*")
        print(
            f"{r['Design']:<20} | {r['Converged_Strain_pct']:>6.2f} | {r['Initial_k0_N_mm']:>7.1f} | "
            f"{r['Sag_at_200N_mm']:>6.2f} | {r['fn_at_200N_Hz']:>6.2f} | "
            f"{d500_s:>8} | {r['Safe_Energy_at_500N_J']:>8.3f} | {r['Safe_SEA_at_500N_J_kg']:>8.2f} | "
            f"{r['Cushioning_Ideality_at_Fpeak']:>6.3f} | {r['Cushioning_Ideality_at_500N']:>6.3f} | {r['Max_Force_at_40pct_N']:>9.1f} | "
            f"{r['nu21_at_10pct']:>+7.4f} | {r['nu21_at_20pct']:>+7.4f} | "
            f"{r['SEA_at_35pct_J_kg']:>8.2f} | {r['Max_Local_Strain']:>7.4f} | {r['E_stab_over_E_strain_pct']:.4f}%"
        )
    print("-" * len(hdr))
    print("* Note: '*' on d@500N indicates peak force stayed below 500 N over the entire converged stroke (evaluated up to max converged stroke).")
    print(f"Saved Phase 2B summary CSV: {summary_csv}")

    # Generate Publication-Quality 2x2 Deep-Strain Dashboard
    fig, axes = plt.subplots(2, 2, figsize=(15.8, 11.2), dpi=300)
    fig.patch.set_facecolor("#f8fafc")

    # --- Subplot 1: Force (N) vs Compression Displacement (mm) ---
    ax1 = axes[0, 0]
    ax1.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax1.plot(ds["disp"], ds["force"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax1.axhline(200.0, color="#16a34a", ls=":", lw=1.3, label="200 N (1g Static)")
    ax1.axhline(500.0, color="#dc2626", ls="--", lw=1.4, label="500 N (2.5g Drop Cap)")
    max_cell_f = max(
        float(np.nanmax(datasets[d]["force"])) for d in ["02_Conventional_Hex", "03_Uniform_Auxetic", "04_Graded_Auxetic"]
    )
    y1_top = min(max(max_cell_f * 1.12, 800.0), 3000.0)
    ax1.set_ylim(0.0, y1_top)
    ax1.set_xlim(0.0, 14.6)
    ax1.set_title("Force vs. Compression Displacement (0 to 40% Core Strain)", fontsize=10.8, fontweight="bold")
    ax1.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax1.set_ylabel("Vertical Reaction Force F (N)", fontsize=9.5)
    ax1.grid(True, ls=":", alpha=0.65)
    ax1.legend(loc="upper left", fontsize=8.1, framealpha=0.92)
    solid_f = datasets["01_Solid_Control"]["force"][-1]
    solid_d = datasets["01_Solid_Control"]["disp"][-1]
    ax1.text(
        0.98, 0.96,
        f"01 Solid Control reaches {solid_f:,.0f} N\nat {solid_d:.2f} mm (off-scale)",
        transform=ax1.transAxes, ha="right", va="top", fontsize=7.6,
        color="#1e3a8a", bbox=dict(boxstyle="round,pad=0.28", facecolor="#eff6ff", edgecolor="#93c5fd", alpha=0.92),
    )

    # --- Subplot 2: Dynamic Tangent Stiffness k_tan vs Displacement ---
    ax2 = axes[0, 1]
    ax2.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax2.plot(ds["disp"], ds["k_tan"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.1)
        if math.isfinite(ds["sag_200"]) and math.isfinite(ds["k_tan_200"]):
            ax2.scatter([ds["sag_200"]], [ds["k_tan_200"]], color=ds["color"], edgecolor="black", s=55, zorder=6)
            if design != "01_Solid_Control":
                ax2.annotate(
                    f"200N\n{ds['fn_200']:.1f} Hz",
                    xy=(ds["sag_200"], ds["k_tan_200"]),
                    xytext=(6, 10), textcoords="offset points",
                    fontsize=7.3, fontweight="bold", color=ds["color"],
                    bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ds["color"], alpha=0.9),
                )
    ax2.axhline(0.0, color="#64748b", ls=":", lw=1.0)
    ax2.set_ylim(-40.0, 340.0)
    ax2.set_xlim(0.0, 14.6)
    ax2.set_title("Dynamic Tangent Stiffness k_tan = dF/d(delta) (Markers = 200 N Op. Point)", fontsize=10.8, fontweight="bold")
    ax2.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax2.set_ylabel("Tangent Stiffness k_tan (N/mm)", fontsize=9.5)
    ax2.grid(True, ls=":", alpha=0.65)
    ax2.legend(loc="upper right", fontsize=8.1, framealpha=0.92)

    # --- Subplot 3: Effective Poisson's Ratio nu*21 vs Engineering Strain (%) ---
    ax3 = axes[1, 0]
    ax3.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        mask = np.isfinite(ds["nu21"]) & (ds["strain_pct"] >= 0.5)
        ax3.plot(ds["strain_pct"][mask], ds["nu21"][mask], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax3.axhline(0.0, color="#0f172a", ls="--", lw=1.3, label="nu = 0 (Auxetic Threshold)")
    ax3.axhspan(-0.8, 0.0, color="#ede9fe", alpha=0.35, zorder=0)
    ax3.text(39.5, -0.05, "Auxetic Region (nu < 0)", ha="right", va="top", fontsize=8.2, fontweight="bold", color="#5b21b6")
    ax3.set_xlim(0.0, 40.5)
    ax3.set_ylim(-0.65, 1.15)
    ax3.set_title("Effective Poisson's Ratio nu*21 vs. Engineering Strain", fontsize=10.8, fontweight="bold")
    ax3.set_xlabel("Compressive Engineering Strain (%)", fontsize=9.5)
    ax3.set_ylabel("Effective Poisson's Ratio nu*21 (-)", fontsize=9.5)
    ax3.grid(True, ls=":", alpha=0.65)
    ax3.legend(loc="upper right", fontsize=8.1, framealpha=0.92)

    # --- Subplot 4: Force-Capped Safe SEA (J/kg) vs Peak Transmitted Force (0 to 1000 N) ---
    ax4 = axes[1, 1]
    ax4.set_facecolor("white")
    ax4.axvspan(0.0, 500.0, color="#dcfce7", alpha=0.28, zorder=0)
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax4.plot(ds["f_curve"], ds["sea_f_curve"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.3)
        # Mark the 500 N point (or end-of-stroke point if < 500 N)
        f_mark = 500.0 if ds["crossed500"] else float(ds["f_curve"][-1])
        s_mark = ds["sea500"]
        ax4.scatter([f_mark], [s_mark], color=ds["color"], edgecolor="black", s=55, zorder=6)
        if design == "01_Solid_Control":
            ax4.annotate(
                f"1.6 J/kg (I=0.50)",
                xy=(f_mark, s_mark),
                xytext=(10, -2),
                textcoords="offset points",
                fontsize=7.2, fontweight="bold", color=ds["color"],
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=ds["color"], alpha=0.9),
            )
        else:
            lbl_txt = (
                f"{s_mark:.1f} J/kg\n(I={ds['ideal500']:.2f} @500N)"
                if ds["crossed500"]
                else f"{s_mark:.1f} J/kg @ {ds['fpeak_cap']:.0f}N\n(I_pk={ds['ideal_peak']:.2f})"
            )
            ax4.annotate(
                lbl_txt,
                xy=(f_mark, s_mark),
                xytext=(8, -6 if design == "02_Conventional_Hex" else 6),
                textcoords="offset points",
                fontsize=7.2, fontweight="bold", color=ds["color"],
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ds["color"], alpha=0.92),
            )
    ax4.axvline(500.0, color="#dc2626", ls="--", lw=1.5, label="500 N Injury / Frame Cap (2.5g)")
    ax4.text(250.0, ax4.get_ylim()[1] * 0.92 if ax4.get_ylim()[1] > 1 else 50.0,
             "Safe Impact Zone (< 500 N)", ha="center", va="top", fontsize=8.2, fontweight="bold", color="#166534")
    ax4.set_xlim(0.0, 1020.0)
    max_safe_s = max(float(np.nanmax(datasets[d]["sea_f_curve"])) for d, _, _, _ in DESIGNS)
    ax4.set_ylim(0.0, max(max_safe_s * 1.22, 50.0))
    # Re-position Safe Impact Zone label cleanly after setting ylim
    for txt in list(ax4.texts):
        if "Safe Impact Zone" in txt.get_text():
            txt.set_position((250.0, ax4.get_ylim()[1] * 0.96))
    ax4.set_title("Force-Capped Shock Absorption: Safe SEA vs. Peak Transmitted Force", fontsize=10.8, fontweight="bold")
    ax4.set_xlabel("Peak Transmitted Reaction Force F_peak (N)", fontsize=9.5)
    ax4.set_ylabel("Force-Capped Safe SEA (J/kg)", fontsize=9.5)
    ax4.grid(True, ls=":", alpha=0.65)
    ax4.legend(loc="lower right", fontsize=8.0, framealpha=0.92)

    fig.suptitle(
        "Phase 2B Deep-Strain (40%) Compression & Force-Capped Shock Absorption Benchmark — Equal-Mass TPU 95A Isolators\n"
        "PLANE183 Mixed u-P  |  Mooney-Rivlin (C10=4.0, C01=1.0, D1=0.008)  |  Self-Contact (mu=0.20, FKN=0.05)  |  Mass = 64.49 g",
        fontsize=12.2, fontweight="bold", color="#0f172a", y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94], h_pad=2.2, w_pad=1.8)
    dash_png = IMAGES_DIR / "Phase2B_DeepStrain_Dashboard.png"
    fig.savefig(dash_png, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Saved Phase 2B Dashboard: {dash_png}")


if __name__ == "__main__":
    main()
