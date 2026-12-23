"""
Phase 2 - Script 2: Python Post-Processing, Master Summary Table & 2x2 Comparison Dashboard
===========================================================================================
Reads phase2_solve/results/<design>_history.csv and <design>_meta.json for all 4 designs:
  - 01_Solid_Control
  - 02_Conventional_Hex
  - 03_Uniform_Auxetic
  - 04_Graded_Auxetic

Outputs:
  - phase2_solve/results/phase2_summary.csv
  - phase2_solve/images/Phase2_Comparison_Dashboard.png (2x2 publication-quality figure)
  - Formatted Master Summary Table printed to stdout
"""

from __future__ import annotations
import os

import csv
import json
import math
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


WORK_DIR = Path(os.environ.get("WHEELCHAIR_WORK_DIR", str(Path(__file__).resolve().parents[1])))
RESULTS_DIR = WORK_DIR / "phase2_solve" / "results"
IMAGES_DIR = WORK_DIR / "phase2_solve" / "images"

FOOTPRINT_AREA_MM2 = 3600.0   # 60 mm x 60 mm common mount footprint
CORE_HEIGHT_MM = 36.0         # Active core height
MOUNT_MASS_KG = 0.06449       # Actual mount mass (53,300 mm^3 * 1210 kg/m^3 = 64.493 g)
SUSPENDED_MASS_KG = 20.75     # Per-mount suspended rider+chair mass for fn at 200 N (~1g)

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
    """Compute smooth dF/d(delta) in N/mm using non-uniform central differences."""
    # Deduplicate any repeated displacement points
    _, unique_idx = np.unique(disp, return_index=True)
    d = disp[unique_idx]
    f = force[unique_idx]
    k_tan = np.gradient(f, d)
    # Map back onto original disp array
    return np.interp(disp, d, k_tan)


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
        # Compressive Eng_Strain is stored positive (+Disp_Y/36), so signed axial strain
        # eps_22 = -Eng_Strain -> nu_21 = -eps_lat / eps_22 = +Lat_Strain / Eng_Strain
        # (inward contraction gives Lat_Strain < 0 and nu_21 < 0 for auxetics).
        with np.errstate(divide="ignore", invalid="ignore"):
            nu21 = np.where(strain > 1e-8, lat_strain / strain, np.nan)

        # Keep CSV column Eff_Poisson_nu21 consistent with signed compression convention
        with hist_path.open("r", encoding="utf-8") as fp_in:
            reader_in = csv.DictReader(fp_in)
            orig_fields = list(reader_in.fieldnames or [])
            orig_rows = list(reader_in)
        for row_i, row_dict in enumerate(orig_rows):
            if np.isfinite(nu21[row_i]):
                row_dict["Eff_Poisson_nu21"] = f"{nu21[row_i]:.6f}"
            else:
                row_dict["Eff_Poisson_nu21"] = ""
        with hist_path.open("w", newline="", encoding="utf-8") as fp_out:
            w_out = csv.DictWriter(fp_out, fieldnames=orig_fields)
            w_out.writeheader()
            w_out.writerows(orig_rows)

        eq_strain = data["Max_Eq_Elastic_Strain"]
        work_mJ = data["Total_Strain_Energy_mJ"]

        # SEA in J/kg: work_mJ * 1e-3 J / MOUNT_MASS_KG
        sea_J_kg = (work_mJ * 1e-3) / MOUNT_MASS_KG
        k_tan = compute_tangent_stiffness(disp, force)

        # Initial stiffness k0 from small-strain linear regime (first non-zero point <= 2% strain, or 1st substep)
        small_idx = np.where((strain > 1e-5) & (strain <= 0.025))[0]
        if len(small_idx) >= 2:
            # Linear least-squares through origin on initial small-strain points
            d_s = disp[small_idx]
            f_s = force[small_idx]
            k0 = float(np.dot(d_s, f_s) / np.dot(d_s, d_s))
        else:
            idx1 = int(np.where(disp > 1e-6)[0][0])
            k0 = float(force[idx1] / disp[idx1])

        # Effective compressive modulus E2 = (F/A_footprint) / (delta/H_core) = k0 * H_core / A_footprint
        e2_mpa = k0 * CORE_HEIGHT_MM / FOOTPRINT_AREA_MM2

        # Operating point at 200 N (1g static load)
        sag_200 = first_crossing_x(disp, force, 200.0)
        k_tan_200 = interp_at_x(disp, k_tan, sag_200) if math.isfinite(sag_200) else float("nan")
        # Natural frequency fn = (1 / 2*pi) * sqrt(k_tan [N/m] / m [kg])
        if math.isfinite(k_tan_200) and k_tan_200 > 0.0:
            fn_200 = (1.0 / (2.0 * math.pi)) * math.sqrt((k_tan_200 * 1000.0) / SUSPENDED_MASS_KG)
        else:
            fn_200 = float("nan")

        converged_strain_pct = float(strain_pct[-1])
        force_40 = interp_at_x(strain_pct, force, 40.0)
        if not math.isfinite(force_40):
            force_40 = float(force[-1])

        nu_10 = interp_at_x(strain_pct, nu21, 10.0)
        nu_20 = interp_at_x(strain_pct, nu21, 20.0)
        sea_35 = interp_at_x(strain_pct, sea_J_kg, 35.0)
        sea_max = float(sea_J_kg[-1])
        max_local_strain_40 = float(eq_strain[-1])

        stab_flag = "Yes (%.3f%%)" % meta.get("Max_Stab_Ratio_pct", 0.0) if meta.get("Stabilized", False) else "No"

        summary_rows.append({
            "Design": design,
            "Converged_Strain_pct": round(converged_strain_pct, 2),
            "Initial_k0_N_mm": round(k0, 2),
            "Initial_E2_MPa": round(e2_mpa, 4),
            "Sag_at_200N_mm": round(sag_200, 3) if math.isfinite(sag_200) else float("nan"),
            "k_tan_at_200N_N_mm": round(k_tan_200, 2) if math.isfinite(k_tan_200) else float("nan"),
            "fn_at_200N_Hz": round(fn_200, 2) if math.isfinite(fn_200) else float("nan"),
            "Force_at_40pct_N": round(force_40, 2),
            "nu21_at_10pct": round(nu_10, 4) if math.isfinite(nu_10) else float("nan"),
            "nu21_at_20pct": round(nu_20, 4) if math.isfinite(nu_20) else float("nan"),
            "SEA_at_35pct_J_kg": round(sea_35, 2) if math.isfinite(sea_35) else float("nan"),
            "SEA_at_MaxConv_J_kg": round(sea_max, 2),
            "Max_Local_Strain_40pct": round(max_local_strain_40, 4),
            "Stabilized": stab_flag,
        })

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
        }

    # Save phase2_summary.csv
    summary_csv = RESULTS_DIR / "phase2_summary.csv"
    fieldnames = [
        "Design", "Converged_Strain_pct", "Initial_k0_N_mm", "Initial_E2_MPa",
        "Sag_at_200N_mm", "k_tan_at_200N_N_mm", "fn_at_200N_Hz",
        "Force_at_40pct_N", "nu21_at_10pct", "nu21_at_20pct",
        "SEA_at_35pct_J_kg", "SEA_at_MaxConv_J_kg", "Max_Local_Strain_40pct", "Stabilized",
    ]
    with summary_csv.open("w", newline="", encoding="utf-8") as fp:
        writer = csv.DictWriter(fp, fieldnames=fieldnames)
        writer.writeheader()
        for r in summary_rows:
            writer.writerow(r)

    # Print formatted Master Summary Table to stdout
    print("=" * 184)
    print("PHASE 2 MASTER SUMMARY TABLE — 2D PLANE STRAIN HYPERELASTIC TPU 95A COMPRESSION (0 -> 40% TARGET STRAIN, m = 20.75 kg/mount)")
    print("=" * 184)
    hdr = (
        f"{'Design':<20} | {'Conv%':>6} | {'k0(N/mm)':>9} | {'E2(MPa)':>8} | "
        f"{'Sag@200':>8} | {'ktan@200':>9} | {'fn@200Hz':>8} | {'F_end(N)':>9} | "
        f"{'nu@10%':>7} | {'nu@20%':>7} | {'SEA@35%':>8} | {'SEA_end':>8} | {'MaxEps':>7} | {'Stabilized?'}"
    )
    print(hdr)
    print("-" * len(hdr))
    for r in summary_rows:
        print(
            f"{r['Design']:<20} | {r['Converged_Strain_pct']:>6.2f} | {r['Initial_k0_N_mm']:>9.2f} | "
            f"{r['Initial_E2_MPa']:>8.4f} | {r['Sag_at_200N_mm']:>8.3f} | {r['k_tan_at_200N_N_mm']:>9.2f} | "
            f"{r['fn_at_200N_Hz']:>8.2f} | {r['Force_at_40pct_N']:>9.2f} | {r['nu21_at_10pct']:>+7.4f} | "
            f"{r['nu21_at_20pct']:>+7.4f} | {r['SEA_at_35pct_J_kg']:>8.2f} | {r['SEA_at_MaxConv_J_kg']:>8.2f} | "
            f"{r['Max_Local_Strain_40pct']:>7.4f} | {r['Stabilized']}"
        )
    print("=" * 184)
    print(f"Saved summary CSV: {summary_csv}")

    # Generate Publication-Quality 2x2 Comparison Dashboard
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.0), dpi=300)
    fig.patch.set_facecolor("#f8fafc")

    # --- Subplot 1: Force (N) vs Compression Displacement (mm) ---
    ax1 = axes[0, 0]
    ax1.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax1.plot(ds["disp"], ds["force"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax1.axhline(200.0, color="#16a34a", ls=":", lw=1.3, label="200 N (1g Static)")
    ax1.axhline(500.0, color="#dc2626", ls="--", lw=1.3, label="500 N (2.5g Drop)")
    # Use log/capped inset or smart y-limit? Plot cellular detail cleanly if solid is huge
    max_cell_f = max(
        datasets[d]["force"][-1] for d in ["02_Conventional_Hex", "03_Uniform_Auxetic", "04_Graded_Auxetic"]
    )
    ax1.set_ylim(0.0, max(max_cell_f * 1.20, 700.0))
    ax1.set_xlim(0.0, 14.6)
    ax1.set_title("Force vs. Compression Displacement (Zoomed to Isolator Operating Regime)", fontsize=10.8, fontweight="bold")
    ax1.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax1.set_ylabel("Vertical Reaction Force F (N)", fontsize=9.5)
    ax1.grid(True, ls=":", alpha=0.65)
    ax1.legend(loc="upper left", fontsize=8.2, framealpha=0.92)
    # Note Solid Control peak force if clipped by y-axis
    solid_f40 = datasets["01_Solid_Control"]["force"][-1]
    solid_dmax = datasets["01_Solid_Control"]["disp"][-1]
    solid_smax = datasets["01_Solid_Control"]["strain_pct"][-1]
    if solid_f40 > ax1.get_ylim()[1]:
        ax1.text(
            0.98, 0.96,
            f"Note: 01 Solid Control reaches\n{solid_f40:,.0f} N at {solid_dmax:.2f} mm ({solid_smax:.1f}%, off-scale)",
            transform=ax1.transAxes, ha="right", va="top", fontsize=7.8,
            color="#1e3a8a", bbox=dict(boxstyle="round,pad=0.3", facecolor="#eff6ff", edgecolor="#93c5fd", alpha=0.92)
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
                    bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=ds["color"], alpha=0.88),
                )
    ax2.axhline(0.0, color="#64748b", ls=":", lw=1.0)
    max_cell_k = max(
        np.nanmax(datasets[d]["k_tan"]) for d in ["02_Conventional_Hex", "03_Uniform_Auxetic", "04_Graded_Auxetic"]
    )
    ax2.set_ylim(-35.0, max(max_cell_k * 1.18, 320.0))
    ax2.set_xlim(0.0, 14.6)
    ax2.set_title("Dynamic Tangent Stiffness k_tan = dF/d(delta) (Markers = 200 N Static Op. Point)", fontsize=10.8, fontweight="bold")
    ax2.set_xlabel("Compression Displacement delta (mm)", fontsize=9.5)
    ax2.set_ylabel("Tangent Stiffness k_tan (N/mm)", fontsize=9.5)
    ax2.grid(True, ls=":", alpha=0.65)
    ax2.legend(loc="upper right", fontsize=8.2, framealpha=0.92)

    # --- Subplot 3: Effective Poisson's Ratio nu*21 vs Engineering Strain (%) ---
    ax3 = axes[1, 0]
    ax3.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        mask = np.isfinite(ds["nu21"]) & (ds["strain_pct"] >= 0.5)
        ax3.plot(ds["strain_pct"][mask], ds["nu21"][mask], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax3.axhline(0.0, color="#0f172a", ls="--", lw=1.3, label="nu = 0 (Auxetic Threshold)")
    ax3.axhspan(-0.8, 0.0, color="#ede9fe", alpha=0.35, zorder=0)
    ax3.text(39.5, -0.06, "Auxetic Region (nu < 0)", ha="right", va="top", fontsize=8.2, fontweight="bold", color="#5b21b6")
    ax3.set_xlim(0.0, 40.5)
    ax3.set_ylim(-0.65, 1.15)
    ax3.set_title("Effective Poisson's Ratio nu*21 vs. Engineering Strain", fontsize=10.8, fontweight="bold")
    ax3.set_xlabel("Compressive Engineering Strain (%)", fontsize=9.5)
    ax3.set_ylabel("Effective Poisson's Ratio nu*21 (-)", fontsize=9.5)
    ax3.grid(True, ls=":", alpha=0.65)
    ax3.legend(loc="upper right", fontsize=8.2, framealpha=0.92)

    # --- Subplot 4: Specific Energy Absorption SEA (J/kg) vs Engineering Strain (%) ---
    ax4 = axes[1, 1]
    ax4.set_facecolor("white")
    for design, _, _, _ in DESIGNS:
        ds = datasets[design]
        ax4.plot(ds["strain_pct"], ds["sea_J_kg"], label=ds["label"], color=ds["color"], linestyle=ds["ls"], lw=2.2)
    ax4.axvline(35.0, color="#64748b", ls=":", lw=1.2, label="35% Reference Strain")
    max_cell_sea = max(
        datasets[d]["sea_J_kg"][-1] for d in ["02_Conventional_Hex", "03_Uniform_Auxetic", "04_Graded_Auxetic"]
    )
    ax4.set_ylim(0.0, max(max_cell_sea * 1.25, 100.0))
    ax4.set_xlim(0.0, 40.5)
    ax4.set_title(f"Specific Energy Absorption SEA (Normalized by Mount Mass = {MOUNT_MASS_KG:.5f} kg)", fontsize=10.8, fontweight="bold")
    ax4.set_xlabel("Compressive Engineering Strain (%)", fontsize=9.5)
    ax4.set_ylabel("Specific Energy Absorption SEA (J/kg)", fontsize=9.5)
    ax4.grid(True, ls=":", alpha=0.65)
    ax4.legend(loc="upper left", fontsize=8.2, framealpha=0.92)
    solid_sea = datasets["01_Solid_Control"]["sea_J_kg"][-1]
    if solid_sea > ax4.get_ylim()[1]:
        ax4.text(
            0.98, 0.96,
            f"Note: 01 Solid Control reaches\n{solid_sea:,.1f} J/kg at {solid_smax:.1f}% strain (off-scale)",
            transform=ax4.transAxes, ha="right", va="top", fontsize=7.8,
            color="#1e3a8a", bbox=dict(boxstyle="round,pad=0.3", facecolor="#eff6ff", edgecolor="#93c5fd", alpha=0.92)
        )

    fig.suptitle(
        "Phase 2 Nonlinear 2D Plane Strain Compression Benchmark — Equal-Mass TPU 95A Isolators (0 to 40% Strain)\n"
        "Mooney-Rivlin (C10=4.0 MPa, C01=1.0 MPa, D1=0.008 MPa^-1)  |  Frictional Self-Contact (mu=0.20)  |  Mass = 64.49 g",
        fontsize=12.4, fontweight="bold", color="#0f172a", y=0.985,
    )
    plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.94], h_pad=2.2, w_pad=1.8)
    dash_png = IMAGES_DIR / "Phase2_Comparison_Dashboard.png"
    fig.savefig(dash_png, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(f"Saved 2x2 Comparison Dashboard: {dash_png}")


if __name__ == "__main__":
    main()
