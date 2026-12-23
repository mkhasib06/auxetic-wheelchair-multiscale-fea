# Auxetic-Isolated Athletic Wheelchair Chassis (Multiscale FEA)

Parametric CAD generation, 2D nonlinear hyperelastic finite-element optimization, energy-conserving `COMBIN39` surrogate modeling, and 3D Craig-Bampton Component Mode Synthesis (CMS) coupled shock dynamics for an equal-mass TPU 95A auxetic seat-rail isolator mounted to a 3.133 kg Aluminum 6061-T6 competition wheelchair chassis. Under a 3.0g, 12 ms half-sine court-threshold impact, the graded auxetic mount (`04b_Gentle_Graded`) reduces peak seat acceleration by 83.0% and peak dynamic frame Von Mises stress by 67.3% (FOS 19.1) while holding transmitted mount force strictly below the 500 N spinal safety cap.

**Full Visual Case Study:** [Read the Portfolio Case Study on Notion](https://mkhasib26.notion.site/Auxetic-Isolated-Athletic-Wheelchair-Chassis-43f8e08b6632813ca15af99910ab7c84) | [MK Hasib Portfolio Home](https://mkhasib26.notion.site/mkhasib-mechanical-engineering-portfolio)

![Phase 3B Coupled System Performance Dashboard](docs/figures/09_Phase3B_System_Performance_Dashboard.png)

<p align="center">
  <img src="docs/figures/03_Phase2D_Graded_Optimization.png" width="56%" alt="Phase 2D Equal-Mass Lattice Optimization" />
  <img src="docs/figures/07_Frame_Isometric_Thumbnail.png" width="40%" alt="Parametric Al 6061-T6 Wheelchair Frame Isometric CAD" />
</p>

## Verified Performance Summary (`data/phase3b_transient_summary.csv` & `data/phase2d_5design_comparison.csv`)

| Mount Configuration | Peak Seat Accel (3.0g / 12 ms) | Peak Mount Force (Cap <= 500 N) | Peak Stroke (mm) | Peak Frame Stress (87,967-Node Expansion) | Dynamic FOS | Safe SEA at 500 N (J/kg) |
| --- | --- | --- | --- | --- | --- | --- |
| `00_Rigid_Mount` | 4.44g (baseline) | 1,098 N | 0.00 | 44.2 MPa | 6.24 | N/A |
| `01_Solid_Control` | 3.74g (-15.7%) | 952 N (exceeds cap) | 0.65 | 38.4 MPa (-13.1%) | 7.19 | 1.58 |
| `02_Conventional_Hex` | 2.13g (-52.0%) | 572 N (exceeds cap) | 2.41 | 23.8 MPa (-46.1%) | 11.6 | 9.09 |
| `03_Uniform_Auxetic` | 0.74g (-83.5%) | 336.4 N (PASS) | 14.1 | 14.3 MPa (-67.7%) | 19.3 | 49.51 |
| `04b_Gentle_Graded` | **0.76g (-83.0%)** | **344.6 N (PASS)** | **8.82** | **14.5 MPa (-67.3%)** | **19.1** | **38.62** |

*All isolator lattices share identical 64.49 g TPU 95A mass (38,900 mm³ core volume, +0.0021% max volume error) inside a 60 × 40 × 60 mm envelope. `04_Graded_Auxetic` (0.85/1.00/1.15 grading) triggered incipient snap-through at 200.2 N near the 196.2 N (1g) static seated preload and was replaced by `04b_Gentle_Graded` (0.93/1.00/1.07 grading, first peak 256.0 N).*

## Repository Structure

```text
auxetic-wheelchair-multiscale-fea/
|-- cad/                # CadQuery parametric equal-mass lattices and tubular Al 6061-T6 chassis
|-- fea_phase2/         # Ansys Mechanical 2D plane-strain hyperelastic (PLANE182/183) setup & solve
|-- chassis_phase3/     # Phase 3A SOLID187 convergence & Phase 3B Craig-Bampton CMS MAPDL pipeline
|-- postprocess/        # Brent-solved COMBIN39 energy matching, dashboards, and convergence plots
|-- data/               # Verified summary CSVs (mesh QA, element check, Phase 2C/2D, Phase 3A/3B)
`-- docs/figures/       # Curated portfolio figures referenced in this README
```

## Dependencies & How to Run

1. **Python / Post-Processing & CAD (`cad/`, `postprocess/`):**
   - Python 3.10+ with `numpy`, `scipy`, `matplotlib`, and `cadquery` (OpenCASCADE kernel).
   - Set `WHEELCHAIR_WORK_DIR` to your local simulation output root (defaults to the repository root if omitted).
   - Example: `python cad/generate_phase1b_models.py` or `python cad/build_wheelchair_frame.py`.
2. **Ansys 26.1 / 2026 R1 Student (`fea_phase2/`, `chassis_phase3/`):**
   - `fea_phase2/setup_and_solve_*.py` and `chassis_phase3/phase3a_mech_qualify.py` run via Ansys Mechanical ACT IronPython scripting.
   - `chassis_phase3/run_phase3b_mapdl.py` executes the Craig-Bampton `MATRIX50` condensation, coupled `COMBIN39`/`COMBIN14`/`MPC184`/`MASS21` transient and harmonic solves, and full-3D `SOLID187` expansion pass (`EXPASS,ON`) in Ansys MAPDL 26.1.
   - Large binary solver files (`.rst`, `.db`, `.wbpj`, `.step`) are intentionally excluded by `.gitignore`; all verified numeric tables are committed in `data/`.
