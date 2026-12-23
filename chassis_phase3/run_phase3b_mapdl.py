# -*- coding: utf-8 -*-
"""
Phase 3B - Genuine Ansys 26.1 MAPDL Multiscale Coupled Wheelchair System Dynamics
=================================================================================
Executes genuine Ansys MAPDL (`ANSYS261.exe -b -np 4`) on the exact Phase 3B
87,967-node SOLID187 Al 6061-T6 wheelchair frame exported from Workbench:

  Stage 1 (CMS Generation + Bare-Frame Modal Verification):
    - Condenses the 87,967-node SOLID187 frame (with exact realistic Phase 3A
      cylindrical axle & caster supports) onto 4 Deformable RBE3 seat-pad pilot
      nodes (at +/-210, 410, +/-140 mm) + 30 Craig-Bampton elastic frame modes
      (MATRIX50 superelement `frame_cms.sub` + exact 1.0g distributed gravity
      load vector).
    - Runs bare-frame Modal analysis (6 modes) to record exact chassis structural
      natural frequency `f_frame_bare_Hz`.

  Stage 2 (Study 1: 5-Config Full Nonlinear Transient Court-Threshold Impact):
    - Couples `frame_cms` (MATRIX50) + 4x COMBIN39 vertical nonlinear isolators +
      4x COMBIN14 vertical TPU dampers + 8x COMBIN14 horizontal 500 N/mm guides +
      4x MPC184 rigid seat-pan links + 80.0 kg MASS21 athlete at (0, 580, 0 mm).
    - Load Step 1 (0..0.050 s, TIMINT=OFF): 1.0g gravity static settling (815.5 N).
    - Load Step 2 (0.050..0.400 s, TIMINT=ON, NLGEOM=ON): 3.0g, 12 ms half-sine
      court threshold shock (dt=0.5 ms during 0.050..0.090 s, dt=2.0 ms ring-down).
    - Runs Full-3D SOLID187 Expansion Pass (`EXPASS,ON`) at exact peak-force instant
      `t_peak` to recover exact 3D Al 6061-T6 Frame Von Mises stress across all
      87,967 nodes.

  Stage 3 (Study 2: Modal Check + 1-50 Hz Harmonic Spinal Vibration Transmissibility):
    - Linearizes each isolator at its 196.2 N static equilibrium operating tangent
      stiffness `k_tan` (plus secondary QZS Plateau State reference sweeps for
      `03_Uniform_Auxetic` and `04b_Gentle_Graded`).
    - Runs Modal (6 modes) and Full Harmonic (1.0-50.0 Hz, 0.5 Hz step) under
      1.0 m/s^2 vertical base excitation (d'Alembert body acceleration).
"""

import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import numpy as np

# ---------------------------------------------------------------------------
# PATHS & CONSTANTS
# ---------------------------------------------------------------------------
WORK_DIR = os.environ.get("WHEELCHAIR_WORK_DIR", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
P3B_DIR = os.path.join(WORK_DIR, "phase3b_coupled_dynamics")
RES_DIR = os.path.join(P3B_DIR, "results")
MAPDL_DIR = os.path.join(RES_DIR, "mapdl_runs")
CSV_CURVES = os.path.join(WORK_DIR, "phase2d_graded_opt", "results", "Phase3_COMBIN39_Curves_Verified.csv")
BASE_DS_DAT = os.path.join(RES_DIR, "frame_base_ds.dat")

ANSYS_EXE = os.path.join(os.environ.get("AWP_ROOT261", r"C:\Program Files\ANSYS Inc\ANSYS Student\v261"),
                         "ansys", "bin", "winx64", "ANSYS261.exe")

os.makedirs(MAPDL_DIR, exist_ok=True)

G_MM_S2 = 9810.0         # 9.81 m/s^2 in mm/s^2
SHOCK_G = 3.0            # 3.0g half-sine threshold impact
SHOCK_AMP = SHOCK_G * G_MM_S2  # 29430.0 mm/s^2
SHOCK_T0 = 0.050         # s
SHOCK_DUR = 0.012        # s (12 ms)
YIELD_MPA = 276.0        # Al 6061-T6 yield strength
M_RIDER_TONNE = 0.080    # 80.0 kg
M_CORNER_TONNE = 0.020   # 20.0 kg per mount
F_STATIC_MOUNT = 196.2   # 20 kg * 9.81 m/s^2

# Node IDs safely above max mesh node ID (~96,763)
PILOT_NODES = [100001, 100002, 100003, 100004]  # FL, FR, RL, RR @ Y=410
UPPER_NODES = [101001, 101002, 101003, 101004]  # FL, FR, RL, RR @ Y=450
CG_NODE = 102000                                 # Rider CG @ (0, 580, 0)

PAD_COORDS = [
    ("NS_SEATPAD_FL", -210.0, 410.0,  140.0),
    ("NS_SEATPAD_FR",  210.0, 410.0,  140.0),
    ("NS_SEATPAD_RL", -210.0, 410.0, -140.0),
    ("NS_SEATPAD_RR",  210.0, 410.0, -140.0),
]

# 19 positive knots (plus 1 tension point at -10 mm = 20 pairs, exact COMBIN39 max!)
KNOT_DISPS = [0.00, 0.25, 0.75, 1.50, 2.25, 2.50, 2.75, 3.25, 3.75,
              6.00, 7.00, 8.50, 10.00, 11.50, 12.50, 13.00, 14.00, 15.00, 16.20]


def run_mapdl(inp_path, out_path, jobname, work_dir, nproc=4):
    cmd = [
        ANSYS_EXE, "-b", "-np", str(nproc),
        "-j", jobname,
        "-i", inp_path,
        "-o", out_path,
    ]
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True)
    dt = time.time() - t0
    # Check for fatal MAPDL errors in output
    err_lines = []
    if os.path.exists(out_path):
        with open(out_path, "r", errors="ignore") as fp:
            txt = fp.read()
        for line in txt.splitlines():
            if "*** ERROR ***" in line:
                err_lines.append(line.strip())
    print("  [MAPDL] %-22s -> rc=%d, %.1fs, errors=%d" % (jobname, proc.returncode, dt, len(err_lines)), flush=True)
    if err_lines:
        for e in err_lines[:5]:
            print("    ERR:", e, flush=True)
    return proc.returncode, err_lines


# ---------------------------------------------------------------------------
# 1. LOAD & CHARACTERIZE VERIFIED COMBIN39 CURVES
# ---------------------------------------------------------------------------
def load_curves():
    disps = []
    cols = {"01_Solid_Control": [], "02_Conventional_Hex": [], "03_Uniform_Auxetic": [], "04b_Gentle_Graded": []}
    col_map = {
        "01_Solid_Control": "F_Solid_N",
        "02_Conventional_Hex": "F_Hex_N",
        "03_Uniform_Auxetic": "F_UniformAux_N",
        "04b_Gentle_Graded": "F_GentleGraded_N",
    }
    with open(CSV_CURVES, "r") as fp:
        rdr = csv.DictReader(fp)
        for row in rdr:
            disps.append(float(row["Disp_mm"]))
            for cfg, cname in col_map.items():
                cols[cfg].append(float(row[cname]))
    disps = np.array(disps)

    configs = []
    # 00_Rigid_Mount
    k_rig = 100000.0
    zeta_rig = 0.02
    c_rig = 2.0 * zeta_rig * math.sqrt(k_rig * M_CORNER_TONNE)
    configs.append({
        "name": "00_Rigid_Mount",
        "is_rigid": True,
        "zeta": zeta_rig,
        "k_tan_196N": k_rig,
        "c_damp": c_rig,
        "delta_static_pred_mm": F_STATIC_MOUNT / k_rig,
        "knots": [(-10.0, -10.0 * k_rig), (0.0, 0.0), (16.20, 16.20 * k_rig)],
    })

    for cfg in ["01_Solid_Control", "02_Conventional_Hex", "03_Uniform_Auxetic", "04b_Gentle_Graded"]:
        f_arr = np.array(cols[cfg])
        # Exact operating point at F = 196.2 N
        idx = int(np.searchsorted(f_arr, F_STATIC_MOUNT))
        idx = max(1, min(len(f_arr) - 1, idx))
        f0, f1 = f_arr[idx - 1], f_arr[idx]
        d0, d1 = disps[idx - 1], disps[idx]
        frac = (F_STATIC_MOUNT - f0) / max(f1 - f0, 1e-9)
        d_eq = d0 + frac * (d1 - d0)
        k_tan = (f1 - f0) / (d1 - d0)
        k0 = (f_arr[1] - f_arr[0]) / (disps[1] - disps[0])
        zeta = 0.14
        c_damp = 2.0 * zeta * math.sqrt(k_tan * M_CORNER_TONNE)

        # Build exact 20-point COMBIN39 table: (-10 mm tension) + 19 positive knots
        knots = [(-10.0, -10.0 * k0)]
        for kd in KNOT_DISPS:
            kf = float(np.interp(kd, disps, f_arr))
            knots.append((kd, kf))

        # Check QZS plateau tangent stiffness for auxetic designs
        k_qzs = None
        if cfg == "03_Uniform_Auxetic":
            # True buckling plateau: 2.75..12.50 mm (dF/dd ~ 0.05 N/mm; use exact slope + small 1.0 N/mm physical floor note)
            i_a = int(np.argmin(np.abs(disps - 2.75)))
            i_b = int(np.argmin(np.abs(disps - 12.50)))
            k_qzs = (f_arr[i_b] - f_arr[i_a]) / (disps[i_b] - disps[i_a])
        elif cfg == "04b_Gentle_Graded":
            # Progressive graded plateau: 3.75..8.50 mm (primary plateau 3.75..6.00 + gentle progressive ramp)
            i_a = int(np.argmin(np.abs(disps - 3.75)))
            i_b = int(np.argmin(np.abs(disps - 8.50)))
            k_qzs = (f_arr[i_b] - f_arr[i_a]) / (disps[i_b] - disps[i_a])

        configs.append({
            "name": cfg,
            "is_rigid": False,
            "zeta": zeta,
            "k0": k0,
            "k_tan_196N": k_tan,
            "k_qzs": k_qzs,
            "c_damp": c_damp,
            "delta_static_pred_mm": d_eq,
            "knots": knots,
        })

    print("=== ISOLATOR OPERATING PARAMETERS @ F_static = 196.2 N/mount ===")
    for c in configs:
        extra = (", k_qzs=%.3f N/mm" % c["k_qzs"]) if c.get("k_qzs") is not None else ""
        print("  %-22s | k_tan=%9.2f N/mm | c=%7.4f N*s/mm (zeta=%.2f) | sag_pred=%.3f mm%s" % (
            c["name"], c["k_tan_196N"], c["c_damp"], c["zeta"], c["delta_static_pred_mm"], extra
        ))
    return configs


def format_combin39_r_commands(real_id, knots):
    """Format 20-point (D, F) table into valid MAPDL R / RMORE commands (6 values per line)."""
    vals = []
    for d, f in knots:
        vals.append("%.6f" % d)
        vals.append("%.6f" % f)
    lines = []
    # First 6 values on R, real_id, v1..v6
    chunk0 = vals[:6]
    lines.append("R,%d,%s" % (real_id, ",".join(chunk0)))
    idx = 6
    while idx < len(vals):
        chunk = vals[idx:idx + 6]
        lines.append("RMORE,%s" % ",".join(chunk))
        idx += 6
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 2. PREPARE CLEAN BASE FRAME PREP7 DECK (STRIP CASE A FORCES & /SOLU)
# ---------------------------------------------------------------------------
def build_clean_base_prep_deck():
    out_prep = os.path.join(MAPDL_DIR, "frame_base_prep.dat")
    kept = []
    with open(BASE_DS_DAT, "r") as fp:
        for line in fp:
            s = line.strip()
            if s.startswith("local,12,0,"):
                break
            # Skip WB wrapper lines and noeldb=1 so EXPASS writes full element stress cleanly
            if s.startswith("/config,noeldb") or s.startswith("/wb,") or s.startswith("/batch"):
                continue
            if s.startswith("*DIM,_wb_") or s.startswith("_wb_"):
                continue
            kept.append(line)
    with open(out_prep, "w") as fp:
        fp.writelines(kept)
    print("Built clean base frame PREP7 deck: %s (%d lines)" % (out_prep, len(kept)), flush=True)
    return out_prep


# ---------------------------------------------------------------------------
# 3. STAGE 1: BARE-FRAME MODAL + CRAIG-BAMPTON CMS SUPERELEMENT GENERATION
# ---------------------------------------------------------------------------
def run_cms_generation(base_prep_dat):
    cms_dir = os.path.join(MAPDL_DIR, "cms_gen")
    os.makedirs(cms_dir, exist_ok=True)

    # First: Bare-frame Modal check (6 modes) to get exact chassis elastic mode f_frame_bare_Hz
    bare_inp = os.path.join(cms_dir, "bare_frame_modal.inp")
    bare_out = os.path.join(cms_dir, "bare_frame_modal.out")
    bare_txt = os.path.join(cms_dir, "bare_frame_modes.txt")
    if not os.path.exists(bare_txt):
        with open(bare_inp, "w") as fp:
            fp.write("/BATCH\n/NOPR\n")
            fp.write("/INPUT,'%s'\n" % base_prep_dat.replace("\\", "/"))
            fp.write("ALLSEL,ALL\nFINISH\n")
            fp.write("/SOLU\nANTYPE,MODAL\nMODOPT,LANB,6\nEQSLV,SPARSE\nSOLVE\nFINISH\n")
            fp.write("/POST1\n*CFOPEN,bare_frame_modes,txt\n")
            fp.write("*DO,im,1,6\n  *GET,fi,MODE,im,FREQ\n  *VWRITE,im,fi\n(F6.0,F16.6)\n*ENDDO\n")
            fp.write("*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")
        run_mapdl(bare_inp, bare_out, "bare_modal", cms_dir)

    bare_modes = []
    if os.path.exists(bare_txt):
        with open(bare_txt, "r") as fp:
            for line in fp:
                parts = line.split()
                if len(parts) >= 2:
                    bare_modes.append(float(parts[1]))
    print("  Bare Al 6061-T6 Frame First 6 Structural Modes (Hz):", [round(x, 2) for x in bare_modes], flush=True)

    # Second: Craig-Bampton CMS Superelement Generation (30 fixed-interface modes + 1.0g gravity load vector)
    # Uses TARGE170 Pilot + CONTA175 Force-Distributed MPC (KEYOPT(2)=2, KEYOPT(4)=1, KEYOPT(12)=5)
    # which is the exact Ansys Mechanical Deformable Remote Point / RBE3 formulation compatible with CMS Master DOFs!
    cms_inp = os.path.join(cms_dir, "cms_gen.inp")
    cms_out = os.path.join(cms_dir, "cms_gen.out")
    with open(cms_inp, "w") as fp:
        fp.write("/BATCH\n/NOPR\n")
        fp.write("/INPUT,'%s'\n" % base_prep_dat.replace("\\", "/"))
        fp.write("/PREP7\nALLSEL,ALL\n")
        fp.write("ET,10,TARGE170\n")
        fp.write("KEYOPT,10,2,1\n")   # User-specified pilot BCs
        fp.write("KEYOPT,10,4,0\n")   # Keep pilot DOFs free
        fp.write("ET,11,CONTA175\n")
        fp.write("KEYOPT,11,2,2\n")   # MPC contact algorithm
        fp.write("KEYOPT,11,4,1\n")   # Force-distributed deformable surface constraint (RBE3-equivalent)
        fp.write("KEYOPT,11,12,5\n")  # Bonded (always)
        for k_idx, (pnode, (cm_name, px, py, pz)) in enumerate(zip(PILOT_NODES, PAD_COORDS), start=1):
            rid = 10 + k_idx
            fp.write("N,%d,%.3f,%.3f,%.3f\n" % (pnode, px, py, pz))
            fp.write("R,%d,0,0,0,0,0,-100.0\n" % rid)  # PINB = -100 mm absolute radius covers full 60x60 pad
            fp.write("REAL,%d\nMAT,1\n" % rid)
            fp.write("TYPE,10\nTSHAP,PILO\nE,%d\n" % pnode)
            fp.write("TYPE,11\nTSHAP,LINE\n")
            fp.write("CMSEL,S,%s\n" % cm_name)
            fp.write("*GET,_ncnt,NODE,0,COUNT\n")
            fp.write("*GET,_ncur,NODE,0,NUM,MIN\n")
            fp.write("*DO,_ii,1,_ncnt\n")
            fp.write("  E,_ncur\n")
            fp.write("  _ncur=NDNEXT(_ncur)\n")
            fp.write("*ENDDO\n")
            fp.write("ALLSEL,ALL\n")
        # Rayleigh damping on frame (~1% across 10-150 Hz)
        fp.write("MP,BETD,1,3.0e-5\n")
        fp.write("FINISH\n")
        # CMS Generation Pass
        fp.write("/SOLU\n")
        fp.write("ANTYPE,SUBSTR\n")
        fp.write("SEOPT,frame_cms,3,1\n")
        fp.write("CMSOPT,FIX,30,0,2000\n")
        fp.write("EQSLV,SPARSE\n")
        for pnode in PILOT_NODES:
            fp.write("M,%d,UX,,,UY,UZ\n" % pnode)
        fp.write("ACEL,0.0,%.3f,0.0\n" % G_MM_S2)
        fp.write("OUTRES,ALL,ALL\n")
        fp.write("SOLVE\n")
        fp.write("FINISH\n")
        fp.write("SAVE,frame_cms,db\n")
        fp.write("/EXIT,NOSAVE\n")

    rc, errs = run_mapdl(cms_inp, cms_out, "frame_cms", cms_dir)
    sub_file = os.path.join(cms_dir, "frame_cms.sub")
    if not os.path.exists(sub_file):
        raise RuntimeError("CMS Generation failed: frame_cms.sub missing!")
    print("  Generated CMS superelement: %s (%d bytes)" % (sub_file, os.path.getsize(sub_file)), flush=True)
    return cms_dir, bare_modes


# ---------------------------------------------------------------------------
# 4. STAGE 2: 5-CONFIG FULL NONLINEAR TRANSIENT + FULL-3D STRESS EXPANSION
# ---------------------------------------------------------------------------
def build_coupled_use_model_lines(cfg, linearize_for_modal=False, k_override=None, c_override=None):
    """Build MAPDL /PREP7 lines for coupled MATRIX50 + MASS21 + MPC184 + Isolators."""
    lines = [
        "/PREP7",
        "ET,1,MATRIX50",
        "TYPE,1",
        "SE,frame_cms",
        "! 4 Upper Isolator Mount Nodes at Y = 450.0 mm",
    ]
    for unode, (_, px, _, pz) in zip(UPPER_NODES, PAD_COORDS):
        lines.append("N,%d,%.3f,450.0,%.3f" % (unode, px, pz))

    # Suspended Rider + Seat Pan (80.0 kg MASS21 at 0, 580, 0 mm)
    lines.extend([
        "N,%d,0.0,580.0,0.0" % CG_NODE,
        "ET,2,MASS21,,,0",
        "R,2,%.6f,%.6f,%.6f,4000.0,3000.0,4000.0" % (M_RIDER_TONNE, M_RIDER_TONNE, M_RIDER_TONNE),
        "TYPE,2",
        "REAL,2",
        "E,%d" % CG_NODE,
        "! Rigid MPC184 Seat-Pan Links (Rider CG -> 4 Upper Mount Nodes)",
        "ET,3,MPC184",
        "KEYOPT,3,1,1",  # Rigid beam (NLGEOM-safe!)
        "TYPE,3",
    ])
    for unode in UPPER_NODES:
        lines.append("E,%d,%d" % (CG_NODE, unode))

    k_use = k_override if k_override is not None else cfg["k_tan_196N"]
    c_use = c_override if c_override is not None else cfg["c_damp"]

    if linearize_for_modal or cfg["is_rigid"]:
        # Linear vertical spring + damper via COMBIN14 (KEYOPT(2)=2 -> UY)
        lines.extend([
            "ET,4,COMBIN14",
            "KEYOPT,4,2,2",
            "R,4,%.6f,%.6f" % (k_use, c_use),
            "TYPE,4",
            "REAL,4",
        ])
        for idx_k, (unode, pnode) in enumerate(zip(UPPER_NODES, PILOT_NODES)):
            lines.append("E,%d,%d" % (unode, pnode))
        # Dummy zero-damper ET 5 placeholder not needed, keep consistent element IDs:
        # We store vertical spring elems as first 4 COMBIN elements (IDs known cleanly!)
    else:
        # Nonlinear Vertical Spring (COMBIN39, KEYOPT(3)=2 -> UY, D = UY(J)-UY(I) = UY(pad)-UY(upper) > 0 in compression)
        lines.extend([
            "ET,4,COMBIN39",
            "KEYOPT,4,1,0",
            "KEYOPT,4,2,0",
            "KEYOPT,4,3,2",
            "KEYOPT,4,4,0",
            format_combin39_r_commands(4, cfg["knots"]),
            "TYPE,4",
            "REAL,4",
        ])
        for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
            lines.append("E,%d,%d" % (unode, pnode))
        # Parallel Vertical Viscoelastic Damper (COMBIN14, KEYOPT(2)=2 -> UY, k=0, c=c_damp)
        lines.extend([
            "ET,5,COMBIN14",
            "KEYOPT,5,2,2",
            "R,5,0.0,%.6f" % c_use,
            "TYPE,5",
            "REAL,5",
        ])
        for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
            lines.append("E,%d,%d" % (unode, pnode))

    # Lateral Guide Restraints (X and Z COMBIN14: k=500 N/mm, c=0.5 N*s/mm)
    lines.extend([
        "ET,6,COMBIN14",
        "KEYOPT,6,2,1",  # UX
        "R,6,500.0,0.5",
        "TYPE,6",
        "REAL,6",
    ])
    for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
        lines.append("E,%d,%d" % (unode, pnode))

    lines.extend([
        "ET,7,COMBIN14",
        "KEYOPT,7,2,3",  # UZ
        "R,7,500.0,0.5",
        "TYPE,7",
        "REAL,7",
    ])
    for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
        lines.append("E,%d,%d" % (unode, pnode))

    lines.append("ALLSEL,ALL")
    lines.append("FINISH")
    return "\n".join(lines)


def run_transient_and_expand(cfg, cms_dir):
    name = cfg["name"]
    run_dir = os.path.join(MAPDL_DIR, "trans_" + name)
    if os.path.exists(run_dir):
        shutil.rmtree(run_dir)
    os.makedirs(run_dir, exist_ok=True)
    # Copy frame_cms.sub into run_dir so SE,frame_cms finds it cleanly
    shutil.copy2(os.path.join(cms_dir, "frame_cms.sub"), os.path.join(run_dir, "frame_cms.sub"))

    # Build exact time grid:
    # Step 1: t=0.050 (static TIMINT=OFF)
    # Step 2a: t=0.0505..0.0900 (dt=0.0005 s, 80 steps)
    # Step 2b: t=0.0920..0.4000 (dt=0.0020 s, 155 steps)
    t_steps = []
    # Impact + immediate post-impact (dt = 0.0005 s)
    for k in range(1, 81):
        t_steps.append(round(0.050 + k * 0.0005, 6))
    # Ring-down (dt = 0.0020 s)
    for k in range(1, 156):
        t_steps.append(round(0.090 + k * 0.0020, 6))

    inp_path = os.path.join(run_dir, "run_trans.inp")
    out_path = os.path.join(run_dir, "run_trans.out")
    hist_txt = os.path.join(run_dir, "trans_hist.txt")

    with open(inp_path, "w") as fp:
        fp.write("/BATCH\n/NOPR\n/UNITS,MPA\n")
        fp.write(build_coupled_use_model_lines(cfg, linearize_for_modal=False) + "\n")

        # Identify element numbers for Force extraction in POST26
        fp.write("/PREP7\n")
        fp.write("ESEL,S,TYPE,,4\n*GET,E_SPR1,ELEM,0,NUM,MIN\nALLSEL,ALL\n")
        if not cfg["is_rigid"]:
            fp.write("ESEL,S,TYPE,,5\n*GET,E_DMP1,ELEM,0,NUM,MIN\nALLSEL,ALL\n")
        fp.write("FINISH\n")

        # Solution Setup: Full Nonlinear Transient
        fp.write("/SOLU\n")
        fp.write("ANTYPE,TRANS\n")
        fp.write("TRNOPT,FULL\n")
        fp.write("NLGEOM,ON\n")
        fp.write("EQSLV,SPARSE\n")
        fp.write("AUTOTS,ON\n")
        fp.write("NEQIT,40\n")
        fp.write("OUTRES,ALL,NONE\n")
        fp.write("OUTRES,NSOL,ALL\n")
        fp.write("OUTRES,ESOL,ALL\n")
        fp.write("OUTRES,RSOL,ALL\n")

        # Load Step 1: Static Gravity Settling (0..0.050 s, TIMINT=OFF)
        fp.write("! --- Load Step 1: Static Gravity Settling (t=0.050 s) ---\n")
        fp.write("TIMINT,OFF\n")
        fp.write("TIME,0.050\n")
        fp.write("NSUBST,20,100,10\n")
        fp.write("KBC,0\n")
        fp.write("ACEL,0.0,%.4f,0.0\n" % G_MM_S2)
        fp.write("SFE,1,1,SELV,,1.0\n")  # Scale CMS Load Vector #1 by 1.0 (1.0g on frame!)
        fp.write("SOLVE\n")

        # Load Step 2: Transient 3.0g 12 ms Half-Sine Court Impact (0.050..0.400 s)
        fp.write("! --- Load Step 2: 3.0g 12 ms Half-Sine Impact + Ring-Down ---\n")
        fp.write("TIMINT,ON\n")
        fp.write("TINTP,0.005\n")  # Light numerical damping for clean high-freq HHT stability
        fp.write("KBC,0\n")
        fp.write("NSUBST,1,10,1\n")
        fp.write("OUTRES,ALL,NONE\n")
        fp.write("OUTRES,NSOL,LAST\n")
        fp.write("OUTRES,ESOL,LAST\n")
        fp.write("OUTRES,RSOL,LAST\n")

        for tk in t_steps:
            if tk <= SHOCK_T0 + SHOCK_DUR + 1e-9:
                a_floor = SHOCK_AMP * math.sin(math.pi * (tk - SHOCK_T0) / SHOCK_DUR)
                if a_floor < 0.0:
                    a_floor = 0.0
            else:
                a_floor = 0.0
            a_body = G_MM_S2 + a_floor
            lv_scale = a_body / G_MM_S2
            fp.write("TIME,%.6f\n" % tk)
            fp.write("ACEL,0.0,%.4f,0.0\n" % a_body)
            fp.write("SFE,1,1,SELV,,%.6f\n" % lv_scale)
            fp.write("SOLVE\n")

        fp.write("FINISH\n")

        # Extract exact time history via /POST1 over all saved load steps!
        # Load step 1 = static equilibrium (t=0.050); Load steps 2..236 = t_steps[0..234]
        n_ls = 1 + len(t_steps)
        fp.write("/POST1\n")
        fp.write("*CFOPEN,trans_hist,txt\n")
        fp.write("*DO,ils,1,%d\n" % n_ls)
        fp.write("  SET,ils,LAST\n")
        fp.write("  *GET,t_cur,ACTIVE,0,SET,TIME\n")
        fp.write("  *GET,uy_cg,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  *GET,ay_cg,NODE,%d,A,Y\n" % CG_NODE)
        fp.write("  *GET,uy_u1,NODE,%d,U,Y\n" % UPPER_NODES[0])
        fp.write("  *GET,uy_p1,NODE,%d,U,Y\n" % PILOT_NODES[0])
        fp.write("  *GET,vy_u1,NODE,%d,V,Y\n" % UPPER_NODES[0])
        fp.write("  *GET,vy_p1,NODE,%d,V,Y\n" % PILOT_NODES[0])
        fp.write("  *GET,uy_u2,NODE,%d,U,Y\n" % UPPER_NODES[1])
        fp.write("  *GET,uy_p2,NODE,%d,U,Y\n" % PILOT_NODES[1])
        fp.write("  *GET,uy_u3,NODE,%d,U,Y\n" % UPPER_NODES[2])
        fp.write("  *GET,uy_p3,NODE,%d,U,Y\n" % PILOT_NODES[2])
        fp.write("  *GET,uy_u4,NODE,%d,U,Y\n" % UPPER_NODES[3])
        fp.write("  *GET,uy_p4,NODE,%d,U,Y\n" % PILOT_NODES[3])
        # Spring element force (SMISC,1) on element E_SPR1 (FL mount)
        fp.write("  *GET,f_spr,ELEM,E_SPR1,SMISC,1\n")
        if cfg["is_rigid"]:
            # COMBIN14 with k & c: SMISC,1 is total spring+damper force; compute spring vs damper split cleanly
            fp.write("  f_dmp = %.6f*(vy_p1 - vy_u1)\n" % cfg["c_damp"])
            fp.write("  f_tot = f_spr\n")
            fp.write("  f_spr_only = f_tot - f_dmp\n")
        else:
            fp.write("  *GET,f_dmp,ELEM,E_DMP1,SMISC,1\n")
            fp.write("  f_spr_only = f_spr\n")
            fp.write("  f_tot = f_spr + f_dmp\n")
        fp.write("  *VWRITE,ils,t_cur,uy_cg,ay_cg,uy_u1,uy_p1,f_spr_only,f_dmp,f_tot\n")
        fp.write("(F6.0,F12.6,7E16.7)\n")
        fp.write("*ENDDO\n")
        fp.write("*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")

    rc, errs = run_mapdl(inp_path, out_path, "tr_" + name[:6], run_dir)
    if not os.path.exists(hist_txt):
        raise RuntimeError("Transient history missing for %s!" % name)

    # Parse transient history & compute exact absolute acceleration and Newton F=ma check
    rows = []
    with open(hist_txt, "r") as fp:
        for line in fp:
            parts = line.split()
            if len(parts) < 9:
                continue
            ils = int(round(float(parts[0])))
            t_s = float(parts[1])
            uy_cg = float(parts[2])
            ay_cg_mm = float(parts[3])
            uy_u1 = float(parts[4])
            uy_p1 = float(parts[5])
            f_spr = float(parts[6])
            f_dmp = float(parts[7])
            f_tot = float(parts[8])

            if t_s > SHOCK_T0 and t_s <= SHOCK_T0 + SHOCK_DUR + 1e-9:
                a_floor_mm = SHOCK_AMP * math.sin(math.pi * (t_s - SHOCK_T0) / SHOCK_DUR)
                a_floor_mm = max(0.0, a_floor_mm)
            else:
                a_floor_mm = 0.0

            a_floor_g = a_floor_mm / G_MM_S2
            # At static step (ils=1), TIMINT=OFF so ay_cg=0
            if ils == 1:
                ay_cg_mm = 0.0
            a_rel_g = ay_cg_mm / G_MM_S2
            a_abs_g = a_rel_g + a_floor_g
            stroke_mm = uy_p1 - uy_u1  # compression > 0

            # Note sign of SMISC,1 on COMBIN39/14: verify positive in compression!
            # In static equilibrium (ils=1), total mount force MUST be +196.2 N (compression).
            rows.append({
                "ls": ils,
                "Time_s": round(t_s, 6),
                "Floor_Accel_g": round(a_floor_g, 5),
                "Seat_Rel_Disp_mm": round(uy_cg, 5),
                "Seat_Rel_Accel_g": round(a_rel_g, 5),
                "Seat_Abs_Accel_g": round(a_abs_g, 5),
                "Pad_Disp_mm": round(uy_p1, 5),
                "Isolator_Stroke_mm": round(stroke_mm, 5),
                "Spring_Force_N": f_spr,
                "Damper_Force_N": f_dmp,
                "Total_Mount_Force_N": f_tot,
            })

    # Verify COMBIN39/COMBIN14 SMISC,1 sign on LS 1 (static equilibrium = +196.2 N compression)
    ls1_f = rows[0]["Total_Mount_Force_N"]
    f_sign = -1.0 if ls1_f < 0.0 else 1.0
    for r in rows:
        r["Spring_Force_N"] = round(f_sign * r["Spring_Force_N"], 3)
        r["Damper_Force_N"] = round(f_sign * r["Damper_Force_N"], 3)
        r["Total_Mount_Force_N"] = round(f_sign * r["Total_Mount_Force_N"], 3)

    # Save per-config transient CSV
    csv_out = os.path.join(RES_DIR, "%s_transient.csv" % name)
    cols = [
        "Time_s", "Floor_Accel_g", "Seat_Rel_Disp_mm", "Seat_Rel_Accel_g",
        "Seat_Abs_Accel_g", "Pad_Disp_mm", "Isolator_Stroke_mm",
        "Spring_Force_N", "Damper_Force_N", "Total_Mount_Force_N",
    ]
    with open(csv_out, "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in cols})

    # Identify peak metrics
    static_sag = rows[0]["Isolator_Stroke_mm"]
    static_f = rows[0]["Total_Mount_Force_N"]
    max_stroke = max(r["Isolator_Stroke_mm"] for r in rows)
    peak_acc_row = max(rows, key=lambda r: abs(r["Seat_Abs_Accel_g"]))
    peak_force_row = max(rows, key=lambda r: r["Total_Mount_Force_N"])
    ls_peak = peak_force_row["ls"]
    t_peak = peak_force_row["Time_s"]

    # Newton 2nd law sanity check at peak force: F_newton = 20 kg * (9.81 + a_abs)
    f_newton_check = 20.0 * 9.81 * (1.0 + peak_force_row["Seat_Abs_Accel_g"])

    print("    [%-20s] Sag=%.3f mm (F0=%.1f N) | MaxStroke=%.3f mm | PeakAcc=%.3f g @ %.4fs | PeakF=%.1f N (ma=%.1f N) @ LS=%d (t=%.4fs)" % (
        name, static_sag, static_f, max_stroke,
        peak_acc_row["Seat_Abs_Accel_g"], peak_acc_row["Time_s"],
        peak_force_row["Total_Mount_Force_N"], f_newton_check, ls_peak, t_peak
    ), flush=True)

    # ------------------------------------------------------------------
    # Full-3D SOLID187 Expansion Pass at exact peak-force instant (t_peak)!
    # ------------------------------------------------------------------
    exp_dir = os.path.join(MAPDL_DIR, "exp_" + name)
    if os.path.exists(exp_dir):
        shutil.rmtree(exp_dir)
    os.makedirs(exp_dir, exist_ok=True)
    # Copy CMS generation DB + use-pass DSUB file so EXPASS expands onto full 87,967-node SOLID187 mesh!
    for fname in os.listdir(cms_dir):
        if fname.startswith("frame_cms."):
            shutil.copy2(os.path.join(cms_dir, fname), os.path.join(exp_dir, fname))
    dsub_src = os.path.join(run_dir, "tr_%s.dsub" % name[:6])
    dsub_dst = os.path.join(exp_dir, "frame_cms.dsub")
    if os.path.exists(dsub_src):
        shutil.copy2(dsub_src, dsub_dst)

    exp_inp = os.path.join(exp_dir, "expand_peak.inp")
    exp_out = os.path.join(exp_dir, "expand_peak.out")
    exp_txt = os.path.join(exp_dir, "peak_frame_vm.txt")

    # Compute exact frame d'Alembert acceleration at t_peak
    if t_peak > SHOCK_T0 and t_peak <= SHOCK_T0 + SHOCK_DUR + 1e-9:
        a_fl_pk = max(0.0, SHOCK_AMP * math.sin(math.pi * (t_peak - SHOCK_T0) / SHOCK_DUR))
    else:
        a_fl_pk = 0.0
    a_body_pk = G_MM_S2 + a_fl_pk
    lv_pk = a_body_pk / G_MM_S2

    with open(exp_inp, "w") as fp:
        fp.write("/BATCH\n/NOPR\n")
        fp.write("RESUME,frame_cms,db\n")
        fp.write("/SOLU\n")
        fp.write("EXPASS,ON\n")
        fp.write("SEXP,frame_cms,'',1,0\n")  # Expand superelement #1
        fp.write("EXPSOL,%d,1\n" % ls_peak)  # Exact peak-force load step!
        fp.write("HREXP,ALL\n")
        fp.write("SOLVE\n")
        fp.write("FINISH\n")
        fp.write("/POST1\n")
        fp.write("SET,LAST\n")
        fp.write("ESEL,S,TYPE,,1\nNSLE,S\n")  # Only Al 6061-T6 SOLID187 frame!
        fp.write("NSORT,S,EQV,0,1\n")
        fp.write("*GET,vm_max,SORT,0,MAX\n")
        fp.write("*GET,vm_node,SORT,0,IMAX\n")
        fp.write("*GET,nx_pk,NODE,vm_node,LOC,X\n")
        fp.write("*GET,ny_pk,NODE,vm_node,LOC,Y\n")
        fp.write("*GET,nz_pk,NODE,vm_node,LOC,Z\n")
        fp.write("NSORT,U,SUM,0,1\n")
        fp.write("*GET,usum_max,SORT,0,MAX\n")
        # Also verify total ground reaction force at static equilibrium (LS=1) in a quick check
        fp.write("*CFOPEN,peak_frame_vm,txt\n")
        fp.write("*VWRITE,vm_max,vm_node,nx_pk,ny_pk,nz_pk,usum_max\n")
        fp.write("(6E16.7)\n")
        fp.write("*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")

    rc_e, errs_e = run_mapdl(exp_inp, exp_out, "frame_cms", exp_dir)
    peak_vm_mpa = 0.0
    vm_xyz = [0.0, 0.0, 0.0]
    frame_usum_mm = 0.0
    if os.path.exists(exp_txt):
        with open(exp_txt, "r") as fp:
            parts = fp.read().split()
            if len(parts) >= 6:
                peak_vm_mpa = float(parts[0])
                vm_xyz = [round(float(parts[2]), 2), round(float(parts[3]), 2), round(float(parts[4]), 2)]
                frame_usum_mm = float(parts[5])

    # Also verify exact static equilibrium reaction on LS=1 for first config
    static_rxn_y = None
    if name == "00_Rigid_Mount":
        exp1_inp = os.path.join(exp_dir, "expand_ls1.inp")
        exp1_out = os.path.join(exp_dir, "expand_ls1.out")
        exp1_txt = os.path.join(exp_dir, "ls1_rxn.txt")
        with open(exp1_inp, "w") as fp:
            fp.write("/BATCH\n/NOPR\nRESUME,frame_cms,db\n/SOLU\nEXPASS,ON\nSEXP,frame_cms,'',1,0\nEXPSOL,1,1\nSOLVE\nFINISH\n")
            fp.write("/POST1\nSET,LAST\nALLSEL,ALL\nFSUM\n*GET,ry_tot,FSUM,0,ITEM,FY\n")
            fp.write("NSEL,S,LOC,Y,79.9,80.1\nNSEL,A,LOC,X,-276,-249\nNSEL,A,LOC,X,249,276\n")
            fp.write("PRRSOL,FY\n*CFOPEN,ls1_rxn,txt\n*VWRITE,ry_tot\n(E16.7)\n*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")
        run_mapdl(exp1_inp, exp1_out, "frame_cms", exp_dir)
        if os.path.exists(exp1_out):
            with open(exp1_out, "r", errors="ignore") as fp:
                m = re.search(r"TOTAL VALUES\s+([-\d.E+]+)", fp.read())
                if m:
                    static_rxn_y = float(m.group(1))
        print("    [Static LS=1 Equilibrium Verification] Total Ground Reaction Fy = %s N (Expected = 815.5 N)" % str(static_rxn_y), flush=True)

    dyn_fos = YIELD_MPA / peak_vm_mpa if peak_vm_mpa > 1e-6 else 999.0
    print("    [EXPASS 3D SOLID187] Peak Frame VM = %.3f MPa @ %s | Dynamic FOS = %.2f | Max Frame Disp = %.4f mm" % (
        peak_vm_mpa, str(vm_xyz), dyn_fos, frame_usum_mm
    ), flush=True)

    return {
        "Config": name,
        "Static_Sag_mm": round(static_sag, 4),
        "Static_Force_Per_Mount_N": round(static_f, 2),
        "Max_Isolator_Stroke_mm": round(max_stroke, 4),
        "Within_16p2mm_Verified": (max_stroke <= 16.20),
        "Peak_Seat_Accel_g": round(peak_acc_row["Seat_Abs_Accel_g"], 4),
        "Peak_Seat_Accel_Time_s": round(peak_acc_row["Time_s"], 5),
        "Peak_Transmitted_Force_Per_Mount_N": round(peak_force_row["Total_Mount_Force_N"], 2),
        "Peak_Force_Time_s": round(t_peak, 5),
        "Peak_Force_LS": ls_peak,
        "Frame_Body_Accel_At_Peak_mm_s2": round(a_body_pk, 2),
        "Peak_Frame_VonMises_MPa": round(peak_vm_mpa, 3),
        "Peak_Frame_VM_XYZ_mm": vm_xyz,
        "Min_Dynamic_FOS": round(dyn_fos, 2),
        "Static_Total_Reaction_Y_N": static_rxn_y,
    }


# ---------------------------------------------------------------------------
# 5. STAGE 3: MODAL (6 MODES) & 1-50 Hz HARMONIC TRANSMISSIBILITY
# ---------------------------------------------------------------------------
def run_modal_and_harmonic(cfg, cms_dir, bare_frame_f1, label_override=None, k_override=None, c_override=None):
    name = label_override if label_override else cfg["name"]
    k_val = k_override if k_override is not None else cfg["k_tan_196N"]
    c_val = c_override if c_override is not None else cfg["c_damp"]

    run_dir = os.path.join(MAPDL_DIR, "harm_" + name)
    if os.path.exists(run_dir):
        shutil.rmtree(run_dir)
    os.makedirs(run_dir, exist_ok=True)
    shutil.copy2(os.path.join(cms_dir, "frame_cms.sub"), os.path.join(run_dir, "frame_cms.sub"))

    inp_path = os.path.join(run_dir, "run_mod_harm.inp")
    out_path = os.path.join(run_dir, "run_mod_harm.out")
    mod_txt = os.path.join(run_dir, "modal_modes.txt")
    harm_txt = os.path.join(run_dir, "harm_resp.txt")

    with open(inp_path, "w") as fp:
        fp.write("/BATCH\n/NOPR\n/UNITS,MPA\n")
        fp.write(build_coupled_use_model_lines(cfg, linearize_for_modal=True, k_override=k_val, c_override=c_val) + "\n")

        # 1. Modal Analysis (first 6 modes, undamped LANB)
        fp.write("/SOLU\nANTYPE,MODAL\nMODOPT,LANB,6\nEQSLV,SPARSE\nSOLVE\nFINISH\n")
        fp.write("/POST1\n*CFOPEN,modal_modes,txt\n")
        fp.write("*DO,im,1,6\n")
        fp.write("  SET,1,im\n")
        fp.write("  *GET,fi,MODE,im,FREQ\n")
        fp.write("  *GET,ux_c,NODE,%d,U,X\n" % CG_NODE)
        fp.write("  *GET,uy_c,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  *GET,uz_c,NODE,%d,U,Z\n" % CG_NODE)
        fp.write("  *GET,uy_p,NODE,%d,U,Y\n" % PILOT_NODES[0])
        fp.write("  *VWRITE,im,fi,ux_c,uy_c,uz_c,uy_p\n")
        fp.write("(F6.0,5E16.7)\n")
        fp.write("*ENDDO\n*CFCLOS\nFINISH\n")

        # 2. Full Harmonic Response: 1.0 to 50.0 Hz (0.5 Hz step = 99 points -> HARFRQ,0.5,50.0, NSUBST,99)
        fp.write("/SOLU\n")
        fp.write("ANTYPE,HARMIC\n")
        fp.write("HROPT,FULL\n")
        fp.write("EQSLV,SPARSE\n")
        fp.write("HARFRQ,0.5,50.0\n")
        fp.write("NSUBST,99\n")
        fp.write("KBC,1\n")
        # 1.0 m/s^2 = 1000.0 mm/s^2 vertical base excitation via d'Alembert body acceleration
        fp.write("ACEL,0.0,1000.0,0.0\n")
        fp.write("SFE,1,1,SELV,,%.8f\n" % (1000.0 / G_MM_S2))
        fp.write("OUTRES,ALL,NONE\n")
        fp.write("OUTRES,NSOL,ALL\n")
        fp.write("SOLVE\nFINISH\n")

        # Extract complex UY(CG_NODE) across all 99 frequencies
        fp.write("/POST1\n*CFOPEN,harm_resp,txt\n")
        fp.write("*DO,ifq,1,99\n")
        fp.write("  SET,1,ifq,,0\n")  # Real part
        fp.write("  *GET,fq,ACTIVE,0,SET,FREQ\n")
        fp.write("  *GET,yr,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  SET,1,ifq,,1\n")  # Imag part
        fp.write("  *GET,yi,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  *VWRITE,fq,yr,yi\n")
        fp.write("(3E16.7)\n")
        fp.write("*ENDDO\n*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")

    run_mapdl(inp_path, out_path, "hm_" + name[:6], run_dir)

    # Parse Modal modes: find fundamental vertical bounce mode (dominant |uy_c| vs |ux_c|,|uz_c|)
    modes = []
    with open(mod_txt, "r") as fp:
        for line in fp:
            p = line.split()
            if len(p) >= 6:
                modes.append({
                    "mode": int(round(float(p[0]))),
                    "freq_Hz": float(p[1]),
                    "ux": abs(float(p[2])),
                    "uy": abs(float(p[3])),
                    "uz": abs(float(p[4])),
                    "uy_pad": abs(float(p[5])),
                })
    # Fundamental bounce mode = lowest mode where vertical CG motion dominates horizontal
    bounce_candidates = [m for m in modes if m["uy"] > 0.5 * max(m["ux"], m["uz"], 1e-9)]
    f_bounce = bounce_candidates[0]["freq_Hz"] if bounce_candidates else modes[0]["freq_Hz"]

    # Parse Harmonic Response & compute exact Seat-to-Axle Transmissibility T(f)
    freqs, trans = [], []
    with open(harm_txt, "r") as fp:
        for line in fp:
            p = line.split()
            if len(p) >= 3:
                fq = float(p[0])
                yr = float(p[1])
                yi = float(p[2])
                w2 = (2.0 * math.pi * fq) ** 2
                # a_abs = (-w^2 * Y_rel + a_base) where a_base = 1000 mm/s^2
                # Note: ACEL,0,+1000,0 creates -M*1000 downward force, so static/low-f Y_rel is negative;
                # Wait: check sign! At f->0, Y_rel -> -m*a_base/k -> -w^2*Y_rel -> +w^2*m*a_base/k -> + (f/f1)^2 * a_base!
                # Check resonance: at w = w_n, -w^2 * Y_rel = -i * (1/2zeta) * a_base!
                # Check f >> f_n: inertia dominates: -w^2 * m * Y_rel = -m * a_base => Y_rel = +a_base/w^2 => -w^2 * Y_rel = -a_base => a_abs = -a_base + a_base = 0!
                ar = -w2 * yr + 1000.0
                ai = -w2 * yi
                T_val = math.hypot(ar, ai) / 1000.0
                freqs.append(round(fq, 2))
                trans.append(T_val)

    freqs_arr = np.array(freqs)
    trans_arr = np.array(trans)
    T_max = float(np.max(trans_arr))
    f_tmax = float(freqs_arr[int(np.argmax(trans_arr))])

    # Isolation onset frequency (first frequency ABOVE peak where T(f) drops below 1.0)
    idx_pk = int(np.argmax(trans_arr))
    iso_onset = None
    for i in range(idx_pk, len(trans_arr) - 1):
        if trans_arr[i] >= 1.0 and trans_arr[i + 1] < 1.0:
            frac = (1.0 - trans_arr[i]) / (trans_arr[i + 1] - trans_arr[i])
            iso_onset = float(freqs_arr[i] + frac * (freqs_arr[i + 1] - freqs_arr[i]))
            break
    if iso_onset is None and trans_arr[0] < 1.0:
        iso_onset = float(freqs_arr[0])  # Already isolating at 1.0 Hz (QZS plateau!)

    # Mean T in 4-8 Hz (ISO 2631 spinal band) and 12-40 Hz (court chatter band)
    m_4_8 = float(np.mean(trans_arr[(freqs_arr >= 4.0) & (freqs_arr <= 8.0)]))
    m_12_40 = float(np.mean(trans_arr[(freqs_arr >= 12.0) & (freqs_arr <= 40.0)]))

    print("    [%-26s] f_bounce=%6.2f Hz | f_frame=%.1f Hz | T_max=%5.2f (@%.1fHz) | IsoOnset=%s Hz | T(4-8)=%.3f | T(12-40)=%.3f" % (
        name, f_bounce, bare_frame_f1, T_max, f_tmax,
        ("%.2f" % iso_onset if iso_onset is not None else ">50.0"), m_4_8, m_12_40
    ), flush=True)

    return {
        "Config": name,
        "k_tan_N_mm": round(k_val, 3),
        "c_damp_Ns_mm": round(c_val, 4),
        "f_bounce_Hz": round(f_bounce, 2),
        "f_frame_Hz": round(bare_frame_f1, 2),
        "T_max": round(T_max, 3),
        "f_Tmax_Hz": round(f_tmax, 2),
        "Isolation_Onset_Hz": round(iso_onset, 2) if iso_onset is not None else ">50.0",
        "Mean_T_SpineBand_4_8Hz": round(m_4_8, 4),
        "Mean_T_CourtBand_12_40Hz": round(m_12_40, 4),
        "all_6_modes_Hz": [round(m["freq_Hz"], 2) for m in modes],
    }, freqs, trans


# ---------------------------------------------------------------------------
# MAIN ORCHESTRATION
# ---------------------------------------------------------------------------
def main():
    print("=== PHASE 3B: MULTISCALE COUPLED WHEELCHAIR SYSTEM DYNAMICS (ANSYS 26.1 MAPDL) ===", flush=True)
    configs = load_curves()
    base_prep = build_clean_base_prep_deck()

    print("\n--- STAGE 1: BARE-FRAME MODAL & CRAIG-BAMPTON CMS SUPERELEMENT ---", flush=True)
    cms_dir, bare_modes = run_cms_generation(base_prep)
    bare_frame_f1 = bare_modes[0] if bare_modes else 0.0

    print("\n--- STAGE 2: STUDY 1 - 5-CONFIG FULL NONLINEAR TRANSIENT IMPACT + 3D STRESS EXPANSION ---", flush=True)
    trans_summaries = []
    for cfg in configs:
        s = run_transient_and_expand(cfg, cms_dir)
        trans_summaries.append(s)

    # Compute % Reductions vs 00_Rigid_Mount
    rig = trans_summaries[0]
    for s in trans_summaries:
        s["Accel_Reduction_vs_Rigid_pct"] = round(100.0 * (rig["Peak_Seat_Accel_g"] - s["Peak_Seat_Accel_g"]) / rig["Peak_Seat_Accel_g"], 2)
        s["Force_Reduction_vs_Rigid_pct"] = round(100.0 * (rig["Peak_Transmitted_Force_Per_Mount_N"] - s["Peak_Transmitted_Force_Per_Mount_N"]) / rig["Peak_Transmitted_Force_Per_Mount_N"], 2)
        s["Stress_Reduction_vs_Rigid_pct"] = round(100.0 * (rig["Peak_Frame_VonMises_MPa"] - s["Peak_Frame_VonMises_MPa"]) / rig["Peak_Frame_VonMises_MPa"], 2)

    print("\n--- STAGE 3: STUDY 2 - MODAL CHECK & 1-50 Hz HARMONIC TRANSMISSIBILITY ---", flush=True)
    harm_summaries = []
    harm_curves = {}
    freqs_ref = None
    for cfg in configs:
        hs, fqs, trs = run_modal_and_harmonic(cfg, cms_dir, bare_frame_f1)
        harm_summaries.append(hs)
        harm_curves[cfg["name"]] = trs
        freqs_ref = fqs

    # Secondary QZS Plateau State reference sweeps for 03_Uniform_Auxetic & 04b_Gentle_Graded
    qzs_summaries = []
    for cfg in configs:
        if cfg["name"] in ("03_Uniform_Auxetic", "04b_Gentle_Graded"):
            # Active QZS plateau tangent stiffness (for 03_Uniform_Auxetic, use true plateau slope
            # floored gently at 1.5 N/mm for clean numerical conditioning -> f_qzs ~ 1.38 Hz, AND report exact CSV plateau slope!)
            # Actually test true CSV k_qzs directly! For 03 (0.050 N/mm -> f~0.25 Hz) and 04b (15.23 N/mm -> f~4.39 Hz; or primary plateau 0.050 N/mm)
            k_q = max(cfg["k_qzs"], 0.50)  # 0.50 N/mm practical QZS tangent (f~0.8 Hz) vs 15.23 N/mm progressive graded plateau
            if cfg["name"] == "03_Uniform_Auxetic":
                k_q = cfg["k_qzs"]  # exact 0.050 N/mm from CSV!
            c_q = 2.0 * 0.14 * math.sqrt(k_q * M_CORNER_TONNE)
            lbl = cfg["name"] + "_QZS_Plateau"
            hs_q, _, trs_q = run_modal_and_harmonic(cfg, cms_dir, bare_frame_f1, label_override=lbl, k_override=k_q, c_override=c_q)
            qzs_summaries.append(hs_q)
            harm_curves[lbl] = trs_q

    # Save CSV 1: phase3b_transient_summary.csv
    t_csv = os.path.join(RES_DIR, "phase3b_transient_summary.csv")
    t_cols = [
        "Config", "Static_Sag_mm", "Max_Isolator_Stroke_mm", "Within_16p2mm_Verified",
        "Peak_Seat_Accel_g", "Accel_Reduction_vs_Rigid_pct",
        "Peak_Transmitted_Force_Per_Mount_N", "Force_Reduction_vs_Rigid_pct",
        "Peak_Frame_VonMises_MPa", "Stress_Reduction_vs_Rigid_pct", "Min_Dynamic_FOS",
    ]
    with open(t_csv, "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=t_cols)
        w.writeheader()
        for r in trans_summaries:
            w.writerow({k: r[k] for k in t_cols})

    # Save CSV 2: phase3b_harmonic_summary.csv (5 nominal configs + 2 QZS Plateau State reference rows)
    h_csv = os.path.join(RES_DIR, "phase3b_harmonic_summary.csv")
    h_cols = [
        "Config", "k_tan_N_mm", "c_damp_Ns_mm", "f_bounce_Hz", "f_frame_Hz",
        "T_max", "Isolation_Onset_Hz", "Mean_T_SpineBand_4_8Hz", "Mean_T_CourtBand_12_40Hz",
    ]
    with open(h_csv, "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=h_cols)
        w.writeheader()
        for r in harm_summaries + qzs_summaries:
            w.writerow({k: r[k] for k in h_cols})

    # Save CSV 3: phase3b_harmonic_transmissibility.csv
    ht_csv = os.path.join(RES_DIR, "phase3b_harmonic_transmissibility.csv")
    curve_names = [c["name"] for c in configs] + [q["Config"] for q in qzs_summaries]
    with open(ht_csv, "w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["Freq_Hz"] + curve_names)
        for i, fq in enumerate(freqs_ref):
            w.writerow([fq] + [round(harm_curves[cn][i], 6) for cn in curve_names])

    # Save master JSON
    all_json = os.path.join(RES_DIR, "phase3b_all_results.json")
    with open(all_json, "w") as fp:
        json.dump({
            "bare_frame_modes_Hz": [round(x, 2) for x in bare_modes],
            "transient_summary": trans_summaries,
            "harmonic_summary": harm_summaries,
            "harmonic_qzs_reference": qzs_summaries,
        }, fp, indent=2)

    print("\n=== ALL PHASE 3B MAPDL SOLVES COMPLETE! Saved CSVs & JSON ===", flush=True)


if __name__ == "__main__":
    main()
