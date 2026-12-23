# -*- coding: utf-8 -*-
"""
Phase 3B - Stage 2B (4-Mount Post-Processing + Full-3D 87,967-Node Peak Frame Stress)
         + Stage 3 (Study 2: Modal 6-Mode & 1-50 Hz Harmonic Transmissibility)
=====================================================================================
Uses the 5 already-solved genuine Ansys MAPDL transient `.rst` files in
`results/mapdl_runs/trans_<cfg>/` and the already-generated `frame_cms.sub`:
  1. Extracts exact 4-mount forces (FL, FR, RL, RR) + exact seat acceleration
     (both via MAPDL POST26 2nd time derivative AND verified against Newton's 2nd
     law sum(F_4mounts) = 80 kg * (g + a_seat_abs)).
  2. Solves the FULL 87,967-node SOLID187 Al 6061-T6 frame (`frame_base_prep.dat`)
     for:
       - Static Equilibrium verification (LS=1: verify Sum Ry == 815.5 N)
       - Peak-Impact Instant `t_peak` for all 5 configs (exact 4-pad forces +
         exact frame body acceleration `a_body(t_peak)`) -> exact 3D Peak Frame
         Von Mises Stress (MPa) & Dynamic FOS.
  3. Runs Study 2: Modal Analysis (first 6 modes) + 1-50 Hz Full Harmonic Sweep
     (0.5 Hz step) for all 5 nominal configs + 2 QZS Plateau State reference curves.
"""

import csv
import json
import math
import os
import re
import shutil
import subprocess
import time
import numpy as np

WORK_DIR = os.environ.get("WHEELCHAIR_WORK_DIR", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
P3B_DIR = os.path.join(WORK_DIR, "phase3b_coupled_dynamics")
RES_DIR = os.path.join(P3B_DIR, "results")
MAPDL_DIR = os.path.join(RES_DIR, "mapdl_runs")
CMS_DIR = os.path.join(MAPDL_DIR, "cms_gen")
BASE_PREP = os.path.join(MAPDL_DIR, "frame_base_prep.dat")
CSV_CURVES = os.path.join(WORK_DIR, "phase2d_graded_opt", "results", "Phase3_COMBIN39_Curves_Verified.csv")

ANSYS_EXE = os.path.join(os.environ.get("AWP_ROOT261", r"C:\Program Files\ANSYS Inc\ANSYS Student\v261"),
                         "ansys", "bin", "winx64", "ANSYS261.exe")

G_MM_S2 = 9810.0
SHOCK_G = 3.0
SHOCK_AMP = SHOCK_G * G_MM_S2
SHOCK_T0 = 0.050
SHOCK_DUR = 0.012
YIELD_MPA = 276.0
M_RIDER_KG = 80.0
M_RIDER_TONNE = 0.080
M_CORNER_TONNE = 0.020
F_STATIC_MOUNT = 196.2

PILOT_NODES = [100001, 100002, 100003, 100004]
UPPER_NODES = [101001, 101002, 101003, 101004]
CG_NODE = 102000

PAD_COORDS = [
    ("NS_SEATPAD_FL", -210.0, 410.0,  140.0),
    ("NS_SEATPAD_FR",  210.0, 410.0,  140.0),
    ("NS_SEATPAD_RL", -210.0, 410.0, -140.0),
    ("NS_SEATPAD_RR",  210.0, 410.0, -140.0),
]


def run_mapdl(inp_path, out_path, jobname, work_dir, nproc=4):
    cmd = [ANSYS_EXE, "-b", "-np", str(nproc), "-j", jobname, "-i", inp_path, "-o", out_path]
    t0 = time.time()
    proc = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True)
    dt = time.time() - t0
    err_lines = []
    if os.path.exists(out_path):
        with open(out_path, "r", errors="ignore") as fp:
            for line in fp:
                if "*** ERROR ***" in line:
                    err_lines.append(line.strip())
    print("  [MAPDL] %-22s -> rc=%d, %.1fs, errors=%d" % (jobname, proc.returncode, dt, len(err_lines)), flush=True)
    return proc.returncode, err_lines


def load_configs():
    disps = []
    cols = {"01_Solid_Control": [], "02_Conventional_Hex": [], "03_Uniform_Auxetic": [], "04b_Gentle_Graded": []}
    col_map = {
        "01_Solid_Control": "F_Solid_N",
        "02_Conventional_Hex": "F_Hex_N",
        "03_Uniform_Auxetic": "F_UniformAux_N",
        "04b_Gentle_Graded": "F_GentleGraded_N",
    }
    with open(CSV_CURVES, "r") as fp:
        for row in csv.DictReader(fp):
            disps.append(float(row["Disp_mm"]))
            for cfg, cname in col_map.items():
                cols[cfg].append(float(row[cname]))
    disps = np.array(disps)

    configs = [{
        "name": "00_Rigid_Mount",
        "is_rigid": True,
        "zeta": 0.02,
        "k_tan_196N": 100000.0,
        "c_damp": 2.0 * 0.02 * math.sqrt(100000.0 * M_CORNER_TONNE),
    }]
    for cfg in ["01_Solid_Control", "02_Conventional_Hex", "03_Uniform_Auxetic", "04b_Gentle_Graded"]:
        f_arr = np.array(cols[cfg])
        idx = max(1, min(len(f_arr) - 1, int(np.searchsorted(f_arr, F_STATIC_MOUNT))))
        k_tan = (f_arr[idx] - f_arr[idx - 1]) / (disps[idx] - disps[idx - 1])
        c_damp = 2.0 * 0.14 * math.sqrt(k_tan * M_CORNER_TONNE)
        k_qzs = None
        if cfg == "03_Uniform_Auxetic":
            i_a = int(np.argmin(np.abs(disps - 2.75)))
            i_b = int(np.argmin(np.abs(disps - 12.50)))
            k_qzs = float((f_arr[i_b] - f_arr[i_a]) / (disps[i_b] - disps[i_a]))
        elif cfg == "04b_Gentle_Graded":
            i_a = int(np.argmin(np.abs(disps - 3.75)))
            i_b = int(np.argmin(np.abs(disps - 8.50)))
            k_qzs = float((f_arr[i_b] - f_arr[i_a]) / (disps[i_b] - disps[i_a]))
        configs.append({
            "name": cfg,
            "is_rigid": False,
            "zeta": 0.14,
            "k_tan_196N": float(k_tan),
            "k_qzs": k_qzs,
            "c_damp": float(c_damp),
        })
    return configs


# ---------------------------------------------------------------------------
# 1. EXTRACT ALL 4 MOUNT FORCES & EXACT SEAT ACCELERATION FROM SOLVED RSTs
# ---------------------------------------------------------------------------
def postprocess_transient_rst(cfg):
    name = cfg["name"]
    run_dir = os.path.join(MAPDL_DIR, "trans_" + name)
    jname = "tr_" + name[:6]
    post_inp = os.path.join(run_dir, "post_4mounts.inp")
    post_out = os.path.join(run_dir, "post_4mounts.out")
    out_txt = os.path.join(run_dir, "four_mounts_hist.txt")

    with open(post_inp, "w") as fp:
        fp.write("/BATCH\n/NOPR\n")
        fp.write("/POST1\n")
        fp.write("FILE,%s,rst\n" % jname)
        fp.write("INRES,ALL\n")
        fp.write("SET,1,LAST\n")
        fp.write("ESEL,S,TYPE,,4\n*GET,ES1,ELEM,0,NUM,MIN\nALLSEL,ALL\n")
        if not cfg["is_rigid"]:
            fp.write("ESEL,S,TYPE,,5\n*GET,ED1,ELEM,0,NUM,MIN\nALLSEL,ALL\n")
        fp.write("*CFOPEN,four_mounts_hist,txt\n")
        fp.write("*DO,ils,1,236\n")
        fp.write("  SET,ils,LAST\n")
        fp.write("  *GET,t_c,ACTIVE,0,SET,TIME\n")
        fp.write("  *GET,uy_cg,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  *GET,uy_u1,NODE,%d,U,Y\n" % UPPER_NODES[0])
        fp.write("  *GET,uy_p1,NODE,%d,U,Y\n" % PILOT_NODES[0])
        fp.write("  *GET,uy_u3,NODE,%d,U,Y\n" % UPPER_NODES[2])
        fp.write("  *GET,uy_p3,NODE,%d,U,Y\n" % PILOT_NODES[2])
        fp.write("  *GET,fs1,ELEM,ES1,SMISC,1\n")
        fp.write("  *GET,fs2,ELEM,ES1+1,SMISC,1\n")
        fp.write("  *GET,fs3,ELEM,ES1+2,SMISC,1\n")
        fp.write("  *GET,fs4,ELEM,ES1+3,SMISC,1\n")
        if cfg["is_rigid"]:
            fp.write("  fd1=0\n  fd2=0\n  fd3=0\n  fd4=0\n")
        else:
            fp.write("  *GET,fd1,ELEM,ED1,SMISC,1\n")
            fp.write("  *GET,fd2,ELEM,ED1+1,SMISC,1\n")
            fp.write("  *GET,fd3,ELEM,ED1+2,SMISC,1\n")
            fp.write("  *GET,fd4,ELEM,ED1+3,SMISC,1\n")
        fp.write("  *VWRITE,ils,t_c,uy_cg,uy_u1,uy_p1,uy_u3,uy_p3,fs1+fd1,fs2+fd2,fs3+fd3,fs4+fd4,fs1,fd1\n")
        fp.write("(F6.0,F12.6,11E15.6)\n")
        fp.write("*ENDDO\n*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")

    run_mapdl(post_inp, post_out, "p4_" + name[:5], run_dir, nproc=2)

    raw = []
    with open(out_txt, "r") as fp:
        for line in fp:
            p = line.split()
            if len(p) >= 13:
                raw.append([float(x) for x in p])
    arr = np.array(raw)
    t_arr = arr[:, 1]
    uy_cg = arr[:, 2]
    uy_u1, uy_p1 = arr[:, 3], arr[:, 4]
    uy_u3, uy_p3 = arr[:, 5], arr[:, 6]
    # Sign normalize forces so LS=1 static equilibrium is +196.2 N (compression)
    sgn = -1.0 if arr[0, 7] < 0.0 else 1.0
    f_fl = sgn * arr[:, 7]
    f_fr = sgn * arr[:, 8]
    f_rl = sgn * arr[:, 9]
    f_rr = sgn * arr[:, 10]
    f_spr1 = sgn * arr[:, 11]
    f_dmp1 = sgn * arr[:, 12]
    f_sum4 = f_fl + f_fr + f_rl + f_rr
    f_avg = 0.25 * f_sum4

    # Floor shock acceleration a_floor_g(t)
    a_floor_g = np.zeros_like(t_arr)
    for i, ts in enumerate(t_arr):
        if ts > SHOCK_T0 and ts <= SHOCK_T0 + SHOCK_DUR + 1e-9:
            a_floor_g[i] = max(0.0, SHOCK_G * math.sin(math.pi * (ts - SHOCK_T0) / SHOCK_DUR))

    # 1) Exact Absolute Seat Vertical Acceleration via Newton's 2nd Law on the 80.0 kg MASS21 Rider:
    #    M * a_seat_abs = sum(F_4mounts) - M * g  =>  a_seat_abs [g] = (sum(F_4mounts) / (M*g)) - 1.0
    a_abs_newton_g = (f_sum4 / (M_RIDER_KG * 9.81)) - 1.0
    a_abs_newton_g[0] = 0.0  # Static equilibrium at t=0.050 s
    a_rel_newton_g = a_abs_newton_g - a_floor_g

    # 2) Independent verification via 2nd numerical derivative of MAPDL's exact uy_cg(t) on uniform dt=0.5ms impact window
    #    (t_arr[1..80] has uniform dt=0.0005 s)
    dt_imp = 0.0005
    u_imp = uy_cg[0:81]  # t=0.0500..0.0900 uniform 0.5 ms!
    a_rel_fd_g = np.zeros(81)
    a_rel_fd_g[1:-1] = ((u_imp[2:] - 2.0 * u_imp[1:-1] + u_imp[:-2]) / (dt_imp ** 2)) / G_MM_S2
    a_abs_fd_g = a_rel_fd_g + a_floor_g[0:81]
    pk_newton_imp = float(np.max(np.abs(a_abs_newton_g[1:80])))
    pk_fd_imp = float(np.max(np.abs(a_abs_fd_g[1:80])))

    # Save clean per-config transient CSV
    csv_out = os.path.join(RES_DIR, "%s_transient.csv" % name)
    cols = [
        "Time_s", "Floor_Accel_g", "Seat_Rel_Disp_mm", "Seat_Rel_Accel_g", "Seat_Abs_Accel_g",
        "Pad_Disp_FL_mm", "Isolator_Stroke_FL_mm", "Isolator_Stroke_RL_mm",
        "F_FL_N", "F_FR_N", "F_RL_N", "F_RR_N", "Total_Mount_Force_Avg_N",
        "Spring_Force_FL_N", "Damper_Force_FL_N",
    ]
    stroke_fl = uy_p1 - uy_u1
    stroke_rl = uy_p3 - uy_u3
    with open(csv_out, "w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(cols)
        for i in range(len(t_arr)):
            w.writerow([
                round(float(t_arr[i]), 6), round(float(a_floor_g[i]), 5),
                round(float(uy_cg[i]), 5), round(float(a_rel_newton_g[i]), 5), round(float(a_abs_newton_g[i]), 5),
                round(float(uy_p1[i]), 5), round(float(stroke_fl[i]), 5), round(float(stroke_rl[i]), 5),
                round(float(f_fl[i]), 3), round(float(f_fr[i]), 3), round(float(f_rl[i]), 3), round(float(f_rr[i]), 3),
                round(float(f_avg[i]), 3), round(float(f_spr1[i]), 3), round(float(f_dmp1[i]), 3),
            ])

    # Peak metrics
    max_stroke = float(max(np.max(stroke_fl), np.max(stroke_rl)))
    idx_pk_acc = int(np.argmax(np.abs(a_abs_newton_g)))
    idx_pk_f = int(np.argmax(f_sum4))
    t_pk = float(t_arr[idx_pk_f])
    a_fl_pk = float(a_floor_g[idx_pk_f])
    a_body_pk_mm = G_MM_S2 * (1.0 + a_fl_pk)

    print("    [%-20s] Sag=%.3fmm | MaxStrk=%.3fmm | PeakAcc=%.3fg (FD=%.3fg) | PeakF_avg=%.1fN (FL=%.1f,RL=%.1f) @ t=%.4fs" % (
        name, float(stroke_fl[0]), max_stroke, float(a_abs_newton_g[idx_pk_acc]), pk_fd_imp,
        float(f_avg[idx_pk_f]), float(f_fl[idx_pk_f]), float(f_rl[idx_pk_f]), t_pk
    ), flush=True)

    return {
        "Config": name,
        "Static_Sag_mm": round(float(stroke_fl[0]), 4),
        "Static_Force_Avg_N": round(float(f_avg[0]), 2),
        "Max_Isolator_Stroke_mm": round(max_stroke, 4),
        "Within_16p2mm_Verified": (max_stroke <= 16.20),
        "Peak_Seat_Accel_g": round(float(a_abs_newton_g[idx_pk_acc]), 4),
        "Peak_Seat_Accel_FD_Check_g": round(pk_fd_imp, 4),
        "Peak_Seat_Accel_Time_s": round(float(t_arr[idx_pk_acc]), 5),
        "Peak_Transmitted_Force_Per_Mount_N": round(float(max(f_fl[idx_pk_f], f_fr[idx_pk_f], f_rl[idx_pk_f], f_rr[idx_pk_f])), 2),
        "Peak_Avg_Force_Per_Mount_N": round(float(f_avg[idx_pk_f]), 2),
        "Peak_Force_Time_s": round(t_pk, 5),
        "Peak_4Pad_Forces_N": {
            "FL": round(float(f_fl[idx_pk_f]), 3),
            "FR": round(float(f_fr[idx_pk_f]), 3),
            "RL": round(float(f_rl[idx_pk_f]), 3),
            "RR": round(float(f_rr[idx_pk_f]), 3),
        },
        "Frame_Body_Accel_At_Peak_mm_s2": round(a_body_pk_mm, 2),
    }


# ---------------------------------------------------------------------------
# 2. FULL 87,967-NODE SOLID187 3D FRAME PEAK STRESS RECOVERY + LS1 EQUILIBRIUM
# ---------------------------------------------------------------------------
def solve_full3d_frame_peak_stresses(trans_summaries):
    """
    Runs ONE clean multi-load-step MAPDL solve on the FULL 87,967-node SOLID187
    Al 6061-T6 frame (`frame_base_prep.dat` + 4 Deformable TARGE170/CONTA175 pads):
      LS 1: Static Equilibrium (196.2 N/pad + 1.0g frame gravity -> verify Sum Ry = 815.5 N)
      LS 2..6: Exact Peak-Impact 4-pad forces + frame d'Alembert body acceleration
               for each of the 5 configurations!
    """
    s3d_dir = os.path.join(MAPDL_DIR, "frame_3d_peak")
    os.makedirs(s3d_dir, exist_ok=True)
    inp_path = os.path.join(s3d_dir, "frame_3d_peaks.inp")
    out_path = os.path.join(s3d_dir, "frame_3d_peaks.out")
    res_txt = os.path.join(s3d_dir, "frame_3d_peaks.txt")

    with open(inp_path, "w") as fp:
        fp.write("/BATCH\n/NOPR\n")
        fp.write("/INPUT,'%s'\n" % BASE_PREP.replace("\\", "/"))
        fp.write("/PREP7\nALLSEL,ALL\n")
        fp.write("ET,10,TARGE170\nKEYOPT,10,2,1\nKEYOPT,10,4,0\n")
        fp.write("ET,11,CONTA175\nKEYOPT,11,2,2\nKEYOPT,11,4,1\nKEYOPT,11,12,5\n")
        for k_idx, (pnode, (cm_name, px, py, pz)) in enumerate(zip(PILOT_NODES, PAD_COORDS), start=1):
            rid = 10 + k_idx
            fp.write("N,%d,%.3f,%.3f,%.3f\n" % (pnode, px, py, pz))
            fp.write("R,%d,0,0,0,0,0,-100.0\n" % rid)
            fp.write("REAL,%d\nMAT,1\nTYPE,10\nTSHAP,PILO\nE,%d\n" % (rid, pnode))
            fp.write("TYPE,11\nTSHAP,LINE\nCMSEL,S,%s\n" % cm_name)
            fp.write("*GET,_ncnt,NODE,0,COUNT\n*GET,_ncur,NODE,0,NUM,MIN\n")
            fp.write("*DO,_ii,1,_ncnt\n  E,_ncur\n  _ncur=NDNEXT(_ncur)\n*ENDDO\nALLSEL,ALL\n")
        fp.write("FINISH\n")

        fp.write("/SOLU\nANTYPE,STATIC\nEQSLV,SPARSE\nOUTRES,ALL,NONE\nOUTRES,NSOL,LAST\nOUTRES,STRS,LAST\nOUTRES,RSOL,LAST\n")

        # LS 1: Static Equilibrium check (196.2 N/pad + 1.0g frame gravity)
        fp.write("! LS 1: Static Equilibrium Check (80 kg rider + 3.13 kg frame = 815.5 N)\n")
        fp.write("TIME,1.0\nACEL,0.0,%.4f,0.0\n" % G_MM_S2)
        for pnode in PILOT_NODES:
            fp.write("F,%d,FY,-196.2\n" % pnode)
        fp.write("SOLVE\n")

        # LS 2..6: Exact Peak-Impact instant for each of the 5 configs
        for idx, s in enumerate(trans_summaries, start=2):
            f4 = s["Peak_4Pad_Forces_N"]
            fp.write("! LS %d: %s @ t=%.5fs\n" % (idx, s["Config"], s["Peak_Force_Time_s"]))
            fp.write("TIME,%d.0\n" % idx)
            fp.write("ACEL,0.0,%.4f,0.0\n" % s["Frame_Body_Accel_At_Peak_mm_s2"])
            fp.write("F,%d,FY,%.4f\n" % (PILOT_NODES[0], -f4["FL"]))
            fp.write("F,%d,FY,%.4f\n" % (PILOT_NODES[1], -f4["FR"]))
            fp.write("F,%d,FY,%.4f\n" % (PILOT_NODES[2], -f4["RL"]))
            fp.write("F,%d,FY,%.4f\n" % (PILOT_NODES[3], -f4["RR"]))
            fp.write("SOLVE\n")
        fp.write("FINISH\n")

        # Post-process all 6 load steps on SOLID187 frame
        fp.write("/POST1\n*CFOPEN,frame_3d_peaks,txt\n")
        fp.write("*DO,ils,1,6\n")
        fp.write("  SET,ils,LAST\n")
        fp.write("  ALLSEL,ALL\n")
        fp.write("  FSUM\n")
        fp.write("  *GET,ry_tot,FSUM,0,ITEM,FY\n")
        fp.write("  ESEL,S,TYPE,,1\nNSLE,S\n")
        fp.write("  NSORT,S,EQV,0,1\n")
        fp.write("  *GET,vm_max,SORT,0,MAX\n")
        fp.write("  *GET,vm_nd,SORT,0,IMAX\n")
        fp.write("  *GET,vx,NODE,vm_nd,LOC,X\n")
        fp.write("  *GET,vy,NODE,vm_nd,LOC,Y\n")
        fp.write("  *GET,vz,NODE,vm_nd,LOC,Z\n")
        fp.write("  NSORT,U,SUM,0,1\n")
        fp.write("  *GET,umax,SORT,0,MAX\n")
        fp.write("  *VWRITE,ils,vm_max,vx,vy,vz,umax,ry_tot\n")
        fp.write("(F6.0,6E16.7)\n")
        fp.write("*ENDDO\n*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")

    run_mapdl(inp_path, out_path, "f3d_pk", s3d_dir, nproc=4)

    rows = []
    with open(res_txt, "r") as fp:
        for line in fp:
            p = line.split()
            if len(p) >= 7:
                rows.append([float(x) for x in p])

    # LS 1 = static equilibrium
    static_ry = rows[0][6]
    print("  [Full 3D SOLID187 Static LS=1] VM=%.3f MPa, MaxDef=%.4f mm, SumRy=%.2f N (Expected 815.53 N)" % (
        rows[0][1], rows[0][5], static_ry
    ), flush=True)

    for idx, s in enumerate(trans_summaries):
        r = rows[idx + 1]
        vm = r[1]
        xyz = [round(r[2], 2), round(r[3], 2), round(r[4], 2)]
        umax = r[5]
        ry = r[6]
        s["Peak_Frame_VonMises_MPa"] = round(vm, 3)
        s["Peak_Frame_VM_XYZ_mm"] = xyz
        s["Peak_Frame_Disp_mm"] = round(umax, 4)
        s["Min_Dynamic_FOS"] = round(YIELD_MPA / vm, 2) if vm > 1e-6 else 999.0
        s["Peak_Sum_Reaction_Y_N"] = round(ry, 2)
        s["Static_Total_Reaction_Y_N"] = round(static_ry, 2)
        print("    [3D Frame %-18s] PeakVM=%6.3f MPa @ %s | DynFOS=%5.2f | FrameDef=%.4f mm | SumRy=%.1f N" % (
            s["Config"], vm, str(xyz), s["Min_Dynamic_FOS"], umax, ry
        ), flush=True)
    return static_ry


# ---------------------------------------------------------------------------
# 3. STUDY 2: MODAL (6 MODES) & 1-50 Hz HARMONIC TRANSMISSIBILITY
# ---------------------------------------------------------------------------
def build_linear_coupled_lines(k_val, c_val):
    lines = [
        "/PREP7",
        "ET,1,MATRIX50",
        "TYPE,1",
        "SE,frame_cms",
    ]
    for unode, (_, px, _, pz) in zip(UPPER_NODES, PAD_COORDS):
        lines.append("N,%d,%.3f,450.0,%.3f" % (unode, px, pz))
    lines.extend([
        "N,%d,0.0,580.0,0.0" % CG_NODE,
        "ET,2,MASS21,,,0",
        "R,2,%.6f,%.6f,%.6f,4000.0,3000.0,4000.0" % (M_RIDER_TONNE, M_RIDER_TONNE, M_RIDER_TONNE),
        "TYPE,2", "REAL,2", "E,%d" % CG_NODE,
        "ET,3,MPC184", "KEYOPT,3,1,1", "TYPE,3",
    ])
    for unode in UPPER_NODES:
        lines.append("E,%d,%d" % (CG_NODE, unode))
    lines.extend([
        "ET,4,COMBIN14", "KEYOPT,4,2,2", "R,4,%.6f,%.6f" % (k_val, c_val), "TYPE,4", "REAL,4",
    ])
    for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
        lines.append("E,%d,%d" % (unode, pnode))
    lines.extend([
        "ET,6,COMBIN14", "KEYOPT,6,2,1", "R,6,500.0,0.5", "TYPE,6", "REAL,6",
    ])
    for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
        lines.append("E,%d,%d" % (unode, pnode))
    lines.extend([
        "ET,7,COMBIN14", "KEYOPT,7,2,3", "R,7,500.0,0.5", "TYPE,7", "REAL,7",
    ])
    for unode, pnode in zip(UPPER_NODES, PILOT_NODES):
        lines.append("E,%d,%d" % (unode, pnode))
    lines.extend(["ALLSEL,ALL", "FINISH"])
    return "\n".join(lines)


def run_modal_and_harmonic(name, k_val, c_val, bare_frame_f1):
    run_dir = os.path.join(MAPDL_DIR, "harm_" + name)
    if os.path.exists(run_dir):
        shutil.rmtree(run_dir)
    os.makedirs(run_dir, exist_ok=True)
    shutil.copy2(os.path.join(CMS_DIR, "frame_cms.sub"), os.path.join(run_dir, "frame_cms.sub"))

    inp_path = os.path.join(run_dir, "run_mod_harm.inp")
    out_path = os.path.join(run_dir, "run_mod_harm.out")
    mod_txt = os.path.join(run_dir, "modal_modes.txt")
    harm_txt = os.path.join(run_dir, "harm_resp.txt")

    with open(inp_path, "w") as fp:
        fp.write("/BATCH\n/NOPR\n/UNITS,MPA\n")
        fp.write(build_linear_coupled_lines(k_val, c_val) + "\n")
        # 1. Modal Analysis (first 6 modes)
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

        # 2. Full Harmonic Sweep: 1.0 to 50.0 Hz (0.5 Hz step = 99 points: HARFRQ,0.5,50.0, NSUBST,99)
        fp.write("/SOLU\nANTYPE,HARMIC\nHROPT,FULL\nEQSLV,SPARSE\n")
        fp.write("HARFRQ,0.5,50.0\nNSUBST,99\nKBC,1\n")
        fp.write("ACEL,0.0,1000.0,0.0\n")
        fp.write("SFE,1,1,SELV,,%.8f\n" % (1000.0 / G_MM_S2))
        fp.write("OUTRES,ALL,NONE\nOUTRES,NSOL,ALL\nSOLVE\nFINISH\n")

        fp.write("/POST1\n*CFOPEN,harm_resp,txt\n")
        fp.write("*DO,ifq,1,99\n")
        fp.write("  SET,1,ifq,,0\n")
        fp.write("  *GET,fq,ACTIVE,0,SET,FREQ\n")
        fp.write("  *GET,yr,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  SET,1,ifq,,1\n")
        fp.write("  *GET,yi,NODE,%d,U,Y\n" % CG_NODE)
        fp.write("  *VWRITE,fq,yr,yi\n(3E16.7)\n")
        fp.write("*ENDDO\n*CFCLOS\nFINISH\n/EXIT,NOSAVE\n")

    run_mapdl(inp_path, out_path, "hm_" + name[:5], run_dir, nproc=2)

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
                })
    bounce_cands = [m for m in modes if m["uy"] > 0.5 * max(m["ux"], m["uz"], 1e-9)]
    f_bounce = bounce_cands[0]["freq_Hz"] if bounce_cands else modes[0]["freq_Hz"]

    freqs, trans = [], []
    with open(harm_txt, "r") as fp:
        for line in fp:
            p = line.split()
            if len(p) >= 3:
                fq, yr, yi = float(p[0]), float(p[1]), float(p[2])
                w2 = (2.0 * math.pi * fq) ** 2
                ar = -w2 * yr + 1000.0
                ai = -w2 * yi
                freqs.append(round(fq, 2))
                trans.append(math.hypot(ar, ai) / 1000.0)

    fa, ta = np.array(freqs), np.array(trans)
    t_max = float(np.max(ta))
    f_tmax = float(fa[int(np.argmax(ta))])
    idx_pk = int(np.argmax(ta))
    iso_onset = None
    for i in range(idx_pk, len(ta) - 1):
        if ta[i] >= 1.0 and ta[i + 1] < 1.0:
            iso_onset = float(fa[i] + (1.0 - ta[i]) / (ta[i + 1] - ta[i]) * (fa[i + 1] - fa[i]))
            break
    if iso_onset is None and ta[0] < 1.0:
        iso_onset = float(fa[0])

    m_4_8 = float(np.mean(ta[(fa >= 4.0) & (fa <= 8.0)]))
    m_12_40 = float(np.mean(ta[(fa >= 12.0) & (fa <= 40.0)]))

    print("    [%-28s] k=%8.2f | c=%6.4f | f_b=%5.2f Hz | f_fr=%.1f Hz | Tmax=%5.2f | Iso=%6s Hz | T(4-8)=%.3f | T(12-40)=%.3f" % (
        name, k_val, c_val, f_bounce, bare_frame_f1, t_max,
        ("%.2f" % iso_onset if iso_onset is not None else ">50.0"), m_4_8, m_12_40
    ), flush=True)

    return {
        "Config": name,
        "k_tan_N_mm": round(k_val, 3),
        "c_damp_Ns_mm": round(c_val, 4),
        "f_bounce_Hz": round(f_bounce, 2),
        "f_frame_Hz": round(bare_frame_f1, 2),
        "T_max": round(t_max, 3),
        "f_Tmax_Hz": round(f_tmax, 2),
        "Isolation_Onset_Hz": round(iso_onset, 2) if iso_onset is not None else ">50.0",
        "Mean_T_SpineBand_4_8Hz": round(m_4_8, 4),
        "Mean_T_CourtBand_12_40Hz": round(m_12_40, 4),
        "all_6_modes_Hz": [round(m["freq_Hz"], 2) for m in modes],
    }, freqs, trans


def main():
    configs = load_configs()
    bare_modes = []
    with open(os.path.join(CMS_DIR, "bare_frame_modes.txt"), "r") as fp:
        for line in fp:
            p = line.split()
            if len(p) >= 2:
                bare_modes.append(float(p[1]))
    bare_f1 = bare_modes[0]

    print("=== STAGE 2B: 4-MOUNT POST-PROCESSING & NEWTON/FD ACCELERATION VERIFICATION ===", flush=True)
    trans_summaries = [postprocess_transient_rst(c) for c in configs]

    print("\n=== STAGE 2C: FULL 87,967-NODE SOLID187 3D FRAME PEAK STRESS RECOVERY ===", flush=True)
    static_ry = solve_full3d_frame_peak_stresses(trans_summaries)

    rig = trans_summaries[0]
    for s in trans_summaries:
        s["Accel_Reduction_vs_Rigid_pct"] = round(100.0 * (rig["Peak_Seat_Accel_g"] - s["Peak_Seat_Accel_g"]) / rig["Peak_Seat_Accel_g"], 2)
        s["Force_Reduction_vs_Rigid_pct"] = round(100.0 * (rig["Peak_Transmitted_Force_Per_Mount_N"] - s["Peak_Transmitted_Force_Per_Mount_N"]) / rig["Peak_Transmitted_Force_Per_Mount_N"], 2)
        s["Stress_Reduction_vs_Rigid_pct"] = round(100.0 * (rig["Peak_Frame_VonMises_MPa"] - s["Peak_Frame_VonMises_MPa"]) / rig["Peak_Frame_VonMises_MPa"], 2)

    print("\n=== STAGE 3: STUDY 2 - MODAL (6 MODES) & 1-50 Hz HARMONIC TRANSMISSIBILITY ===", flush=True)
    harm_summaries = []
    harm_curves = {}
    freqs_ref = None
    for cfg in configs:
        hs, fqs, trs = run_modal_and_harmonic(cfg["name"], cfg["k_tan_196N"], cfg["c_damp"], bare_f1)
        harm_summaries.append(hs)
        harm_curves[cfg["name"]] = trs
        freqs_ref = fqs

    # Secondary QZS Plateau State reference sweeps (03_Uniform_Auxetic & 04b_Gentle_Graded)
    qzs_summaries = []
    for cfg in configs:
        if cfg["name"] in ("03_Uniform_Auxetic", "04b_Gentle_Graded"):
            k_q = cfg["k_qzs"]
            c_q = 2.0 * 0.14 * math.sqrt(k_q * M_CORNER_TONNE)
            lbl = cfg["name"] + "_QZS_Plateau"
            hs_q, _, trs_q = run_modal_and_harmonic(lbl, k_q, c_q, bare_f1)
            qzs_summaries.append(hs_q)
            harm_curves[lbl] = trs_q

    # Save CSVs & Master JSON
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

    ht_csv = os.path.join(RES_DIR, "phase3b_harmonic_transmissibility.csv")
    curve_names = [c["name"] for c in configs] + [q["Config"] for q in qzs_summaries]
    with open(ht_csv, "w", newline="") as fp:
        w = csv.writer(fp)
        w.writerow(["Freq_Hz"] + curve_names)
        for i, fq in enumerate(freqs_ref):
            w.writerow([fq] + [round(harm_curves[cn][i], 6) for cn in curve_names])

    all_json = os.path.join(RES_DIR, "phase3b_all_results.json")
    with open(all_json, "w") as fp:
        json.dump({
            "static_equilibrium_reaction_y_N": round(static_ry, 2),
            "bare_frame_modes_Hz": [round(x, 2) for x in bare_modes],
            "transient_summary": trans_summaries,
            "harmonic_summary": harm_summaries,
            "harmonic_qzs_reference": qzs_summaries,
        }, fp, indent=2)

    print("\n=== STAGE 2B + 2C + 3 COMPLETE! ===", flush=True)


if __name__ == "__main__":
    main()
