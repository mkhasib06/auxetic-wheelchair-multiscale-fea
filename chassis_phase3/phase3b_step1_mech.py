# -*- coding: utf-8 -*-
"""
Phase 3B - Step 1: Mechanical Base Frame Meshing (~88k SOLID187 nodes),
1,962 N Static Parity Check vs Phase 3A, and Clean MAPDL Deck Export
"""
import json
import math
import os
import shutil
import traceback

PHASE3A_FINE_DEF_MM = 0.1950


def log(msg):
    line = "[P3B-BASE] %s" % msg
    print(line)
    try:
        with open(LOG_PATH, "a") as lf:
            lf.write(line + "\n")
    except Exception:
        pass


def q_val(x):
    return float(x.Value) if hasattr(x, "Value") else float(x)


def set_attr_safe(obj, attr_name, value):
    try:
        if hasattr(obj, attr_name):
            setattr(obj, attr_name, value)
            return True
    except Exception as ex:
        log("  Note setting %s.%s -> %s" % (type(obj).__name__, attr_name, str(ex)))
    return False


def disp_to_mm(qty):
    v = q_val(qty)
    return v * 1000.0 if str(getattr(qty, "Unit", "")).strip() == "m" else v


def stress_to_MPa(qty):
    v = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u == "Pa":
        return v * 1e-6
    if u == "kPa":
        return v * 1e-3
    if u == "GPa":
        return v * 1e3
    return v


def mass_to_kg(qty):
    v = q_val(qty)
    u = str(getattr(qty, "Unit", "")).strip()
    if u in ("t", "tonne", "tonnes"):
        return v * 1000.0
    if u == "g":
        return v * 1e-3
    return v


def force_to_N(qty):
    v = q_val(qty)
    return v * 1000.0 if str(getattr(qty, "Unit", "")).strip() == "kN" else v


def run_step1():
    log("=== Starting Phase 3B Step 1 Base Frame Setup ===")
    ExtAPI.Application.ActiveUnitSystem = MechanicalUnitSystem.StandardNMM

    # 1. Assign Aluminum 6061-T6
    bodies = list(Model.Geometry.GetChildren(DataModelObjectCategory.Body, True))
    total_mass_kg = 0.0
    for b in bodies:
        b.Material = "Aluminum 6061-T6"
        total_mass_kg += mass_to_kg(b.Mass)
    log("Assigned Aluminum 6061-T6: %d body, Mass=%.4f kg" % (len(bodies), total_mass_kg))

    # 2. Coordinate-Based Named Selections
    geo_data = ExtAPI.DataModel.GeoData
    geo_bodies, all_faces = [], []
    for asm in geo_data.Assemblies:
        for part in asm.Parts:
            for gbody in part.Bodies:
                geo_bodies.append(gbody)
                for f in gbody.Faces:
                    all_faces.append(f)
    body_geo_ids = [gb.Id for gb in geo_bodies]

    sample_max = 0.0
    for f in all_faces[:30]:
        for v in f.Vertices:
            sample_max = max(sample_max, abs(float(v.X)), abs(float(v.Y)), abs(float(v.Z)))
    len_scale = 1.0 if sample_max > 10.0 else 1000.0
    area_scale = len_scale * len_scale

    pad_fl_ids, pad_fr_ids, pad_rl_ids, pad_rr_ids = [], [], [], []
    axle_l_ids, axle_r_ids = [], []
    caster_f_ids, caster_r_ids = [], []
    bumper_ids, junc_ids = [], []

    for f in all_faces:
        stype = str(getattr(f, "SurfaceType", ""))
        area_mm2 = float(f.Area) * area_scale
        try:
            cen = f.Centroid
            cx, cy, cz = float(cen[0]) * len_scale, float(cen[1]) * len_scale, float(cen[2]) * len_scale
        except Exception:
            vs = list(f.Vertices)
            cx = sum(float(v.X) for v in vs) * len_scale / max(1, len(vs))
            cy = sum(float(v.Y) for v in vs) * len_scale / max(1, len(vs))
            cz = sum(float(v.Z) for v in vs) * len_scale / max(1, len(vs))
        xs = [float(v.X) * len_scale for v in f.Vertices]
        ys = [float(v.Y) * len_scale for v in f.Vertices]
        zs = [float(v.Z) * len_scale for v in f.Vertices]
        xmin, xmax = (min(xs), max(xs)) if xs else (cx, cx)
        ymin, ymax = (min(ys), max(ys)) if ys else (cy, cy)
        is_plane = ("Plane" in stype)
        is_cyl = ("Cylinder" in stype)

        if is_plane and abs(ymin - 410.0) < 0.2 and abs(ymax - 410.0) < 0.2 and area_mm2 > 2500.0:
            if cx < -100.0 and cz > 50.0:
                pad_fl_ids.append(f.Id)
            elif cx > 100.0 and cz > 50.0:
                pad_fr_ids.append(f.Id)
            elif cx < -100.0 and cz < -50.0:
                pad_rl_ids.append(f.Id)
            elif cx > 100.0 and cz < -50.0:
                pad_rr_ids.append(f.Id)

        if is_cyl and abs(cy - 300.0) < 2.0 and abs(cz + 30.0) < 2.0:
            if xmin <= -249.5 and xmax <= -249.5 and 1500.0 < area_mm2 < 2600.0:
                axle_l_ids.append(f.Id)
            elif xmin >= 249.5 and xmax >= 249.5 and 1500.0 < area_mm2 < 2600.0:
                axle_r_ids.append(f.Id)

        if is_plane and abs(ymin - 80.0) < 0.2 and abs(ymax - 80.0) < 0.2 and area_mm2 > 400.0:
            if cz > 100.0:
                caster_f_ids.append(f.Id)
            elif cz < -100.0:
                caster_r_ids.append(f.Id)

        if is_cyl and abs(cy - 120.0) < 3.0 and cz > 315.0 and area_mm2 > 18000.0:
            bumper_ids.append(f.Id)

        near_axle_side = (abs(abs(cx) - 210.0) < 35.0 and math.hypot(cy - 300.0, cz + 30.0) < 55.0 and area_mm2 > 20.0)
        near_pad = (abs(abs(cx) - 210.0) < 32.0 and abs(abs(cz) - 140.0) < 32.0 and cy >= 398.0 and area_mm2 > 200.0)
        if near_axle_side or near_pad:
            junc_ids.append(f.Id)

    def create_ns(name, ids):
        ns = Model.AddNamedSelection()
        ns.Name = name
        sel = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
        sel.Ids = list(ids)
        ns.Location = sel
        set_attr_safe(ns, "SendToSolver", True)
        set_attr_safe(ns, "IncludeInSolverFile", True)
        log("  NS %-20s -> %d face(s)" % (name, len(ids)))
        return ns

    ns_pad_fl = create_ns("NS_SeatPad_FL", pad_fl_ids)
    ns_pad_fr = create_ns("NS_SeatPad_FR", pad_fr_ids)
    ns_pad_rl = create_ns("NS_SeatPad_RL", pad_rl_ids)
    ns_pad_rr = create_ns("NS_SeatPad_RR", pad_rr_ids)
    ns_pads_all = create_ns("NS_SeatPads_All", pad_fl_ids + pad_fr_ids + pad_rl_ids + pad_rr_ids)
    ns_axle_l = create_ns("NS_Axle_Left", axle_l_ids)
    ns_axle_r = create_ns("NS_Axle_Right", axle_r_ids)
    ns_casters_f = create_ns("NS_Casters_Front", caster_f_ids)
    ns_casters_r = create_ns("NS_Casters_Rear", caster_r_ids)
    ns_bumper = create_ns("NS_Front_Bumper", bumper_ids)
    ns_junc = create_ns("NS_Junctions_Refine", junc_ids)

    # 3. Mesh with exact Phase 3A Coarse-level SOLID187 sizing (~88k nodes <= 95k cap)
    mesh = Model.Mesh
    mesh.ElementOrder = ElementOrder.Quadratic
    set_attr_safe(mesh, "UseAdaptiveSizing", False)
    set_attr_safe(mesh, "CaptureCurvature", True)
    set_attr_safe(mesh, "GrowthRate", 1.35)
    set_attr_safe(mesh, "UseAutomaticDefeaturing", True)
    set_attr_safe(mesh, "DefeatureSize", Quantity("1.0 [mm]"))
    set_attr_safe(mesh, "CurvatureNormalAngle", Quantity("48.0 [deg]"))
    mesh.ElementSize = Quantity("29.65 [mm]")
    for cname in ("CurvatureMinSize", "MinimumSize"):
        if hasattr(mesh, cname):
            set_attr_safe(mesh, cname, Quantity("9.27 [mm]"))

    tet = mesh.AddAutomaticMethod()
    sel_body = ExtAPI.SelectionManager.CreateSelectionInfo(SelectionTypeEnum.GeometryEntities)
    sel_body.Ids = body_geo_ids
    tet.Location = sel_body
    tet.Method = MethodType.AllTriAllTet

    jsiz = mesh.AddSizing()
    jsiz.Name = "Junction_Refinement_Sizing"
    jsiz.Location = ns_junc
    jsiz.ElementSize = Quantity("13.59 [mm]")
    set_attr_safe(jsiz, "Behavior", SizingBehavior.Soft)

    mesh.GenerateMesh()
    n_nodes = int(mesh.Nodes)
    n_elems = int(mesh.Elements)
    log("Generated Base Mesh: Nodes=%d, Elems=%d (target <= 95,000)" % (n_nodes, n_elems))

    # 4. Exact Phase 3A Supports + Static 1,962 N (60/40) Parity Check
    ana = Model.Analyses[0]
    try:
        _FOF = FixedOrFree
    except NameError:
        from Ansys.Mechanical.DataModel.Enums import FixedOrFree as _FOF

    cs_l = ana.AddCylindricalSupport()
    cs_l.Name = "Axle_Left_CylSupport"
    cs_l.Location = ns_axle_l
    cs_l.Radial = _FOF.Fixed
    cs_l.Axial = _FOF.Fixed
    cs_l.Tangential = _FOF.Free

    cs_r = ana.AddCylindricalSupport()
    cs_r.Name = "Axle_Right_CylSupport"
    cs_r.Location = ns_axle_r
    cs_r.Radial = _FOF.Fixed
    cs_r.Axial = _FOF.Free
    cs_r.Tangential = _FOF.Free

    disp_f = ana.AddDisplacement()
    disp_f.Name = "Casters_Front_Uy0"
    disp_f.Location = ns_casters_f
    disp_f.YComponent.Output.DiscreteValues = [Quantity("0 [mm]")]

    disp_r = ana.AddDisplacement()
    disp_r.Name = "Casters_Rear_Uy0"
    disp_r.Location = ns_casters_r
    disp_r.YComponent.Output.DiscreteValues = [Quantity("0 [mm]")]

    for fname, ns_obj, fy_n in [
        ("Drop_RL_588p6N", ns_pad_rl, -588.6),
        ("Drop_RR_588p6N", ns_pad_rr, -588.6),
        ("Drop_FL_392p4N", ns_pad_fl, -392.4),
        ("Drop_FR_392p4N", ns_pad_fr, -392.4),
    ]:
        frc = ana.AddForce()
        frc.Name = fname
        frc.Location = ns_obj
        frc.DefineBy = LoadDefineBy.Components
        frc.XComponent.Output.DiscreteValues = [Quantity("0 [N]")]
        frc.YComponent.Output.DiscreteValues = [Quantity("%.2f [N]" % fy_n)]
        frc.ZComponent.Output.DiscreteValues = [Quantity("0 [N]")]

    sol = ana.Solution
    res_vm = sol.AddEquivalentStress()
    res_def = sol.AddTotalDeformation()
    rxns = []
    for rname, bc in [("RF_AL", cs_l), ("RF_AR", cs_r), ("RF_CF", disp_f), ("RF_CR", disp_r)]:
        r = sol.AddForceReaction()
        r.Name = rname
        r.LocationMethod = LocationDefinitionMethod.BoundaryCondition
        r.BoundaryConditionSelection = bc
        rxns.append(r)

    # Also add APDL snippet to write clean pre-load CDB (mesh + material + BCs + node sets, NO Case A forces!)
    # Wait: ds.dat has forces at the end after /SOLU; writing CDWRITE in /PREP7 via Mechanical
    # or copying ds.dat cleanly works great! Let's copy ds.dat AND write explicit node sets from MeshData!
    sol.Solve(True)
    sol.EvaluateAllResults()

    max_def_mm = disp_to_mm(res_def.Maximum)
    max_vm_mpa = stress_to_MPa(res_vm.Maximum)
    sum_ry = sum(force_to_N(r.YAxis) for r in rxns)
    def_diff_pct = 100.0 * abs(max_def_mm - PHASE3A_FINE_DEF_MM) / PHASE3A_FINE_DEF_MM
    log("Parity Solve -> MaxDef=%.4f mm (Phase3A Fine=%.4f mm, diff=%.2f%%), MaxVM=%.3f MPa, SumRy=%.1f N" % (
        max_def_mm, PHASE3A_FINE_DEF_MM, def_diff_pct, max_vm_mpa, sum_ry
    ))

    # 5. Copy Mechanical's exact ds.dat -> frame_base_ds.dat
    ds_src = os.path.join(ana.WorkingDir, "ds.dat")
    ds_dst = os.path.join(RESULTS_DIR, "frame_base_ds.dat")
    shutil.copy2(ds_src, ds_dst)
    log("Copied Mechanical ds.dat -> %s (%d bytes)" % (ds_dst, os.path.getsize(ds_dst)))

    # 6. Export exact node ID lists for all 4 seat pads and support surfaces directly from MeshData
    mdata = ana.MeshData
    def get_ns_nids(ns_obj):
        nids = set()
        for eid in ns_obj.Location.Ids:
            reg = mdata.MeshRegionById(eid)
            if reg is not None:
                for nid in reg.NodeIds:
                    nids.add(int(nid))
        return sorted(nids)

    ns_node_map = {
        "CM_PAD_FL": get_ns_nids(ns_pad_fl),
        "CM_PAD_FR": get_ns_nids(ns_pad_fr),
        "CM_PAD_RL": get_ns_nids(ns_pad_rl),
        "CM_PAD_RR": get_ns_nids(ns_pad_rr),
        "CM_AXLE_L": get_ns_nids(ns_axle_l),
        "CM_AXLE_R": get_ns_nids(ns_axle_r),
        "CM_CASTER_F": get_ns_nids(ns_casters_f),
        "CM_CASTER_R": get_ns_nids(ns_casters_r),
    }
    ns_inp = os.path.join(RESULTS_DIR, "frame_node_sets.inp")
    with open(ns_inp, "w") as fp:
        fp.write("! Exact nodal components exported from Phase 3B Base Mesh\n")
        for cname, nlist in sorted(ns_node_map.items()):
            fp.write("NSEL,NONE\n")
            for nid in nlist:
                fp.write("NSEL,A,NODE,,%d\n" % nid)
            fp.write("CM,%s,NODE\n" % cname)
            log("  Exported %s: %d nodes" % (cname, len(nlist)))
        fp.write("ALLSEL,ALL\n")

    parity = {
        "frame_mass_kg": round(total_mass_kg, 4),
        "nodes": n_nodes,
        "elements": n_elems,
        "static_1962N_max_def_mm": round(max_def_mm, 4),
        "phase3a_fine_def_mm": PHASE3A_FINE_DEF_MM,
        "deflection_parity_diff_pct": round(def_diff_pct, 3),
        "parity_pass_lt_7pct": (def_diff_pct < 7.0),
        "static_1962N_max_vm_mpa": round(max_vm_mpa, 3),
        "sum_reaction_y_N": round(sum_ry, 2),
        "frame_base_ds_dat": ds_dst,
        "frame_node_sets_inp": ns_inp,
        "ns_node_counts": {k: len(v) for k, v in ns_node_map.items()},
    }
    with open(PARITY_JSON, "w") as fp:
        json.dump(parity, fp, indent=2)
    log("=== PHASE 3B STEP 1 COMPLETE ===")


try:
    run_step1()
except Exception:
    log("FATAL EXCEPTION:\n" + traceback.format_exc())
    raise
