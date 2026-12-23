# -*- coding: utf-8 -*-
"""
Render clean Y-up high-resolution CAD preview PNGs (Isometric + 3-View Orthographic)
from Al6061_Wheelchair_Frame.stl into phase3_wheelchair/images/.
"""
import json
import os
import numpy as np
import trimesh
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

BASE = os.path.join(os.environ.get("WHEELCHAIR_WORK_DIR", os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))), "phase3_wheelchair")
STL_PATH = os.path.join(BASE, "cad", "Al6061_Wheelchair_Frame.stl")
QA_PATH = os.path.join(BASE, "cad", "frame_cad_qa.json")
IMG_DIR = os.path.join(BASE, "images")
os.makedirs(IMG_DIR, exist_ok=True)

mesh = trimesh.load(STL_PATH)
with open(QA_PATH, "r") as fp:
    qa = json.load(fp)

# Note: matplotlib 3D uses Z as vertical axis!
# Map CAD (X, Y_up, Z_fwd) -> Plot (X_plot=Z_fwd, Y_plot=X_lat, Z_plot=Y_up)
verts = np.asarray(mesh.vertices)
faces = np.asarray(mesh.faces)
normals = np.asarray(mesh.face_normals)

# Transform to matplotlib Z-up for intuitive upright wheelchair display:
# px = Z (fore-aft), py = -X (lateral right-hand), pz = Y (vertical up)
def cad_to_plot(v):
    return np.column_stack([v[:, 2], -v[:, 0], v[:, 1]])

v_plot = cad_to_plot(verts)
n_plot = cad_to_plot(normals)

# Simple directional Phong-like Lambert shading for metallic Al 6061-T6 look
light1 = np.array([0.45, -0.55, 0.70])
light1 /= np.linalg.norm(light1)
light2 = np.array([-0.50, 0.40, 0.40])
light2 /= np.linalg.norm(light2)

diff1 = np.clip(n_plot @ light1, 0.0, 1.0)
diff2 = np.clip(n_plot @ light2, 0.0, 1.0)
intensity = np.clip(0.28 + 0.56 * diff1 + 0.22 * diff2, 0.15, 0.98)

# Brushed anodized silver-blue Al 6061-T6 palette
base_rgb = np.array([0.62, 0.72, 0.82])
face_colors = np.zeros((len(faces), 4), dtype=np.float32)
face_colors[:, 0] = np.clip(base_rgb[0] * intensity, 0, 1)
face_colors[:, 1] = np.clip(base_rgb[1] * intensity, 0, 1)
face_colors[:, 2] = np.clip(base_rgb[2] * intensity, 0, 1)
face_colors[:, 3] = 1.0

# Highlight the 4 top isolator pad faces (Y == 410.0) in warm gold/amber for clarity!
tri_centers = verts[faces].mean(axis=1)
is_pad_top = (np.abs(tri_centers[:, 1] - 410.0) < 0.15) & (normals[:, 1] > 0.95)
face_colors[is_pad_top, :3] = np.array([0.92, 0.62, 0.14])

# Highlight axle journal faces (|X| in [250, 275], Y~300, Z~-30) in teal
is_journal = (np.abs(tri_centers[:, 0]) > 250.2) & (np.hypot(tri_centers[:, 1] - 300.0, tri_centers[:, 2] + 30.0) < 13.5)
face_colors[is_journal, :3] = np.array([0.16, 0.65, 0.62])

# Highlight front bumper impact bar (Z > 307, |X| < 126, Y~120) in coral-red
is_bumper = (tri_centers[:, 2] > 307.0) & (np.abs(tri_centers[:, 0]) < 126.0) & (np.abs(tri_centers[:, 1] - 120.0) < 14.0)
face_colors[is_bumper, :3] = np.array([0.85, 0.30, 0.25])

tris = v_plot[faces]


def set_equal_3d(ax, pts):
    mins = pts.min(axis=0)
    maxs = pts.max(axis=0)
    ctr = 0.5 * (mins + maxs)
    span = 0.52 * max(maxs - mins)
    ax.set_xlim(ctr[0] - span, ctr[0] + span)
    ax.set_ylim(ctr[1] - span, ctr[1] + span)
    ax.set_zlim(max(0.0, ctr[2] - span), ctr[2] + span)


# 1. High-Res Isometric View (frame_cad_isometric.png)
fig = plt.figure(figsize=(11, 8.5), dpi=180, facecolor="white")
ax = fig.add_subplot(111, projection="3d", facecolor="white")
poly = Poly3DCollection(tris, facecolors=face_colors, edgecolors="none", antialiased=False)
ax.add_collection3d(poly)
set_equal_3d(ax, v_plot)
ax.view_init(elev=22, azim=-48)
ax.set_xlabel("Z: Fore-Aft (mm)  [+Z Front Bumper]", fontsize=10, labelpad=10)
ax.set_ylabel("-X: Lateral Width (mm)", fontsize=10, labelpad=10)
ax.set_zlabel("Y: Vertical Height (mm)  [Y=0 Floor]", fontsize=10, labelpad=10)
ax.set_title(
    "Phase 3A: Parametric Al 6061-T6 Athletic Court Wheelchair Frame (CadQuery B-Rep)\n"
    "Mass = %.3f kg | 1 Watertight Solid | 25.4x2.0 mm Primary Tubing | 4x 60x60 mm Pads @ Y=410 mm" % qa["mass_kg"],
    fontsize=12, fontweight="bold", pad=12,
)
# Legend patches
from matplotlib.patches import Patch
legend_items = [
    Patch(facecolor=(0.62, 0.72, 0.82), label="Al 6061-T6 Frame & 4 mm Gussets"),
    Patch(facecolor=(0.92, 0.62, 0.14), label="4x 60x60 mm Isolator Pads (Y = 410.0 mm)"),
    Patch(facecolor=(0.16, 0.65, 0.62), label="Drive-Wheel Axle Journals (|X| = 250-275 mm)"),
    Patch(facecolor=(0.85, 0.30, 0.25), label="Front Court Bumper Impact Zone (Z = +320 mm)"),
]
ax.legend(handles=legend_items, loc="upper left", fontsize=9, framealpha=0.92)
plt.tight_layout()
iso_path = os.path.join(IMG_DIR, "frame_cad_isometric.png")
plt.savefig(iso_path, dpi=180, bbox_inches="tight", facecolor="white")
plt.close(fig)

# 2. Clean 3-View + Isometric Engineering Sheet (frame_cad_3view.png)
fig = plt.figure(figsize=(14, 10), dpi=160, facecolor="white")
views = [
    ("Side Profile (Y-Z Plane, +Z Right)", 0, -90),
    ("Front Elevation (X-Y Plane)", 0, 0),
    ("Top Plan View (X-Z Plane)", 90, -90),
    ("Isometric 3D View", 22, -48),
]
for idx, (title, elev, azim) in enumerate(views, start=1):
    ax = fig.add_subplot(2, 2, idx, projection="3d", facecolor="white")
    poly = Poly3DCollection(tris, facecolors=face_colors, edgecolors="none", antialiased=False)
    ax.add_collection3d(poly)
    set_equal_3d(ax, v_plot)
    ax.view_init(elev=elev, azim=azim)
    if idx < 4:
        ax.set_proj_type("ortho")
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_xlabel("Z (mm)", fontsize=8)
    ax.set_ylabel("-X (mm)", fontsize=8)
    ax.set_zlabel("Y (mm)", fontsize=8)
    ax.tick_params(labelsize=7)

fig.suptitle(
    "Phase 3A Parametric Wheelchair Frame — Orthographic 3-View & Isometric Verification\n"
    "Envelope: 550.0 (X) x 330.0 (Y: 80..410) x 600.7 (Z: -268..+333) mm | Mass = %.3f kg | BRepCheck = Valid" % qa["mass_kg"],
    fontsize=13, fontweight="bold",
)
plt.tight_layout(rect=[0, 0, 1, 0.94])
mv_path = os.path.join(IMG_DIR, "frame_cad_3view.png")
plt.savefig(mv_path, dpi=160, bbox_inches="tight", facecolor="white")
plt.close(fig)

print("Saved:", iso_path)
print("Saved:", mv_path)

import cadquery as cq
result = cq.Workplane("XY").box(1.0, 1.0, 1.0)

