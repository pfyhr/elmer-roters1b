"""High-quality mp4 of the Roters 1b |B| field as the armature pulls in.
Full cross-section (mirrored about r=0), rotated 90° CCW to match the slide.
Sweeps open -> closed gap, dwelling at both ends before the loop.
-> can-llm-sim-em/images/roters1b_bfield_animation.mp4
"""
import os, json
from pathlib import Path
import numpy as np, meshio
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
import matplotlib.animation as animation
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

HERE = Path(__file__).resolve().parent
VTU = HERE / "results_nonlinear"
# Defaults to ./figures; set ROTERS_ANIM_OUT to redirect (e.g. the deck repo).
OUT = Path(os.environ.get("ROTERS_ANIM_OUT", HERE / "figures" / "roters1b_bfield_animation.mp4"))
OUT.parent.mkdir(parents=True, exist_ok=True)
VMAX = 2.5


def tag(disp_mm):
    return f"disp_{disp_mm:+.2f}mm".replace("+", "p").replace("-", "m").replace(".", "p")


rows = json.loads((HERE / "nonlinear_sweep_results.json").read_text())
rows = sorted(rows, key=lambda r: r["ref_disp_mm"], reverse=True)   # open -> closed

frames = []
for r in rows:
    f = VTU / f"{tag(r['disp_mm'])}.vtu"
    if not f.exists():
        continue
    m = meshio.read(f)
    x, y = m.points[:, 0], m.points[:, 1]
    B = np.asarray(m.point_data["b"]); Bmag = np.hypot(B[:, 0], B[:, 1])
    A = np.asarray(m.point_data["potential"]).ravel()
    tris = np.vstack([c.data for c in m.cells if c.type == "triangle"])
    frames.append(dict(mx=-y, x=x, B=Bmag, stream=x*A, tris=tris, ref=r["ref_disp_mm"]))

# global display limits (Xd = -y, Yd = ±x) so the device doesn't jump
GX0 = min(d["mx"].min() for d in frames); GX1 = max(d["mx"].max() for d in frames)
GR = max(d["x"].max() for d in frames)
pad = 0.004
print(f"{len(frames)} sweep frames")

# figsize aspect ~matches the wide-short device so equal-aspect fills it (no dead space)
fig, ax = plt.subplots(figsize=(7.6, 3.4), dpi=140)
fig.subplots_adjust(left=0.01, right=0.87, top=0.90, bottom=0.02)
cax = fig.add_axes([0.885, 0.12, 0.022, 0.76])
fig.colorbar(ScalarMappable(Normalize(0, VMAX), cmap="jet"), cax=cax, label="|B| (T)")

def draw(k):
    d = frames[plan[k]]
    ax.clear()
    for side in (+1, -1):                        # mirror about r=0
        tri = mtri.Triangulation(d["mx"], side*d["x"], d["tris"])
        ax.tripcolor(tri, d["B"], cmap="jet", shading="gouraud", vmin=0, vmax=VMAX)
        ax.tricontour(tri, d["stream"], levels=14, colors="w", linewidths=0.6, alpha=0.9)
    ax.set_xlim(GX0 - pad, GX1 + pad); ax.set_ylim(-GR - pad, GR + pad)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(f"Roters 1b  |B|  —  armature displacement {d['ref']:.1f} mm", fontsize=11)

DWELL = 25                                       # ~1.25 s hold at each end
n = len(frames)
plan = [0]*DWELL + list(range(n)) + [n-1]*DWELL

ani = animation.FuncAnimation(fig, draw, frames=len(plan), blit=False)
writer = animation.FFMpegWriter(fps=20, codec="libx264",
                                extra_args=["-pix_fmt", "yuv420p", "-crf", "18"])
ani.save(OUT, writer=writer, dpi=130)
print("saved", OUT)
