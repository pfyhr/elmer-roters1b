"""Figures for the can-llm-sim deck Roters slides:
  1) roters1b_before.svg   -- buggy ½∫J·A force (~4x low) vs Roters & FEMM refs.
  2) roters1b_after.svg    -- the FIXED co-energy force, now on the references.
  3) roters1b_fluxmap.png  -- FEM |B| at the closed gap, rotated 90° CCW
     (axisymmetric: flux lines = contours of r*A).
"""
import os, glob, json, numpy as np, meshio
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, matplotlib.tri as mtri
HERE = os.path.dirname(os.path.abspath(__file__)) + "/"
# Output dir defaults to ./figures; set ROTERS_FIG_OUT to redirect (e.g. the deck repo).
OUT = os.environ.get("ROTERS_FIG_OUT", HERE + "figures") + "/"
os.makedirs(OUT, exist_ok=True)

ref = json.load(open(HERE + "reference_force_data.json"))
rot = ref["reference_roters"]; fem = ref["reference_femm"]
sweep = json.load(open(HERE + "nonlinear_sweep_results.json"))
fixed = json.load(open(HERE + "true_coenergy_force.json"))

rx = [p["displacement_mm"] for p in rot]; rf = [p["force_N"] for p in rot]
fx = [p["displacement_mm"] for p in fem]; ff = [p["force_N"] for p in fem]
bs = sorted(sweep, key=lambda p: p["ref_disp_mm"])
bx = [p["ref_disp_mm"] for p in bs]; bf = [p["force_raw_abs_N"] for p in bs]
ts = sorted(fixed, key=lambda p: p["ref_disp_mm"])
tx = [p["ref_disp_mm"] for p in ts]; tf = [p["force_N"] for p in ts]


def refs(ax):
    ax.plot(fx, ff, "-", color="0.6", lw=1.2, label="FEMM reference")
    ax.plot(rx, rf, "s-", color="tab:green", lw=2, ms=4, label="Roters 1941 reference")


# ---------- 1) before ----------
fig, ax = plt.subplots(figsize=(5.8, 4.2))
refs(ax)
ax.plot(bx, bf, "o--", color="tab:red", lw=2, ms=4, label="Elmer ½∫J·A (buggy)")
ax.annotate("~4× low\nat closed gap", (bx[0], bf[0]), xytext=(7, 33),
            fontsize=10, color="tab:red",
            arrowprops=dict(arrowstyle="->", color="tab:red"))
ax.set_xlim(-1, 39); ax.set_ylim(0, 110)
ax.set_xlabel("armature displacement (mm)  [0 = closed gap]")
ax.set_ylabel("axial force (N)")
ax.set_title("Before — co-energy force sits ~4× low")
ax.grid(alpha=.3); ax.legend(fontsize=9, loc="upper left")
fig.tight_layout(); fig.savefig(OUT + "roters1b_before.svg", bbox_inches="tight")
print("saved roters1b_before.svg")

# ---------- 2) after ----------
fig, ax = plt.subplots(figsize=(5.8, 4.2))
refs(ax)
ax.plot(tx, tf, "o-", color="tab:blue", lw=2, ms=4, label="Elmer fixed ∫B·dH")
ax.set_xlim(-1, 39); ax.set_ylim(0, 110)
ax.set_xlabel("armature displacement (mm)  [0 = closed gap]")
ax.set_ylabel("axial force (N)")
ax.set_title("After — within 4.9 N of the textbook")
ax.grid(alpha=.3); ax.legend(fontsize=9, loc="upper left")
fig.tight_layout(); fig.savefig(OUT + "roters1b_after.svg", bbox_inches="tight")
print("saved roters1b_after.svg")

# ---------- 3) flux map: FULL cross-section (mirror about r=0), rotated 90° CCW ----------
def tag(disp_mm):  # same filename convention the sweep/animation use
    return f"disp_{disp_mm:+.2f}mm".replace("+", "p").replace("-", "m").replace(".", "p")

# Pick the closed-gap frame (smallest reference displacement) from whatever the
# sweep actually produced — don't hard-code a filename that may only exist as a
# stale leftover on the dev box (fresh-machine reproducibility).
closed = min(sweep, key=lambda p: p["ref_disp_mm"])
vtu = HERE + f"results_nonlinear/{tag(closed['disp_mm'])}.vtu"
if not os.path.exists(vtu):
    cands = sorted(glob.glob(HERE + "results_nonlinear/*.vtu"))
    if not cands:
        raise SystemExit("no results_nonlinear/*.vtu found — run nonlinear_sweep.py first")
    vtu = cands[0]
m = meshio.read(vtu)
pts = m.points[:, :2]; x, y = pts[:, 0], pts[:, 1]
B = np.asarray(m.point_data["b"]); Bmag = np.hypot(B[:, 0], B[:, 1])
A = np.asarray(m.point_data["potential"]).ravel()
stream = x * A                                       # axisymmetric stream fn (physical r = x)
tris = np.vstack([c.data for c in m.cells if c.type == "triangle"])

fig, ax = plt.subplots(figsize=(6.2, 3.4))
tpc = None
for side in (+1, -1):                                # mirror about the r=0 axis
    tri = mtri.Triangulation(-y, side*x, tris)       # + rotate 90° CCW: (r,z)->(-z, ±r)
    tpc = ax.tripcolor(tri, Bmag, cmap="jet", shading="gouraud", vmin=0, vmax=2.5)
    ax.tricontour(tri, stream, levels=14, colors="w", linewidths=0.6, alpha=0.9)
ax.set_aspect("equal"); ax.axis("off")
cb = fig.colorbar(tpc, ax=ax, shrink=0.8, pad=0.02)
cb.set_label("|B| (T)")
ax.set_title("FEM |B| at closed gap", fontsize=10)
fig.savefig(OUT + "roters1b_fluxmap.png", dpi=150, bbox_inches="tight")
print("saved roters1b_fluxmap.png | Bmax", round(Bmag.max(), 2), "T")
