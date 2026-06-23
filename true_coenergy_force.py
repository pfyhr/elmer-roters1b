"""Recompute plunger force from TRUE nonlinear co-energy.

Post-mortem of the force gap vs the Roters/FEMM references. Two bugs
in the original post-processing, both fixed here:

1. `coil_coenergy` used W' = 1/2 * J * A — the LINEAR co-energy formula.
   Under deep saturation (B ~ 2.5 T) the true co-energy density is
   w'(B) = B*H(B) - int_0^B H dB', up to ~1.8x larger, and the error is
   displacement-dependent, which distorted the force curve shape.

2. Energy integrals must use the FE-consistent element B (gradients of
   the potential), NOT the smoothed nodal `b` field from BSolver. With
   nodal B the identity int J*A dV = int H*B dV is violated by ~37%;
   with element B it closes to 0.03%.

With both fixes, F = |dW'/dx| at constant current lands on the FEMM
reference with RMSE 0.6 N over the full stroke (4.9 N vs the digitised
Roters book curve). The Elmer field solutions in results_nonlinear/
were correct all along.

Note: in Elmer's axisymmetric MagnetoDynamics2D the VTU "potential" is
A_phi itself (verified: B_r = -dA/dz, B_z = dA/dr + A/r reconstructs
the stored b field to ~1.5% median).

Run:  python3 true_coenergy_force.py
"""
import json
import math
import sys
from pathlib import Path

import meshio
import numpy as np
from matplotlib.path import Path as MplPath

sys.path.insert(0, str(Path(__file__).parent))
from femm_model import load_femm

WORKDIR = Path(__file__).parent
MU0 = 4e-7 * math.pi


def coenergy_tables(bh_b_h):
    bh = np.array(bh_b_h)
    Bt, Ht = bh[:, 0], bh[:, 1]
    Bg = np.linspace(0, 6, 4001)
    Hg = np.interp(Bg, Bt, Ht)
    beyond = Bg > Bt[-1]
    Hg[beyond] = Ht[-1] + (Bg[beyond] - Bt[-1]) / MU0  # vacuum-slope continuation
    w = np.concatenate([[0], np.cumsum(0.5 * (Hg[1:] + Hg[:-1]) * np.diff(Bg))])
    return Bg, Hg, Bg * Hg - w  # B grid, H(B), w'(B)


def true_coenergy(vtu, fem, shift_m, Bg, Hg, wprime_g):
    m = meshio.read(vtu)
    xy = m.points[:, :2]
    tris = next(c.data for c in m.cells if c.type == "triangle")
    Az = m.point_data["potential"].ravel()
    p1, p2, p3 = xy[tris[:, 0]], xy[tris[:, 1]], xy[tris[:, 2]]
    a1, a2, a3 = Az[tris[:, 0]], Az[tris[:, 1]], Az[tris[:, 2]]
    det = (p2[:, 0] - p1[:, 0]) * (p3[:, 1] - p1[:, 1]) - (p3[:, 0] - p1[:, 0]) * (p2[:, 1] - p1[:, 1])
    dadr = ((a2 - a1) * (p3[:, 1] - p1[:, 1]) - (a3 - a1) * (p2[:, 1] - p1[:, 1])) / det
    dadz = ((a3 - a1) * (p2[:, 0] - p1[:, 0]) - (a2 - a1) * (p3[:, 0] - p1[:, 0])) / det
    rc = (p1[:, 0] + p2[:, 0] + p3[:, 0]) / 3.0
    zc = (p1[:, 1] + p2[:, 1] + p3[:, 1]) / 3.0
    ac = (a1 + a2 + a3) / 3.0
    vol = 2 * math.pi * rc * 0.5 * np.abs(det)
    Be = np.hypot(-dadz, dadr + ac / np.maximum(rc, 1e-12))  # element B from A_phi

    pts_m, loops = fem["points_m"], fem["loops"]

    def poly(loop, shift=0.0):
        return MplPath([(pts_m[p][0], pts_m[p][1] + shift) for p in loop])

    cent = np.column_stack([rc, zc])
    iron = poly(loops["plunger"], shift_m).contains_points(cent) | poly(loops["yoke"]).contains_points(cent)
    wp = np.where(iron, np.interp(Be, Bg, wprime_g), Be ** 2 / (2 * MU0))
    return float(np.sum(wp * vol))


def main():
    fem = load_femm(WORKDIR / "roters1b.fem")
    Bg, Hg, wprime_g = coenergy_tables(fem["bh_curve_b_h"])
    sweep = json.load(open(WORKDIR / "nonlinear_sweep_results.json"))
    x_mm, Wp = [], []
    for e in sweep:
        tag = f"disp_{e['disp_mm']:+.2f}mm".replace("+", "p").replace("-", "m").replace(".", "p")
        vtu = WORKDIR / "results_nonlinear" / f"{tag}.vtu"
        if not vtu.exists():
            print("missing", tag)
            continue
        x_mm.append(e["ref_disp_mm"])
        Wp.append(true_coenergy(vtu, fem, e["total_shift_mm"] / 1000.0, Bg, Hg, wprime_g))
        print(f"x={x_mm[-1]:7.3f} mm  W'={Wp[-1]:.4f} J")

    x = np.array(x_mm)
    F = np.abs(np.gradient(np.array(Wp), x / 1000.0))
    ref = json.load(open(WORKDIR / "reference_force_data.json"))
    for name in ("reference_roters", "reference_femm"):
        xr = np.array([d["displacement_mm"] for d in ref[name]])
        Fr = np.array([d["force_N"] for d in ref[name]])
        m = (x >= xr.min()) & (x <= xr.max())
        rmse = math.sqrt(np.mean((F[m] - np.interp(x[m], xr, Fr)) ** 2))
        print(f"RMSE vs {name}: {rmse:.2f} N")

    out = [{"ref_disp_mm": float(a), "coenergy_true_J": float(b), "force_N": float(c)}
           for a, b, c in zip(x, Wp, F)]
    (WORKDIR / "true_coenergy_force.json").write_text(json.dumps(out, indent=2))
    print("Wrote true_coenergy_force.json")


if __name__ == "__main__":
    main()
