"""Run nonlinear Elmer sweep for Roters1b using roters1b.fem as source."""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

from femm_model import INCH_TO_M, load_femm

WORKDIR = Path(".")
RESULTS_DIR = WORKDIR / "results_nonlinear"
RESULTS_DIR.mkdir(exist_ok=True)
IN_TO_MM = 25.4
LBF_TO_N = 4.4482216152605
MU0 = 1.2566370614e-6


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


def parse_nodes(path: Path) -> dict[int, tuple[float, float, float]]:
    nodes = {}
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            p = line.split()
            nodes[int(p[0])] = (float(p[2]), float(p[3]), float(p[4]))
    return nodes


def parse_elements(path: Path):
    elems = []
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            p = line.split()
            elems.append((int(p[1]), int(p[2]), [int(x) for x in p[3:]]))
    return elems


def parse_vtu(path: Path):
    txt = path.read_text(encoding="utf-8")
    end = txt.find("</VTKFile>")
    if end != -1:
        txt = txt[: end + len("</VTKFile>")]
    root = ET.fromstring(txt)
    arrays = {}
    for da in root.iter():
        if not da.tag.endswith("DataArray"):
            continue
        nm = da.attrib.get("Name", "").lower()
        val = (da.text or "").strip()
        if nm:
            arrays[nm] = val
    potential = [float(x) for x in arrays["potential"].split()]
    bflat = [float(x) for x in arrays["b"].split()]
    bvec = [(bflat[3 * i], bflat[3 * i + 1], bflat[3 * i + 2]) for i in range(len(potential))]
    bmag = [math.sqrt(x * x + y * y + z * z) for x, y, z in bvec]
    return potential, bmag, bvec


def tri_area(r1, z1, r2, z2, r3, z3):
    return abs(0.5 * ((r2 - r1) * (z3 - z1) - (r3 - r1) * (z2 - z1)))


def coil_coenergy(nodes, elems, potential, coil_j):
    w = 0.0
    for body, etype, conn in elems:
        if body != 3 or etype != 303:
            continue
        n1, n2, n3 = conn
        r1, z1, _ = nodes[n1]
        r2, z2, _ = nodes[n2]
        r3, z3, _ = nodes[n3]
        area = tri_area(r1, z1, r2, z2, r3, z3)
        rcent = (r1 + r2 + r3) / 3.0
        av = (potential[n1 - 1] + potential[n2 - 1] + potential[n3 - 1]) / 3.0
        vol = 2.0 * math.pi * rcent * area
        w += 0.5 * coil_j * av * vol
    return w


def gradient(x, y):
    n = len(x)
    if n <= 1:
        return [0.0] * n
    out = [0.0] * n
    for i in range(n):
        if i == 0:
            out[i] = (y[1] - y[0]) / (x[1] - x[0])
        elif i == n - 1:
            out[i] = (y[-1] - y[-2]) / (x[-1] - x[-2])
        else:
            out[i] = (y[i + 1] - y[i - 1]) / (x[i + 1] - x[i - 1])
    return out


def interp(xs, ys, x):
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            t = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + t * (ys[i + 1] - ys[i])
    return ys[-1]


def virtual_work_force(x_m, w):
    if len(x_m) < 2:
        return [0.0 for _ in x_m]
    dx = 0.5 * min(abs(x_m[i + 1] - x_m[i]) for i in range(len(x_m) - 1))
    out = []
    for x in x_m:
        wp = interp(x_m, w, min(x_m[-1], x + dx))
        wm = interp(x_m, w, max(x_m[0], x - dx))
        out.append(-((wp - wm) / (2.0 * dx)))
    return out


def write_bh_file(path: Path, bh_curve):
    with path.open("w", encoding="utf-8") as f:
        for b, h in bh_curve:
            f.write(f"{b:.8f} {h:.8f}\n")


def write_sif(path: Path, coil_j: float, ss_iters: int):
    text = f"""Header
  CHECK KEYWORDS Warn
  Mesh DB "." "roters1b"
  Include Path ""
  Results Directory "results"
End

Simulation
  Max Output Level = 5
  Coordinate System = Axi Symmetric
  Coordinate Mapping(3) = 1 2 3
  Simulation Type = Steady State
  Steady State Max Iterations = {ss_iters}
  Output Intervals = 1
  Solver Input File = "{path.name}"
  Post File = "roters1b_nl.ep"
End

Constants
  Permittivity Of Vacuum = 8.854187817e-12
  Permeability Of Vacuum = 1.2566370614e-6
End

Body 1
  Target Bodies(1) = 1
  Equation = 1
  Material = 1
End
Body 2
  Target Bodies(1) = 2
  Equation = 1
  Material = 2
End
Body 3
  Target Bodies(1) = 3
  Equation = 1
  Material = 3
  Body Force = 1
End
Body 4
  Target Bodies(1) = 4
  Equation = 1
  Material = 2
End

Solver 1
  Equation = "MagnetoDynamics2D"
  Procedure = "MagnetoDynamics2D" "MagnetoDynamics2D"
  Variable = "Potential"
  Exec Solver = Always
  Nonlinear System Max Iterations = 60
  Nonlinear System Convergence Tolerance = 1.0e-8
  Nonlinear System Relaxation Factor = 0.9
  Linear System Solver = Iterative
  Linear System Iterative Method = BiCGStab
  Linear System Max Iterations = 1000
  Linear System Convergence Tolerance = 1.0e-11
  Linear System Preconditioning = ILU1
  Linear System ILUT Tolerance = 1.0e-3
  Steady State Convergence Tolerance = 1.0e-7
End

Solver 2
  Equation = "fields"
  Procedure = "MagnetoDynamics2D" "BSolver"
  Exec Solver = After Timestep
  Target Variable = "Potential"
  Linear System Solver = Direct
  Linear System Direct Method = Banded
End

Solver 3
  Equation = "ResultOutput"
  Procedure = "ResultOutputSolve" "ResultOutputSolver"
  Exec Solver = After Timestep
  Output File Name = "roters1b_nl"
  Output Format = "vtu"
  VTU Format = Logical True
  Binary Output = Logical False
End

Equation 1
  Active Solvers(3) = 1 2 3
End

Material 1
  Relative Permeability = 1.0
  Electric Conductivity = 0.0
End
Material 2
  Electric Conductivity = 0.0
  H-B Curve = Variable "dummy"
    Real
      Include "bh_curve_hb.dat"
    End
End
Material 3
  Relative Permeability = 1.0
  Electric Conductivity = 0.0
End

Body Force 1
  Current Density = {coil_j}
End

Boundary Condition 1
  Target Boundaries(1) = 1
  Potential = 0
End
Boundary Condition 2
  Target Boundaries(1) = 2
  Potential = 0
End
"""
    path.write_text(text, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fem", default="roters1b.fem")
    ap.add_argument("--densify", type=int, default=int(os.environ.get("ELMER_DISPLACEMENT_DENSIFY", "1")))
    ap.add_argument("--ss-iters", type=int, default=int(os.environ.get("ELMER_STEADY_STATE_ITERS", "3")))
    ap.add_argument("--base-shift-mm", type=float, default=float(os.environ.get("ELMER_BASE_SHIFT_MM", "0.0")))
    ap.add_argument("--from-index", type=int, default=0)
    ap.add_argument("--to-index", type=int, default=-1)
    args = ap.parse_args()

    fem = load_femm(Path(args.fem))
    if fem["coil_j"] is None:
        raise RuntimeError("Failed to derive coil current density from FEMM file.")
    write_bh_file(WORKDIR / "bh_curve_hb.dat", fem["bh_curve_b_h"])

    roters_raw = json.loads((WORKDIR / "roters_refdata_inch_lbf.json").read_text(encoding="utf-8"))
    ref_roters = sorted(
        [{"displacement_mm": float(d["x"]) * IN_TO_MM, "force_N": float(d["y"]) * LBF_TO_N} for d in roters_raw],
        key=lambda d: d["displacement_mm"],
    )

    x0, x1 = ref_roters[0]["displacement_mm"], ref_roters[-1]["displacement_mm"]
    n = (len(ref_roters) - 1) * max(args.densify, 1) + 1
    disp_ref_mm = [x0 + (x1 - x0) * i / (n - 1) for i in range(n)]
    # Positive reference displacement corresponds to negative plunger shift in current orientation.
    disp_mm = [-x for x in disp_ref_mm]

    sweep = []
    i0 = max(args.from_index, 0)
    i1 = len(disp_mm) - 1 if args.to_index < 0 else min(args.to_index, len(disp_mm) - 1)
    for i in range(i0, i1 + 1):
        dmm = disp_mm[i]
        tag = f"disp_{dmm:+.2f}mm".replace("+", "p").replace("-", "m").replace(".", "p")
        print(f"Running {tag}")
        shift_total = args.base_shift_mm + dmm
        run(["python3", "build_mesh.py", "--output", "roters1b.msh", "--plunger-shift-mm", str(shift_total)])
        if (WORKDIR / "roters1b").exists():
            shutil.rmtree(WORKDIR / "roters1b")
        run(["ElmerGrid", "14", "2", "roters1b.msh", "-autoclean"])

        sif = WORKDIR / "roters1b_nl.sif"
        write_sif(sif, fem["coil_j"], args.ss_iters)

        if (WORKDIR / "results").exists():
            for p in (WORKDIR / "results").glob("roters1b_nl*"):
                p.unlink()
        run(["ElmerSolver", sif.name])

        vtu = WORKDIR / "results" / "roters1b_nl_t0001.vtu"
        ep = WORKDIR / "results" / "roters1b_nl.ep"
        shutil.copy2(vtu, RESULTS_DIR / f"{tag}.vtu")
        shutil.copy2(ep, RESULTS_DIR / f"{tag}.ep")

        nodes = parse_nodes(WORKDIR / "roters1b" / "mesh.nodes")
        elems = parse_elements(WORKDIR / "roters1b" / "mesh.elements")
        potential, bmag, _bvec = parse_vtu(vtu)
        w = coil_coenergy(nodes, elems, potential, fem["coil_j"])
        sweep.append(
            {
                "disp_mm": dmm,
                "ref_disp_mm": disp_ref_mm[i],
                "total_shift_mm": shift_total,
                "coenergy_J": w,
                "bmax_T": max(bmag),
                "coil_j_used_A_per_m2": fem["coil_j"],
            }
        )

    sweep.sort(key=lambda d: d["ref_disp_mm"])
    x_m = [d["ref_disp_mm"] / 1000.0 for d in sweep]
    w = [d["coenergy_J"] for d in sweep]
    force_fd = [-v for v in gradient(x_m, w)]
    force_vw = virtual_work_force(x_m, w)
    for d, f_fd, f_vw in zip(sweep, force_fd, force_vw):
        d["force_raw_N"] = f_fd
        d["force_vw_N"] = f_vw
        d["force_raw_abs_N"] = abs(f_fd)
        d["force_vw_abs_N"] = abs(f_vw)

    (WORKDIR / "nonlinear_sweep_results.json").write_text(json.dumps(sweep, indent=2), encoding="utf-8")
    print("Wrote nonlinear_sweep_results.json")


if __name__ == "__main__":
    main()
