"""Build Roters1b mesh from roters1b.fem definition."""
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from femm_model import load_femm

# Physical groups
PG_AXIS = 1
PG_OUTER = 2
PG_AIR = 11
PG_PLUNGER = 12
PG_COIL = 13
PG_YOKE = 14


def poly(points_m: dict[int, tuple[float, float]], loop: list[int], shift_m: float = 0.0) -> list[tuple[float, float]]:
    out = []
    for pid in loop:
        r, z = points_m[pid]
        if pid in set([12, 13, 20, 19, 8]):
            z += shift_m
        out.append((r, z))
    return out


def add_poly(lines, poly_pts, pid0, lid0, loop0, surf0, lc):
    pids = []
    pid = pid0
    for r, z in poly_pts:
        lines.append(f"Point({pid}) = {{{r:.12e}, {z:.12e}, 0, {lc:.12e}}};")
        pids.append(pid)
        pid += 1
    lids = []
    lid = lid0
    for i in range(len(pids)):
        a, b = pids[i], pids[(i + 1) % len(pids)]
        lines.append(f"Line({lid}) = {{{a}, {b}}};")
        lids.append(lid)
        lid += 1
    lines.append(f"Curve Loop({loop0}) = {{{', '.join(str(x) for x in lids)}}};")
    lines.append(f"Plane Surface({surf0}) = {{{loop0}}};")
    return pid, lid, loop0 + 1, surf0 + 1, surf0, lids


def write_geo(path: Path, shift_m: float = 0.0) -> None:
    fem = load_femm(Path("roters1b.fem"))
    pts = fem["points_m"]
    loops = fem["loops"]

    outer = poly(pts, loops["outer"], shift_m=0.0)
    plunger = poly(pts, loops["plunger"], shift_m=shift_m)
    coil = poly(pts, loops["coil"], shift_m=0.0)
    yoke = poly(pts, loops["yoke"], shift_m=0.0)

    lc_outer = 2.5e-3
    lc_core = 7.0e-4

    lines = [
        'SetFactory("OpenCASCADE");',
        "Mesh.Algorithm = 6;",
        "Mesh.Optimize = 1;",
        "Mesh.OptimizeNetgen = 1;",
    ]
    pid, lid, loop_id, surf_id = 1, 1, 1, 1
    pid, lid, loop_id, surf_id, s_outer, _ = add_poly(lines, outer, pid, lid, loop_id, surf_id, lc_outer)
    pid, lid, loop_id, surf_id, s_plunger, _ = add_poly(lines, plunger, pid, lid, loop_id, surf_id, lc_core)
    pid, lid, loop_id, surf_id, s_coil, _ = add_poly(lines, coil, pid, lid, loop_id, surf_id, lc_core)
    pid, lid, loop_id, surf_id, s_yoke, _ = add_poly(lines, yoke, pid, lid, loop_id, surf_id, lc_core)

    lines += [
        f"air[] = BooleanDifference{{ Surface{{{s_outer}}}; Delete; }}{{ Surface{{{s_plunger}, {s_coil}, {s_yoke}}}; }};",
        "Coherence;",
        "eps = 1e-5;",
    ]

    r_max, z_top = outer[1][0], outer[1][1]
    z_bot = outer[3][1]
    eps = 1e-5
    lines += [
        f"c_axis[] = Curve In BoundingBox{{{-eps:.12e}, {z_bot-eps:.12e}, -eps, {eps:.12e}, {z_top+eps:.12e}, eps}};",
        f"c_right[] = Curve In BoundingBox{{{r_max-eps:.12e}, {z_bot-eps:.12e}, -eps, {r_max+eps:.12e}, {z_top+eps:.12e}, eps}};",
        f"c_bottom[] = Curve In BoundingBox{{{-eps:.12e}, {z_bot-eps:.12e}, -eps, {r_max+eps:.12e}, {z_bot+eps:.12e}, eps}};",
        f"c_top[] = Curve In BoundingBox{{{-eps:.12e}, {z_top-eps:.12e}, -eps, {r_max+eps:.12e}, {z_top+eps:.12e}, eps}};",
    ]

    # Gentle airgap refinement box between plunger OD and coil ID.
    lines += [
        "Field[1] = Box;",
        "Field[1].XMin = 1.58e-2;",
        "Field[1].XMax = 1.82e-2;",
        "Field[1].YMin = -2.0e-2;",
        "Field[1].YMax = 2.1e-1;",
        "Field[1].ZMin = -1.0;",
        "Field[1].ZMax = 1.0;",
        "Field[1].VIn = 1.5e-4;",
        "Field[1].VOut = 2.5e-3;",
        "Background Field = 1;",
    ]

    lines += [
        f"Physical Curve({PG_AXIS}) = {{c_axis[]}};",
        f"Physical Curve({PG_OUTER}) = {{c_right[], c_bottom[], c_top[]}};",
        f"Physical Surface({PG_AIR}) = {{air[]}};",
        f"Physical Surface({PG_PLUNGER}) = {{{s_plunger}}};",
        f"Physical Surface({PG_COIL}) = {{{s_coil}}};",
        f"Physical Surface({PG_YOKE}) = {{{s_yoke}}};",
    ]

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_mesh(output_msh: Path, shift_mm: float = 0.0) -> None:
    geo = output_msh.with_suffix(".geo")
    write_geo(geo, shift_m=shift_mm / 1000.0)
    subprocess.run(["gmsh", "-2", str(geo), "-format", "msh2", "-o", str(output_msh)], check=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="roters1b.msh")
    ap.add_argument("--plunger-shift-mm", type=float, default=0.0)
    args = ap.parse_args()
    write_mesh(Path(args.output), args.plunger_shift_mm)
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()

