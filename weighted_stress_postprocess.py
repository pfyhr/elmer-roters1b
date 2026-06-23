"""Compute FEMM-style weighted stress tensor force from Elmer results.

This script:
1) Rebuilds each displacement mesh (geometry only, no Elmer solve),
2) Solves Laplace weighting function w in air with w=1 on air-plunger boundary,
   w=0 on all other air boundaries,
3) Integrates weighted Maxwell stress z-force over air in axisymmetric form.
"""
from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

from nonlinear_sweep import MU0, parse_elements, parse_nodes, parse_vtu

WORKDIR = Path(".")
RESULTS_JSON = WORKDIR / "nonlinear_sweep_results.json"
RESULTS_DIR = WORKDIR / "results_nonlinear"


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


def tri_geom(nodes, n1, n2, n3):
    r1, z1, _ = nodes[n1]
    r2, z2, _ = nodes[n2]
    r3, z3, _ = nodes[n3]
    det = (r2 - r1) * (z3 - z1) - (r3 - r1) * (z2 - z1)
    area = abs(0.5 * det)
    if area < 1e-18:
        return area, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (r1 + r2 + r3) / 3.0
    # Shape-function coefficients in (r,z):
    b1 = z2 - z3
    b2 = z3 - z1
    b3 = z1 - z2
    c1 = r3 - r2
    c2 = r1 - r3
    c3 = r2 - r1
    return area, (b1, b2, b3), (c1, c2, c3), (r1 + r2 + r3) / 3.0


def build_edge_body_map(elems):
    edge_bodies = {}
    for _eid, (body, etype, conn) in enumerate(elems, start=1):
        if etype != 303:
            continue
        n1, n2, n3 = conn
        for a, b in ((n1, n2), (n2, n3), (n3, n1)):
            e = (a, b) if a < b else (b, a)
            edge_bodies.setdefault(e, []).append(body)
    return edge_bodies


def build_weight_field(nodes, elems):
    """Solve Laplace equation on air with Dirichlet BCs for weighted stress."""
    air_body = 1
    plunger_body = 2

    air_tris = [(body, etype, conn) for (body, etype, conn) in elems if body == air_body and etype == 303]
    air_nodes = set()
    for _b, _t, conn in air_tris:
        air_nodes.update(conn)

    edge_bodies = build_edge_body_map(elems)

    # Dirichlet on air boundary:
    # w=1 on air-plunger interface, w=0 elsewhere on air boundary.
    w_dirichlet = {}
    for (a, b), bodies in edge_bodies.items():
        uniq = set(bodies)
        if air_body not in uniq:
            continue
        others = [x for x in uniq if x != air_body]
        if not others:
            # External boundary of air
            for nid in (a, b):
                w_dirichlet.setdefault(nid, 0.0)
            continue
        if plunger_body in others:
            for nid in (a, b):
                w_dirichlet[nid] = 1.0
        else:
            for nid in (a, b):
                w_dirichlet.setdefault(nid, 0.0)

    unknown_nodes = sorted(n for n in air_nodes if n not in w_dirichlet)
    uidx = {nid: i for i, nid in enumerate(unknown_nodes)}
    n = len(unknown_nodes)

    rows = [dict() for _ in range(n)]
    rhs = [0.0] * n
    diag = [0.0] * n

    for _body, _etype, conn in air_tris:
        n1, n2, n3 = conn
        area, b, c, _rcent = tri_geom(nodes, n1, n2, n3)
        if area < 1e-18:
            continue
        loc = [n1, n2, n3]
        # k_ij = integral gradNi.gradNj dA = (b_i b_j + c_i c_j)/(4A)
        k = [[0.0] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                k[i][j] = (b[i] * b[j] + c[i] * c[j]) / (4.0 * area)

        for i in range(3):
            ni = loc[i]
            if ni not in uidx:
                continue
            ri = uidx[ni]
            for j in range(3):
                nj = loc[j]
                kij = k[i][j]
                if nj in uidx:
                    cj = uidx[nj]
                    rows[ri][cj] = rows[ri].get(cj, 0.0) + kij
                else:
                    rhs[ri] -= kij * w_dirichlet.get(nj, 0.0)

    for i in range(n):
        diag[i] = rows[i].get(i, 1.0)
        if abs(diag[i]) < 1e-18:
            diag[i] = 1.0

    def matvec(x):
        y = [0.0] * n
        for i in range(n):
            s = 0.0
            for j, v in rows[i].items():
                s += v * x[j]
            y[i] = s
        return y

    # Preconditioned CG
    x = [0.0] * n
    r = rhs[:]
    z = [r[i] / diag[i] for i in range(n)]
    p = z[:]
    rz_old = sum(r[i] * z[i] for i in range(n))
    tol = 1e-10
    max_iter = 3000
    for _ in range(max_iter):
        Ap = matvec(p)
        denom = sum(p[i] * Ap[i] for i in range(n))
        if abs(denom) < 1e-30:
            break
        alpha = rz_old / denom
        for i in range(n):
            x[i] += alpha * p[i]
            r[i] -= alpha * Ap[i]
        rnorm = math.sqrt(sum(v * v for v in r))
        if rnorm < tol:
            break
        z = [r[i] / diag[i] for i in range(n)]
        rz_new = sum(r[i] * z[i] for i in range(n))
        if abs(rz_old) < 1e-30:
            break
        beta = rz_new / rz_old
        for i in range(n):
            p[i] = z[i] + beta * p[i]
        rz_old = rz_new

    w = dict(w_dirichlet)
    for nid, i in uidx.items():
        w[nid] = x[i]
    return w


def weighted_stress_force_z(nodes, elems, bvec, w):
    fz = 0.0
    for body, etype, conn in elems:
        if body != 1 or etype != 303:
            continue
        n1, n2, n3 = conn
        area, b, c, rcent = tri_geom(nodes, n1, n2, n3)
        if area < 1e-18:
            continue
        # grad Ni
        den = 2.0 * area
        dndr = [bb / den for bb in b]
        dndz = [cc / den for cc in c]
        wloc = [w.get(n1, 0.0), w.get(n2, 0.0), w.get(n3, 0.0)]
        dwdr = sum(wloc[i] * dndr[i] for i in range(3))
        dwdz = sum(wloc[i] * dndz[i] for i in range(3))

        br = (bvec[n1 - 1][0] + bvec[n2 - 1][0] + bvec[n3 - 1][0]) / 3.0
        bz = (bvec[n1 - 1][1] + bvec[n2 - 1][1] + bvec[n3 - 1][1]) / 3.0

        # Weighted stress tensor differential z-force density (planar form),
        # with axisymmetric Jacobian in integration below.
        dfz = -0.5 / MU0 * ((bz * bz - br * br) * dwdz + 2.0 * br * bz * dwdr)
        vol = 2.0 * math.pi * max(rcent, 0.0) * area
        fz += dfz * vol
    return fz


def main():
    data = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    for d in data:
        disp_mm = float(d["disp_mm"])
        tag = f"disp_{disp_mm:+.2f}mm".replace("+", "p").replace("-", "m").replace(".", "p")
        vtu = RESULTS_DIR / f"{tag}.vtu"
        if not vtu.exists():
            raise FileNotFoundError(f"Missing VTU for {tag}: {vtu}")

        total_shift = float(d["total_shift_mm"])
        run(["python3", "build_mesh.py", "--output", "roters1b.msh", "--plunger-shift-mm", str(total_shift)])
        if (WORKDIR / "roters1b").exists():
            subprocess.run(["rm", "-rf", "roters1b"], check=True)
        run(["ElmerGrid", "14", "2", "roters1b.msh", "-autoclean"])

        nodes = parse_nodes(WORKDIR / "roters1b" / "mesh.nodes")
        elems = parse_elements(WORKDIR / "roters1b" / "mesh.elements")
        _pot, _bmag, bvec = parse_vtu(vtu)

        w = build_weight_field(nodes, elems)
        fw = weighted_stress_force_z(nodes, elems, bvec, w)
        d["force_wst_N"] = fw
        d["force_wst_abs_N"] = abs(fw)
        print(f"{tag}: weighted stress Fz = {fw:.6f} N")

    RESULTS_JSON.write_text(json.dumps(data, indent=2), encoding="utf-8")
    print(f"Updated {RESULTS_JSON}")


if __name__ == "__main__":
    main()
