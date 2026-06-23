"""Diagnose force curve erratic behavior and regenerate report with mesh diagnostics."""
from __future__ import annotations

import json
import math
from collections import defaultdict
from pathlib import Path

IN_TO_MM = 25.4
LBF_TO_N = 4.4482216152605


def parse_nodes(path: Path):
    nodes = {}
    for line in path.read_text(encoding='utf-8').splitlines():
        p = line.split()
        nid = int(p[0])
        nodes[nid] = (float(p[2]) * 1000.0, float(p[3]) * 1000.0)  # mm
    return nodes


def parse_elements(path: Path):
    elems = []
    for line in path.read_text(encoding='utf-8').splitlines():
        p = line.split()
        body = int(p[1])
        etype = int(p[2])
        conn = tuple(int(x) for x in p[3:])
        if etype == 303:
            elems.append((body, conn))
    return elems


def local_poly_derivative(x, y, win=5):
    n = len(x)
    out = []
    for i in range(n):
        lo = max(0, i - win // 2)
        hi = min(n, i + win // 2 + 1)
        xs = x[lo:hi]
        ys = y[lo:hi]
        x0 = x[i]
        # quadratic fit in shifted variable t=x-x0: y=a t^2 + b t + c
        # normal equations
        s0 = len(xs)
        s1 = s2 = s3 = s4 = 0.0
        sy = sty = st2y = 0.0
        for xv, yv in zip(xs, ys):
            t = xv - x0
            t2 = t * t
            s1 += t
            s2 += t2
            s3 += t2 * t
            s4 += t2 * t2
            sy += yv
            sty += t * yv
            st2y += t2 * yv

        # Solve 3x3 for [a,b,c]
        # [s4 s3 s2][a]=[st2y]
        # [s3 s2 s1][b] [sty]
        # [s2 s1 s0][c] [sy]
        M = [
            [s4, s3, s2, st2y],
            [s3, s2, s1, sty],
            [s2, s1, s0, sy],
        ]
        # gaussian elimination
        for r in range(3):
            piv = M[r][r]
            if abs(piv) < 1e-14:
                piv = 1e-14
            for c in range(r, 4):
                M[r][c] /= piv
            for rr in range(3):
                if rr == r:
                    continue
                fac = M[rr][r]
                for c in range(r, 4):
                    M[rr][c] -= fac * M[r][c]
        a, b, _c = M[0][3], M[1][3], M[2][3]
        _ = a
        out.append(b)
    return out


def rmse(a, b):
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)) / len(a))


def write_svg_overlay(path, series, title, xlab, ylab):
    # series: list of (x,y,color,label,marker)
    w, h = 960, 600
    left, right, top, bottom = 90, 40, 60, 90
    pw, ph = w - left - right, h - top - bottom

    xs_all = [x for xs, _, _, _, _ in series for x in xs]
    ys_all = [y for _, ys, _, _, _ in series for y in ys]
    xmin, xmax = min(xs_all), max(xs_all)
    ymin, ymax = min(ys_all), max(ys_all)
    if abs(xmax - xmin) < 1e-12:
        xmax = xmin + 1.0
    if abs(ymax - ymin) < 1e-12:
        ymax = ymin + 1.0

    def sx(x):
        return left + (x - xmin) / (xmax - xmin) * pw

    def sy(y):
        return top + ph - (y - ymin) / (ymax - ymin) * ph

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}">',
        '<rect x="0" y="0" width="100%" height="100%" fill="white"/>',
        f'<text x="{w/2:.1f}" y="30" text-anchor="middle" font-size="22" font-family="Arial">{title}</text>',
        f'<line x1="{left}" y1="{top+ph}" x2="{left+pw}" y2="{top+ph}" stroke="black" stroke-width="2"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+ph}" stroke="black" stroke-width="2"/>',
    ]

    for xs, ys, color, _label, marker in series:
        pts = ' '.join(f"{sx(x):.2f},{sy(y):.2f}" for x, y in zip(xs, ys))
        out.append(f'<polyline fill="none" stroke="{color}" stroke-width="3" points="{pts}"/>')
        for x, y in zip(xs, ys):
            cx, cy = sx(x), sy(y)
            if marker == 'circle':
                out.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="3.5" fill="{color}"/>')
            elif marker == 'square':
                out.append(f'<rect x="{cx-3:.2f}" y="{cy-3:.2f}" width="6" height="6" fill="{color}"/>')
            elif marker == 'triangle':
                out.append(f'<polygon points="{cx:.2f},{cy-4:.2f} {cx-4:.2f},{cy+4:.2f} {cx+4:.2f},{cy+4:.2f}" fill="{color}"/>')

    nt = 6
    for i in range(nt + 1):
        tx = xmin + (xmax - xmin) * i / nt
        px = sx(tx)
        out.append(f'<line x1="{px:.2f}" y1="{top+ph}" x2="{px:.2f}" y2="{top+ph+8}" stroke="black"/>')
        out.append(f'<text x="{px:.2f}" y="{top+ph+28}" text-anchor="middle" font-size="12" font-family="Arial">{tx:.1f}</text>')
    for i in range(nt + 1):
        ty = ymin + (ymax - ymin) * i / nt
        py = sy(ty)
        out.append(f'<line x1="{left-8}" y1="{py:.2f}" x2="{left}" y2="{py:.2f}" stroke="black"/>')
        out.append(f'<text x="{left-12}" y="{py+4:.2f}" text-anchor="end" font-size="12" font-family="Arial">{ty:.1f}</text>')

    lx = left + pw - 300
    ly = top + 20
    for i, (_xs, _ys, color, label, _m) in enumerate(series):
        yy = ly + 24 * i
        out.append(f'<line x1="{lx}" y1="{yy}" x2="{lx+40}" y2="{yy}" stroke="{color}" stroke-width="3"/>')
        out.append(f'<text x="{lx+50}" y="{yy+5}" font-size="14" font-family="Arial">{label}</text>')

    out.append(f'<text x="{left + pw/2:.1f}" y="{h-24}" text-anchor="middle" font-size="16" font-family="Arial">{xlab}</text>')
    out.append(f'<text x="24" y="{top+ph/2:.1f}" transform="rotate(-90,24,{top+ph/2:.1f})" text-anchor="middle" font-size="16" font-family="Arial">{ylab}</text>')
    out.append('</svg>')
    path.write_text('\n'.join(out), encoding='utf-8')


def write_mesh_svg(nodes, elems, path):
    # Draw material interfaces to expose stair-step geometry.
    edge_bodies = defaultdict(list)
    for body, conn in elems:
        n1, n2, n3 = conn
        for a, b in ((n1, n2), (n2, n3), (n3, n1)):
            k = (a, b) if a < b else (b, a)
            edge_bodies[k].append(body)

    segs = []
    for (a, b), bs in edge_bodies.items():
        if len(bs) == 1 or (len(bs) == 2 and bs[0] != bs[1]):
            r1, z1 = nodes[a]
            r2, z2 = nodes[b]
            segs.append((r1, z1, r2, z2))

    # bounds
    rs = [v[0] for v in nodes.values()]
    zs = [v[1] for v in nodes.values()]
    rmin, rmax = min(rs), max(rs)
    zmin, zmax = min(zs), max(zs)

    w, h = 960, 520
    left, right, top, bottom = 70, 30, 30, 50
    pw, ph = w - left - right, h - top - bottom

    def sx(r):
        return left + (r - rmin) / (rmax - rmin) * pw

    def sy(z):
        return top + ph - (z - zmin) / (zmax - zmin) * ph

    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}">',
        '<rect x="0" y="0" width="100%" height="100%" fill="white"/>',
        '<text x="480" y="22" text-anchor="middle" font-size="20" font-family="Arial">Mesh Interfaces (Current Baseline)</text>',
        '<rect x="70" y="30" width="860" height="440" fill="#f8f9fa" stroke="#999" stroke-width="1"/>',
    ]
    for r1, z1, r2, z2 in segs:
        out.append(f'<line x1="{sx(r1):.2f}" y1="{sy(z1):.2f}" x2="{sx(r2):.2f}" y2="{sy(z2):.2f}" stroke="#1f2937" stroke-width="0.4"/>')

    out.append('<text x="500" y="505" text-anchor="middle" font-size="14" font-family="Arial">r [mm]</text>')
    out.append('<text x="20" y="250" transform="rotate(-90,20,250)" text-anchor="middle" font-size="14" font-family="Arial">z [mm]</text>')
    out.append('</svg>')
    path.write_text('\n'.join(out), encoding='utf-8')


def main():
    root = Path('.')
    data = json.loads((root / 'nonlinear_sweep_results.json').read_text(encoding='utf-8'))
    data = sorted(data, key=lambda d: d['ref_disp_mm'])

    roters = json.loads((root / 'roters_refdata_inch_lbf.json').read_text(encoding='utf-8'))
    femm = json.loads((root / 'femm_refdata_inch_lbf.json').read_text(encoding='utf-8'))
    xr = [float(d['x']) * IN_TO_MM for d in roters]
    yr = [float(d['y']) * LBF_TO_N for d in roters]
    xf = [float(d['x']) * IN_TO_MM for d in femm]
    yf = [float(d['y']) * LBF_TO_N for d in femm]

    xe = [d['ref_disp_mm'] for d in data]
    ye_raw = [abs(d['force_N']) for d in data]

    # Smooth derivative diagnostic: fit force directly with local quadratic on x.
    # Equivalent to denoising the numerical derivative artifacts.
    dy_dx = local_poly_derivative(xe, [d['coenergy_J'] for d in data], win=5)
    ye_smooth = [abs(-v * 1000.0) for v in dy_dx]  # J/mm -> N

    # RMSE using nearest ref point at same x-grid.
    def nearest(xs, ys, x):
        j = min(range(len(xs)), key=lambda i: abs(xs[i] - x))
        return ys[j]

    yr_on_e = [nearest(xr, yr, x) for x in xe]
    yf_on_e = [nearest(xf, yf, x) for x in xe]

    rmse_raw_rot = rmse(ye_raw, yr_on_e)
    rmse_raw_femm = rmse(ye_raw, yf_on_e)
    rmse_s_rot = rmse(ye_smooth, yr_on_e)
    rmse_s_femm = rmse(ye_smooth, yf_on_e)

    write_svg_overlay(
        root / 'force_comparison_diagnostic.svg',
        [
            (xe, ye_raw, '#0b5fff', 'Elmer raw (co-energy finite diff)', 'circle'),
            (xe, ye_smooth, '#7c3aed', 'Elmer smoothed derivative', 'triangle'),
            (xr, yr, '#d9480f', 'Roters reference', 'square'),
            (xf, yf, '#2b8a3e', 'FEMM reference', 'square'),
        ],
        'Force Comparison Diagnostic',
        'Plunger displacement [mm]',
        'Force [N]',
    )

    nodes = parse_nodes(root / 'roters1b' / 'mesh.nodes')
    elems = parse_elements(root / 'roters1b' / 'mesh.elements')
    write_mesh_svg(nodes, elems, root / 'mesh_interfaces.svg')

    report = f'''# Roters1b Nonlinear Replica Report (Diagnostics)

Date: 2026-02-22

## What Is Wrong

The Elmer force curve is jagged because the model uses a **fixed structured mesh with body re-classification** as the plunger moves.
This creates a stair-step material boundary in the air gap and abrupt element ownership changes between displacement steps.
Force is obtained by numerical differentiation of co-energy, which amplifies these step changes.

## Evidence

- Material interface mesh (shows stair-step boundary):

![mesh interfaces](mesh_interfaces.svg)

- Force comparison with raw vs smoothed derivative:

![force diagnostic](force_comparison_diagnostic.svg)

## Quantitative Error

- Raw Elmer RMSE vs Roters: **{rmse_raw_rot:.3f} N**
- Raw Elmer RMSE vs FEMM: **{rmse_raw_femm:.3f} N**
- Smoothed-derivative RMSE vs Roters: **{rmse_s_rot:.3f} N**
- Smoothed-derivative RMSE vs FEMM: **{rmse_s_femm:.3f} N**

## Recommendation

To get physically smooth force like reference, use a **body-fitted moving mesh** (ALE/remeshed geometry) and compute force with Maxwell stress (or virtual work on a smooth energy curve), not finite differences on stair-stepped co-energy.
'''

    nb = {
        'cells': [{'cell_type': 'markdown', 'metadata': {}, 'source': report}],
        'metadata': {
            'kernelspec': {'display_name': 'Python 3', 'language': 'python', 'name': 'python3'},
            'language_info': {'name': 'python', 'version': '3.14'},
        },
        'nbformat': 4,
        'nbformat_minor': 5,
    }
    (root / 'roters1b_report.ipynb').write_text(json.dumps(nb, indent=2), encoding='utf-8')

    print('Wrote mesh_interfaces.svg, force_comparison_diagnostic.svg, roters1b_report.ipynb')
    print('RMSE raw rot/femm:', rmse_raw_rot, rmse_raw_femm)
    print('RMSE smooth rot/femm:', rmse_s_rot, rmse_s_femm)


if __name__ == '__main__':
    main()
