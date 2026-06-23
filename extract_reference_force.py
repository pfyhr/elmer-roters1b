"""Extract reference force curves from force_reference_frame0.png.

Outputs metric data in JSON:
- reference_roters: marker points
- reference_femm: digitized line
"""
from __future__ import annotations

import json
import subprocess
from collections import deque, defaultdict
from pathlib import Path

IMG = Path('force_reference_frame0.png')
OUT = Path('reference_force_data.json')


def black_pixels(path: Path):
    p = subprocess.run(
        f"convert {path} -depth 8 txt:-",
        shell=True,
        check=True,
        text=True,
        stdout=subprocess.PIPE,
    )
    pts = set()
    for line in p.stdout.splitlines():
        if not line or line.startswith('#'):
            continue
        if '(0)' not in line:
            continue
        a = line.split(':', 1)[0]
        x, y = a.split(',')
        pts.add((int(x), int(y)))
    return pts


def components(pts: set[tuple[int, int]]):
    vis = set()
    comps = []
    for p0 in pts:
        if p0 in vis:
            continue
        q = deque([p0])
        vis.add(p0)
        comp = []
        while q:
            x, y = q.popleft()
            comp.append((x, y))
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    if dx == 0 and dy == 0:
                        continue
                    n = (x + dx, y + dy)
                    if n in pts and n not in vis:
                        vis.add(n)
                        q.append(n)
        comps.append(comp)
    return comps


def px_to_units(x: float, y: float):
    # Calibrated from tick positions in the image.
    # x ticks: 0 in at x=70, 1.4 in at x=487
    # y ticks: 0 lbf at y=300, 25 lbf at y=9
    x_in = (x - 70.0) * (1.4 / (487.0 - 70.0))
    y_lbf = (300.0 - y) * (25.0 / (300.0 - 9.0))
    x_mm = x_in * 25.4
    y_N = y_lbf * 4.4482216152605
    return x_in, y_lbf, x_mm, y_N


def main() -> None:
    black = black_pixels(IMG)

    # Focus on plot interior to avoid labels.
    pts = {
        (x, y)
        for (x, y) in black
        if 64 <= x <= 529 and 20 <= y <= 296 and y <= 288
    }

    comps = components(pts)
    comps.sort(key=len, reverse=True)

    # FEMM line: largest connected component in plot interior.
    femm_comp = comps[0]
    by_x = defaultdict(list)
    for x, y in femm_comp:
        by_x[x].append(y)

    femm = []
    for x in sorted(by_x):
        ys = sorted(by_x[x])
        y = ys[len(ys) // 2]
        x_in, y_lbf, x_mm, y_N = px_to_units(x, y)
        if 0.0 <= x_in <= 1.5 and 0.0 <= y_lbf <= 30.0:
            femm.append(
                {
                    'x_px': x,
                    'y_px': y,
                    'displacement_in': x_in,
                    'force_lbf': y_lbf,
                    'displacement_mm': x_mm,
                    'force_N': y_N,
                }
            )

    # Roters markers: near-circular components with area ~37 px, excluding legend dots around y~165.
    roters = []
    for c in comps:
        n = len(c)
        xs = [p[0] for p in c]
        ys = [p[1] for p in c]
        w = max(xs) - min(xs) + 1
        h = max(ys) - min(ys) + 1
        if n == 37 and w <= 9 and h <= 9:
            cx = sum(xs) / n
            cy = sum(ys) / n
            # remove legend markers near y~165 (right side legend only)
            if cx > 250 and 160 <= cy <= 172:
                continue
            x_in, y_lbf, x_mm, y_N = px_to_units(cx, cy)
            if 0.0 <= x_in <= 1.55 and 0.0 <= y_lbf <= 30.0:
                roters.append(
                    {
                        'x_px': cx,
                        'y_px': cy,
                        'displacement_in': x_in,
                        'force_lbf': y_lbf,
                        'displacement_mm': x_mm,
                        'force_N': y_N,
                    }
                )

    roters.sort(key=lambda d: d['displacement_in'])

    data = {
        'calibration': {
            'x_zero_px': 70.0,
            'x_1p4in_px': 487.0,
            'y_zero_lbf_px': 300.0,
            'y_25lbf_px': 9.0,
        },
        'reference_roters': roters,
        'reference_femm': femm,
    }
    OUT.write_text(json.dumps(data, indent=2), encoding='utf-8')
    print(f'Wrote {OUT}')
    print(f'Roters points: {len(roters)}')
    print(f'FEMM samples: {len(femm)}')


if __name__ == '__main__':
    main()
