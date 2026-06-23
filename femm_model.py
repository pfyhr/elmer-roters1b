"""Load Roters1b model definition directly from FEMM .fem file."""
from __future__ import annotations

from pathlib import Path

INCH_TO_M = 0.0254

# Region boundary loops in point ids (0-based, FEMM indexing).
# These are the canonical Roters1b loops from roters1b.fem.
PLUNGER_LOOP = [12, 13, 20, 19, 8]
COIL_LOOP = [2, 5, 6, 11]
YOKE_LOOP = [0, 1, 4, 3, 7, 10, 9, 18, 11, 6, 5, 2]
OUTER_LOOP = [17, 16, 15, 14]


def _parse_key_value(line: str):
    if "=" not in line:
        return None, None
    k, v = line.split("=", 1)
    return k.strip(), v.strip()


def load_femm(path: Path) -> dict:
    lines = path.read_text(encoding="utf-8").splitlines()

    points_in = {}
    blocks = []
    bh = []
    total_amps = None
    num_points = 0
    in_block = False
    block = {}
    in_bh = False
    bh_n = 0

    i = 0
    while i < len(lines):
        s = lines[i].strip()

        if s.startswith("[NumPoints]"):
            _, v = _parse_key_value(s)
            num_points = int(v)
            for j in range(i + 1, i + 1 + num_points):
                p = lines[j].split()
                pid = j - (i + 1)
                points_in[pid] = (float(p[0]), float(p[1]))
            i += num_points

        elif s == "<BeginBlock>":
            in_block = True
            block = {}
        elif s == "<EndBlock>":
            in_block = False
            blocks.append(block)
        elif in_block:
            k, v = _parse_key_value(s)
            if k is not None:
                if k == "<BlockName>":
                    block["name"] = v.strip('"')
                elif k == "<BHPoints>":
                    bh_n = int(float(v))
                    in_bh = bh_n > 0
                elif in_bh and bh_n == 0:
                    in_bh = False
                else:
                    try:
                        block[k] = float(v)
                    except ValueError:
                        block[k] = v
            elif in_bh and s and not s.startswith("<"):
                p = s.split()
                if len(p) >= 2:
                    bh.append((float(p[0]), float(p[1])))
                    if len(bh) >= bh_n:
                        in_bh = False

        elif s == "<BeginCircuit>":
            pass
        elif s.startswith("<TotalAmps_re>"):
            _, v = _parse_key_value(s)
            total_amps = float(v)

        i += 1

    # Coil turns from block labels section.
    coil_turns = None
    block_names = [b.get("name", "") for b in blocks]
    coil_block_idx = None
    for idx, name in enumerate(block_names, start=1):
        if name.lower() == "coil":
            coil_block_idx = idx
            break

    nlabels = 0
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("[NumBlockLabels]"):
            _, v = _parse_key_value(s)
            nlabels = int(v)
            for j in range(i + 1, i + 1 + nlabels):
                p = lines[j].split()
                if len(p) < 9:
                    continue
                bidx = int(float(p[2]))
                if coil_block_idx is not None and bidx == coil_block_idx:
                    coil_turns = int(float(p[7]))
            break

    # Coil polygon area from FEMM point ids.
    coil_poly = [points_in[i] for i in COIL_LOOP]
    area_in2 = 0.0
    for i in range(len(coil_poly)):
        x1, y1 = coil_poly[i]
        x2, y2 = coil_poly[(i + 1) % len(coil_poly)]
        area_in2 += x1 * y2 - x2 * y1
    area_in2 = abs(0.5 * area_in2)
    area_m2 = area_in2 * INCH_TO_M * INCH_TO_M

    points_m = {k: (v[0] * INCH_TO_M, v[1] * INCH_TO_M) for k, v in points_in.items()}

    return {
        "points_in": points_in,
        "points_m": points_m,
        "bh_curve_b_h": bh,
        "total_amps": total_amps,
        "coil_turns": coil_turns,
        "coil_area_m2": area_m2,
        "coil_j": (total_amps * coil_turns / area_m2) if total_amps and coil_turns else None,
        "loops": {
            "plunger": PLUNGER_LOOP,
            "coil": COIL_LOOP,
            "yoke": YOKE_LOOP,
            "outer": OUTER_LOOP,
        },
    }

