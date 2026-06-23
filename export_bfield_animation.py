from __future__ import annotations

import json
import math
import traceback
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent
RESULTS_JSON = ROOT / 'nonlinear_sweep_results.json'
VTU_DIR = ROOT / 'results_nonlinear'
FRAMES_DIR = ROOT / 'bfield_frames'
GIF_PATH = ROOT / 'bfield_animation.gif'
COLOR_VMIN_T = 0.0
COLOR_VMAX_T = 2.0
COLOR_LEVELS = np.linspace(COLOR_VMIN_T, COLOR_VMAX_T, 65)


def parse_vtu(path: Path):
    root = ET.parse(path).getroot()
    arrays = {}
    unnamed_three = None
    for da in root.iter('DataArray'):
        name = da.attrib.get('Name', '').lower()
        txt = (da.text or '').strip()
        if name:
            arrays[name] = txt
        if da.attrib.get('Name', '') == '' and da.attrib.get('NumberOfComponents', '') == '3' and txt:
            unnamed_three = txt

    bflat = [float(x) for x in arrays['b'].split()]
    bmag = []
    for i in range(len(bflat) // 3):
        bx, by, bz = bflat[3 * i], bflat[3 * i + 1], bflat[3 * i + 2]
        bmag.append(math.sqrt(bx * bx + by * by + bz * bz))

    pflat = [float(x) for x in (unnamed_three or '').split()]
    pts = [(pflat[3 * i], pflat[3 * i + 1], pflat[3 * i + 2]) for i in range(len(pflat) // 3)]
    return pts, bmag


def tag_from_disp(disp_mm: float) -> str:
    return f"disp_{disp_mm:+.2f}mm".replace('+', 'p').replace('-', 'm').replace('.', 'p')


def main() -> None:
    data = json.loads(RESULTS_JSON.read_text(encoding='utf-8'))
    FRAMES_DIR.mkdir(exist_ok=True)

    ordered = []
    for row in data:
        tag = tag_from_disp(float(row['disp_mm']))
        vtu = VTU_DIR / f'{tag}.vtu'
        ordered.append((float(row['ref_disp_mm']), float(row['disp_mm']), vtu))

    # Global color range for consistent comparison across frames.
    global_max = 0.0
    parsed = []
    for ref_mm, disp_mm, vtu in ordered:
        pts, bmag = parse_vtu(vtu)
        local_max = max(bmag) if bmag else 0.0
        global_max = max(global_max, local_max)
        parsed.append((ref_mm, disp_mm, pts, bmag))

    frame_paths = []
    for idx, (ref_mm, disp_mm, pts, bmag) in enumerate(parsed):
        r_mm = [p[0] * 1000.0 for p in pts]
        z_mm = [p[1] * 1000.0 for p in pts]

        # plot the axisymmetric (r,z) half-section "lying down": z horizontal,
        # r vertical — a landscape frame with upright labels.
        tri = mtri.Triangulation(z_mm, r_mm)

        fig, ax = plt.subplots(figsize=(9, 4.2), dpi=120)
        cf = ax.tricontourf(tri, bmag, levels=COLOR_LEVELS, cmap='viridis')
        cbar = fig.colorbar(cf, ax=ax, fraction=0.046, pad=0.02)
        cbar.set_label('|B| [T]')
        cbar.set_ticks(np.linspace(COLOR_VMIN_T, COLOR_VMAX_T, 5))

        ax.set_aspect('equal')
        ax.set_xlim(-105.0, 255.0)
        ax.set_ylim(0.0, 105.0)
        ax.set_xlabel('z [mm]')
        ax.set_ylabel('r [mm]')
        ax.set_title(f'Roters1b |B| field, displacement = {ref_mm:.2f} mm')
        ax.grid(True, alpha=0.15)

        out = FRAMES_DIR / f'frame_{idx:03d}_disp_{ref_mm:05.2f}mm.png'
        fig.tight_layout()
        fig.savefig(out)
        plt.close(fig)
        frame_paths.append(out)

    # Build GIF animation.
    images: list[Image.Image] = []
    for p in frame_paths:
        images.append(Image.open(p).convert('P', palette=Image.ADAPTIVE))

    if images:
        images[0].save(
            GIF_PATH,
            save_all=True,
            append_images=images[1:],
            duration=350,
            loop=0,
            optimize=False,
        )

    print(f'Wrote {len(frame_paths)} frames to {FRAMES_DIR}')
    print(f'Wrote animation: {GIF_PATH}')


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise
