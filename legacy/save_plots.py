"""Save geometry plots as PNG files for review."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import sys
sys.path.insert(0, '.')
from geometry import POINTS_M, POINTS_INCH, BH_CURVE
from geometry import PLUNGER_BOUNDARY, COIL_BOUNDARY, YOKE_OUTER

def plot_region(ax, point_ids, points, color, label, alpha=0.3):
    coords = [points[i] for i in point_ids]
    coords.append(coords[0])
    xs, ys = zip(*coords)
    ax.fill(xs, ys, alpha=alpha, color=color, label=label)
    ax.plot(xs, ys, '-', color=color, linewidth=1.5)

# --- Main geometry plot (inches) ---
pts = POINTS_INCH

fig, axes = plt.subplots(1, 2, figsize=(16, 8))

ax = axes[0]
ax.set_title('Full Domain (inches)')
outer_with_axis = [17, 16, 15, 14, 8, 12]
plot_region(ax, outer_with_axis, pts, 'lightblue', 'Air (outer)', alpha=0.15)
plot_region(ax, PLUNGER_BOUNDARY, pts, 'steelblue', 'Plunger (steel)')
plot_region(ax, YOKE_OUTER, pts, 'slategray', 'Yoke (steel)')
plot_region(ax, COIL_BOUNDARY, pts, 'orange', 'Coil (2550 turns)', alpha=0.5)
for idx, (r, z) in pts.items():
    ax.plot(r, z, 'k.', markersize=4)
    ax.annotate(str(idx), (r, z), fontsize=7, xytext=(3, 3), textcoords='offset points')
ax.axvline(x=0, color='gray', linestyle='--', linewidth=0.5, label='Symmetry axis')
ax.set_xlabel('r [inch]')
ax.set_ylabel('z [inch]')
ax.set_aspect('equal')
ax.legend(loc='upper right', fontsize=8)
ax.grid(True, alpha=0.3)

ax2 = axes[1]
ax2.set_title('Device Detail (inches)')
plot_region(ax2, PLUNGER_BOUNDARY, pts, 'steelblue', 'Plunger (steel)')
plot_region(ax2, YOKE_OUTER, pts, 'slategray', 'Yoke (steel)')
plot_region(ax2, COIL_BOUNDARY, pts, 'orange', 'Coil', alpha=0.5)
for idx, (r, z) in pts.items():
    if idx not in (14, 15, 16, 17):
        ax2.plot(r, z, 'k.', markersize=5)
        ax2.annotate(str(idx), (r, z), fontsize=8, xytext=(3, 3), textcoords='offset points')
ax2.axvline(x=0, color='gray', linestyle='--', linewidth=0.5)
ax2.set_xlabel('r [inch]')
ax2.set_ylabel('z [inch]')
ax2.set_aspect('equal')
device_pts = [pts[i] for i in range(14) if i in pts] + [pts[18], pts[19], pts[20]]
rs = [p[0] for p in device_pts]
zs = [p[1] for p in device_pts]
margin_r = (max(rs) - min(rs)) * 0.15
margin_z = (max(zs) - min(zs)) * 0.1
ax2.set_xlim(min(rs) - margin_r, max(rs) + margin_r)
ax2.set_ylim(min(zs) - margin_z, max(zs) + margin_z)
ax2.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('geometry_review.png', dpi=150)
print('Saved geometry_review.png')

# --- B-H curve ---
fig2, ax = plt.subplots(figsize=(10, 6))
ax.plot(BH_CURVE[:, 1], BH_CURVE[:, 0], 'o-', color='steelblue', markersize=4)
ax.set_xlabel('H [A/m]')
ax.set_ylabel('B [T]')
ax.set_title('Roters 1020 1/2 Hard Steel — B-H Curve')
ax.grid(True, alpha=0.3)
ax.set_xscale('log')
ax.set_xlim(100, 200000)
plt.tight_layout()
plt.savefig('bh_curve.png', dpi=150)
print('Saved bh_curve.png')

# --- Key dimensions ---
print('\nKey dimensions (inches → mm):')
print(f'  Plunger radius:     {0.65625:.4f}" = {0.65625*25.4:.2f} mm')
print(f'  Coil inner radius:  {0.6875:.4f}" = {0.6875*25.4:.2f} mm')
print(f'  Coil outer radius:  {1.5625:.4f}" = {1.5625*25.4:.2f} mm')
print(f'  Coil z-range:       {2.0:.1f}" to {5.5:.1f}" = {2*25.4:.1f} to {5.5*25.4:.1f} mm')
print(f'  Yoke outer radius:  {1.75:.4f}" = {1.75*25.4:.2f} mm')
print(f'  Air gap (radial):   {(0.6875-0.65625):.5f}" = {(0.6875-0.65625)*25.4:.3f} mm')
print(f'  Domain:             r=[0, {2.5:.1f}"], z=[{-2.5:.1f}", {8.0:.1f}"]')
print(f'  Turns: 2550, Current: 1.5 A (series)')
print(f'  NI = {2550*1.5:.0f} A-turns')
