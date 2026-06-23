#!/usr/bin/env bash
# End-to-end Roters 1b reproduction: mesh -> Elmer nonlinear sweep -> force
# comparison vs Roters textbook + FEMM references -> animation + figures.
# Requires: python3 (+ requirements.txt), gmsh, ElmerGrid, ElmerSolver on PATH.
# Optional: ImageMagick `convert` (step 2), ffmpeg (the mp4 in step 6).
set -euo pipefail
cd "$(dirname "$0")"

echo "[1/5] Nonlinear Elmer sweep (build mesh + ElmerGrid + ElmerSolver per displacement)..."
python3 nonlinear_sweep.py

echo "[2/5] Digitise reference force plot (Roters textbook markers + FEMM line)..."
python3 extract_reference_force.py

echo "[3/5] True nonlinear co-energy force + comparison to references..."
python3 true_coenergy_force.py

echo "[4/5] |B| field animation (GIF)..."
python3 export_bfield_animation.py

echo "[5/5] Deck figures: before/after force, flux map -> ./figures ..."
python3 make_roters_figs.py

# Optional high-quality MP4 of the pull-in (needs ffmpeg):
# python3 make_roters_anim.py

echo
echo "Done. Key outputs:"
echo "  nonlinear_sweep_results.json   force sweep (per displacement)"
echo "  true_coenergy_force.json       fixed co-energy force + RMSE vs references"
echo "  bfield_animation.gif           |B| as the armature pulls in"
echo "  figures/                       roters1b_before/after.svg, fluxmap.png"
