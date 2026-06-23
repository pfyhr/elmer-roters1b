# Roters 1b — an agent-reproduced solenoid force benchmark (Elmer)

![|B| field as the armature pulls in](docs/roters1b_bfield.gif)

A small, fully scripted reproduction of the **Roters 1b** plunger/solenoid
electromagnet — a classic textbook example (H.C. Roters, *Electromagnetic Devices*)
that is also shipped as a [FEMM](https://www.femm.info) example. The pipeline builds
the geometry, solves the **nonlinear** axisymmetric magnetostatics in
[Elmer](https://www.elmerfem.org) as the armature pulls in, animates the |B| field,
and compares the computed pull-in force against **two independent references**: the
Roters textbook curve and FEMM.

**The story it tells.** A naïve force estimate (½∫J·A) came out ~4× low. Recomputing
the force from the *true nonlinear co-energy* (∫B·dH with element-consistent B) lands
the curve on both references — a worked example of a physics bug caught and fixed
against external ground truth. (See `roters1b_before.svg` vs `roters1b_after.svg`.)

---

## Prerequisites

**External binaries** (must be on `PATH`; not pip-installable):

| tool | used for | required? |
|---|---|---|
| `gmsh` | meshing (`build_mesh.py`) | yes |
| `ElmerGrid`, `ElmerSolver` | the FE solve ([Elmer](https://www.elmerfem.org)) | yes |
| ImageMagick `convert` | digitising the reference plot (`extract_reference_force.py`) | optional |
| `ffmpeg` | the high-quality MP4 (`make_roters_anim.py`) | optional |

FEMM itself is **not** required — `femm_model.py` parses the `.fem` file as text.

**Python** (3.9+):

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt   # numpy, matplotlib, meshio, Pillow
```

## Run it

```bash
./run.sh
```

That runs the whole pipeline end-to-end (~minutes). Outputs land in `figures/`,
`results_nonlinear/`, and the `*_results.json` files.

## Pipeline (what `run.sh` does, in order)

1. **`nonlinear_sweep.py`** — per displacement: `build_mesh.py` → gmsh →
   ElmerGrid → write SIF → ElmerSolver → parse.
   → `nonlinear_sweep_results.json`, `results_nonlinear/*.vtu`
2. **`extract_reference_force.py`** — digitise the Roters textbook markers +
   FEMM line from `force_reference_frame0.png`. → `reference_force_data.json`
3. **`true_coenergy_force.py`** — the physics fix: force from true nonlinear
   co-energy, with RMSE vs both references. → `true_coenergy_force.json`
4. **`export_bfield_animation.py`** — |B| as the armature pulls in.
   → `bfield_animation.gif`
5. **`make_roters_figs.py`** — deck figures.
   → `figures/roters1b_{before,after}.svg`, `fluxmap.png`

Auxiliary (not in `run.sh`): `weighted_stress_postprocess.py` (alternative Maxwell-stress
force metric), `diagnose_and_report.py` (jagged-force diagnostic + notebook),
`make_roters_anim.py` (MP4 — needs `ffmpeg`). `legacy/` holds superseded scripts.

Figure/animation scripts default to writing into `./figures`; set `ROTERS_FIG_OUT` /
`ROTERS_ANIM_OUT` to redirect them elsewhere.

## Repository layout

| kept (source / reference) | generated (git-ignored) |
|---|---|
| `*.py` scripts, `run.sh` | `roters1b.geo/.msh`, `roters1b/` (mesh) |
| `roters1b.fem` (FEMM model) | `results/`, `results_nonlinear/`, `*.vtu`, `*.ep` |
| `roters_refdata_inch_lbf.json`, `femm_refdata_inch_lbf.json` | `roters1b_nl.sif`, `bh_curve_hb.dat` |
| `force_reference_frame0.png`, `force_reference.gif` | `*_results.json`, `figures/`, `bfield_*` |

## References

- H.C. Roters, *Electromagnetic Devices* (Wiley, 1941) — the "1b" plunger benchmark.
- D. Meeker, *Finite Element Method Magnetics (FEMM)*, https://www.femm.info — the
  `roters1b.fem` model and the FEMM reference force.
- *Elmer FEM*, CSC – IT Center for Science, https://www.elmerfem.org.

## License

The original code in this repository is released under the **MIT License** (see `LICENSE`).

**Third-party scope (not covered by the MIT license):**
- `roters1b.fem` is derived from a [FEMM](https://www.femm.info) example distributed under
  the **Aladdin Free Public License**; it is included only for reproducibility.
- `roters_refdata_inch_lbf.json`, `femm_refdata_inch_lbf.json`, `force_reference_frame0.png`
  are reference values digitised from published sources (Roters; FEMM) for comparison only.
- [Elmer](https://www.elmerfem.org) (LGPL) and gmsh (GPL) are runtime dependencies invoked
  as separate programs — neither bundled nor modified here.
