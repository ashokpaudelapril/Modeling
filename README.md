# MacEtch modeling project

This workspace explores metal assisted chemical etching of silicon. The research goal is a validated 3D model of patterned catalyst etching. Current simulations are research prototypes; see [model review](docs/MODEL_REVIEW.md) for their limits and the conference plan.

## Project map

| Path | Contents | Status |
| --- | --- | --- |
| [`FEM_Models/`](FEM_Models/) | Main FEniCS notebooks, including the existing 3D notebook | Separate Git repository; see its own README |
| [`studies/three_d/`](studies/three_d/) | Dependency free 3D finite volume hole transport and separate Si/electrolyte transport benchmarks | Runnable, uncalibrated numerical studies |
| [`Models/`](Models/) | Original 1D finite difference model | Prototype with known stability and unit issues |
| [`Modular Modeling/`](Modular%20Modeling/) | Conceptual FEniCS modules | Skeleton with placeholder geometry |
| [`docs/background/`](docs/background/) | Original equations summary, poster, and supporting image | Background and archived build files |
| [`docs/MODEL_REVIEW.md`](docs/MODEL_REVIEW.md) | Model audit, 3D research path, and publication milestones | Working research plan |

## Reproduce the small 3D study

From the project root, run:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 studies/three_d/three_d_study.py
```

The script compares a square catalyst patch with a y-invariant stripe on several grids. It writes [`studies/three_d/results/three_d_study.csv`](studies/three_d/results/three_d_study.csv). Inputs are illustrative; this is a numerical benchmark rather than a calibrated MacEtch recipe. Run the single-case solver with `python3 studies/three_d/three_d_hole_benchmark.py --help`.

The coupled fixed-interface benchmark adds separate Si and electrolyte grids with hole, HF, and H2O2 transport. It checks species balances and assumed interface stoichiometry, then compares square and stripe patterns:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 studies/three_d/three_d_coupled_study.py
```

Its output is [`studies/three_d/results/three_d_coupled_study.csv`](studies/three_d/results/three_d_coupled_study.csv). The reported Si-equivalent rate is derived from an illustrative hole-consumption flux; there is no moving front or experimental calibration.

The old FEniCS notebooks now use consumption signs in the HF and H2O2 weak forms. Their prior saved outputs were cleared because those outputs predated the equation corrections. FEniCS is required to rerun them; their shared-domain geometry and illustrative coefficients still prevent quantitative etch-depth claims.

## Repository note

`FEM_Models/` is now a normal directory in this repository. The merge commit preserves the original notebook repository history as a second parent. `FEM_Models.git.backup/` is an ignored local backup of its former Git metadata.
