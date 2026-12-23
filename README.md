# MacEtch modeling project

This workspace explores metal assisted chemical etching of silicon. The research goal is a validated 3D model of patterned catalyst etching. Current simulations are research prototypes; see [model review](docs/MODEL_REVIEW.md) for their limits and the conference plan.

## Project map

| Path | Contents | Status |
| --- | --- | --- |
| [`FEM_Models/`](FEM_Models/) | Main FEniCS notebooks, including the existing 3D notebook | Separate Git repository; see its own README |
| [`studies/three_d/`](studies/three_d/) | Dependency free 3D finite volume hole transport and reduced surface reaction benchmark | Runnable, uncalibrated numerical study |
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

## Repository note

`FEM_Models/` has its own `.git` directory and appears in the outer repository as a Git link. The outer repository currently has no `.gitmodules` entry, so a fresh clone will not automatically populate it. The nested repository also has a local commit beyond its recorded `origin/master` and a modified `side_model.ipynb`. Preserve that history and notebook work when preparing the project for sharing.
