# FEniCS notebook inventory

This directory contains the original FEniCS explorations, now tracked in the main Modeling repository. The notebooks use legacy `fenics`/`dolfin`; they have not been run in the current environment. Their saved outputs were cleared after correcting weak-form signs, so rerunning them requires FEniCS.

| File | What it contains | Current limitation |
| --- | --- | --- |
| `model.ipynb` | 2D unit-square hole, HF, H2O2, and oxide reaction/diffusion fields | Idealized geometry; verbose solver logs would be large; no physical moving etch front |
| `boundary_model.ipynb` | 2D unit square with a patterned catalyst boundary and a plotted depth proxy | Depth proxy integrates oxide concentration rather than a Si removal flux |
| `side_model.ipynb` | 2D catalyst-side geometry, profile plots, and analysis cells | Profile integrates oxide concentration, so it is not physical etch depth |
| `side_model_real.ipynb` | 2D 10 µm × 10 µm physical-size mesh and profile plots | Uses a Si-equivalent recession proxy; shared-domain geometry and illustrative coefficients remain |
| `Model_3d.ipynb` | 32³ cube mesh, four reaction/diffusion fields, and PVD output | Fields share one domain; no moving interface; saves four full fields every step |
| `analysis.ipynb` | Empty file | No analysis to run |
| `equations.tex`, `equations.pdf` | Model equations | Background material |
| `Richard_H._Thaler_Cass_R._Sunstein_Nudge_Improv..pdf` | A PDF unrelated to MacEtch by filename/content | Kept in place pending owner review |

The current 3D notebook is a useful record of the intended variables. The independent [`../studies/three_d/`](../studies/three_d/) benchmark is a small, runnable numerical step toward the 3D research model. Neither currently predicts a validated 3D etch profile. See [`../docs/MODEL_REVIEW.md`](../docs/MODEL_REVIEW.md) for the equation audit and publication plan.
