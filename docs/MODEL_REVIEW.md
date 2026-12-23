# MacEtch model review and route to process development

## What the project is trying to do

The research poster sets the goal: model metal assisted chemical etching of Si under a patterned metal catalyst, including hole injection and transport, Si oxidation, and HF driven dissolution. The intended use is to understand how bath chemistry, catalyst geometry, and time change etch rate and shape, then compare those predictions with experiments.

The repository contains three different levels of work:

| Location | Current role | Suitable use now |
| --- | --- | --- |
| `Models/` | 1D finite difference concentration and thickness prototype | Numerical debugging and unit checks |
| `studies/three_d/` | Dependency free 3D hole transport and fixed-interface Si/electrolyte transport studies | Reproducible numerical benchmarks; parameters are illustrative |
| `FEM_Models/*.ipynb` | 2D and 3D FEniCS reaction and diffusion demonstrations | Qualitative field visualization after equation fixes |
| `Modular Modeling/` | Conceptual FEM scaffold with placeholder geometry and commented out solves | Design reference only |

No existing model is yet a validated predictor of etch depth, sidewall shape, or a production recipe.

## Why RAM and storage rise

1. The 64 × 64 2D notebooks solve four FEM systems at every time step. `model.ipynb` and `boundary_model.ipynb` use 5,000 steps, or 20,000 solves each. Before the equation corrections, their saved outputs included about **8.6 MB of solver text per notebook**. Those outputs have now been cleared. Saving the same verbose output again would inflate notebook files and the Jupyter session, but it is distinct from peak solver RAM.
2. `Model_3d.ipynb` creates a 32 × 32 × 32 cube mesh (35,937 vertices and roughly 196,608 tetrahedra), solves four fields for 1,000 steps, and writes **4,000 full field snapshots** to PVD/VTK. Sparse matrix assembly, nonlinear solver work, and output buffers can dominate RAM; the files also consume substantial disk space. Peak RAM has not been measured here.
3. Rebuilding nonlinear solves at every step is expensive. The stored scalar histories are small; they are not the main RAM problem. `boundary_model.ipynb` and `side_model.ipynb` additionally rescan every mesh vertex for every x position at every step, which is a major CPU cost.

### Low memory run settings

Start with a 2D mesh of 16 × 16 or 32 × 32, 100–200 steps, and save only scalar diagnostics per step. Save full fields every 20–50 steps and at the final time. Set FEniCS log level to warning for routine runs and clear old notebook outputs before saving. Run one case per fresh process when comparing parameter sets, so solver objects and figures from prior cases are released. Record peak resident memory with `/usr/bin/time -l` on macOS and record wall time with each run. Increase mesh and saved field frequency only after the physics and outputs pass checks.

The 3D notebook's four fields × 1,000 snapshots should be reduced to every 50th step plus the final state (about 84 snapshots total). That reduces stored fields by roughly 48×; it does **not** guarantee a 48× reduction in peak solver RAM. If 3D is required, test matrix solver memory separately after output reduction.

## Issues that prevent process predictions

| Priority | Finding | Consequence |
| --- | --- | --- |
| Corrected, rerun needed | The old 2D and 3D notebooks had negative consumption terms in `F_HF` and `F_H2O2`. They now use `+R*v*dx`, and the incorrect oxide sink sign in `side_model_real.ipynb` was corrected. | Saved outputs were cleared; FEniCS runs are still needed to check the revised equations. |
| 1 | The same mesh represents Si, HF solution, H2O2 solution, and bulk `C_SiO2`. There are no separate material domains or moving Si/solution boundary. | The maps do not describe transport in the actual catalyst/Si/solution geometry. |
| 1 | `boundary_model.ipynb` and `side_model.ipynb` accumulate etch depth by integrating `C_SiO2` over y. Concentration is an inventory, not a surface recession rate. | Their plotted “etch profile” is not an etch depth in physical units. |
| Corrected, rerun needed | `side_model_real.ipynb` now uses x bins and a selection tolerance consistent with its 10 µm mesh. Its plotted Si-equivalent recession proxy integrates the volumetric etch rate over each column. | The proxy has units of length but remains tied to a shared-domain reaction model without a moving interface. |
| Corrected, rerun needed | `side_model_real.ipynb` now initializes `p_prev` from `p` and uses a positive oxide-consumption term in `F_SiO2`. Its x bins now match the 10 µm mesh. | The plotted Si-equivalent profile remains a shared-domain proxy, not a measured moving boundary. |
| 2 | The `Models/` 1D RK4 step is `1e-7 s`; the HF grid spacing is 100 nm / 19 ≈ 5.26 nm. The explicit diffusion limit `dx²/(2D_HF)` is ≈ `1.39e-8 s`. | Its HF step is about 7.2× too large and may oscillate or be hidden by clamping. |
| 2 | `Models/macetch_constants.py` labels `1e-3` and `1e-2 mol/m³` as possible molarity. They are `1e-6 M` and `1e-5 M`, respectively, because `1 M = 1000 mol/m³`. | Apparent concentration sweeps may be off by 1000×. |
| 2 | The main notebook estimates integrated oxidation and etching by multiplying only the *final* rate by total time. | “Efficiency” is not a true time integral. |
| 2 | Literature supports hole injection and lateral diffusion as a source of off catalyst attack, while actual dissolution pathways can vary. The current fixed oxide intermediate is a modeling hypothesis. | Calibrate the reaction mechanism to observations before using it to choose bath conditions. |

## How to turn the simulation into a process tool

1. **Define measurable targets.** Choose etch depth versus time, undercut or sidewall taper, roughness/porosity, and across pattern uniformity. Record catalyst material, thickness, pattern width and pitch, Si orientation and doping, temperature, bath composition, agitation, and run time.
2. **Build the smallest physical model.** Use a 2D cross section with separate Si and electrolyte domains, a patterned metal/Si boundary, HF and oxidant transport in solution, hole transport in Si, and interfacial reaction fluxes. Track surface recession from the **Si consumption flux**: `v_n = J_Si × M_Si / rho_Si` (m/s). Add oxide as an interfacial state only if data support it.
3. **Check conservation and numerics.** Verify all concentrations stay nonnegative without clipping; HF consumed is consistent with the chosen reaction stoichiometry; charge injection and oxidation are consistent; etch depth converges as mesh and time step are refined. A no oxidant or no catalyst case should have negligible catalyst driven etch.
4. **Calibrate on a small experiment set.** At fixed geometry and temperature, measure depth at several times for a baseline bath. Vary HF at fixed oxidant and oxidant at fixed HF. Include at least one catalyst width/pitch change to reveal transport or lateral hole effects. Fit uncertain kinetic and transport parameters to part of the data; reserve another condition for validation.
5. **Use the validated model to rank conditions.** Sweep bath ratio, absolute concentrations, pattern size, and time. Compare predicted depth rate, lateral attack, and reactant depletion. Select a few candidates for confirmatory experiments, including one condition predicted to perform poorly. Report uncertainty bands from plausible fitted parameters, not only one best curve.

Useful comparisons: depth versus time tests the net rate; width/pitch dependence tests transport and lateral holes; HF dependence tests dissolution limitation; oxidant dependence tests hole supply and off catalyst attack. A model that only matches one curve cannot distinguish these mechanisms.

## The 3D research target

The intended deliverable is a **3D predictive model**, not only a 2D visualization. A useful 3D model should accept a real catalyst pattern and bath conditions, then predict a time sequence of the etched surface, depth, lateral undercut, and reactant depletion. Start with a square or circular Au patch, because its edges and corners create genuinely 3D transport that a 2D cross section cannot capture. Later use the actual mask geometry from collaborators.

Build this in stages so each added mechanism earns its computational cost:

1. **3D fixed geometry, one field.** Solve hole transport in Si under a patterned catalyst with physically scaled dimensions and a specified injection flux. Map hole flux near the catalyst edge and test mesh convergence. This is a small, reproducible 3D benchmark.
2. **3D coupled transport.** Add separate electrolyte domain(s) for HF and H2O2 and consistent interfacial fluxes. Test species and charge balances before adding motion. Distinguish direct dissolution from an oxide intermediate using data, not the present notebook's assumed bulk oxide concentration.
3. **3D moving front.** Convert local Si consumption flux to normal velocity and update the Si/electrolyte interface. Use a moving mesh while deformation is modest; switch to an implicit interface/level set method if topology changes, the front pinches, or remeshing becomes frequent. Check that removed Si volume equals integrated reaction flux × Si molar volume.
4. **Validation and uncertainty.** Fit only a limited set of kinetic parameters to experiments. Validate on unseen geometry and bath conditions. Report errors in depth and lateral profile, numerical convergence, peak RAM, run time, and parameter uncertainty.

The existing `Model_3d.ipynb` is an entry point for stage 1, but its uniform unit cube, shared material domain, and field output need correction. Its current output does not demonstrate a moving 3D etch front. `studies/three_d/three_d_hole_benchmark.py` is a separate, dependency free benchmark: a square catalyst patch injects holes into a 3D Si block, with recombination, side insulation, a bottom sink, and a simplified top-surface reaction. It exports a surface map and checks the integrated hole balance. Run `python3 studies/three_d/three_d_hole_benchmark.py --n 16 --csv /tmp/macetch_holes.csv`. Its Si-equivalent recession velocity uses illustrative parameters; it is **not a calibrated etch-depth prediction**. `studies/three_d/three_d_study.py` compares square and stripe patterns across grids and writes a CSV study table.

### Coupled fixed-interface benchmark added

`studies/three_d/three_d_coupled_benchmark.py` uses two separate, flat 3D grids. Holes occupy Si; HF and H2O2 occupy electrolyte. The catalyst patch injects holes at `J_inj = J0 × c_H2O2,face/c_H2O2,bulk`. The top Si surface consumes holes at `J_h = k_h × p_face × c_HF,face/c_HF,bulk`. At the electrolyte bottom face, the chosen illustrative stoichiometry consumes `6/4 × J_h` HF and `J_inj/2` H2O2. The Si bottom has zero hole concentration, the electrolyte top has fixed bulk concentrations, and all lateral faces are insulated. Face values are handled with cell-centered finite volumes and Robin fluxes. This is a numerical coupling study, not a mechanistic validation of these stoichiometric choices.

Run `PYTHONDONTWRITEBYTECODE=1 python3 studies/three_d/three_d_coupled_study.py`. It writes `studies/three_d/results/three_d_coupled_study.csv` for 8³, 12³, and 16³ grids with square and y-invariant stripe patterns. Every run checks individual species balances, interface stoichiometry, and solver convergence; the table records runtime and process peak resident memory. Peak RSS is a process high-water mark and may carry over between cases in the same process. The corner/center ratio changes with grid resolution, so the present grids are a convergence *study*, not evidence of a converged physical corner effect. No front motion, external calibration, or experimental validation is included.

### Collaborator ready validation package

For each experimental wafer, request: catalyst mask image or CAD and thickness; Si orientation, doping, and resistivity; bath HF and oxidant concentrations, temperature, agitation, and volume; etch duration; and SEM/profilometry measurements of depth, width, taper, and roughness at several positions. Keep image scale bars and raw measurements. Agree on one withheld geometry or bath condition **before** fitting so the later comparison tests prediction rather than curve fitting.

### What could be novel

3D MacEtch structures and charge transport studies already exist, so a 3D simulation alone would not establish novelty. A compelling contribution would be a **validated, geometry aware prediction** of where and when etch fronts become nonuniform, with a demonstrated improvement in process selection over a simple empirical rate law. The specific publishable claim should be decided after a focused literature review and the first blind validation result.

## First implementation milestone

The old notebook consumption signs have been corrected in source, their stale outputs cleared, and the fixed-interface 3D benchmark now includes explicit HF and oxidant transport, peak RAM recording, and a square-versus-stripe comparison. The next steps are to run the notebooks in a working FEniCS environment, finish consistent dimensional parameterization and separate material domains in that solver, and obtain an experimental or published depth/time and edge/corner profile for validation. Move to front tracking only after fluxes and conservation checks work for the chosen chemistry. Keep the 1D solver as a fast numerical test case only after its explicit stability and concentration units are corrected.

## External mechanism references

- [Metal Assisted Chemical Etching of Silicon: A Review](https://www-old.mpi-halle.mpg.de/mpi/publi/pdf/10184_11.pdf) discusses hole injection, lateral diffusion, bath composition, and morphology.
- [A review of the mechanism and optimization of metal assisted chemical etching](https://link.springer.com/article/10.1186/s40486-024-00217-x) discusses process parameters and morphology.
- [Charge Transport in Uniform Metal Assisted Chemical Etching for 3D High Aspect Ratio Micro and Nanofabrication on Silicon](https://pdfs.semanticscholar.org/5373/1a7d18d2ff0afe14038bc0742528e2441745.pdf) is prior work connecting charge transport and 3D profiles.
- [Kinked silicon nanowires: Superstructures by metal assisted chemical etching](https://orca.cardiff.ac.uk/id/eprint/126032/1/Mainmanuscrip%5Bnl-2019-02568z%5Dedited.pdf) includes a 2D finite element electrochemical model.

The process plan above is a modeling and experiment design proposal. The current repository has not been calibrated to data, and FEniCS was unavailable in this environment during this review.

## Publication path without a current experimental collaborator

As checked on 19 December 2026, the [252nd ECS Meeting](https://www.electrochem.org/252/deadlines) in Detroit (17–21 October 2027) lists **2 April 2027** as the abstract deadline. It is the first practical conference target for a simulation focused result. [IEEE NEMS 2027](https://ieeenems2027.com/pages/submission) extended its submission deadline to 23 December 2026, but the current model does not yet have defensible results for that deadline. The [2027 MRS Fall Meeting](https://www.mrs.org/meetings-events/annual-meetings/) is a possible later venue; its symposium and abstract call should be checked when announced.

The conference claim should be narrow: for example, a reproducible 3D model showing how catalyst edges and corners alter hole distribution and local dissolution flux, with a quantified difference from a 2D approximation. Do not claim verified etch depth or process optimization until the surface motion and chemistry are implemented and checked.

Minimum evidence before an ECS abstract:

1. Explicit equations, domains, boundary conditions, units, and parameter sources.
2. A real 3D catalyst pattern, at least one 2D comparison, and a numerical mesh/time convergence check.
3. Conservation checks for holes and reactants, and removed Si volume once a moving front is included.
4. A parameter study showing a **specific new 3D effect**, such as edge/corner enhancement or depth dependent reactant starvation, rather than only a concentration image.
5. Comparison with published experimental trends, with the original paper and any digitization uncertainty cited. The [2015 Li–Zhao–Wong paper](https://pdfs.semanticscholar.org/5373/1a7d18d2ff0afe14038bc0742528e2441745.pdf) reports depth and sidewall width against doping and catalyst geometry; its exact conditions need to be matched before using it as a benchmark.
6. Reproducible code, input files, runtime, peak RAM, and scripts that regenerate each figure.

Working schedule toward 2 April 2027: finish model specification and literature benchmark selection in January; implement and verify the 3D solver in February; finish convergence, sensitivity, and benchmark comparisons by mid March; draft and review the abstract and figures in late March. The submission should be delayed if the evidence is not ready. A later journal paper should add new or independently withheld experimental validation and a substantially deeper analysis; a conference abstract alone does not establish that validation.
