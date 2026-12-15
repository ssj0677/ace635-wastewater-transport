# ACE635 wastewater transport and wind redistribution

Reproducible code and selected numerical outputs for the final report:

**Wastewater Transport and Wind-Driven Redistribution in an Idealized Coastal
Section: Two-Layer Modeling, Transport Verification, and Two-Dimensional
OpenFOAM Simulations**, Sejin Son, ACE635, Fall 2026.

This repository includes the numerical implementations used for the report and
a portable script that redraws **Figures 1–10**. The new plotting script preserves
the underlying numerical data; its typography, panel arrangement, and camera
view need not be pixel-identical to the submitted report. Figure 7 was originally
visualized manually in ParaView; the script recreates its two concentration
fields without the ParaView interface. The Word report and lecture images are
not included.

[한국어 시작 안내](README_KO.md)

![Wind comparison at 600 s](figures/fig09_wind_at_600s.png)

## Start here

Use Python 3.10 or later. The tested scientific environment is recorded in
`tested_environment.json`. OpenFOAM is **not** required for plotting archived
results or for the Python verification and two-layer calculations.

Open a terminal **inside this repository**, where `requirements.txt` and
`run.py` are located:

```powershell
py -m pip install -r requirements.txt
py -X utf8 report_figures.py
py -X utf8 run.py check
```

On Linux/macOS, substitute `python` or `python3` for `py -X utf8`.
Figures are written as PNG and PDF to a new `outputs/report_figures_*` folder.
CSV files contain the transport errors and final wind metrics. `outputs/` is
ignored by Git so repeated calculations do not enter the source repository.

### Recalculate, rather than redraw, the results

```powershell
# Three 1-D spatial methods and BE/CN time refinement: 25 calculations
py -X utf8 run.py verify

# Same-grid pure-advection stability and accuracy comparison
py -X utf8 run.py stability

# Seven two-layer discharge scenarios used in Figures 5 and 6
py -X utf8 -m two_layer.run_scenarios --all

# Full comparison with archived 1-D reference values
py -X utf8 run.py check --full
```

`verify --demo` is a faster learning example, not the report's final settings.
The full spatial study uses dt = 0.001 s for 600 s and can take a few minutes.
Temporal errors use the exact time evolution of the **same spatially discrete
operator**, thereby separating time error from spatial error.

## Figure-to-code map

| Report figure | Numerical source | Portable plotting / recalculation |
|---|---|---|
| 1. Domain and mesh | `openfoam/mesh.py`; actual archived cell geometry | `report_figures.py`; `run.py prepare --wind 6` |
| 2. Analytical and numerical profiles | `verification/transport_1d.py` | `report_figures.py`; `run.py verify` |
| 3. Separate h and dt refinement | `verification/run_verification.py` | `report_figures.py`; `run.py verify` |
| 4. Stability versus accuracy | `verification/stability.py` | `report_figures.py`; `run.py stability` |
| 5. Discharge and diffusivity | `two_layer/model.py` | `report_figures.py`; `python -m two_layer.run_scenarios --all` |
| 6. Equal-volume release duration | `two_layer/model.py` | Same seven-scenario command |
| 7. Early and late +6 m/s fields | OpenFOAM; manual ParaView view in report | `report_figures.py` recreates t = 20 and 600 s |
| 8. Three winds at 100 and 300 s | `openfoam/build_case.py`, `openfoam/Allrun` | `report_figures.py`; `run.py foam-all` |
| 9. Three winds at 600 s | Same OpenFOAM cases | Same commands |
| 10. Concentration and velocity | Same cases; `openfoam/analyze.py` | Same commands |

`plots.py` additionally recreates the earlier presentation plots and the wind
animation (`py -X utf8 run.py figures`). Those filenames use slide numbers from
the earlier presentation; **report figure numbers are provided by
`report_figures.py`**.

## How the code fits together

1. `verification/transport_1d.py` builds FVM or P1 FEM matrices and solves
   `(M + theta*dt*K)c_new = (M - (1-theta)*dt*K)c_old`.
2. `two_layer/model.py` is the original staggered two-layer implementation.
   Its config and seven scenario arrays are under `reference_data/two_layer`.
3. `openfoam/mesh.py` generates `blockMeshDict`; **OpenFOAM's `blockMesh`**
   actually constructs the mesh.
4. `openfoam/build_case.py` converts daily discharge and wind into boundary
   values and writes fresh initial/constant/system files.
5. `openfoam/Allrun` calls `blockMesh`, `topoSet`, `checkMesh`, and
   `buoyantBoussinesqPimpleFoam`. A `scalarTransport` function object advances
   the tracer using the computed fluxes.
6. `openfoam/analyze.py` checks the flux budgets and computes concentration-
   weighted position and the fraction of tracer below z = 0.5 m.
7. `report_figures.py` draws the archived arrays. It does not rerun CFD.

For a line-by-line Korean introduction, see
[`docs/01_코드_학습가이드.md`](docs/01_코드_학습가이드.md).
The older slide correspondence in `docs/02_슬라이드_코드_대응표.md` is retained
for learning; use the figure table above for the final report.

## Run OpenFOAM

Install OpenCFD **OpenFOAM v2606** separately. The checked Windows setup uses
the Keysight/MSYS distribution. If installed elsewhere, set
`ACE635_OPENFOAM_BASH` and `ACE635_OPENFOAM_BASHRC`; see
[`docs/03_OpenFOAM_파일과_실행.md`](docs/03_OpenFOAM_파일과_실행.md).
The Linux launch path is implemented but was not tested on this PC.

```powershell
# Write inputs only; do not execute a solver
py -X utf8 run.py prepare --wind 6

# First check the installation with a short, coarse case
py -X utf8 run.py foam --wind 6 --refine 2 --end 10

# Full report conditions: 600 s, 10,368 cells
py -X utf8 run.py foam --wind 6
py -X utf8 run.py foam-all

# One-at-a-time numerical sensitivity cases (Table 5)
py -X utf8 supplemental/run_wind_sensitivity.py --prepare-only
# Remove --prepare-only to execute all four cases
```

Cases are created in new folders under `C:/ACE635_runs` on Windows. Existing
results are protected. Open the printed **`case.foam`** file in ParaView;
select `C` for normalized concentration and `U` for velocity.

Additional source implementations for the report's checks are in
`supplemental/`: `matched_case.py` generates the prescribed-flow OpenFOAM
transport benchmark, `compare.py` compares it with the independent 1-D BE
calculation, and `verify_shear.py` reproduces the transient shear benchmark.
Run those scripts as shown in [`docs/REPORT_REPRODUCTION.md`](docs/REPORT_REPRODUCTION.md).
Their archived results are included separately from the primary wind fields.

## Interpretation and limits

- `C` in the CFD files means **C*** = (C_actual − C_bg)/(C_eff − C_bg),
  not a measured mg/L concentration.
- The 2-D wind model is a passive tracer in uniform-density water. The solver
  name includes “Boussinesq”, but density-dependent brine sinking is **off**.
- The separate two-layer model has two prescribed layer densities; it is not
  a salinity-dependent density law for the 2-D wind calculation.
- The CFD section is 40 m × 2 m, one cell thick, with nonuniform horizontal
  spacing and refinement near the 0.4 m bed slot. A complete 3-D coastal
  outfall is not represented.
- The three wind cases use 0, +6, and −6 m/s; nu = 0.005 m2/s,
  D = 0.0005 m2/s, 12 PIMPLE outer corrections, implicit Euler, and van Leer
  tracer advection. Source Q = 10,000 m3/day is distributed over an assumed
  effective outlet length of 10 m.
- Tracer below 0.5 m means material still suspended in the bottom part of
  the water column, **not deposited sediment**.
- Analytical comparisons are numerical **verification**. Neither archived
  CFD arrays nor agreement between two implementations is independent field
  or experimental **validation**.
- No new 600 s CFD runs were needed to assemble this repository. Archived
  fields are provided for reproducible plotting; full rerun commands are
  separate.

See `THIRD_PARTY_NOTICES.md` for scope and licensing notes. The repository
does not bundle OpenFOAM, lecture files, fonts, or the submitted report.
