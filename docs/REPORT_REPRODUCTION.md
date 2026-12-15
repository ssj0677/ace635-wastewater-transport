# Final-report reproduction notes

## Supplementary checks

These are separate benchmark problems, not extra wind scenarios.

```powershell
# Constant prescribed velocity; independent Python versus OpenFOAM BE comparison
py -X utf8 supplemental/matched_case.py pulse_nx100_dt1p0 --kind pulse --nx 100 --dt 1
py -X utf8 supplemental/compare.py pulse_nx100_dt1p0
```

The original seven-case suite is: pulse (100 cells, 1 s), (200, 0.5),
(400, 0.25); continuous source (100, 1), (200, 0.5), (400, 0.25),
and (200, 0.25). Use matching names and arguments. Pulse runs end at 600 s;
continuous-source runs end at 3,600 s. The scalar field is named `T` in this
**scalarTransportFoam** benchmark; it is dimensionless tracer, not temperature.
It is named `C` in the wind cases. Existing case names are protected.

```powershell
# Actual buoyantBoussinesqPimpleFoam velocity verification against a shear series
py -X utf8 supplemental/verify_shear.py
```

This creates fresh cases with nz = 16, 32, 64 and dt = 0.25 s, plus nz = 64,
dt = 0.125 s, all at 600 s and 12 PIMPLE outer iterations. Reference errors
are 0.040604%, 0.020030%, 0.019080%, and 0.008500%. Original one- and two-
iteration summaries are retained in `reference_data/shear` for the discussion
of insufficient pressure–velocity iteration. Only the corrected 12-iteration
benchmark is the default runnable shear script.

The shear script and matched scripts are adaptations of the original calculation
scripts with local paths and launchers replaced. Their full OpenFOAM suites
were not rerun during repository preparation. The main wind input generator,
Python checks, and figure commands are checked separately; completion records
are listed in `REPRODUCTION_CHECKS.json`.

## Data organization

- `reference_data/transport`: original periodic transport profiles and errors.
- `reference_data/stability`: four final arrays, including unstable FTCS.
- `reference_data/wind`: 31 saved times for the three primary wind cases,
  plus audited budgets and input fingerprints.
- `reference_data/two_layer`: seven configurations, numerical arrays, summaries.
- `reference_data/shear`: analytical comparison arrays and iteration summaries.
- `reference_data/matched`: seven archived independent-code comparison results.
- `reference_data/sensitivity`: additional wind audits; full extra CFD time
  directories are excluded to keep the repository small.

These are project-generated simulation outputs. They are not observational data.
Personal absolute paths in archived JSON metadata have been removed. Original
source hashes are retained in `source_provenance.json`.

## Figure fidelity

The original report images and original Word-assembly script are not included.
The repository redraws all ten figure subjects from the calculation arrays.
The source for the two-layer numerical model is preserved; the core 1-D and
wind code uses the previously checked student-readable refactor. Small plotting
differences are expected across Matplotlib versions and installed fonts.

Figure 7 in the report is described as a ParaView visualization. `report_figures.py`
recreates its physical field comparison directly from archived arrays. For the
interactive original workflow, rerun the wind case and open `case.foam`.
