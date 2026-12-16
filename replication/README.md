# Replication set

The shareable material behind the technical paper: Kravchenko, A. (2026), *A fast Julia solver
for the GTAP model: Speed and accuracy on the full GTAP 12b Data Base*, ESCAP Trade, Investment and
Innovation Working Paper ESCAP/2-WP/177, <https://hdl.handle.net/20.500.12870/11090> (how to cite
it: the main README). The paper's tagged source is `paper-r1`
(the repository root); the raw run archive — logs, receipts and solution files — is held by
the author.

## tables\

The table-source files behind every number of the paper. `build_paper.py` (in the author's
archive) reads these CSVs and computes every figure, time and count in the text and tables
from them; none is typed by hand. File names match the paper's experiments: `benchmark_*`
and `exp_gempack_*` for the six-case benchmark, `exp_us301_*` for the seventh case,
`exp_stress_*` for the stress test, `exp_double_factor_*` for the double-precision factor
trial, `exp_order_convergence.csv` for the order experiment, `exp_level_path.csv` for the
common-shock-path check, and `exp_adaptive_10x10.csv` for the comparison with the adaptive
Runge-Kutta methods of GEMPACK 12.2 on the 10-sector, 10-region aggregation (matched and
full output sets, pass counts, exception counts and largest gaps).

Four tables are of a later round, in which the solver was run again with Julia 1.13.4 and
the code of this repository (the benchmark itself was made with Julia 1.11.3 and is
unchanged): `exp_julia113_check.csv` (the EU-Thailand case timed again, three runs at each
setting with the two report files of `--integrated-reports on`, as the benchmark's runs
were made, and three without, the launcher's default), `exp_default_runs.csv` (the 36 runs
of the six cases at the launcher's defaults), `exp_repeat.csv` (largest differences between
two runs of one setting, and between runs under the two versions of Julia) and
`exp_preparation_times.csv` (the preparation of the databases and closures as timed; the
paper writes these times out in words).

## adaptive_10x10\

Scripts and configurations of the aggregated adaptive-methods experiment:

- `extract_flexagg.py`, `make_mapping.py` — build the 10-sector, 10-region aggregation of
  GTAP 12b with the FlexAgg toolchain packaged with the GTAP Data Base (licensed data; not
  in this repository).
- `make_cmfs.py` — writes the 21 GEMSIM command files: Gragg 2-4-6, 8-16-24 and the
  80-120-160 reference, and BoSha32 and DoPri54 with adaptive step size at tolerances 0.1
  and 0.01, for tariff-power cuts of 10, 60 and 90 per cent.
- `scope_10x10.cmf`, `m10.cmf`, `m60.cmf`, `m90.cmf`, `paths_10x10.example.toml` — the
  solver side: scope, scenarios and paths file for `prepare.jl` and `run_fast.jl`.
- `gtapv7_gemsim.sti` — the TABLO stored input that writes the GEMSIM statement files
  (the same condensation as the benchmark, output switched from Fortran to GEMSIM).
- `analyse_common.py` — the comparison: every run against GEMPACK's Gragg 80-120-160, on
  the shared output set and (for GEMPACK's runs) on all of GEMPACK's outputs; writes
  `tables\exp_adaptive_10x10.csv`. It and `make_cmfs.py` take the folders of the runs from
  the environment (`GTAP10X10_GEMPACK_RUNS`, `GTAP10X10_JULIA_RUNS`).

GEMPACK 12.2 is the free Limited Executable-Image installation (copsmodels.com); its licence
conditions require citing the GEMPACK manual and do not allow redistributing its programs or
licence files, so nothing of GEMPACK is here.

## level_path\

The common-shock-path check of the stress test's 58 remaining discrepancies:

- `analyze_level.py` — compares the solver's `--shock-path level` reference run with
  GEMPACK's settled subinterval run in the 58 previously discrepant results (read from
  `tables\exp_stress_cells_outside.csv`) and with the solver's own geometric-path run; writes
  `level_path_58_cells.csv`, of which `tables\exp_level_path.csv` is the summary.
- `level_path_58_cells.csv` — the 58 results, cell by cell, on both paths.
