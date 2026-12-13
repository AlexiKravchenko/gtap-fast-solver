# Architecture of the solver

For agents who need to change or debug the code. Start with [AGENTS.md](../../AGENTS.md); the method
in full, with its mathematics, is in the technical paper (ESCAP/2-WP/177, technical annex).

## The problem being solved

The standard GTAP model, version 7 (`model/gtapv7.tab`), is written as **linearised equations** in
percentage changes of its variables, with coefficients that are functions of the database (flows in
US$ million, elasticities). A scenario sets some variables exogenous (the **closure**) and shocks some of
them (for example `tms`, the power of an import tariff). Because the coefficients change as the economy
moves, the linear system is integrated along the path of the shock, from 0 to 1, updating the database as
it goes; the end state is the new equilibrium.

GEMPACK, the usual tool, does this with Euler or Gragg steps and Richardson extrapolation, refactorizing
the matrix at every step. This solver:

1. **Condenses** the model (substitutes out and omits variables as `gtapv7.sti` says) to fewer unknowns:
   558,424 for the full GTAP 12b, 5,287 for a 10×10 aggregation, 716 for the 3×3 example.
2. **Assembles** the matrix of the condensed system for the database and closure, and **factorizes it
   once** (PARDISO LU, single precision by default; 15.4 GB for GTAP 12b). This is `prepare.jl`.
3. In each run, follows the path by **Gauss–Legendre collocation** (three stages, order six) on
   intervals of the shock (`accurate`: 4 intervals × 3 sweeps), with the data in logarithms. Each sweep
   needs linear solves with the *current* matrix; these are done by **flexible GMRES preconditioned by the
   stored factor**, tested in double precision against the current matrix. Nothing is factorized in a run.
4. For a closure with swaps, corrects the stored factor by a **low-rank update** (Schur complement on the
   swapped columns) instead of factorizing again.
5. Recovers the substituted variables (backsolves), integrates reports along the path (welfare
   decomposition), writes results, and checks the end state against the demand equations in levels
   (behaviour check).

## Processes

```text
run_fast.jl (launcher)                                   prepare.jl (launcher)
  reads paths.toml / options                               reads paths.toml / options
  pads the scenario to the scope (zero shocks)             checks the model folder (condenses it if needed)
  writes <run>\<name>.cmf and cases.csv                    starts package\prepare_worker.jl twice:
  builds the package if scripts changed                      assemble <model> <db> <scope> <out>  -> matrix\, structure.jls
  starts: julia --project=package package\run.jl             factor <scope> <out> [single|double]  -> factor\ (factor_double\)
          --batch-manifest cases.csv ...                   writes the closing JSON line
  watches free memory (guard), opts out of throttling
  keeps generated code (package\keep.jl)
  prints the behaviour check and a closing JSON line
```

Both launchers start the heavy work in **child Julia processes** and only orchestrate; their shared
helpers are in `launcher_common.jl` (standard library only: option parsing, settings file, JSON, guard,
child processes). `compare_runs.jl` and `aggregate.jl` run in one process.

## The code, file by file

Launchers (repository root):

| File | Job |
|---|---|
| `run_fast.jl` | Runs scenarios: settings (`accurate`/`fast`/`reference`), padding to the scope, package build (`source_stamp` hashes `scripts/` and `package/src/`), keeping generated code, closing JSON line, `--collect-statements`. |
| `prepare.jl` | `standard`, `closure` or `factor`: one-time preparation; never overwrites a prepared folder. |
| `compare_runs.jl` | Result-by-result comparison of two runs against the yardstick; exit code 0 = none outside. |
| `aggregate.jl` | Aggregates a database with a GTAPAgg-style `.agg` mapping; `--write-mapping` writes a template. |
| `launcher_common.jl` | Shared helpers: `installation()` (settings file), `model_files()` / `own_condensation()` (model folder checks), `read_options`, guard, `run_child`, JSON, `solver_version`. |

Solver (`scripts/`, loaded in this order by `run_gtap_gragg_condensed.jl` and by the package):

| File | Module | Job |
|---|---|---|
| `run_gtap_gragg_condensed.jl` | (Main) | The run: reads the command file, builds the condensed system, `gauss_collocation_interval` (the collocation and its sweeps), extra sweeps, results, reports. `main` is the entry for one scenario. The file name keeps the history (Gragg was the first method); the default integrator is Gauss. |
| `run_gtap_gragg_condensed_batch.jl` | (Main) | `batch_main`: several scenarios from `cases.csv` in one process. |
| `gtap_condensed_eq4.jl` | `GTAPCondensedEQ4` | Prepared artifacts (matrix, pattern, factor checkpoints), PARDISO calls, command-file parsing (`parse_cmf_exogenous`, `parse_cmf_swaps`, `parse_cmf_shocks`). |
| `gtap_pardiso_gmres.jl` | `GTAPPardisoGMRES` | Flexible GMRES with the stored factor as preconditioner; batched PARDISO solves (a block of up to three right-hand sides is applied one at a time: see "The factor" below). |
| `gtap_closure_lowrank.jl` | `GTAPClosureLowRank` | The low-rank correction of the standard factor for a closure with swaps. |
| `gtap_axt_reader.jl`, `gtap_axs_reader.jl` | `GTAPAXTReader`, `GTAPAXSReader` | Read the compiled model (TABLO's table and statement files, or the solver's own `.jct`/`.jcs`). |
| `gtap_axt_compiler.jl` | `GTAPAXTCompiler` | Expressions of the compiled model into Julia expressions. |
| `gtap_tab_compiler.jl` | `GTAPTabCompiler` | Parser of the TABLO language of `gtapv7.tab` (formulas, coefficients, sets). |
| `gtap_tab_formula_codegen.jl` | `GTAPTabFormulaCodegen` | Formulas of the model file into generated Julia functions. |
| `gtap_axt_native.jl` | `GTAPAXTNative` | Coefficients of the model from the database, natively (no GEMPACK). |
| `gtap_axs_native.jl` | `GTAPAXSNative` | The static blocks of the condensed matrix as generated functions (in parts of 32, "change 11"). |
| `gtap_native_condensed.jl` | `GTAPNativeCondensed` | Assembles the condensed matrix for a database and closure; the **identity** of a prepared folder. |
| `gtap_generated_code.jl` | `GTAPGeneratedCode` | `generated_function`: generated code compiled once per process and kept as small packages (`GTAPKept_<id>`) between runs. |
| `gtap_har_state.jl` | `GTAPHARState` | Fast reader/in-place writer of the database (`.har`) used along the path. |
| `gtap_nonlinear_state.jl` | `GTAPNonlinearState` | The database state along the path: updates of flows from the solved changes. |
| `gtap_behaviour_check.jl` | `GTAPBehaviourCheck` | The check of the end state against the CES demand equations in levels. |
| `gtap_failure_diagnosis.jl` | `GTAPFailureDiagnosis` | `--diagnose` (on by default): reads the log of a stopped or unsettled run and the base data, names the cells and regions, and writes the closure swap to try (suggests only). |
| `gtap_model_folder.jl` | `GTAPModelFolder` | Which compiled pair a model folder holds and whether it matches its text. |
| `gtap_tab_condenser.jl` | `GTAPTabCondenser` | Condenses a model from `gtapv7.tab` + `gtapv7.sti` and writes `gtapv7.jct`/`gtapv7.jcs` (TABLO's layout). |
| `gtap_har_io.jl` | `GTAPHarIO` | General reader and writer of header array files (used by the aggregation). |
| `gtap_aggregate.jl` | `GTAPAggregate` | The aggregation (rules of GTAP's FlexAgg). |
| `cge301_closures.jl` | — | Report integration of the Section 301 study (`--integrated-reports on`; needs a region `usa`). |
| `vern9_tableau_generated.jl` | — | Coefficients of Verner's 9(8) Runge–Kutta method, for an alternative integrator of the run script (`vern9_step`); not the default. |

Package (`package/`):

| File | Job |
|---|---|
| `src/GTAPFastSolver.jl` | The package: `include`s `scripts/run_gtap_gragg_condensed_batch.jl`; `__init__` re-sets PARDISO and switches; `run_batch` is the entry. |
| `src/precompile.jl`, `src/precompile_statements.jl` | Methods compiled ahead when the package is built (renew with `run_fast.jl --collect-statements`). |
| `run.jl` | Child-process entry of a run: `GTAPFastSolver.run_batch(ARGS)`. |
| `prepare_worker.jl` | Child-process entry of the preparation (`assemble`, `factor`); loads the scripts as files. |
| `keep.jl` | Compiles the generated code a run left in `<kept_code>\pending` into `GTAPKept_<id>` packages. |
| `make_environment.jl` | Writes `Manifest.toml` from another Julia project when it is missing (the repository ships one). |
| `Project.toml`, `Manifest.toml` | Pinned dependencies (MKL, Pardiso via `../packages/PardisoILP64`, CSV, DataFrames, ...). |

## Folders the solver writes

Work folder (`work` in the settings file):

```text
<work>\
  prepared\standard\        prepare.jl standard (default target)
    matrix\                 assembled matrix (artifact.complete marks it finished)
    structure.jls           pattern and condensed structure (serialized Julia; names solver types)
    factor\                 PARDISO factor of the standard closure (checkpoint.complete)
    factor_double\          optional, prepare.jl factor --factor-precision double
    factor_check.toml       unknowns, non-zeros, factor size, residual of a check solve, julia_version
    assemble.log, factor.log
  prepared\<closure>\       prepare.jl closure --out ...: matrix\ and structure.jls only
  runs\<name>\              one run
    <name>.cmf              the padded command file the solver read
    cases.csv               the batch manifest (label, scenario, folders, runner arguments)
    configuration.json      every option of the run, the model used, solver_version
    solve.log               the log: passes, residuals, accepted intervals
    work\                   scratch (stage.har, trajectory lanes)
    results\                see below
  kept_code\                generated code compiled and kept (GTAPKept_*), solver_built.txt (package stamp)
```

`results\` of a run:

| File | Holds |
|---|---|
| `julia_integrated_solution.csv` | Every result: `variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change`; element names in lower case. Percentage changes for most variables; US$ million for `ev`, `del_tbal*` and the welfare decomposition (`cnt*`). |
| `julia_gauss_updated.har` | The updated database at the end of the path. |
| `collocation_accuracy.csv` | Per interval: stage residuals, sweeps, the worst result, whether it needed refinement. |
| `collocation_convergence.csv`, `nonlinear_passes.csv` | Per sweep and per pass: residuals, iterations, timings. |
| `behaviour_check.csv` | The behaviour check, one line per group of demand equations. |
| `diagnosis.txt` | With `--diagnose on` (the default), after a run that stopped or needs refinement: cells, regions, cause, swap to try. |
| `summary.csv`, `setup_timings.csv` | Machine, Julia version, settings, times. |
| `integrated_solution_limitations.txt` | What the integrated reports leave out. |

A database folder holds `basedata.har`, `sets.har`, `default.prm` (an aggregation also
`aggregation.json` and `aggregation.agg`). A model folder holds `gtapv7.tab`, `gtapv7.sti` and either
the solver's `gtapv7.jct`/`gtapv7.jcs`, TABLO's `gtapv7.axt`/`gtapv7.axs`, or TABLO's
`gtapv7.gst`/`gtapv7.gss` — exactly one compiled pair.

## The identity of a prepared folder

A prepared matrix is only valid for the model, database closure layout and code that made it. When a
run or a later preparation loads `structure.jls`, the solver computes an identity
(`_native_matrix_cache_identity` in `scripts/gtap_native_condensed.jl`) from:

- the model's compiled pair and its `gtapv7.tab`, `gtapv7.sti` (by SHA-256), the database's `sets.har`;
- the Julia **major.minor** version and word size (serialized Julia data is not stable across minors:
  after a Julia update every folder must be prepared again);
- the code of the files in `NATIVE_MATRIX_CACHE_CODE_FILES`:
  `gtap_axt_reader.jl`, `gtap_axt_compiler.jl`, `gtap_har_state.jl`, `gtap_tab_compiler.jl`,
  `gtap_tab_formula_codegen.jl`, `gtap_axt_native.jl`, `gtap_axs_reader.jl`, `gtap_axs_native.jl`,
  `gtap_condensed_eq4.jl`, `gtap_native_condensed.jl`.

If it differs, the run stops with "Native matrix cache identity differs from the compiled model inputs
or code". Consequences for a change of code:

- An edit to `gtap_axt_reader.jl`, `gtap_axt_compiler.jl`, `gtap_har_state.jl`, `gtap_tab_compiler.jl`
  or `gtap_axs_reader.jl` invalidates **every prepared folder of every user**. That is a major version
  (users must prepare again, about 10 minutes and 19 GB per full database). Put new code in a new file
  instead where you can (this is why `gtap_model_folder.jl` exists).
- In `gtap_tab_formula_codegen.jl` and `gtap_axs_native.jl`, lines that end with the comment
  `# (change 10)` or `# (change 11)` are left out of the digest (and `generated_function(` is read as
  `Core.eval(`). This let two performance changes keep existing folders valid. Use the same device only
  for changes that provably compute the same values in the same order.
- `gtap_axt_native.jl`, `gtap_condensed_eq4.jl` and `gtap_native_condensed.jl` enter with **pinned**
  digests (`NATIVE_MATRIX_CACHE_V3_*_CODE_HASH`): editing them does not change the identity. If your edit
  changes the assembled matrix, prepared folders made before it are silently reused with the old matrix.
  Then change the identity deliberately (for example bump the `format=` line) and treat it as a major
  version.
- Files not in the list (the run, GMRES, low-rank, behaviour check, aggregation, launchers) can change
  without touching prepared folders; the package is rebuilt once at the next run.

A further trap of the compiled route: the solver takes the formulas of TABLO's table file from number
310 on as those TABLO generated (fixed in the pinned `gtap_axt_native.jl`). A TABLO-compiled model file
with fewer formulas than the standard 309 would silently skip one; models condensed by the solver itself
are not affected.

## The factor

The application of the stored factor is where a full-database run spends its time (about half of the
solve; each application reads all 10 GB of the factor, so it is bound by memory bandwidth). Five things
to know before touching it:

- **Form.** The solver keeps the matrix by columns (CSC) and PARDISO reads rows (CSR). A factor "by
  columns" is made of the column arrays as they are; PARDISO then holds a factor of the transpose and
  applies it with its transposed solve (`iparm(12) = 2`), which runs on one core whatever the threads. A
  factor "by rows" (the default since 1.6.0) is made of the arrays of the transpose (`iparm(12) = 0`) and
  is applied with PARDISO's parallel solve. The form is stored in the checkpoint's `iparm` and in
  `<folder>_check.toml` (`factor_form`). `prepare.jl --factor-form best` (the default) makes the factor
  by rows and, if it has a perturbed pivot, the other form too, and keeps the one whose check solve
  needs fewer iterations (GTAP 12b: rows; the 3×3 example: columns). An older prepared folder keeps
  `factor\` by columns; `prepare.jl factor` adds `factor_rows\` if that is the better one, and
  `factor_folder` (launcher_common.jl) then prefers it.
- **One right-hand side at a time.** With several right-hand sides in one call PARDISO gives each a thread
  that reads the whole factor; a block of three then costs as much as three single applications, and two
  cost more. `run_lockstep_block!` applies blocks of up to `SEQUENTIAL_BLOCK_LIMIT` one at a time with
  `iparm(25) = 2`; larger blocks (a closure's correction, 20 columns) stay one call. Measured for GTAP
  12b, 8 threads: 1, 3, 6, 12 right-hand sides 0.33, 0.99, 1.55, 2.1 s.
- **Never lower PARDISO's thread count** (`set_nprocs!`) below the count of the factorization (8): its
  parallel solve switches off and stays off when the count is raised again.
- **Index type.** The matrix handed to PARDISO must have indices of the library's integer type
  (`Pardiso.MklInt`, 64 bits here). The wrapper converts any other type on every call: 52 million indices
  for GTAP 12b, a tenth of a second each time.
- **Quality beats size.** A perturbed pivot (`perturbed_pivots` in the check file) costs iterations in
  every solve: the factor by columns of GTAP 12b has one and needs 16 iterations in the check solve, the
  factor by rows none and 3. A renumbering that made the factor 8 per cent smaller had three perturbed
  pivots and was far worse. Judge a change of the factorization by `iterations` in the check file and by
  the factor applications of a run (`pardiso_batch_counts` in `summary.csv`), not by size alone.

The launchers' own code is compiled without optimisation (`@compiler_options` at the head of run_fast.jl
and prepare.jl), and modules take the settings of the module they are defined in. Call
`restore_module_options!()` before heavy work in a module of `scripts\` that a launcher loads, as
run_fast.jl does before the check of a run on a large database (for a small one the optimising costs
more than it saves). Time a launcher change by the clock on a full-database run and on the 3×3, in
a process that has opted out of power throttling. A new function on the path of every solve has to be
in `package/src/precompile_statements.jl` (`--collect-statements`, AGENTS.md), or each run compiles it.

## Environment variables

| Variable | Effect |
|---|---|
| `GTAP_COMPILED_CODE` | Folder where generated code is kept between runs; the launcher sets it to `kept_code`. |
| `GTAP_NATIVE_FUSED_SUMS`, `GTAP_NATIVE_ZERO_FORMULAS`, `GTAP_NATIVE_THREADED_ADD` | `0` switches off a performance device of the native assembly (default on); for debugging only. |

## Numbers to know

| | 3×3 example | 10×10 aggregation | Full GTAP 12b |
|---|---:|---:|---:|
| Unknowns (condensed) | 716 | 5,287 | 558,424 |
| Matrix non-zeros | — | 71,347 | 51.8 million |
| Preparation | ~1½ min (compiling) | ~1½ min (compiling) | ~10 min (assembly 2, factor 8) |
| Prepared on disk | small | 20 MB | 19 GB |
| A run, accurate | ~10 s after the first | ~1 s solve, ~11 s in all | ~2½ min |
| Memory of a run | < 4 GB | < 4 GB | ~50 GB |

Measured on the development laptop (Intel Core Ultra 9 185H, 64 GB, Windows 11, Julia 1.13.4).
On a 32 GB laptop (Intel Core i7-6700HQ, Windows 10, Julia 1.11.3) the full database takes 47 minutes
to prepare and 12.5 minutes a run, with 45.7 GB of commit charge at the peak (the solver 37 GB): it
fits only while Windows can enlarge the pagefile (README "The full database on 32 GB").
