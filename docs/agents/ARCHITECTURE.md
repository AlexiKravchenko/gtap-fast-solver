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
| `gtap_pardiso_gmres.jl` | `GTAPPardisoGMRES` | Flexible GMRES with the stored factor as preconditioner, its residuals weighted by the size of each equation ("What a linear solve is held to" below); batched PARDISO solves (a block of up to three right-hand sides is applied one at a time: see "The factor" below). The store of kept directions. |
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
  (users must prepare again, about 9 minutes and 19 GB per full database). Put new code in a new file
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

The application of the stored factor is the largest single item of a full-database run (each
application reads all 10 GB of the factor, so it is bound by memory bandwidth). Five things to know
before touching it:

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

## A sweep, and what a run waits for

A sweep evaluates the three stages of an interval: for each, the matrix is refreshed for the state of
the stage, a linear system is solved, and the rates of all variables are worked out. There is one
coefficient engine, so the three refreshes come one after another (0.8 s each for GTAP 12b, more when
other work competes for the threads). What a run waits for, in the order it mattered:

- **One behind the other** (`collocation-stage-pipeline`, `auto`: on for a factor by rows). A stage starts
  its solve as soon as its own matrix is there, and the factor serves the applications in the order
  they are asked for (`batched_factor_solve!` with no group announced). Before, every stage waited for
  the other two, and the factor stood idle for the 2.7 s of the three refreshes of every sweep. The
  stage with the highest lambda needs the most iterations and takes the engine first (`stage_order`,
  `on_refresh_start` in run_gtap_gragg_condensed.jl). With a factor by columns the stages still wait
  and solve in lockstep, in blocks of three right-hand sides.
- **Kept directions** (`DirectionStore`, `kept_space`, `learn!` in gtap_pardiso_gmres.jl; launcher option
  `--kept-directions`, on by default; solver options `gmres-kept-directions`, the room of the store at
  the start, and `gmres-kept-directions-most`). Every GMRES iteration applies the factor once,
  `z = F^-1 v`; the `z` are kept for the whole run. A later solve makes their images with its own
  matrix, fits its residual with them (no application of the factor) and searches outside their span
  only: 89 applications instead of 177 in the EU–Thailand run on GTAP 12b, 224 instead of
  425 in a tariff scenario with shocks of 145 per cent.
  Six things hold the store up:
  - *The residuals are weighted* (next section). With plain residuals the fit of the store left the
    small equations of the model unsolved: 34 results of the tariff scenario came out wrong.
  - *Nothing is dropped.* A store cut by age makes solves slower than no store (231 to 275
    applications against 184 on recorded systems). So does a store cut to the directions in which the
    factor is most stale (72 cut to 64 by that measure: 21 applications in the next solve against 9):
    the directions with little staleness carry the earlier solutions, which a solve also starts from.
  - *It gets room when it is full* (`more_room!`): 128 directions at the start and 128 more when a
    scenario fills them, 256 at most (`KEPT_DIRECTIONS`, `KEPT_DIRECTIONS_MOST` in run_fast.jl). An
    FTA scenario keeps about 90; the tariff scenario fills 128 in its second interval and keeps
    224. The images array of a stage follows the room of the store (`room`).
  - *The images are those of the matrix of the solve.* Images kept from an earlier matrix contradict
    newer ones, and a correction of "the rows that changed" is no cheaper than the whole product (the
    rows that hold all but 1e-7 of the change hold two thirds of the entries). The images are made by
    `products!`, eight directions for each pass through the matrix and a group of eight to a task.
  - *The store learns between the solves*, once a sweep, from the solves of that sweep in the order of
    their evaluation numbers (`learn_from_sweep`). The stages of a sweep overlap; if the store took
    directions in during the solves, what a solve saw would depend on which stage finished first, and
    two runs of one scenario would differ.
  - *Its small algebra runs on all threads* (`gram`, `products_with!`, `combine!`, `cross`,
    `take_out!`: the rows in blocks of 65,536, a block to a task). Through BLAS, which has two threads
    here, the table of the fit and the two products of every application took as long as the
    applications the store saves.
  A model of fewer than 50,000 unknowns has no store (`KEPT_DIRECTIONS_FROM_ROWS`): it applies its
  factor in microseconds. A direction is 13 MB of memory for GTAP 12b (the store and an array of
  images for each stage): 3 GB with room for 128, 6 GB for 256. The store's start matrix is the matrix
  of the scenario's own closure at the initial data, which is what the preconditioner inverts (the
  factor alone, or the factor with a closure's correction).
- **The end of a sweep** (new stage states, checks, distances: four passes over the database) and the
  learning of the store are tasks side by side in `gauss_collocation_interval`; all are done before
  the next sweep begins.
- **Threads.** The solver process has 8 Julia threads for a large database (`solver_threads` in
  run_fast.jl; 4 for a stored factor under 1 GB) and PARDISO its own 8. The generated model code is
  laid out for the number of Julia threads: a run with another number compiles six functions again.

After these, the EU–Thailand run spends 38 of the 71 seconds of its solve in 86 to 89
applications of the factor (0.43 s each beside the other work, 0.34 s when nothing else runs).

## What a linear solve is held to

The equations of the model are written in very different units: the rows of the matrix of GTAP 12b
differ in size by fifteen orders of magnitude (2-norms from 1e-6 to 1e10). A plain residual norm is
the residual of the largest equations. On a tariff scenario with shocks of 145 per cent, solves that
had met 1e-9 in the plain norm were still 2e-7 to 4e-5 from solved in the small equations, single
unknowns were off by 0.6 to 0.9 in the last sweep of an interval, and the linear solves alone put 0.4
of a yardstick into a result.

So every residual of a solve is that of the system with each equation divided by the size of its row
(`row_scale` of `gmres_right_pardiso`; the weights are made once for a scenario by `equation_weights`
from the matrix of its closure at the initial data; solver option `gmres-residual-norm rows`, which
the launcher always passes): the norm GMRES makes small, the norm the tolerance is measured in, the
fit of the kept directions and the choice between two starting guesses. A vector of the weighted
system is taken back to the units of the equations before the factor is applied, so the
preconditioner is what it was. In this norm the error of the unknowns follows the residual (relative
error 0.3 to 2 times the relative residual on recorded systems), and the tolerances are set by what
the results need (`SETTINGS` in run_fast.jl):

| Setting | First sweep of an interval | Later sweeps | What the linear solves leave in a result |
|---|---|---|---|
| `accurate` | 1e-6 | 1e-8 | 0.00006 of the yardstick (tariff scenario), 0.00002 to 0.00005 (EU–Thailand) |
| `fast` | 1e-6 | 1e-7 | 0.0015 (tariff scenario), 0.0003 (EU–Thailand) |
| `reference` | 1e-7 | 1e-9 | 0.00003 and less |

The first sweep can be looser because the sweeps after it take out what it leaves (the stage residual
falls 10 to 100 times a sweep). The second keeps the last tolerance because an interval may end with
it: the driver refuses a schedule in which a sweep that can end an interval is looser than
`gmres-tolerance`. The plain rule costs fewer applications on a hard scenario (300 against 425
without the store); that is the price of solving the small equations.

To judge a change of the linear solver, run an easy case and a hard one (EU–Thailand; a scenario
with very large shocks and a closure with swaps) and compare each with a run of the same code at the
tightest tolerances without kept directions: the largest difference as a share of the yardstick is
what the linear solves put in. Compare with the reference setting as well, but do not read that
distance as the linear solver's: on the tariff scenario the `accurate` setting is 0.9 of a yardstick
from its reference in one result (the price of land in coal in Panama) whatever the linear solver
does. That is the path with four intervals.

## The garbage collector and PARDISO

While a thread is inside a foreign call, Julia's garbage collector waits for it, and every other
thread that needs a collection stands still meanwhile: 3 to 6 seconds of a run on GTAP 12b. A call
can be marked as safe for the collector; everything it is handed is kept alive and turned into
pointers before the mark. Both kinds of PARDISO call are marked:

- the **reading of the stored factor** (`pardiso_checkpoint_call`, 5 to 10 s), which is what lets it
  run beside the rest of the set-up: it is started as the first thing a scenario does
  (`early_factor_restore`) and collected where the set-up needs the factor;
- the **solves** (`ccall_pardiso` in the wrapper, `Pardiso.COLLECTOR_SAFE[] = true`).

The marking is `state = ccall(:jl_gc_safe_enter, Int8, ())` before the call and
`ccall(:jl_gc_safe_leave, Cvoid, (Int8,), state)` after it: no thread argument. Given one, the second
function takes the thread's address for the state to put back and leaves the thread marked as safe
while it runs Julia code; the collector then works beside it, and the process dies with an access
violation in Julia's own tables or "GC error (probable corruption)" once enough objects are made
beside the solves. That mistake was in the code during development and cost a day's search.

## The end of a run

The check against the demand equations in levels (`gtap_behaviour_check.jl`) is made by the solver
process when a scenario has ended (`behaviour_check_files` in run_gtap_gragg_condensed_batch.jl): its
code is compiled there, and it reads only the 18 variables it uses from the solution file. The
launcher sends the shocked variables with the case (column `behaviour_check_shocked` of `cases.csv`),
prints the summary the process left (`behaviour_check_summary.txt`) and makes the check itself only
when there is none.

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
| Preparation | ~1½ min (compiling) | ~1½ min (compiling) | ~9 min (assembly 2, factor 7) |
| Prepared on disk | small | 20 MB | 19 GB |
| A run, accurate | ~8 s after the first | ~1 s solve | ~1.5 min |
| Memory of a run | < 4 GB | < 4 GB | ~50 GB |

Measured on the development laptop (Intel Core Ultra 9 185H, 64 GB, Windows 11, Julia 1.13.4).
On a 32 GB laptop (Intel Core i7-6700HQ, 4 cores, Windows 10, Julia 1.11.3) a run of the full database
takes about 5 minutes (12.5 with version 1.2.1; the preparation took 47 minutes then, and the factor
by rows alone 30 with version 1.8.0), with 52.5 GB of commit charge at the peak (the solver 41.5 GB):
it fits only while Windows can enlarge the pagefile (README "The full database on 32 GB"). The solver
has four Julia threads there (half the logical processors). The same route (3×3 example, full
preparation, runs, a closure with swaps) is tested on Julia 1.11, 1.12 and 1.13; the list of methods
compiled ahead has to be collected on each of them (`--collect-statements`), because a line written by
one Julia version often does not apply on another. On Julia 1.11 it has to be collected again after a
change of code that adds or removes an anonymous function, a comprehension or a macro call such as
`@threads`: Julia 1.11 numbers the names it makes up for these through the whole process, so every
threaded loop loaded after the change gets a new name and its line of the list no longer applies. The
run then compiles those loops itself: `methods_compiled_in_run` in its closing line rises from about
120 to about 155. On Julia 1.13 the names stay (about 85 before and after); Julia 1.12 was not tried
with such a change. After a change of code, look at that count on each Julia version.
