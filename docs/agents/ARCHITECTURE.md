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
   once** (PARDISO LU, single precision by default; 15.6 GB for GTAP 12b). This is `prepare.jl`.
3. In each run, follows the path by **Gauss–Legendre collocation** (three stages, order six) on
   intervals of the shock (`accurate`: 4 intervals × 3 sweeps), with the data in logarithms. Each sweep
   needs linear solves with the *current* matrix; these are done by **flexible GMRES preconditioned by the
   stored factor**, tested in double precision against the current matrix. Nothing is factorized in a run.
4. For a closure with swaps, corrects the stored factor by a **low-rank update** (Schur complement on the
   swapped columns) instead of factorizing again.
5. Recovers the substituted variables (backsolves), adds reports up along the path (the welfare
   decomposition; with `--welfare on` every part of it), writes results, and checks the end
   state against the demand equations in levels (behaviour check).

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
child processes, the build of the solver package and the keeping of generated code). `compare_runs.jl`
and `aggregate.jl` run in one process. The launchers themselves and the comparison run compiled ("The
launchers, compiled" below).

**Preparation and run selection**. The stock rule in launcher_common.jl uses a 1 MB file limit.
The default in setup.jl also counts regions R, sectors S, factors and margin goods M. For the standard
eight-factor case it anticipates 51RS + (103 + M)R + 12S + 2M + 15 rows. The extra generic preparation
range ends at 210,000 rows, 850,000 margin cells MR²S and 250,000 input cells RS². It needs 1 GiB plus
64,000 bytes per estimated row available. These are initial limits for testing. Other models retain
the stock preparation rule. A run checks the estimate against the actual factor statistics.

calibration.jl profiles expanded shocks before scope padding, grouping them by instrument, axis
coverage, active and negative counts, maximum and Euclidean magnitude in powers-of-two bands.
The machine key includes Julia, processor model, affinity, total memory and resource class.
The source, model, database, factor, closure, scope and numerical settings contribute to the profile
key. A trial starts only for up to three unmeasured classes and only when the planning budget
covers its measured paths. The budget assumes a possible 10 per cent saving, 120 seconds for
compilation and one second per 500,000 matrix entries per scenario. These are heuristics for
deciding whether to measure. The winner depends on the local measurements. Between 20,000 and
99,999 unknowns the pilot tries both stage schedules. An override fixes the schedule. Stage settings
below 10,000 unknowns and factor precision rules are independent of this choice.

The trial calls the same launcher with explicit code and stage choices, with nested calibration
disabled. The temporary run tree is private to that call. A profile is written by rename after
comparison. An incomplete trial cannot supply a winner. Results that miss the exact comparison
block switching for the class. A batch uses one plan across its classes weighted by their counts.
The retained timings are resident scenario times. Calibration pays any first compilation itself.

**Planning and progress.** Both launchers call `select_plan` before starting a worker or taking
an output folder. `preparation_estimate.jl` projects the matrix from the dimensions, allowing
for both bilateral trade and the input structure. `run_estimate.jl` interpolates earlier timings
in log space by row count for each code path. It adjusts for the nonzero count, factor size,
shock coverage and magnitude, settings and requested outputs. It counts compilation and any
planned pilot separately. The machine probe is deliberately weak evidence. The limits on
the range are heuristic. Treat projected disk space as a check on the output drive, with
separate allowance for pilot scratch on the cache drive. Other locations, such as Julia's
depot and a separate correction store, may also need space.

**Memory selection.** `low_memory.jl` compares the ordinary forecast to available RAM
and commit before any trial. A reduced plan uses a separate forecast key, a compact
workspace and a second checkpoint. Its first build is sequential. With a warm reduced
factor and at least 50,000 unknowns, an automatic plan that would normally overlap stages
tries the smaller factor with overlapping stages if both budgets fit, including the guard.
An explicit `--memory-mode reduced` uses sequential stages unless the user also requests
`--stage-mode batched`. `reduced_cache.jl` stages a new checkpoint outside
the standard preparation. Only a batch accepted by `accepted_batch` can promote it.
If a reduced worker fails, retry once in a new process with the standard factor, sequential
stages and a fresh memory check. A guard stop suppresses the retry.

`scripts/gtap_reduced_factor.jl` eliminates a single layer of singleton columns from
the fixed base matrix. Their pivot rows are distinct. The smaller PARDISO system gives
the retained variables, then the removed variables follow independently from their
original equations. The current matrix, residual test and maximum Krylov dimension stay
unchanged. The solver regenerates the mapping on each load, checks the numerical matrix
identity, MKL settings, metadata and handle checksum and solves a known right-hand side.
On multithreaded reloads the checksum reader works alongside the matrix check and the
construction of the reduced system. Join it before entering MKL, including on failure.
Native validation and the early restore task share a single read of the same prepared
matrix in a scenario. A different preconditioner folder gets its own read. Each scenario
still verifies the native baseline before it starts using the factor.
The checksum detects accidental damage. As with all local MKL checkpoints, only load
preparations and caches you trust.

The timing history in `kept_code/planning_v1` holds up to seven recent observations of worker
overhead and solve time per key. The key includes the machine, solver source, factor, model,
closure, settings and shock class. A 30-day-old profile expires. The launcher ignores corrupt
records. The history affects the forecast only. It cannot change a setup or accept a result.
The same generated package name can refer to different work folders. For the small generic
package the planner checks the source paths recorded in the Julia cache header. A mismatch
adds an allowance for recompilation. A slow package load reported by the worker is discounted
when recording ordinary start-up time. The planner never loads or modifies a cached module.

`aggregation_advice.jl` keeps the labels required by the supplied inputs. The remaining slots
start from a soft target of at most 50 regions and 40 sectors, reduced for tight resources.
The target can grow to preserve the named labels and residual groups. The size check in
`planning.jl` tests the implied new preparation and output before ranking free slots by shares
of EVFP and VFOB. In JSON, `safe` concerns the labels and `fits_budget` concerns the resource
estimate. A proposed map never changes an input database or starts a preparation.

`progress.jl` reads new lines from the worker log on a timer. It counts completed Gauss sweeps,
allows early acceptance and refinement, and weights scenarios by predicted time. The meter
uses standard error. Setup and preparation phases use elapsed time until the worker exits.
The usual residual, behaviour and comparison checks remain authoritative.

**Generic preparation** takes a route of its own. What a large database needs is what made a small one slow: nearly all of its
set-up was the compiler, at work on code that runs in a fraction of a second, and most of its solve
was tasks waiting for each other.

- **Generic model code** ("The code of the model" below). Both launchers set
  `GTAP_GENERATED_CODE_GENERIC=1` for the processes they start. The code written for the model is then
  the same for every database of that model: compiled with the solver package for the standard model,
  compiled once and kept for any other. Some aggregations require additional functions that
  are compiled and kept on first use.
- **The preparation runs through the package**: `prepare.jl` starts `package\prepare_run.jl small
  <model> <db> <scope> <out> ...` once (`GTAPFastSolver.prepare`), which makes the matrix, the factor
  and the trial of the other form of the factor in one process. The steps themselves
  (`scripts\gtap_prepare_steps.jl`) are the ones `prepare_worker.jl` runs for a large database.
  `structure.jls` then names the solver's types as the package has them, which a run from the script
  files cannot read: the folder gets the mark `structure_written_through_package.txt`, and
  `run_fast.jl --from-files` stops on it and says what to do (`GTAP_SMALL_DATABASE=no` prepares by
  the route of a large database, whose folders both kinds of run read).
- **The stages of a sweep one after another** (`stages_in_turn` in launcher_common.jl, from the
  unknowns in the check file of the factor). Below 50,000 unknowns one task takes the three stages in
  turn and applies the factor itself (`collocation-stage-batch false`, `trajectory-workers 1`,
  `pardiso-batch-size 1`); below 10,000 PARDISO applies it on one thread (`threads 1`). "A sweep, and
  what a run waits for" has the figures.
- No process is started with `-O0`. That flag was tried for small databases, to compile quickly what
  a process compiles itself. Julia 1.13 takes a compiled package made with more optimisation than the
  process asks for; Julia 1.11 does not: it builds a copy of the solver without optimisation and runs
  that. What must compile quickly gets a setting of its own module instead (`build(...; light=true)`
  in `gtap_generated_code.jl`, for generic code a preparation meets for the first time).
- A run of a system of fewer than 50,000 unknowns makes no full garbage collection between its steps
  or in its set-up (`collect_between_steps`, `large_system` in the run script).

**A database that lacks flows the model counts on.** The formulas of the model run as generated
code (`gtap_tab_formula_codegen.jl`), which writes a division without a Zerodivide default as a plain
division: 0/0 gives NaN and the code goes on, where GEMPACK stops. The one such case of the standard
model is a commodity that a region does not export (`PW_PM(c,r)`, the ratio of the FOB to the basic
value of its exports), and the equations of its three export summaries then read 0 = 0. The solver
guards both, at the level of the data, so that the code written for the model and its compiled form
stay what they are and a database that needs no guard pays nothing:

- **A coefficient that is a zero divided by a zero** (`_guard_zero_by_zero!` in gtap_axt_native.jl,
  after the formulas of the model file at every refresh). For a coefficient named in
  `ZERO_BY_ZERO_VALUES` (`PW_PM` => 1) whose formula is one quotient with no Zerodivide default in
  force, the cells that came out NaN get the value, and the formulas of the model file that read it,
  directly or through another, are worked out again for their own NaN cells (by the interpreter of
  `gtap_tab_compiler.jl`: `VOW`, `VWOW`). That is enough for the standard model, where NaN goes through every
  formula. A formula of the user's own can have a condition on the value, which NaN makes false without a trace, so in
  such a model the formula itself is given the value (`_with_zero_by_zero_values`). A model file that gives the formula a default itself needs
  nothing and is left alone.
- **An equation without a coefficient** (`EquationGuard` in gtap_native_condensed.jl). A row of the
  matrix that is empty, with no term in a shocked variable either, gets a one where the coefficient
  of the variable it is named after stands (`E_pxw(c,r)`: `pxw(c,r)`), at every refresh, before the
  zeros are dropped: the variable does not change. The rows are found by the preparation
  (`equations_without_coefficients`), kept in `structure.jls` as plain arrays and carried by the
  provider; a run never looks for them. It does look, at every refresh, whether a row held back has come to life
  (`_refuse_live_equations`): never in the standard model, where a flow that is zero stays zero, but possible in a
  model of the user's own, and then the run stops. Taking the one away there instead would give the right equation,
  but the residual of a row is measured by its size at the start, which is nothing.

The preparation says what it guarded (`guard_missing_flows!` in gtap_prepare_steps.jl:
`assemble.log`, and `guarded.txt` in the prepared folder, whose first line both launchers print and
put in their closing line as `guarded`). Both files are pinned in the identity of a prepared folder,
so folders made before the guard stay valid. Any other coefficient that is not finite still stops
the preparation before anything is written, named with its cells in the order of the model file
(`refuse_coefficients_not_finite`). To guard a further formula, add its coefficient and value to
`ZERO_BY_ZERO_VALUES`; test against GEMPACK on a copy of the model with the same default written in
(`code\guard12` of the record named under "Results by group of shocks").

## The code, file by file

Launchers (repository root):

| File | Job |
|---|---|
| `run_fast.jl` | Runs scenarios: settings (`accurate`/`fast`/`reference`), padding to the scope, package build (`source_stamp` hashes `scripts/` and `package/src/`), keeping generated code, closing JSON line, `--collect-statements`. |
| `prepare.jl` | `standard`, `closure` or `factor`: one-time preparation; never overwrites a prepared folder, nor touches a file that the solver did not write ("What a preparation may touch" below). |
| `compare_runs.jl` | Compares two runs, or a run with GEMPACK's files, result by result: the yardstick and the exact tolerance. "The comparison of runs" below. |
| `aggregate.jl` | Aggregates a database with a mapping of GTAPAgg, `.agg` or `.agr`; `--write-mapping` writes a template. |
| `launcher_common.jl` | Shared helpers: `installation()` (settings file), `model_files()` / `own_condensation()` (model folder checks), `read_options`, guard, `run_child`, JSON, `solver_version`, `small_database`, `stages_in_turn`, the build of the solver package (`source_stamp`, `prepare_package`), `keep_code`, `collect_statements`. |
| `launcher\` | The launchers as a compiled package (`GTAPLauncher`): `src\GTAPLauncher.jl` loads `launcher_common.jl`, `run_fast.jl`, `prepare.jl` and `compare_runs.jl` as they are and goes through a workload. |

Solver (`scripts/`, loaded in this order by `run_gtap_gragg_condensed.jl` and by the package):

| File | Module | Job |
|---|---|---|
| `run_gtap_gragg_condensed.jl` | (Main) | The run: reads the command file, builds the condensed system, `gauss_collocation_interval` (the collocation and its sweeps), extra sweeps, results, reports. `main` is the entry for one scenario. The file name keeps the history (Gragg was the first method); the default integrator is Gauss. |
| `run_gtap_gragg_condensed_batch.jl` | (Main) | `batch_main`: several scenarios from `cases.csv` in one process. |
| `gtap_condensed_eq4.jl` | `GTAPCondensedEQ4` | Prepared artifacts (matrix, pattern, factor checkpoints), PARDISO calls, the readers of a command file (`parse_cmf_exogenous`, `parse_cmf_swaps`, `parse_cmf_shocks`), which hand over to the next file. |
| `gtap_shock_rules.jl` | `GTAPShockRules` | Shocks given by a rule, as in an experiment of RunGTAP: `prepare.jl` and `run_fast.jl` write them out, one component a statement, into a temporary file that takes the place of the user's from then on (`plain_command_file`); each statement keeps its line. `POWERS` has the two values of every tax, checked against the `.shk` files of RunGTAP. Not part of the solver. |
| `gtap_command_file.jl` | `GTAPCommandFile` | The statements of a scenario or scope file, read strictly. The reader stops, with the line, on a `Shock`, `Swap` or `Subtotal` statement of a form the solver does not act on; on one that stands inside a statement without its semicolon (GEMPACK would read it as part of that one); on a component shocked twice; on GEMPACK's other shock and closure statements (`ashock`, `final_level`, a closure file); and on an `Exogenous` list with something that is not a variable. Several `Exogenous` lists are one closure, as in GEMPACK. The launchers read a scenario with it before a process starts (`refuse_other_closure` in `run_fast.jl` also refuses a scenario whose own closure is not the base one); the solver reads with the same functions. |
| `gtap_pardiso_gmres.jl` | `GTAPPardisoGMRES` | Flexible GMRES with the stored factor as preconditioner, its residuals weighted by the size of each equation ("What a linear solve is held to" below); batched PARDISO solves (a block of up to three right-hand sides is applied one at a time: see "The factor" below). The store of kept directions. |
| `gtap_closure_lowrank.jl` | `GTAPClosureLowRank` | The low-rank correction of the standard factor for a closure with swaps. |
| `gtap_axt_reader.jl`, `gtap_axs_reader.jl` | `GTAPAXTReader`, `GTAPAXSReader` | Read the compiled model (TABLO's table and statement files, or the solver's own `.jct`/`.jcs`). |
| `gtap_axt_compiler.jl` | `GTAPAXTCompiler` | Expressions of the compiled model into Julia expressions. |
| `gtap_tab_compiler.jl` | `GTAPTabCompiler` | Parser of the TABLO language of `gtapv7.tab` (formulas, coefficients, sets). |
| `gtap_model_text.jl` | `GTAPModelText` | What a model file says beyond its equations: whether it is the standard model (`is_standard`), which variables are changes (`change_variables`), which formulas are worked out once (`is_initial`) and which count at all (`program_in_force`), what of it the solver cannot follow (`check_model`, `check_indices`), and whether a database meets what it asserts (`failed_assertions`). "A model of the user's own" below. |
| `gtap_tab_formula_codegen.jl` | `GTAPTabFormulaCodegen` | Formulas of the model file into generated Julia functions. |
| `gtap_axt_native.jl` | `GTAPAXTNative` | Coefficients of the model from the database, natively (no GEMPACK). |
| `gtap_axs_native.jl` | `GTAPAXSNative` | The static blocks of the condensed matrix as generated functions (in parts of 32, "change 11"). |
| `gtap_native_condensed.jl` | `GTAPNativeCondensed` | Assembles the condensed matrix for a database and closure; the **identity** of a prepared folder. |
| `gtap_database_identity.jl` | `GTAPDatabaseIdentity` | Which database a prepared folder was made from: the identifier of its matrix (`database_identifier`) and the comparison with the files of a run (`refuse_another_database`), for the launcher and the solver. |
| `gtap_generated_code.jl` | `GTAPGeneratedCode` | `generated_function`: generated code compiled once per process and kept as small packages (`GTAPKept_<id>`) between runs; the generic form of that code (`generic_form`), one function for every database of a model, and the functions compiled with the package (`BUILT_IN`). |
| `gtap_har_state.jl` | `GTAPHARState` | Fast reader/in-place writer of the database (`.har`) used along the path. |
| `gtap_nonlinear_state.jl` | `GTAPNonlinearState` | The database state along the path: updates of flows from the solved changes. |
| `gtap_welfare_decomposition.jl` | `GTAPWelfareDecomposition` | `--welfare on`: the recipes of the substituted welfare variables at every stage (`compile_welfare_pass`, `welfare_rates`), the welfare and volume files (`welfare_tables`, `volume_tables`), the checks (`welfare_checks`); for every run, the unknowns that appear in one equation only taken from their own equations (`own_equation_rows`, `take_from_own_equations!`, `core_share`: "What a linear solve is held to"). "The welfare decomposition" below. |
| `gtap_subtotals.jl` | `GTAPSubtotals` | Results by group of shocks: the `Subtotal` statements of a scenario file (`parse_cmf_subtotals`, `subtotal_members`), the weights of a stage and the files (`subtotals.csv`, `subtotal_groups.csv`). "Results by group of shocks" below. |
| `gtap_behaviour_check.jl` | `GTAPBehaviourCheck` | The check of the end state against the CES demand equations in levels. A cell with a flow below 1.2e-38, the smallest normal number of the single precision the data are stored in, is left out: a share of such flows is rounding. So is a group for which a model of the user's own has an equation or an elasticity of its own (`RESTS_ON`). Under a shock to `ams` the imports are checked in effective units, the quantity times `ams` and the price over it (`import_efficiency`); they are left out, with the reason, where a swap makes `ams` endogenous or the run did not reach the end of the path. |
| `gtap_failure_diagnosis.jl` | `GTAPFailureDiagnosis` | `--diagnose` (on by default): reads the log of a stopped or unsettled run and the base data, names the cells and regions, and writes the closure swap to try (suggests only). The runs of one call share a log; each is looked at in its own part of it (`parts_of_log`). |
| `gtap_model_folder.jl` | `GTAPModelFolder` | Which compiled pair a model folder holds and whether it matches its text. |
| `gtap_prepare_steps.jl` | (where it is loaded) | The steps of the preparation: `prepare_assemble`, `prepare_factor`, `prepare_small`, the guard of a database that lacks flows (`guard_missing_flows!`), the refusal of other coefficients that are not finite, `exercise_model_code`. Loaded by `prepare_worker.jl` and by the package. |
| `gtap_tab_condenser.jl` | `GTAPTabCondenser` | Condenses a model from `gtapv7.tab` + `gtapv7.sti` and writes `gtapv7.jct`/`gtapv7.jcs` (TABLO's layout). |
| `gtap_har_io.jl` | `GTAPHarIO` | General reader and writer of header array files (used by the aggregation). |
| `gtap_aggregate.jl` | `GTAPAggregate` | The aggregation (rules of GTAP's FlexAgg). |
| `cge301_closures.jl` | — | Report integration of the Section 301 study (`--integrated-reports on`; needs a region `usa`). |
| `vern9_tableau_generated.jl` | — | Coefficients of Verner's 9(8) Runge–Kutta method, for an alternative integrator of the run script (`vern9_step`); not the default. |

Package (`package/`):

| File | Job |
|---|---|
| `src/GTAPFastSolver.jl` | The package: `include`s `scripts/run_gtap_gragg_condensed_batch.jl` and the steps of the preparation; `__init__` re-sets PARDISO and switches; `run_batch` is the entry of a run, `prepare` that of the preparation of a small database. |
| `src/built_in.jl` | Compiles the generic code of the standard model into the package when it is built (`BUILT_IN_STANDARD_MODEL` says how that went). |
| `src/precompile.jl`, `src/precompile_statements.jl` | Methods compiled ahead when the package is built (renew with `run_fast.jl --collect-statements`). |
| `run.jl` | Child-process entry of a run: `GTAPFastSolver.run_batch(ARGS)`. |
| `prepare_worker.jl` | Child-process entry of the preparation of a large database (`assemble`, `factor`); loads the scripts as files. |
| `prepare_run.jl` | Child-process entry of the preparation of a small database: `GTAPFastSolver.prepare(ARGS)`. |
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
    factor_double\          in double precision: made by prepare.jl factor --factor-precision double, or in
                            the place of factor\ where that one fails its check ("The factor" below)
    factor_check.toml       unknowns, non-zeros, factor size, residual of a check solve, julia_version
    assemble.log, factor.log
    guarded.txt             what the solver guards in this database, if anything
    preparation.json        the mark of the folder: what was prepared, with what, and whether it is finished
    structure_written_through_package.txt     a small database only
  prepared\<closure>\       prepare.jl closure --out ...: matrix\ and structure.jls only
  runs\<name>\              one run; a run under the name of an earlier one takes its place ("The folder
                            of a run" below)
    <name>.cmf              the padded command file the solver read
    cases.csv               the batch manifest (label, scenario, folders, runner arguments: the options
                            of a scenario, its own path of the shocks among them)
    configuration.json      every option of the run, the model used, solver_version; written first: it
                            marks the folder as the solver's
    solve.log               the log: passes, residuals, accepted intervals
    work\                   temporary state (stage.har, trajectory lanes), possibly in solve_*\
    results\                see below
    replaced_run\           the earlier run until the replacement passes its checks
    replaced_attempt\       a run that ended without passing them, while the next run of the name is made
  runs\corrections\         the correction of the standard factor for each closure with swaps, worked out
                            by its first run and read by later ones
  kept_code\                generated code compiled and kept (GTAPKept_*)
```

**The folder of a run.** The launcher deletes and writes over only what the solver wrote (`refuse_folder`,
`put_aside`, `settle_replaced` in run_fast.jl). A folder is the solver's when it has the launcher's
`configuration.json`; any other that has a file a run would write over stops the call. Of an earlier run the
files named in `RESULT_FILES` go, so that no welfare file or diagnosis of before is read as this run's, with
the launcher's own. Earlier scratch files stay, and the launcher names what it left in
`results\`. The previous results wait in `replaced_run\` through retries. Removing them requires
both `has_results` (a complete summary and the stated number of solution rows) and acceptance
of the replacement batch (`passed_checks` in the closing record). A run that ended without being
accepted has whole results as well: with a run waiting in `replaced_run\`, `put_aside` moves it to
`replaced_attempt\`, and `settle_replaced` removes it once the next run has its results. Nothing that
has whole results is removed before the run that takes its place has its own. One `try` goes
from the first file that is moved to the end of the solver process. **A new output file goes into
`RESULT_FILES`** (a regression test looks for one that does not). A dry run removes nothing and is refused
under the name of a run (`has_run`: by what the run left, or by `dry_run` in the configuration when it was
never started). Everything the call reads is read, and everything that can stop it looked at, before a file
is touched: a scenario may be the command file of the run it replaces.

**A session** (`run_fast.jl --session`, `session.jl`). The launcher goes through `launch_scenarios` for every
line it reads, as for a call. While `KEPT_SOLVER` is set, `run_child` hands the command line of a run to
`run_in_session`, which sends its arguments to `package\run_session.jl` (`GTAPFastSolver.run_session`) in place of
starting `package\run.jl`. That process gives `batch_main` the same `ResidentSolverCache` every time. Its two
output streams come back on one pipe; the launcher writes them to the `solve.log` of the run up to the mark of its
end. A scenario that stops ends the process, so that nothing of it is left for the next one, and its exit code and
log are those of a call. The process says on that pipe that it has taken a request, before it begins the run: a
process that had gone since the last command (the launcher hears of that only at its next wait) says nothing, and
`run_in_session` then has the run made by another, once. The cache knows most of what it holds by path alone.
`session_files` therefore notes the time and size of every file the solver reads, and `still_good` has the process
started again after a change: **a new input file of the solver goes into that list**. The process traces what it
compiles to a file of its own, in a temporary folder, since a file in the folder of one run would be held open while
later runs took that folder over; `hand_trace!` copies the lines that the file gained during a run to
`compile_trace.txt` of that run, so `keep_code` keeps model code that a session was the first to compile with its
compiled methods, and `methods_compiled_in_run` counts as in a call. A session adds nothing to the timing history.
Prepared matrices are mapped into memory, so Windows deletes no prepared folder while the process is there
(`release`).

**After a successful solve.** `run_cleanup.jl` isolates the new worker in a fresh subfolder
when `work\` already contains files. It reserves the native stage file and parallel worker
directories before the child starts. The launcher requires a successful exit, complete results,
settled intervals and the requested checks for every scenario before cleaning any of them.
It checks file identities and the configuration again and removes only the stage file and
empty directories it created. It never scans old runs for files to delete. `--keep-work`
disables removal. The closing `cleanup` record reports `cleaned`, `kept`, `retained` (an
unaccepted or incomplete run) or `incomplete` (cleanup skipped a file or encountered an error).
Checkpoints belong to results. Direct calls to the solver scripts manage their own scratch.

The note of the state of the code from which the solver package was last built is not in the work
folder: it lies beside Julia's own compiled files of the package (`built_record` in
launcher_common.jl), so that a new work folder does not have the package looked at again.

`results\` of a run:

| File | Holds |
|---|---|
| `julia_integrated_solution.csv` | Every result: `variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change`; element names in lower case. `value` is the third of the last three for a variable in per cent and the second for one declared as a change, whose third is NaN: US$ million for `ev`, `del_tbal*` and the welfare decomposition (`cnt*`), a ratio for `del_tbalry` and the tax ratios. With `--welfare on` also the substituted variables it recovered (all 41 `cnt*`, `qxs`, `qfd`, `qfe` and the like), an array of more than 200,000 cells excepted (those are in `welfare.har`). |
| `welfare.har`, `volume.har` | With `--welfare on`: the model's welfare file (WELVIEW: 30 arrays, headers `A` to `F1`) and volume file (GTAPVOL: 12 arrays), with the headers, names, sets and element names that GEMPACK writes, by which RunGTAP and ViewHAR know them. |
| `welfare_by_region.csv` | With `--welfare on`: by region EV, its seven contributions, their sum, EV_ALT, and what EV differs by from both. |
| `welfare_checks.csv`, `welfare_summary.txt` | With `--welfare on`: each parent against the sum of its parts, EV against EV_ALT, EV and EV_ALT against the sum of the seven contributions; the line and the figures the launcher reports. |
| `subtotals.csv`, `subtotal_groups.csv`, `subtotals_summary.txt` | For a scenario file with `Subtotal` statements: every row of the solution file with its result and the part of each group (`total,subtotal_1,...`, in the unit of the result); the groups, with a fingerprint of the components each shocks; the line and the figures the launcher reports. With `--welfare on` also `welfare_subtotal_N.har`, the welfare file of each group. |
| `julia_gauss_updated.har` | The updated database at the end of the path. |
| `collocation_accuracy.csv` | Per interval: stage residuals, sweeps, the worst result. An interval whose `maximum_scaled_stage_residual` is above the limit of `--refine-limit` needs refinement. |
| `collocation_convergence.csv`, `nonlinear_passes.csv` | Per sweep and per pass: residuals, iterations, timings. |
| `behaviour_check.csv` | The behaviour check, one line per group of demand equations. |
| `diagnosis.txt` | With `--diagnose on` (the default), after a run that stopped or needs refinement: cells, regions, cause, swap to try. For a run that was not started, because one before it in the call stopped the process: that. |
| `summary.csv`, `setup_timings.csv` | Machine, Julia version, settings, times (`total_wall_seconds`: the path and the writing of the results; `path_seconds`: the path alone), the unknowns (`rows`) and the rows of the solution file (`solution_rows`); `stage_refinement_needed`: an interval ended above `collocation_refinement_limit`, which is what the launcher's `needs_refinement` says. A run writes `summary.csv` last: a folder without it is that of a run that did not end. |
| `integrated_solution_limitations.txt` | What the integrated reports leave out. |

A database folder holds `basedata.har`, `sets.har`, `default.prm` (an aggregation also
`aggregation.json` and `aggregation.agg` or `.agr`). A model folder holds `gtapv7.tab`, `gtapv7.sti` and either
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

The line ends of the code files do not count: the identity is taken of their text with plain line feeds. Up to version
2.1.0 it was taken of their bytes, and a folder prepared with a git clone on Windows was refused by a ZIP download;
`_same_identity` takes those identities too. `.gitattributes` gives every clone plain line feeds.

If it differs, the run stops with "Native matrix cache identity differs from the compiled model inputs
or code".

The identity ties the structure to `sets.har` only. The matrix at the initial data, the factor and
the guard follow the values. So the **identifier of the prepared matrix** is made of the SHA-256 of
`basedata.har`, `default.prm` and `sets.har` (`database_identifier` in gtap_database_identity.jl). It is in
`matrix\metadata.jls`, as the first line of `matrix\artifact.complete`, and in the description of the factor,
which is refused for a matrix of another identifier. There is no record beside the matrix that could be
missing or exchanged. The launcher compares the identifier with the files it is given before it touches
anything (0.15 seconds for GTAP 12b); the solver does so again when it loads the matrices of the run's
closure and of the standard closure (`refuse_prepared_for_another`), and holds the two places of the
identifier against each other. "... was made from another database" is the message of both.

The identifier says of which database a folder was made, not that its files are still those that were made. So
the solver also holds the guard of `structure.jls` against the matrix that it has just worked out from the files
of the run (`refuse_another_guard`: no equation held back has a coefficient, and none without one is left), and
compares the prepared matrix with that matrix
(`refuse_another_matrix`: every column that the two closures share; two entries differ when the gap is more than
a millionth of the largest entry of the row). That finds a file of another folder, stands in for the digests that a
folder of before version 2.0.0 lacks (it has that of `basedata.har` alone), and finds a folder that was prepared by a version which did not use `ESBQ` from a database that has one. A stored correction for a
closure with swaps that is of another matrix is made again (`load_low_rank_preconditioner_cache` returns
`nothing`).

Consequences for a change of code:

- An edit to `gtap_axt_reader.jl`, `gtap_axt_compiler.jl`, `gtap_har_state.jl`, `gtap_tab_compiler.jl`
  or `gtap_axs_reader.jl` invalidates **every prepared folder of every user**. That is a major version
  (users must prepare again, about 9 minutes and 19 GB per full database). Put new code in a new file
  instead where you can (this is why `gtap_model_folder.jl` exists).
- In `gtap_tab_formula_codegen.jl` and `gtap_axs_native.jl`, lines that end with the comment
  `# (change 10)`, `# (change 11)` or `# (change 12)` are left out of the digest (and `generated_function(` is
  read as `Core.eval(`). This let two performance changes keep existing folders valid, and a correction that
  changes no formula of the standard model (change 12: two indices over different sets). Use the same device
  only for changes that provably compute the same values in the same order for the standard model; of another
  model, the comparison of the matrices finds a folder whose values would differ.
- `gtap_axt_native.jl`, `gtap_condensed_eq4.jl` and `gtap_native_condensed.jl` enter with **pinned**
  digests (`NATIVE_MATRIX_CACHE_V3_*_CODE_HASH`): editing them does not change the identity. If your edit
  changes the assembled matrix, prepared folders made before it are silently reused with the old matrix.
  Then change the identity deliberately (for example bump the `format=` line) and treat it as a major
  version.
- Files not in the list (the run, GMRES, low-rank, behaviour check, aggregation, launchers) can change
  without touching prepared folders; the package is rebuilt once at the next run.

The compiled file of TABLO has the formulas of the model file first and those that its condensation made
behind them. Where the second begins is worked out (`first_generated_formula` in gtap_axt_native.jl): the
targets of those are coefficients that the condensation named, `C00286` or `jc00001`.

## The code of the model: as written, and generic

Five generators write Julia code for the model that the solver is given: the formulas of the model
file (`gtap_tab_formula_codegen.jl`), the formulas of the compiled model in parts of 32, the
backsolves and the blocks of the matrix in parts (`gtap_axt_native.jl`), and the constant blocks in
parts of 32 (`gtap_axs_native.jl`). `generated_function(origin, code)` (`gtap_generated_code.jl`)
turns each piece into a function, found by the hash of its code: among the functions the process has
made, those compiled with the package (`BUILT_IN`), those of a kept package (`GTAPKept_<id>` in the
folder of kept code); a piece found nowhere is compiled in the process and written to `pending\`,
from where `keep.jl` makes a kept package of it. The log of a process says where its functions came
from ("generated code: 40 functions; 40 compiled with the solver, ...").

**As written** (a large database). The generators write the numbers of the database into the code:
`for i in 1:163`, the strides and offsets of every array, the places of named elements and of
subsets. Every database therefore has code of its own, compiled in its first run in about a minute
and kept. Loops with enough work go to the threads, and the blocks of the matrix are cut into as
many parts as the process has threads, balanced by size.

**Generic** (`GTAP_GENERATED_CODE_GENERIC=1`; a small database). `generic_form` takes every whole
number out of the code: where a number stood the code reads it from a vector the function is handed
(`#numbers[k]`), and arrays of numbers, and tuples that are read by position, come from a second
vector. What is left, the shape, is hashed and compiled; `Generic` holds the function of the shape
with the numbers of one database and is called like the function of the code as written. The values
computed are the same in the same order: the prepared matrix is the same to the last bit by both
forms. Left in the code: numbers that are not `Int` (they are the model's), true and false, the
exponent of a power, and the 1 of the generators' index arithmetic (`x - 1`, `1 + x`, `1:n`). For
one shape to serve every database, its layout must follow neither the sizes of the sets nor the
process that writes it: no loop goes to the threads (`layout_threads`), and the blocks of the matrix
go into parts of 32 (`block_parts`), which the refresh still runs side by side. With that, the 40
functions of the standard model have the same hashes for the 3 × 3 example, a 7 × 6 and a 10 × 10
database, and the 41 of a changed model for 7 × 6 and 16 × 24. A database whose sets relate in
another way (an empty set, a subset that is its whole set) differs in a function or two, which are
compiled and kept for it.

- **The standard model is compiled with the package.** While Julia builds the package,
  `package\src\built_in.jl` prepares the model of `model\` for `example_3x3\` in the generic form,
  assembles the matrix, refreshes it twice and recovers the substituted variables, those of the
  welfare decomposition too (`exercise_model_code`): 50 seconds of the three and a quarter minutes of a
  build. Every method a preparation or a run needs of that code is then in the package. `BUILT_IN_STANDARD_MODEL` says how it went; if
  it failed, the package is built without the code and a run compiles and keeps it. The model files
  and the example are part of `source_stamp`, so a change of either builds the package again.
- **Another model** is compiled by the preparation that first meets it (without optimisation: it
  needs the code at once), which goes through the same uses, and `prepare.jl` starts `keep.jl` when
  it has ended, where the code is compiled in full for every later process: 104 seconds in all on
  the development laptop, once for the model and the folder of kept code.
- **To check that databases share their code**, set `GTAP_GENERATED_CODE_LIST=<file>`: every piece
  asked for adds a line with its hash. The same list means the same compiled code. Do this after any
  change of a generator.
- **Hashes of code as written must not change.** A changed hash makes every full-database user
  compile the code of the model again. The generic form has hashes of its own (`GENERIC_FORM`), and
  what was changed for speed in the hashing writes the same bytes (`write_form`). RECIPES.md, "Change
  the code that writes the model's code", has the check that hashes every kept piece again.

Three things that cost time and are settled:

- The numbers are read where they stood. Given names at the head of the function, thousands of
  values lived from its first statement to its last, and Julia 1.13 had not compiled the code of the
  standard model after ten minutes and seven gigabytes.
- Julia's own expansion of macros (`macroexpand`) took half of the half second a process needs to
  get the code of a small model ready. In the generic form, code whose only macro is `@inbounds` is
  expanded by `plain_form` itself (`inbounds_only`).
- A stream named in code that is compiled into a package (`stdout`) is that of the process that built
  the package. `PREPARE_LOG` holds `nothing` for "what this process writes to".

## The factor

The application of the stored factor is the largest single item of a full-database run (each
application reads all 10 GB of the factor, so it is bound by memory bandwidth). Seven things to know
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
  `factor_folder` (launcher_common.jl) then prefers it. A factor that fails its check solve is
  removed, never left for a run to take; if it was the one by rows, the one by columns is made in its
  place.
- **The limit for pivots.** PARDISO replaces a pivot that is smaller than a limit, relative to the matrix as
  it has scaled it, and the iterations of every solve make up for the difference. The limit belongs to the
  precision: about the square root of its rounding, 1e-8 in double and 1e-4 in single. Factors in single
  precision had 1e-8 until 2.0.0. A pivot just above that lets the entries of the factor grow beyond what
  single precision holds: of the factors by rows of eight databases of 3 × 3 to 16 × 24 two failed their
  check (10 × 10, 16 × 24) and three needed 8 to 12 iterations a solve, where 2 or 3 do with 1e-4; and of 25
  equations added to the model one at a time nine left one form or both without use. Below 50,000 unknowns
  the limit is 1e-4 now (`pivot_exponent` in gtap_prepare_steps.jl). Above it is still 1e-8, with which the
  factor of GTAP 12b by rows has no perturbed pivot; 1e-4 has not been tried there.
- **Precision.** Single. If none in single precision passes its check, `prepare.jl standard` makes one in
  double precision (`make_factor`: in gtap_prepare_steps.jl for a small database, in prepare.jl otherwise
  and only under `SMALL_FACTOR_GB`), unless the call names the precision. A run without `--factor-precision`
  takes the factor that the folder has (`prepared_precision`, launcher_common.jl). The correction for swaps
  is tried on one system before it is used, with a factor in double precision against a limit, each equation
  by its size (`finalize_low_rank_preconditioner`).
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

A new function on the path of every solve has to be in `package/src/precompile_statements.jl`
(`--collect-statements` of either launcher, AGENTS.md), or each run compiles it.

**Where a factor is made.** In a new folder, `<name>_being_made_<tag>_<form>`, which takes its name
(`factor`, or that of a trial) when the check solve has passed (`prepare_factor`). Until then its mark
`checkpoint.complete` is taken back: whatever stopped the preparation, a folder with the mark is a
factor that a run can use. The tag is made by the launcher for one call. It clears away only folders with the
tag and without the mark (`being_made` in prepare.jl), not whatever looks like one.

**What a preparation may touch.** `take_folder` in prepare.jl decides before anything is written. A folder
that has nothing under a name of `PREPARED_NAMES` is free, whatever else is in it. One that has is refused,
unless its `preparation.json` says that a preparation of this solver was stopped there (`finished` is false
and the process it names has ended): then what that one left makes way, file by file, with the folders of
its tag. The names alone prove nothing: a user may have an `assemble.log` too. **A new file of the
preparation goes into `PREPARED_NAMES`** (a regression test looks). `prepare.jl factor` writes beside a
matrix that is finished: its logs take a name that is free (`factor_double_2.log`), and a check file that is
not one stops it. The mark of the matrix (`artifact.complete`) is written last, after `structure.jls`. A
folder of a factor is renamed and removed with `rename_folder` and `remove_folder` (gtap_model_folder.jl),
never with `mv` and `rm`: Windows does neither to a folder of which a program has a file open (a virus
scanner reads new files), and `mv` then copies the 15 GB and fails at the end.

## The launchers, compiled

Julia compiles a script afresh at every call. With the compiler held back the two launchers still
took three to four seconds of every call for themselves, as long as the solver process of a small
database. `launcher\` is a package, `GTAPLauncher`, that loads `launcher_common.jl`, `run_fast.jl`, `prepare.jl`
and `compare_runs.jl` as they are (each in a module of its own, with the names of
`launcher_common.jl` in reach), so that Julia compiles them once. Started as a script, each of the three
puts `launcher\` on the load path, loads the package and hands its arguments to its function there
(`GTAPLauncher.run_fast`, `prepare`, `compare_runs`): 0.6 seconds for a dry run instead of 3.4, half a
second for a small comparison instead of 4.8. If the package cannot be loaded, or with
`GTAP_LAUNCHER=plain`, the script runs as it is: the two launchers uncompiled (`@compiler_options
compile=min`, with `restore_module_options!()` before heavy work in a module of `scripts\`), the
comparison compiled at the call.

- Julia builds the package again by itself after a change of any file it loads (the four above and the
  files of `scripts\` that they include): about 35 seconds at the next call.
- Only what the **workload** at the end of `GTAPLauncher.jl` goes through is compiled ahead: it calls
  them as a user does (version, help, an estimate, a preparation of each kind, a dry run, a run, a run of
  two with a closure, a run with the progress display, one with its folders named, a session, a run that
  stops, comparisons of two runs), with `CHILD_STAND_IN` in place of the child processes: a
  function that leaves the files each child would leave. A new path of a launcher that the workload
  does not take is compiled at every call, with full optimisation, which is slow: add it to the
  workload. `GTAPLauncher.WORKLOAD_FAILED` lists the calls that failed while the package was built.
- Three things decide whether what the workload went through is there at a call. Each cost a share of a
  second of every call, 1.4 seconds between them; `tests\regression.jl` counts the methods that a call
  still compiles in the launcher process (35, of 143).
  - **Julia keeps a method of another module** (`join`, `vcat`, `show` for a value of the launcher) only
    where a method of the package calls it with types that were worked out ahead. One that is reached with
    types found at the call is compiled while the package is built, dropped, and compiled again at every
    call. `keep_compiled` marks everything that is compiled during the workload to be kept (with the two
    functions of Julia that the package PrecompileTools uses; a Julia without them builds the package as
    before).
  - **A method is compiled for the types of its arguments, the kind of stream among them**: a terminal for a
    user, a file or a pipe for a script. The workload writes to a file. What it compiled of Julia's printing
    for the file is compiled for the other two as well (`compile_for_other_streams`). A function of the
    launcher that is given a stream marks it `@nospecialize` (`select_plan`, `start_progress`,
    `progress_state`), and one of `scripts\` that prints as it goes is given a buffer (`printed_at_end`).
  - **The stand-in must not cut a function short** (`CHILD_STAND_IN[] === nothing || return`): what follows
    the return is then compiled at every call, where it is reached with types found at the call. Let the
    workload pass, with what the machine happens to have free replaced by fixed figures (`select_plan`),
    with its files in its own temporary folder (`record_times`), and with nothing that depends on how long
    the stand-in took.
- What a launcher learns from the machine must be asked for at each call, not kept in a constant: a
  constant of the package is that of the process that built it (`julia_program()`).
- `prepare_package` looks at the times and sizes of the solver's files first (`source_glance`) and
  hashes them only when one has changed.

Time a launcher change by the clock on a full-database run and on the 3×3, in a process that has
opted out of power throttling.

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

**A small system takes the stages in turn.** All of the above is for a factor whose application
takes a third of a second. Below 50,000 unknowns an application takes a fraction of a millisecond to
a few milliseconds, and the hand-over between the tasks of the stages and the task that serves the
factor took several times that: the launcher then has one task take the three stages one after
another and apply the factor itself, and below 10,000 unknowns on one PARDISO thread
(`stages_in_turn`). Linear solves of a run, stages side by side against in turn: 0.10 to 0.25 s
against 0.03 to 0.07 for a 7 × 6 database (0.01 to 0.03 on one thread), 2.6 to 6.8 s against 0.6 to
1.5 for 16 × 24 (which is slower on one thread: 0.9 to 2.4). A later stage then starts from what the
earlier ones of its sweep found, so the iterations differ from those of stages side by side and the
results in their last digits.

**Tables written as a run goes** (`nonlinear_passes.csv`, `collocation_convergence.csv`,
`collocation_accuracy.csv`) are written whole each time. After every pass that was a file opened and
closed for each linear solve: half the time of a run of a 7 × 6 database. A table is now written
when its last writing is two seconds old and when the scenario has ended or stopped (`table_due`,
`write_waiting_tables`); with interval checkpoints, at every checkpoint.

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

Below 10,000 unknowns the first sweep has the tolerance of the later ones (`one_tolerance` of
`stages_in_turn`). An application of the factor costs a tenth of a millisecond there, and the looser
first sweep could cost an interval a sweep: an unknown taken from its own equation (below) carries
what the solve left in the others, times the coefficients of its equation, and the
contribution of endowments of a region whose endowments do not change, a sum of large terms that
cancel, came out of a first sweep with 2e-4 US$ million, above the 1e-4 at which an interval may
stop after its second sweep. A capital shock on 2,518 unknowns took 39 linear solves instead of 30.
On 21,553 unknowns the tighter first sweep costs a twelfth more applications and saves no sweep, so
larger systems keep the looser one; the full database takes its three sweeps either way.

To judge a change of the linear solver, run an easy case and a hard one (EU–Thailand; a scenario
with very large shocks and a closure with swaps) and compare each with a run of the same code at the
tightest tolerances without kept directions: the largest difference as a share of the yardstick is
what the linear solves put in. Compare with the reference setting as well, but do not read that
distance as the linear solver's: on the tariff scenario the `accurate` setting is 0.9 of a yardstick
from its reference in one result (the price of land in coal in Panama) whatever the linear solver
does. That is the path with four intervals.

**Unknowns that appear in one equation only** (`OwnEquationRows` in gtap_welfare_decomposition.jl).
A third of the unknowns of the condensed system are reports that no other equation reads: the
contribution variables it keeps, the trade balances, world and regional indices, the summaries of
utility (235 of 716 on the 3 × 3 example). Two rules follow from that, for every solve of every run:

- *They are taken from their own equations after the solve*, exactly
  (`take_from_own_equations!`): the linear solver gives them to its tolerance, which is coarse for a
  cell of a few thousand dollars beside cells of billions. One product of the matrix with the
  solution does it, `x += (rhs - A x) / coefficient` for each of them. They are found anew in the
  matrix of every solve, from its column pointers (`own_equation_rows`): a refresh drops the
  coefficients that are zero at its state, so the stored pattern of GTAP 12b differs from solve to
  solve, and nothing about it may be kept between solves. (A list of the other entries of each such
  equation, made again whenever the pattern differed, cost a run of GTAP 12b eight seconds, half of
  them in the collector: watch `collector_pauses` and `collector_seconds` in `summary.csv` after a
  change of anything that runs at every solve.)
- *Their equations do not count in what the solve is held to.* The tolerance of a solve is
  multiplied by the share of the weighted right-hand side that the other equations hold
  (`core_share`; `core_linear_tolerance` in `nonlinear_passes.csv`). The equation of the population
  contribution is `cntpop = 0.01 × income × pop`: divided by the size of its row, the one
  coefficient of `cntpop`, a population shock of a few per cent put 350,000 on the right-hand side
  where the equations of the economy held 40, and a tolerance of 1e-8 relative to that left the
  economy solved to 1e-4. For a scenario without such a shock the share is 0.9 to 1.

**A solve that ends above its tolerance** is compared with what rounding in double precision alone
leaves on the same measure, eps · ‖ |A||x| + |b| ‖ / ‖b‖ (`linear_solve_rounding_floor` in the run
script). Within ten times that, and not above 1e-5, it is taken as solved, with a line in the log;
otherwise the run stops (`GMRES failed ...`, with the tolerance and the floor). The case behind it: a
shock that enters only equations of size 1 (the capital stock of one region) on a matrix whose other
rows reach 7e9. In the plain norm rounding alone leaves 9e-9 there, a direct solve in double
precision reaches 3e-9, and version 1.5.0, which asked for 1e-9 in that norm, stopped. In the
weighted norm the same solve ends at 5e-9 against 1e-8. `taken_at_rounding_floor` is written without
a closure on purpose: a new closure in the run script renames those after it on Julia 1.11 and the
list of methods compiled ahead no longer applies.

## A variable assigned twice and read by an inner function

`gmres_right_pardiso` assigned its `workspace` argument again when none was given, and a function
defined further down read it. Julia keeps such a variable in a box, and everything taken from it
(the basis, the residual, the work vectors) lost its type. Calls of other functions with these
arrays cost little, but the loop that divides a basis vector by the weights of the equations went
through the array element by element with a dynamic call for each: 0.3 ms for 2,518 rows at every
iteration, more than the application of the factor. The workspace in use now has a name of its own
(`held`). For a 16 × 24 database by the route of a large one the solve of a run fell from 4.1 to 3.0
seconds; what it gives on the full database has not been measured.

To look for others, read the lowered code of a function for `Core.Box()`
(`Base.uncompressed_ir(method).code`; RECIPES.md, "Change solver code safely", has the lines). `main` of the run script has fifteen such variables (`factor`, `base_system`,
`equation_scale`, ...): they are handed on to functions and not looped over, which is why they cost
nothing there. Do not write a loop over one of them in `main` or in `evaluate`.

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

## When the sweeps of an interval end

An interval takes the sweeps of its setting (`collocation-iterations`; three at `accurate`). Three things
end them or add to them (`gauss_collocation_interval`, `gauss_early_stop` in run_gtap_gragg_condensed.jl):

- **Settled.** From the second sweep on (`collocation-minimum-iterations`) an interval whose stage residual
  and whose change of the solution are both at or below 0.0001 (`collocation-scaled-tolerance`) ends there.
- **The limit for refinement** (`collocation-refinement-limit`, the launcher's `--refine-limit`, 0.005). An
  interval above it after the sweeps of the setting is swept again, up to `collocation-refinement-iterations`
  more times (`--extra-sweeps`). An interval above the limit is not taken for settled: a limit below 0.0001
  is met, or the sweeps are used up. The launcher gives the solver the limit whatever the number of extra
  sweeps; a run ends with `needs refinement` (the launcher, and `stage_refinement_needed` in `summary.csv`)
  when an interval is above it at its last sweep.
- **A limit that stops the run** (`collocation-stage-limit`, 0: none; the launcher does not pass it). For a
  program that starts the solver itself: an interval that ends above it stops the run (`check_gauss_stage`)
  before the checkpoint of the interval, a summary or a solution is written, and a run that is resumed is
  held to it in the intervals that it finds. Where it is the lower of the two limits, the extra sweeps are
  taken for it.

## The end of a run

The check against the demand equations in levels (`gtap_behaviour_check.jl`) is made by the solver
process when a scenario has ended (`behaviour_check_files` in run_gtap_gragg_condensed_batch.jl): its
code is compiled there, and it reads only the 18 variables it uses from the solution file. The
launcher sends the shocked variables with the case (column `behaviour_check_shocked` of `cases.csv`),
prints the summary the process left (`behaviour_check_summary.txt`) and makes the check itself only
when there is none. For the imports the check reads the command file of the run (the closure, the swaps
and the shocks to `ams`) and, where `ams` is shocked, the summary of the run: the path of the shocks and
whether the run reached the end of it.

## The welfare decomposition

A contribution variable (`CNT*`, section 11-5 of `gtapv7.tab`) is not a function of the end state: it
is a sum along the path of the shocks of `[0.01 * EVSCALFACT] * (a tax or a value) * (the change of a
quantity)`. So every cell is added up at every stage, with the weights of the solution, and the sums
depend on the path (`--welfare on` takes `--shock-path level` unless told otherwise). Thirteen of the
41 variables are unknowns of the condensed system; the condensation substitutes the other 28 out, with
the quantities the welfare tables read.

What `--welfare on` adds to a run (`scripts\gtap_welfare_decomposition.jl`; the second point is for the
standard model, see "A model of the user's own"):

1. **The recipes at every stage.** After the linear solve and the correction of the welfare block,
   the recipes of the substituted welfare variables are run (`welfare_rates`: a second pass of the
   kind that recovers `qfe` and `qxs` for the update of the data) and their rates are put behind the
   rates of the solution (`IntegratedDerivative`), so every rule of the integrator applies to them
   unchanged. The measures that decide the sweeps of an interval stop before them (`measured` in the
   run script): a run with the option takes the steps of a run without it, and the results the two
   have in common are equal digit for digit wherever two runs of one command are (below 10,000
   unknowns, where PARDISO works on one thread; above, both differ in their last digits).
2. **The scaling factor.** A refresh recomputes every coefficient from the data, so `EVSCALFACT` is one
   in the refreshed coefficients; the coefficients it is made of are part of the run's state
   (gtap_nonlinear_state.jl). For the recipes the factor of the stage is put in its array, **and the
   condensation's own coefficients that hold it are made again** with the model's formulas
   (`_scaled_coefficients`: every generated formula that reads the factor, directly or through
   another). TABLO folds the factor into such coefficients (the sum of a tax over commodities times
   the factor, as the multiplier of `pop` in the recipe of a parent). Left as the refresh made them,
   a parent and the sum of its cells disagree as soon as the factor leaves one: by 2 per cent in the
   test that found it.
3. **The recipes are TABLO's substituted expressions**, not the equations as the model file writes
   them. A parent equals the sum of its cells on a solution of the stage's linear system, not for
   arbitrary rates: test a change with a solved stage (`code\dev\two_stages.jl` of the record below).
4. **At the end**: the recovered variables go into the solution file, `welfare.har` and `volume.har`
   are written (`welfare_tables`, `volume_tables`: the post-simulation module of `gtapv7.tab` written
   out by hand, division by zero included: the reciprocal of the number of regions, as `Zerodivide
   default RNREG` gives it), with `welfare_by_region.csv`, and the sums are checked (`welfare_checks`).

**Three gaps, and they are not one.** EV against the sum of its seven contributions is what a reader of
the welfare file finds. It is made of EV against EV_ALT, which measures how finely the path was
followed, and EV_ALT against that sum, which no solution closes, since the equations of the model file
are not the same on the two sides:

- `ams`: the contribution of a bilateral import-augmenting technical change (`E_CNTtech_ams`) has the
  scaling factor of the source region, its term in EV_ALT that of the destination. Where `ams` is
  shocked the gap can be several per cent of EV. GEMPACK's welfare file has it too.
- `pxwwld`: the price index of world trade is taken off the terms of trade and off the term of
  investment and saving, and cancels where the accounts of a region balance. The gap is the index times
  what the accounts are off by: thousandths of a US$ million.

The launcher prints all three, and `contributions_note` says why when the second part is more than one in
ten thousand of EV. The two reasons above are those of the standard equations; for a model whose welfare section has
others it names those (`own_welfare_equations`). Do not give one for another: with a change in `ams`, EV and EV_ALT agree to 0.05 where
the contributions miss 88,061 by 3,976. The equations are GTAP's and stay as published;
`model\README.md` has the change for a copy.

For every run, with or without the option:

- **The contribution variables kept in the system are taken from their own equations** after each
  linear solve, with every other unknown that appears in one equation only ("What a linear solve is
  held to" above). The linear solver gave them to its tolerance, which left the cells of a few
  thousand dollars 20 per cent off.
- **EV, EV_ALT and the scaling of the contributions are put right after each linear solve**
  (`correct_auxiliary_welfare_derivative!`), by the equations of the standard model written out by hand.
  A model of the user's own has them from the solve itself (next section).

For a small database the recipes are one more piece of the model's generic code, compiled with the
package (41 pieces, `exercise_welfare_code` in gtap_prepare_steps.jl); they are made for every
welfare variable so that the code is the same for every scenario. For a large database a variable
that cannot move in the run (a technology contribution without a technology shock) is left out of
the recipes and of the sums: zero in `welfare.har`, absent from the solution file, named in
`setup_timings.csv` (`left_out_as_zero`). Those are the largest arrays, and the recipes are then code
of their own for each such set of variables, compiled once and kept.

The record of the checks, with scenarios and scripts:
`_results\2026_12_14_009_welfare_decomposition_gempack_parity` of the analytics archive.

## A model of the user's own

The solver has rules of the standard model written out by hand: the data move by that model's `Update`
statements (`state_derivative`), and the welfare block is put right after each solve, because a refresh
works `INCOMEEV`, `UTILPRIVEV` and ten more coefficients out again from their `Formula (initial)`. For any
other model file these rules are a guess, and wrong guesses went into the results without a word: a
variable declared `(change)` was reported as a percentage, one whose name begins with `cnt` was scaled, a
base-year value moved with the data, and a copy of EV had the value from before the correction.

`prepare_native_condensed_provider` therefore asks whether the file is the standard model
(`is_standard`; comments, labels, blanks and case apart). If it is not, the provider has `own_text` and
the file is taken at its word:

1. **Units** (both models): `provider.changes`, from the declarations, decides how a result is written, how
   a shock moves along the path and in what unit a group's part is. No name is looked at.
2. **`(initial)` formulas are worked out once**, in the order of the file, from the data as read
   (`_work_out_initial_formulas!` in gtap_axt_native.jl), and left out of the generated pass that a
   refresh runs.
3. **The welfare block is solved by the model's own equations.** Its twelve carried coefficients
   (`WELFARE_COEFFICIENTS`) start from their initial formulas (`first_welfare_values!`), go into the
   matrix at every refresh (`sync_native_data!`) and move as their `Update` statements say
   (`carry_auxiliary_welfare!`). Nothing is corrected after the solve, so whatever reads EV or a
   contribution is right, in the run and in the groups of shocks.
4. **Reads and formulas count in GEMPACK's order**: the equations have the values after all of them,
   wherever they stand. `program_in_force` keeps the formulas that the equations depend on
   (`formulas_in_force`: all up to the last equation, and later ones for a coefficient in use) without those
   that a later `Read` replaces (`replaced_by_reads`). `check_order` refuses what would make the order of a
   refresh differ from that of the file: a use before the values are complete, a formula that feeds on its
   own result. Two coefficients that read one header get an array each.
5. **What cannot be followed is refused** (`check_model`, by the launcher before it condenses and again by
   the solver, for a folder prepared earlier). Two kinds. First, a change of what the solver has of the
   standard model in its own code, which is compared with the standard file statement by statement: the `Update`
   statements (`check_updates`), where the data they move are read from (`check_reads`), over which sets these
   and the variables that move them are declared, and in what unit (`check_declarations`), and the sets that
   `gtap_runtime_sets` works out (`check_sets`). **Code that comes to rely on another statement of the standard
   model needs a line there.** Second, what the reader does not know or would take for something else: an
   `Update` statement of the user's own, a set that nothing fills (a sum over it was zero), a misspelt keyword.
   Statements after the last equation (reports) are looked at only where they may matter all the same. Carrying
   a coefficient of the user's own forward would take a state of its own, with a rate from the right-hand side
   of its `Update` statement.
6. **Indices are held against the sets** (`check_indices`, when the elements are known): the code made for a
   formula takes an element that a set does not have for the first of that set, since the standard model
   guards such places by conditions.

What the standard model itself needs of this is written out for it, and a regression test compares it with the
file: `ESUBQ` has its default from a formula and is read behind it (`STANDARD_READ_LAST`; every refresh puts the
values that were read back, so that the code generated for the standard model stays what it was).

The two paths check each other: with nothing but reports added, a model of the user's own has to give the
results of the standard model at the exact tolerance. The regression test "a changed model is solved as
its text says" holds that, welfare files included. `--welfare on` writes its tables by hand for both, so it
asks whether the section still has the standard model's sets, variables and formulas
(`welfare_section_kept`).

**The database is held against the model** when it is read, for every model: the labels of each array against
the elements of the sets (`_check_labels` in gtap_axt_native.jl; numbers are taken by their places), and at the
preparation the `Assertion` statements of the file (`failed_assertions`, `refuse_failed_assertions`).

## Results by group of shocks

A scenario file may name groups of its shocks with GEMPACK's `Subtotal` statement, and every result
is then split into what each group brought (`scripts\gtap_subtotals.jl`; launcher option
`--subtotals`, on by default; solver option `subtotals`). The part of a group is the sum along the
path of the responses to its shocks alone. How a run makes it:

1. **After an interval is accepted**, for each stage, at the state of the stage's last sweep (the
   evaluations leave it in `subtotal_inputs`): the matrix is refreshed once more and the linear
   system solved for each group, with the shocks of the group alone on the right-hand side
   (`subtotal_rates!`, `subtotal_solve` in the run script). The preconditioner is that of the run's
   own solves; the store of kept directions is read, never added to.
2. **Everything a run works out from a solution is worked out from the group's**: the unknowns of one
   equation from their own equations, the welfare block of the standard model
   (`correct_auxiliary_welfare_derivative!`, which is linear in the rates), and with `--welfare on` the
   recipes of the welfare decomposition.
3. **The rates are added up along the interval** (`make_parts!`). A change (US$ million, a ratio) is
   added with the weights of the interval. A variable in per cent is weighted by its level relative
   to the start, so its part is in points of the percentage change of its level (GEMPACK's rule for
   subtotals): the part is the integral over the interval of level × rate of the group, both taken from
   the polynomial through the stages that is the solution there (`path_weights!`: a weight for each
   stage and variable). The level at the stages alone is not enough: the rent of a sector that nearly
   vanishes within an interval came out 25 points short. The integral takes 4, 8, 16, 32, 64 points
   until each weight is what it was with half of them and the weights applied to the whole rate give
   the change of the level itself. That second test alone is not enough either: where a price falls
   and recovers within an interval the errors of the two cancel in the whole, and the parts were several
   per cent off. Quantities that 64 points do not settle are counted and said (`parts_not_settled`).
4. **The run itself is not touched**: `gauss_collocation_interval` keeps its signature, the measures
   of convergence do not see the parts, and a run with groups gives the files of a run without them,
   byte for byte below 10,000 unknowns. A group's solve starts further from its solution than those
   of the run, so it is given three times their iterations; one that still ends above a residual of
   1e-6 ends the parts (`add_subtotals!`: "not made" in `subtotals_summary.txt`, no `subtotals.csv`),
   and the run goes on.

Things to know:

- The parts of groups that take every shock once add up to the result by construction, to the
  tolerance of the groups' solves. `subtotals_summary.txt` and the launcher's line give the largest gap
  in per cent and in US$ million, over the unknowns and the variables `--welfare on` recovers
  (`adding_up`): at most 1.2e-5 of a percentage point and US$ 0.002 million at `accurate` in the tests,
  the full database among them.
- **So the gap says nothing of how exact a part is.** A part carries the error of the path, as the
  result does, and more of it where a price or a trade flow nearly vanishes. The comparison with a
  `reference` run shows it: `compare_runs.jl` takes in the parts of both.
- The parts are sums along the path: the launcher takes the `level` path when a scenario file has the
  statement, as it does for `--welfare on`.
- A group costs one linear solve at every stage of the path, started from its solution at the stage
  before: on GTAP 12b about 35 seconds for each group of the EU–Thailand scenario.
- Not made: with the acceleration step, under a fiscal closure of the Section 301 study, by a
  resumed run, by an integrator other than Gauss; the run stops and says so.

The comparison with GEMPACK's subtotals, its scenarios and scripts, the 12 × 12 case made to strain
the parts among them: `_results\2026_12_15_001_solver_guard_subtotals_exact_release` of the analytics
archive.

## The comparison of runs

`compare_runs.jl` may say that two runs agree only when it has looked at all that both have.

1. **What a run should have is taken from its own record** (`record_of`: `summary.csv`), never from the
   files that are there: the rows of the solution file (`solution_rows`), the number of groups of shocks,
   whether the welfare decomposition was made, whether the path was gone through to its end. A folder
   without `summary.csv` is that of a run that did not end. Only `--integrated-reports on` is looked up in
   `configuration.json`. A solution file named by itself is taken as it is. A result that a file of a run has
   twice is refused (`refuse_twice`): it was left out with its whole variable, and the rest agreed.
2. **What both have is compared** (`compare_tables!`; `judge!` for one result): the solution
   (`solution_of`) and the files of the integrated reports (`reports_of`); the parts of groups of shocks
   (`parts_of`), once `subtotals.csv` has a part for each group and a row for every result, with that
   result; the welfare and volume files (`WELFARE_FILES`, with the number of arrays in each). In these
   the cells under `PERCENT_ELEMENTS` (tax rates, price changes) have the floor of a percentage, the
   others that of US$ million. Arrays with the same element names are compared place by place, without a
   label for every cell: the welfare file of GTAP 12b has 36 million. The unit of a variable is read from
   the columns of the solution file (`unit_of`); the names of the standard model say whether a change is
   money or a ratio, and any other change has a floor from its own size (`floor_of`).
3. **What both were asked for and cannot be compared fails the comparison** (`failures`); what only one
   was asked for is said (`notes`). A group is known by the fingerprint of the components it shocks
   (`groups_of`), not by its description. Two runs whose configurations have the same `model_sha256` and
   `closure_sha256` must have the same results (`same_results_expected`): one that only one of them has
   fails the comparison. Between other runs such results are counted and said.
4. **`--settled`**, a second run of the reference: results in which the two differ are counted and do not
   decide. What that run has nothing of (these groups, the welfare files) is judged without it and counted
   apart (`alone`): taken as not settled none of it would decide, and it is no result in which the two
   agree.
5. **What a comparison cannot show is said**: different paths of the shocks, the same intervals, a run that
   needs refinement itself (`configured`, `needs_refinement`).

Exit code 0: nothing outside the deciding tolerance, and nothing left out that both were asked for. 1:
otherwise. 2: a file that cannot be read, is not complete or has a result twice. A result that is NaN or infinite in either is
outside by both tolerances. Not compared: the updated database and the tables in which a run reports on itself.
**A new file that a run writes belongs into the comparison, or on the list of those without results** in the
regression test "a run with a file that is not complete does not pass", which takes away every file in turn.

## Environment variables

| Variable | Effect |
|---|---|
| `GTAP_COMPILED_CODE` | Folder where generated code is kept between runs; the launcher sets it to `kept_code`. |
| `GTAP_NATIVE_FUSED_SUMS`, `GTAP_NATIVE_ZERO_FORMULAS`, `GTAP_NATIVE_THREADED_ADD` | `0` switches off a performance device of the native assembly (default on); for debugging only. |
| `GTAP_SMALL_DATABASE` | `no`: every database takes the route of a large one (for comparisons, and for a folder that a run from the script files is to read). |
| `GTAP_GENERATED_CODE_GENERIC` | `1`: the code of the model in its generic form; the launchers set it for the processes of a small database. |
| `GTAP_GENERATED_CODE_LIST` | A file to which every piece of model code asked for adds a line with its hash ("The code of the model" above). |
| `GTAP_LAUNCHER` | `plain`: the launchers run as scripts, not as the compiled package. |

## Numbers to know

| | 3×3 example | 10×10 aggregation | Full GTAP 12b |
|---|---:|---:|---:|
| Unknowns (condensed) | 716 | 5,287 | 558,424 |
| Matrix non-zeros | — | 71,347 | 51.8 million |
| Preparation | ~4 s | ~4 s | ~9 min (assembly 2, factor 7) |
| Prepared on disk | small | 20 MB | 19 GB |
| A run, accurate | ~4 s from the command, the first too; 0.2 s of it the solve | ~4 s; 0.3 s the solve | ~1.5 min |
| Memory of a run | < 1 GB | < 1 GB | ~50 GB |

Measured on the development laptop (Intel Core Ultra 9 185H, 64 GB, Windows 11, Julia 1.13.4).
On a 32 GB laptop (Intel Core i7-6700HQ, 4 cores, Windows 10, Julia 1.11.3) a run of the full database
takes about 5 minutes (12.5 with version 1.2.1; the preparation took 47 minutes then, and the factor
by rows alone 30 with version 1.8.0), with 52.5 GB of commit charge at the peak (the solver 41.5 GB):
it fits only while Windows can enlarge the pagefile (README "The full database on 32 GB"). The solver
has four Julia threads there (half the logical processors).

**Julia versions.** The solver is tested on Julia 1.13 only, and the list of methods compiled ahead
is collected there (`--collect-statements`): after a change of code, look at `methods_compiled_in_run`
in the closing line of a run (about 80 on a small database). Versions up to 1.8.1 were also tested
on Julia 1.11 and 1.12, whose lines of the list are from then: a line written by one Julia version
often does not apply on another, and Julia 1.11 numbers the names it makes up for anonymous
functions, comprehensions and `@threads` loops through the whole process, so its lines stop applying
after any change of code that adds or removes one (a run there then compiles those loops itself).
