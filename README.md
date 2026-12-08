# fast_solver: every speed change of this task in one code

Julia only: nothing else is needed to prepare a database, run a scenario and compare two runs (since 3 December
2026, noon; see "Julia only" below for what was checked and what is still to be run).

- `scripts\` is the Julia solver with all the changes already applied (18 files). It is the study's solver
  (`CGE301\sim2\solver\native_julia\scripts`, untouched) after the anchored edits of `..\code\make_fast_solver.py`,
  plus one new file (`gtap_generated_code.jl`); `..\patches\fast_solver.diff` shows every changed line.
- `package\` wraps those same script files as a Julia package, so that Julia keeps their compiled form between
  runs (added 3 December; see "Start-up"). It adds no solver code.
- `packages\PardisoILP64\` is the PARDISO wrapper that the package loads (Pardiso.jl 1.1.2 for MKL with 64-bit
  integers, MIT licence; a copy of the study's, file for file). Since 5 December the package names it by a
  relative path (`package\Manifest.toml`: `path = "../packages/PardisoILP64"`), so the folder as a whole can be
  moved or cloned: `..\..\2026_12_04_002_portable_solver_package`.
- `model\` is the standard GTAP model, version 7, already compiled (added on the night of 3 December; see "The
  model comes with the solver"). The scripts use it unless another model folder is named, so TABLO, the
  compiler of GEMPACK, is not needed to prepare a database or run a scenario. `model\README.md` says how to use
  a model that was changed and compiled with TABLO.
- `run_fast.jl` is the one launcher. It sets every option itself, so there are no variants to choose and no
  other launcher behind it. `julia fast_solver\run_fast.jl --help` lists its options.
- `prepare.jl` makes what a run needs, once for a database and a closure: the assembled matrix, its pattern and
  the factor of the standard closure, and the assembled matrix of a closure with swaps (`package\prepare_worker.jl`
  does the work, in separate processes).
- `compare_runs.jl` compares two runs result by result with the yardstick.
- `launcher_common.jl` is what the three scripts share (the folders of the installation, child processes, the
  throttling opt-out, the memory guard, small CSV and JSON helpers). All three use Julia's standard library only.
- `paths.example.toml` is the pattern for the settings file `paths.toml` (see "Folders of an installation").
- `run_fast.py` is the earlier launcher (2 and 3 December). It is not needed any more. It is kept, unchanged in
  what it does, because the benchmark scripts of those two days call it (`..\code`, and `code\` of
  `2026_12_02_002_fast_solver_path_and_startup` and `2026_12_02_001_rungtap_examples_fast_solver`).

```powershell
julia fast_solver\run_fast.jl --name eu_tha_standard --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
```

```powershell
julia fast_solver\run_fast.jl --name eu_tha_rigid --scenario scenarios\eu_tha_rigid.cmf --scope scenarios\scope_eu_tha_rigid.cmf --closure C:\temp\gtap12b_try\julia_12b\closure_eu_tha_rigid --setting fast
```

Several scenarios of one closure in one Julia process (as many `--scenario` files as names):

```powershell
julia fast_solver\run_fast.jl --name eu_tha_standard gbr_ind_standard --scenario scenarios\eu_tha_standard.cmf scenarios\gbr_ind_standard.cmf --scope scenarios\scope_standard.cmf
```

Results go to `C:\temp\gtap12b_try\fast_solver_runs\<name>\results` (change with `--out`), the options that were
passed to `configuration.json` beside it. The log (`solve.log`) is in the folder of the first name.

Preparation, once for a database and a closure (nothing prepared is ever overwritten):

```powershell
julia fast_solver\prepare.jl standard --scope scenarios\scope_standard.cmf
```

```powershell
julia fast_solver\prepare.jl closure --scope scenarios\scope_eu_tha_rigid.cmf --out C:\temp\gtap12b_try\julia_12b\closure_eu_tha_rigid
```

Two runs compared (exit code 0 when no result is outside the yardstick):

```powershell
julia fast_solver\compare_runs.jl C:\temp\gtap12b_try\fast_solver_runs\eu_tha_standard C:\temp\gtap12b_try\fast_solver_runs\eu_tha_standard_fast
```

## A factor in double precision: an option (4 December 2026; tried on this machine on 5 December)

The factor of the standard closure is made in single precision (14.5 GB for GTAP 12b). A factor in double
precision (24.9 GB) is an option of the preparation and of the launcher; single precision stays the default and
every existing command gives what it gave. The user asked for the option in order to try it on a machine with
128 GB.

**Tried on this machine on 5 December (EU-Thailand, accurate setting, two runs with each factor): the results
are the same (no result of 643,184 outside the yardstick), a run applies the factor 182 times instead of 218,
each application takes 1.79 seconds instead of 1.22, and the solve takes 193 seconds instead of 169, 15 per cent
longer. On this machine the option does not pay.** It fitted in the 64 GB: 6.1 GB of commit charge stayed free
at the lowest, against 6.7 with the factor in single precision, and 9.3 GB of memory against 18.4. (This section
said before that such a run would not fit; that was wrong for the present solver.) Record:
`..\..\2026_12_04_001_double_precision_factor_option`, section "The trial on the full database".

With the standard closure prepared as usual (`prepare.jl standard`):

```powershell
julia fast_solver\prepare.jl factor --scope scenarios\scope_standard.cmf --factor-precision double
```

```powershell
julia fast_solver\run_fast.jl --name eu_tha_standard_double --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --factor-precision double
```

- `prepare.jl factor` makes one more factor for a standard closure that is prepared already; the matrix is not
  assembled again. The factor in double precision goes to `factor_double\` beside `factor\`, with its own log
  (`factor_double.log`) and check file (`factor_double_check.toml`), so both factors can be kept and compared.
  `prepare.jl standard --factor-precision double` assembles and makes only the factor in double precision.
- `run_fast.jl --factor-precision double` takes that factor. Nothing else in the command to the solver changes,
  except that a closure with swaps gets a correction store of its own (`<closure>_double.jls`), because the
  correction is built with the factor. `configuration.json` and the last line of the launcher name the precision.
- The results should agree with those of the factor in single precision to the tolerance of the linear solves:
  every solve is tested against the matrix in double precision either way. `compare_runs.jl` on the two run
  folders shows it. What differs is the work: fewer iterations for a solve, twice the bytes moved in each
  (the application of the factor is bound by memory traffic: 0.85 s for 9 GB, whatever the number of threads).
  Whether a run is shorter is the thing to measure: `nonlinear_passes.csv` of a run has the iterations of every
  solve, `summary.csv` the seconds, and the log of the launcher the free commit charge as it falls.
- The threshold below which PARDISO replaces a small pivot stays at 10^-8 of the size of the matrix for both
  precisions, the value of every factor made so far. PARDISO's own value for double precision is 10^-13; on the
  small matrix of the check it gave the worse factor (the same one pivot perturbed, four corrections in the
  check solve against none). To try it on the full matrix, set `GTAP_FACTOR_PIVOT_EXPONENT=13` in the
  environment before `prepare.jl factor`. The check file records the threshold and the pivots perturbed.
- Nothing in `scripts\` or `package\src` changed, so the solver package is not built again. The solver reads
  the precision from the stored factor, as it did when the factor was in double precision (July); a copy of it
  made for small models ran with factors in both precisions on the RunGTAP examples of 2 December (48 of 77
  cases in double precision).

Checked here, without any solve on the full database
(`..\..\2026_12_04_001_double_precision_factor_option`): the launcher's command and files are the same as before
without the option and with `single` (four kinds of call); with `double` only the folder of the factor and the
correction store differ; a missing factor in double precision and wrong uses are refused before any work starts;
and the factorization step itself runs in both precisions on a small matrix (1,874 unknowns: the check system
solved to 3 x 10^-14 without correction in double precision, to 7 x 10^-12 after 15 corrections in single).
The package folder also changed in `prepare_worker.jl` only, which the launcher's stamp does not cover.
**Run since, on 5 December: the factorization in double precision of the full matrix (855 seconds, 2 pivots
perturbed, check solve to 4.9 x 10^-15 without a correction step) and four runs of the EU-Thailand case with a
heap-size hint of 10 GB instead of 18, two with each factor** (job 128 of the queue of the experiments, on the
user's "Yes test" of 4 December, 19:05; `..\..\2026_12_04_001_double_precision_factor_option`,
`code\full_model_test.py`, results in its `outputs\`). The factor in double precision stays in
`C:\temp\gtap12b_try\julia_12b\standard\factor_double` (25 GB of disk). Not run: a closure with swaps with that
factor, and anything on another machine. The code goes to the machine with 128 GB through GitHub, when the user
asks for the push; the list below says what the folder still needs for that.

## Folders of an installation: `paths.toml` (3 December 2026, afternoon)

Added because the solver is to be hosted on GitHub (https://github.com/unescap) and the run instructions of the
technical paper are written for someone who takes it from there. `run_fast.jl` and `prepare.jl` read the folders
of an installation from a small settings file, `paths.toml` beside the scripts (`installation()` in
`launcher_common.jl`; `--paths FILE` names another file). Copy `paths.example.toml` and set two entries (three
until the night of 3 December, when the model got its place in the solver folder):

```toml
database = 'C:\gtap\gtap12b'    # basedata.har, default.prm, sets.har
work     = 'D:\gtap_work'       # the solver writes here: prepared\, runs\, kept_code\
```

Optional entries: `model` (a model folder of your own, compiled with TABLO; without it the model is the one in
`model\`), `base_cmf`, `standard`, `runs`, `kept_code`, `project`. Every folder can still be given on the
command line of one call.

- **This machine has no `paths.toml`, on purpose.** Without the file the scripts use the database and the work
  folders they used before (under `C:\temp\gtap12b_try`), so every command above works as it did. The model is
  `model\` of this folder since the night of 3 December; before, it was read from `CGE301\sim2\solver\model`,
  which holds the same five files byte for byte.
- Checked without a solve: for the five stored dry runs of the morning, the launcher writes the same command
  files, `cases.csv` and `configuration.json`, byte for byte, with its built-in folders and with a settings file
  that names the same folders; a settings file with three entries leads to `<work>\prepared\standard`,
  `<work>\runs` and `<work>\kept_code`; a missing or unknown entry is refused in one line.
- Not checked: a real run or a real preparation that takes its folders from `paths.toml`.

Still to do before the folder can go to GitHub as it is described in the paper (section "How to run it"):

1. DONE on 5 December, 06:56 to 07:06 (job 129 of the queue of the experiments, the last;
   `..\..\2026_12_04_002_portable_solver_package`). The solver package named its PARDISO wrapper by an absolute
   path into the study's folder; the wrapper is now in `packages\PardisoILP64` and `package\Manifest.toml` names
   it by a relative path. Checked on this machine: the package built again (108.5 s), two runs of EU-Thailand at
   the accurate setting ended, no result of 643,184 outside the yardstick against the benchmark's run, the same
   times (solve 168.8 and 162.6 s), and Julia loads the wrapper from the solver's own folder. Not checked:
   `julia --project=package -e "using Pkg; Pkg.instantiate()"` on another machine (point 6). For the push: the
   wrapper's own `.gitignore` leaves out `deps\deps.jl`, without which the wrapper does not load; either the
   file is committed or `Pkg.build("Pardiso")` is part of the installation.
2. The built-in folders of this machine in `installation()` have to go, and with them the names that point at the
   study (`cge301_closures.jl`, the option `cge301-integrate-reports`). The model no longer comes from the study's
   folder (night of 3 December); the database, the work folders and the fallback Julia project still do.
3. The scenario and scope files (`..\scenarios`) have to be in the repository. The base command file is there
   now (`model\standard.cmf`).
4. The model files are in `model\` since the night of 3 December, on the user's word that the default model is
   to come with the solver: `gtapv7.tab` and `gtapv7.sti` are GTAP's; `gtapv7.axt` and `gtapv7.axs` were written
   by TABLO (GEMPACK Release 12.1.004, 18 December 2023). To be confirmed with the Center for Global Trade
   Analysis before the repository is opened: that these files may be put in a public repository.
5. A licence, a repository name, and `run_fast.py` taken out.
6. The installation tried once on a second machine.

## The model comes with the solver (3 December 2026, night)

The user asked for the default GTAP model to be preloaded, so that TABLO is not needed, with TABLO kept as an
option for someone who wants to change the model before compiling it (request and how it was read:
`..\..\2026_12_03_003_preloaded_gtap_model\request.txt`).

Until then an installation had to bring its own model folder: GTAP's model file and the two files that TABLO
writes when it compiles the model. Compiling the model was the one step that needed GEMPACK. Now:

- `model\` holds the standard GTAP model, version 7, already compiled: `gtapv7.tab`, `gtapv7.sti`,
  `gtapv7.axt`, `gtapv7.axs`, and the base command file `standard.cmf`. They are the five files the solver
  read before from the study's folder, byte for byte (SHA-256 in `model\README.md`).
- `run_fast.jl` and `prepare.jl` take that folder when no other is named. `paths.toml` needs two entries, the
  database and the work folder.
- The option: a model folder of one's own, compiled with TABLO, named with the entry `model` of `paths.toml`
  or with `--model-dir` for one call (`model\README.md` gives the steps). A folder named for one call brings
  its own `standard.cmf` if it has one; otherwise the base command file is that of `model\`.
- Both scripts check the model folder before anything else and say what a model folder holds if a file is
  missing. `configuration.json` of a run and the last line of both scripts record which model was used
  (`"model": "built-in"` or `"own folder"`).
- Nothing in `scripts\` or `package\` changed: the solver is given a folder, as before. The package is not
  rebuilt, and everything prepared stays valid, because a prepared closure is tied to the content of the model
  files, not to their place.

Checked without a solve (`code\dry_runs.sh` of the request's folder; dry runs of the launcher before and after
the change):

- Standard closure at the accurate setting and a closure with swaps at the fast setting: the command file is
  the same byte for byte, `cases.csv` is the same, and `configuration.json` differs in the model folder and the
  new entry `"model"` only.
- A settings file with the two entries leads to the model in `model\`.
- A copy of the model folder named with `--model-dir` gives the same command files and is recorded as
  `"own folder"`.
- A folder without the two TABLO files is refused by both scripts in one line, before anything is written.

Not checked yet, because the timing runs of the controlled benchmark had the machine that night: one real run
with the model in `model\`.

The option itself could not be tested with a model compiled afresh. The user allowed one run of TABLO
(22:45): TABLO of Release 12.2 stopped after 0.2 seconds, because the licence file of this machine
(`C:\GP\licen.gem`) is an installer-generated executable-image licence that expired on 19 November 2026 and is
not activated. The model program of the benchmark (`GTAPV7.exe`, built with Release 12.1.004) still runs with a
warning; TABLO does not. Until a valid licence is on a machine, a changed model cannot be compiled there, and
the standard model that comes with the solver is the only one that can be run. The comparison of two compiled
models is ready for when the two files exist (`code\read_compiled.jl` in the request's folder; a few seconds,
no GEMPACK).

## Julia only (3 December 2026, noon)

The user asked why a Python launcher stood between them and a Julia solver ("it should be pure julia").
`run_fast.jl` does what `run_fast.py` did and gives the solver the same instructions.

Checked:

- Same instructions. With `--dry-run`, for five combinations of options (standard closure accurate; closure with
  swaps fast; two scenarios in one process; `--shock-path level`; `--from-files`), the command file is the same
  byte for byte, `cases.csv` is the same, and every setting and every item of the launch command is the same as
  in the stored runs of `run_fast.py` (the only differences: the program is named by its full path, and the run
  folder).
- Same results. Two runs through `run_fast.jl`: EU-Thailand standard, accurate (201.4 s process, 176.5 s solve)
  and EU-Thailand rigid, fast (158.6 s, 135.3 s). Against the runs of the morning (same settings, `run_fast.py`)
  no result of 643,184 is outside the yardstick; largest gaps 0.00017 and 0.00011 percentage point, 0.0084 and
  0.0020 USD million. Against 8 intervals: 0.00041 and 0.0020 point, none outside.
- `compare_runs.jl` gives the archive's figures for a stored pair (`eu_tha_standard_six_off` against
  `eu_tha_standard_fine`: 643,184 results, none outside, 0.00034 point, EV 0.0009).

Not benchmark times: the machine was in use for other work at that hour. A run with `run_fast.py` at the same
hour took 145.8 s (125.6 s solve) for the rigid fast case, against 135.5 s (118.5 s) in the morning. The user then
asked for no more runs that day.

Saved for later (to run when the machine is free; about 25 minutes of solver time in all):

1. `run_fast.jl` timed on a quiet machine, beside `run_fast.py`, same case, one after the other.
2. `prepare.jl closure` for one closure with swaps into a new folder; compare `matrix\` and `structure.jls` with
   the stored closure; one run on it.
3. `prepare.jl standard` into a new folder (about 11 minutes, 18 GB); compare the matrix with the stored one; one
   run with `--standard <new folder>`.
4. Two scenarios in one process through `run_fast.jl`.
5. `--collect-statements` and `--from-files` in a real run (so far only in `--dry-run`).
6. One run and one preparation that take their folders from a `paths.toml` (added in the afternoon; so far
   checked by dry runs only, see "Folders of an installation").

Asked for by the technical review of the paper (3 December 2026, evening; plan and times in
`2026_12_03_001_fast_solver_technical_paper\outputs\review_response.md`, section 3). Items 7 and 8 were started
the same evening on the user's word ("run both"): `..\..\2026_12_03_002_controlled_benchmark_stress_test`, where
the queue, its state and the way to stop it are described.

7. A controlled benchmark against GEMPACK: one run at a time, throttling ruled out, repetitions. (The
   Runge–Kutta methods of Release 12.2 cannot be run: the model program here was built with Release 12.1.004.)
8. A stress test: larger shocks and tariff increases at the fast, the accurate and the reference setting, with
   iterations and residuals recorded.
9. Batches of 10, 50 and 100 scenarios in one process (about 0.5, 2.2 and 4.5 hours).
10. A cross-check of one case with a solver on the levels (needs a levels version of the model first), and runs
    on a second computer.

Suggested by the same review for this folder and not made: a rule that adds a sweep or halves an interval when a
stage residual is high; a check of the residuals by the launcher, with an exit code.

For the model that comes with the solver (3 December 2026, night; see that section above):

11. One real run with the model in `model\`, the launcher's default since that night (3 minutes), compared with
    a run made before.
12. The standard model compiled afresh with TABLO, the two files it writes read by the solver and compared with
    those in `model\` (written by Release 12.1.004). This is the test of the option for a changed model. Tried
    on 3 December at 22:45 with the user's leave: TABLO of this machine (Release 12.2) does not start, its
    licence is expired and not activated. It needs a machine with a valid source-code licence of GEMPACK, or
    the two files from one; the comparison then takes seconds
    (`..\..\2026_12_03_003_preloaded_gtap_model\code\read_compiled.jl`).

Made for the stress test (3 December 2026, evening): `--setting reference`, 8 intervals x 6 sweeps with the
tolerances of `accurate` (an interval stops sooner once its residuals are below 0.0001, as the solver's setting
`collocation-scaled-tolerance` has it at every setting). It is the finer run that the other two settings are
judged by, about four times the work of `accurate`. Checked by a dry run before its first use; its first real
runs are those of the stress test.

`prepare.jl` has not been run at all yet: it is written from the two routines the preparation of 1 December
called (`check.jl assemble` and the factor part of `check.jl solve` in the study's folder), with the solver's
scripts of this folder. Records: `2026_12_03_001_fast_solver_technical_paper\outputs\julia_launcher_check.csv`,
run folders in `C:\temp\gtap12b_try\pure_julia_check\runs` (`eu_tha_rigid_ab_jl` there is a run that was stopped
half-way and is to be ignored).

## What is combined

| Where | Change | Effect on the numbers |
|---|---|---|
| solver | coefficient refresh 2.5 s to 1.4 s (subset positions as arrays, unwanted columns and blocks skipped, values written by position, closure selection kept, zeros dropped on all threads) | none: same matrix, value for value |
| solver | coefficient refresh 1.4 s to 0.74 s, part 1: the values are added into the matrix on all threads; formulas that give zero because a parameter is zero (ESUBC, ESUBT, ESUBQ in GTAP 12b) are left out while it stays zero | none: same matrix, bit for bit |
| solver | coefficient refresh 1.4 s to 0.74 s, part 2: the three formulas with large sums and a small target (C00311, C00418, C00419) computed in one pass on all threads | rounding: 9 of 51.8 million matrix values differ, by at most 1.3e-14 relative |
| solver | the three stage systems of a sweep solved together, one factor application for all three | run-to-run noise only |
| solver | first-sweep solves started from an extrapolation of earlier solutions | within the solve tolerance |
| solver | sweep acceleration step computed side by side, unused part skipped (the step itself is used only with `--acceleration on`) | none: same weights, bit for bit |
| solver | closure correction of a swapped closure built with block solves | within the solve tolerance |
| solver | start-up: the code the solver generates from the model's files is compiled once and kept between runs | none: same coefficients and matrix, bit for bit |
| settings | 4 intervals x 3 sweeps (`--setting accurate`, the default) or 4 x 2 (`--setting fast`) instead of 4 x 6 | see "Benchmark" below |
| settings | first sweep solved to 1e-7, later sweeps to 1e-9; with `fast` also the first solve of the run to 1e-7 | see "Benchmark" below |
| settings | closure correction stored and reused (`--correction-store`) | none |
| settings | scenario padded to the assembly scope (`--scope`) | none; saves about 25 s of start-up |
| settings | the acceleration step at the last sweep of an interval left out (since 3 December; `--acceleration on` brings it back) | within the spread between two runs; see "Acceleration step" below |
| launcher | start-up: the solver is loaded as a package whose compiled form Julia keeps; about 840 further methods are compiled when the package is built instead of in every run | none |
| launcher | several scenarios in one process (`--name a b --scenario a.cmf b.cmf`) | none |
| launcher | `--shock-path level`: GEMPACK's path for the shocks; the default `geometric` is the path of every earlier result | see "Shock path" below |
| machine | Windows power throttling switched off for the solver process | none; without it the run can take twice as long |
| machine | Julia heap-size hint 18 GB and a guard that stops the run below 3 GB of free commit | none |

## Benchmark

2 December 2026, machine MIDELL (Core Ultra 9 185H, 64 GB), GTAP 12b, three FTAs x two closures. Every run is a
Julia process of its own, started cold and alone on the machine. Seconds for the whole process, the solver's own
timer in brackets. The study's solver is `CGE301\sim2\solver` unchanged at its setting of 4 intervals x 6 sweeps.
These times were taken before the start-up changes of 3 December: each process still compiled everything. The
runs had the acceleration step on, as the launcher then always did; the six cases as the launcher runs them now
are in the second table.

| Case | Study solver | `--setting accurate` | `--setting fast` |
|---|---:|---:|---:|
| eu_tha standard | 762 (613) | 294 (190) | 236 (134) |
| eu_tha rigid | 945 (681) | 294 (186) | 246 (135) |
| gbr_ind standard | 732 (579) | 269 (162) | 237 (130) |
| gbr_ind rigid | 753 (591) | 270 (166) | 231 (123) |
| aus_ind standard | 668 (523) | 267 (168) | 224 (123) |
| aus_ind rigid | 742 (582) | 273 (166) | 232 (125) |
| Times as fast as the study's solver, whole process | 1 | 2.5 to 3.2 | 3.0 to 3.8 |
| Times as fast, solve alone | 1 | 3.1 to 3.7 | 4.2 to 5.1 |
| Largest gap to the 8-interval run, percentage variables | 0.00007 to 0.00056 | 0.00009 to 0.00032 | 0.00021 to 0.00199 |
| Largest gap in EV, USD million | 0.0044 | 0.0025 | 0.0276 |
| Cells outside the yardstick, of 643,184 per case | 0 | 0 | 0 |

- `accurate` loses nothing against the study's setting: its gaps lie inside the range of the study's own runs.
  `fast` stays within 0.002 percentage point.
- The rigid runs of this code loaded the closure correction from its store (2 s). The study's runs rebuilt it,
  as the benchmark of 1 December did: 113 s of the 945 s for EU–Thailand, 10 s for the two India closures.
- About 100 s of every run in this table are outside the solve (Julia start-up, loading and compiling the
  coefficient engine, the first refresh, reading the factor, writing results). The next section removes most of it.
- Single runs; two runs of one setting differ by a few seconds and by up to about 0.0003 in the largest gap.

Detail: `..\JULIA_SPEED_DEEP_DIVE.md`, "The final state". Figures: `..\outputs\final_benchmark.csv`
(`..\code\final_benchmark_table.py`); queues `..\code\run_final_benchmark.ps1`, `..\code\run_one_code_benchmark.ps1`.

### The six cases as the launcher runs them now

3 December 2026, same machine and data: started as a package with everything kept (see "Start-up") and with
the acceleration step left out, at both settings. Beside `--setting accurate` the same run with
`--acceleration on`, made the same morning, the two runs of a case one after the other. The `--setting fast`
runs were made in a queue of their own at the end of the morning (09:03 to 09:17). One run each; seconds for the
whole process, the solver's own timer in brackets. The study's solver was not run again: its column repeats the
table above.

| Case | `--setting accurate`, as the launcher runs it now | Accurate with `--acceleration on` | `--setting fast`, as the launcher runs it now | Study solver, 2 December |
|---|---:|---:|---:|---:|
| eu_tha standard | 199 (169) | 184 (169) | 130 (116) | 762 (613) |
| eu_tha rigid | 178 (162) | 190 (173) | 136 (119) | 945 (681) |
| gbr_ind standard | 162 (147) | 165 (150) | 130 (115) | 732 (579) |
| gbr_ind rigid | 159 (143) | 171 (154) | 128 (112) | 753 (591) |
| aus_ind standard | 159 (144) | 161 (146) | 124 (109) | 668 (523) |
| aus_ind rigid | 160 (144) | 173 (156) | 131 (114) | 742 (582) |
| Times as fast as the study's solver, whole process | 3.8 to 5.3 | 4.1 to 5.0 | 5.4 to 7.0 | 1 |
| Times as fast, solve alone | 3.6 to 4.2 | 3.6 to 3.9 | 4.8 to 5.7 | 1 |
| Largest gap to the 8-interval run, percentage variables | 0.00006 to 0.00034 | 0.00004 to 0.00033 | 0.00020 to 0.00199 | 0.00007 to 0.00056 |
| Largest gap in EV, USD million | 0.0017 | 0.0025 | 0.0276 | 0.0044 |
| Cells outside the yardstick, of 643,184 per case | 0 | 0 | 0 | 0 |

- The first run of the morning (EU–Thailand standard, 199 s) spent 30 s outside the solve, the eleven others 15
  to 17 s. None of its timed start-up stages was slower, so the extra time is not explained. A second run of
  that case with the launcher's defaults, later the same morning, took 179 s (164).
- Two runs of one setting differ by a few seconds, so single cases do not show what the step costs. The part of
  the solve it belongs to was 7 to 9 s shorter without it in every case; see "Acceleration step".
- `--setting fast`, all six cases with the present start-up: 124 to 136 s, against 224 to 246 s on 2 December;
  the solve alone 109 to 119 s against 123 to 135 s. 14 to 17 s of a run are outside the solve. The gaps to the
  8-interval run are those of 2 December (0.00020 to 0.00199 in a percentage variable against 0.00021 to
  0.00199; the largest in EV 0.0276 USD million in both), as they should be: the acceleration step never acted
  at that setting. Lowest free commit of a run 11.2 to 13.4 GB. An earlier single run of EU–Thailand standard
  at `fast` the same morning took 133 s (119).
- The rigid runs loaded the closure correction from its store, as on 2 December.

Runs and comparisons: `..\..\2026_12_02_002_fast_solver_path_and_startup\README.md`, "The six benchmark cases
without the step".

## Start-up

Added 3 December 2026. Until then every process compiled the solver afresh: of the 294 s of an EU–Thailand run,
104 s were outside the solve, and about 15 s of compiling sat inside the solve as well. Three things are now
kept between processes, each made once and reused by every later run:

| What is kept | Where | Made | Seconds to make |
|---|---|---|---:|
| the solver's own compiled code (the scripts as a package) | Julia's folder `%USERPROFILE%\.julia\compiled\v1.11\GTAPFastSolver` | by the launcher before the first run, and again after a script changes | 51 to 59 |
| a list of about 840 methods Julia would otherwise compile in every run | `package\src\precompile_statements.jl`, compiled with the package | once (`--collect-statements`) | in the above |
| the code the solver generates from the model's files (17 functions for GTAP 12b), compiled | `C:\temp\gtap12b_try\kept_code` (`--kept-code`) and `.julia\compiled\v1.11\GTAPKept_*` | after the first run of a model and data base | 40 to 45 |

Same evening, same machine, same scripts (one run each, seconds; the solver's own timer in brackets). The runs
had the acceleration step on, as the launcher then always did, except in the last row; the six cases as the
launcher runs them now are in the second table of "Benchmark".

| Run | Started the old way (`--from-files`) | Everything kept | Outside the solve, before and after |
|---|---:|---:|---:|
| eu_tha standard, accurate | 292 (185) | 184 (169) | 107 to 15 |
| eu_tha rigid, fast | 246 (135) on 2 December | 139 (117) | 111 to 22 |
| eu_tha and gbr_ind standard, accurate, in one process | 564 as two processes on 2 December | 338 (170 and 151) | 211 to 17 |
| eu_tha standard, accurate, `--shock-path level`, acceleration step on | 298 (194) | 193 and 196 (179 and 181) | 103 to 15 |
| eu_tha standard, accurate, `--shock-path level` as the launcher runs it now (step left out) | not run | 184, 186 and 191 (170, 172 and 176) | 14 to 15 after |

- The results are the same on the default shock path. The generated code gives the same 594 coefficient arrays,
  the same matrix (51.8 million values) and the same shock columns, bit for bit, whether it comes from the
  scripts as they were before, is evaluated as before, is compiled in the process or is loaded from the kept
  package. Every default-path run above agrees with the run before the change in all 643,184 cells of the
  yardstick; the largest differences (0.006 to 0.012 USD million, 0.0001 to 0.0004 in a percentage variable) are
  in the cells where two runs of the unchanged code differ as well (0.006 and 0.0001 there), far below the
  yardstick's floors of 1.0 and 0.01. The level path is a separate matter: see "Shock path".
- Of the 22 s outside the solve in the rigid run, 5 s were a stall reading the model's files from the G: drive.
- What is left outside the solve (15 s): starting Julia and loading the packages 3 to 4 s, reading the factor
  4.6 s, the stored matrix structure 1.4 s, preparing the coefficient engine 2.1 s (was 38 s), the first refresh
  1.2 s (was 22 s), writing the results.
- A second scenario in the same process costs its solve and 2 s. Free commit stayed above 11 GB in that run; single
  runs of the same night left 10 to 12 GB free.
- The first run of a new model or data base compiles its generated code in the run as before (about a minute)
  and keeps it afterwards. Nothing has to be done by hand.
- After a change in `scripts\`: the launcher rebuilds the package before the next run, and Julia rebuilds the
  kept model code inside that run (about 40 s, once). Run once with `--collect-statements` to refresh the list of
  methods, whose internal names shift when a script changes; without that a run still works and is a few seconds
  slower to start.
- `--from-files` starts the solver the old way (script files, the study's Julia project, nothing kept). Setting
  `GTAP_GENERATED_CODE=plain` makes the generated code be evaluated exactly as before the change.
- Files the solver writes when started as a package (a closure correction, an interval checkpoint) name its
  types under `GTAPFastSolver`; the solver started from files cannot read those. The package reads both kinds.

Measurements and checks: `..\..\2026_12_02_002_fast_solver_path_and_startup\README.md`.

## Shock path

`--shock-path geometric` (the default) moves each shock from 0 to its full size at a constant rate of growth of
the shocked level; every earlier result of this task used it. `--shock-path level` moves it in a straight line
in levels, as GEMPACK does. The main results agree either way; the results that depend on the path (the welfare
decomposition, the price and quantity indices) move to GEMPACK's values with `level`. EU–Thailand, standard
closure, `accurate`, against GEMPACK's result:

| | `geometric` | `level` |
|---|---:|---:|
| Largest gap, welfare decomposition, USD million | 0.957 | 0.016 |
| Largest gap, EV and trade balance, USD million | 0.113 | 0.088 |
| Largest gap, percentage changes | 0.0064 | 0.0055 |
| Cells that differ in the sixth digit, of 643,184 | 124,204 to 132,921 | 119,420 to 124,830 |
| Cells outside the yardstick | 0 | 0 |
| Seconds, whole process (solve), everything kept, 3 December | 184 and 188 (169 and 174) | 184, 186 and 191 (170, 172 and 176) |

The `level` column is three runs of 3 December as the launcher runs that path now. They agree with each other
to 0.003 USD million in the welfare decomposition, 0.017 in EV and the trade balances and 0.0006 in a percentage
variable, which is the spread between two runs on the default path.

The `geometric` column was measured with the acceleration step on, as the launcher then ran that path. Without
the step (the default now) it reads the same: 0.958, 0.113, 0.0064, 125,153 cells, none outside.

## Acceleration step

At the last sweep of an interval the solver can mix the three sweeps with fitted weights instead of taking the
last one (the "acceleration step" of the study's solver, which keeps it). The launcher leaves it out since
3 December 2026, on both shock paths. `--acceleration on` brings it back: the solver then gets the command line
of the earlier runs again, argument for argument (checked against stored runs of 2 and 3 December). With
`--setting fast` the option changes nothing, because the step needs three sweeps.

It was left out first on the level path, where it made the results move, and then on the default path, where a
test on the six benchmark cases showed that it gains nothing.

### Level path

- With the step on, 13 level-path runs of the same scenario did not give the same result. Thailand's largest
  welfare term (`cntqmsr`, 1417.82 USD million without the step) came out between 1417.71 and 1418.39: seven runs
  within 0.003 of the value without the step, six off by 0.02, 0.03, 0.05, 0.08, 0.10 and 0.57. The largest
  movement in a percentage variable was 0.036 point. Every run was still inside the yardstick, and the gap to
  GEMPACK in the welfare decomposition ran from 0.016 to 0.59. The 0.046 quoted here on 2 December came from one
  of the six.
- Without the step the result repeats (figures above), is as close to GEMPACK as the best runs with it, and the
  run is some seconds shorter (187 s on average against 195).
- Cause, from runs that print what the step sees. The weights are fitted on a measure of what the sweeps left
  undone. In that measure three numbers count for 99% and more: for each of the three stages, the one solution
  component that moved most in the first sweep. These are changes of trade balances in USD million: Ecuador's
  (`del_tbal(ecu)`) or China's in one commodity in the first interval, a cell of `del_tbal`, `del_tbalc` or
  `cnttotr` later.
  On the level path the first sweep of the first interval has no starting guess for its linear solves, and it is
  solved to 1e-7. That leaves an error of 0.3 to 1.7 USD million in Ecuador's trade balance (its value there is
  0.04 to 0.35), of a different size in every run, and the second sweep takes it back. In the second interval the
  second and third sweeps move that number by about 0.001 USD million each, which is the noise of the linear
  solves, so their ratio is arbitrary. The fit reads both as slow convergence and puts weight on the earlier
  sweeps: up to 9% on the first sweep and 37% on the second were seen, where the first sweep is thousands of
  times further from the answer than the third. In the last two intervals the largest weight was 0.975 to 0.979
  and 1.017 in all 13 runs.
- The solver log gives only the largest of the three weights (`acceleration_maximum_coefficient` in `solve.log`).
  That figure does not tell an affected run from a good one: affected runs had 0.49 to 1.06 in the first two
  intervals, good ones 0.82 to 1.05.

### Default path

Test of 3 December on the six benchmark cases, `accurate`: each case run without the step and with it (figures
in the second table of "Benchmark"), and set beside the benchmark run of 2 December, Julia on 8 intervals and
GEMPACK.

- Without the step every case is as close to the 8-interval run as with it (one run each). Largest gap in a
  percentage variable: 0.00006 to 0.00034 without, 0.00004 to 0.00033 with. In EV: 0.0001 to 0.0017 USD million
  without, 0.0003 to 0.0025 with; without the step the gap is smaller in four cases, the same in one and larger
  in one (UK–India standard, by 0.0007). No cell is outside the yardstick, against the 8-interval run or against
  GEMPACK, and the largest gaps to GEMPACK are the same with and without the step to 0.002 USD million and
  0.00003 in a percentage variable.
- EU–Thailand standard has three runs of each kind (2 and 3 December). Largest gap to the 8-interval run in a
  percentage variable: 0.00034, 0.00047 and 0.00050 without the step, 0.00032, 0.00033 and 0.00074 with. In EV:
  0.0009, 0.0011 and 0.0014 USD million without, 0.0017, 0.0020 and 0.0045 with.
- A run without the step differs from a run with it by about as much as two runs with it differ from each
  other: at most 0.0017 USD million in EV and 0.00024 in a percentage variable, against 0.0016 and 0.00021
  between the runs of 2 and 3 December (and 0.0025 and 0.00042 between two runs with the step on EU–Thailand).
  The three EU–Thailand runs without the step differ from each other by at most 0.0005 and 0.00016.
- The weights are steady on EU–Thailand only: there the largest weight was 0.996 to 1.080 in the four intervals
  and within 0.002 of itself between 2 and 3 December. On the four India cases it lay between 0.57 and 1.23 and
  differed between the two runs (Australia–India standard, second interval: 0.60 and 0.85). There the third
  sweep is already at the level where further sweeps stop improving (rms residual 5e-9, as in the later sweeps
  of the 8-interval runs), so the fit has little but noise to work on. What it follows in those cases was not
  printed. It did no visible harm there, and no good.
- The step costs 7 to 9 s of a run: that is how much shorter the part of the solve outside the linear solves and
  the refreshes is without it, in every case. The whole solve was 6.5 s shorter on average (151.5 s against
  158.0).
- On EU–Thailand, prints of what the step sees showed why it is steady there: the numbers the fit follows shrank
  from sweep to sweep in every interval (in the first, from 1.95 to 0.06 to 0.0002), and the weights came out as
  0.0001, 0.0003 and 0.9996.

Not tested: cases in which three sweeps do not get this far. Each run records how far they got
(`results\collocation_accuracy.csv`, `root_mean_squared_scaled_stage_residual`: 4e-8 and less in the six cases).

### Small models

The 65 multi-step RunGTAP examples of 2 December ran with the step, on both paths. Run again without it
(260 runs), three of the four versions move by at most 0.2 of that task's tolerance; single NUS333 examples move
by up to 241 tolerances, in both directions, and the count of cells outside against GEMPACK changes by 3 at most
in about 20,000. No consistent effect there, so that task's tables stand, and its driver still uses the step.

Runs, tables and the diagnostic: `..\..\2026_12_02_002_fast_solver_path_and_startup\README.md`, "Level path" and
"The six benchmark cases without the step".

## What it needs

Prepared once per database and closure with the study's own tools (not part of this folder): the assembled matrix,
its structure file and the factor of the standard closure (`--standard`), and for a swapped closure its assembled
folder (`--closure`). Defaults point at the GTAP 12b files of this task under `C:\temp\gtap12b_try`.

Julia 1.11 with the packages of the study's project (`CGE301\sim2\solver\native_julia\packages\GTAPPreparedRunner`);
`package\Manifest.toml` pins the same versions, and `package\make_environment.jl` makes it again from the study's
project if it is missing. Nothing is downloaded.

Memory: the three-stage solve leaves 10 to 12 GB of commit free on the 64 GB machine. Run one solve at a time.

Disk: the kept code takes about 2 MB in `--kept-code` and, in Julia's folder, about 55 MB for the solver package
and 15 MB for the model code of GTAP 12b. All of it can be deleted at any time; it is made again by the next run.

## Switches

The three parts of the refresh that were added last can each be switched off with an environment variable set
to `0` before the launcher is started: `GTAP_NATIVE_THREADED_ADD` (adding step on all threads),
`GTAP_NATIVE_ZERO_FORMULAS` (zero formulas left out), `GTAP_NATIVE_FUSED_SUMS` (large sums in one pass). With
all three off the refresh gives the same matrix and coefficient arrays, bit for bit, as before they were added.
With only `GTAP_NATIVE_FUSED_SUMS=0` the matrix is identical and a refresh takes about 0.3 s longer.

`GTAP_GENERATED_CODE=plain`: the generated code is evaluated in the solver's own modules, as before 3 December,
and nothing of it is kept.

## Rebuilding `scripts\` from the study's solver

```powershell
python code\make_fast_solver.py build
```

That writes `C:\temp\gtap12b_try\solver_fast\scripts`; copy its `.jl` files here. The edits are anchored to exact
text, so the build stops if the study's solver has changed under an edit. Then run one scenario with
`--collect-statements`.
