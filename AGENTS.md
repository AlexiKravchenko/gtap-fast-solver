# AGENTS.md — start here

Instructions for AI coding agents (Claude Code, Codex, Copilot, Cursor and the like) working in this
repository. Read this file first; it takes five minutes and saves hours. Three deeper files follow it:

| File | Read it when |
|---|---|
| [docs/agents/ARCHITECTURE.md](docs/agents/ARCHITECTURE.md) | you need to know how the solver works, what each file does, and what the prepared and run folders hold |
| [docs/agents/RECIPES.md](docs/agents/RECIPES.md) | you have a concrete task: run, add a scenario, aggregate, change the model, change the code, release |
| [docs/agents/GLOSSARY.md](docs/agents/GLOSSARY.md) | a GTAP or solver term is unclear (closure, scope, `tms`, condensation, yardstick, ...) |
| [docs/agents/CODEX.md](docs/agents/CODEX.md) | you are OpenAI Codex: sandbox, network, Codex Cloud set-up |

Folder rules are in `scripts/AGENTS.md`, `model/AGENTS.md` and `docs/AGENTS.md`; read the one of a
folder before editing in it (Codex loads them by itself).

Human-facing documents: [README.md](README.md) (the reference for users), the installation guide
(`docs/index.html`, served at <https://alexikravchenko.github.io/gtap-fast-solver/>),
[CHANGELOG.md](CHANGELOG.md), and the READMEs of `model/`, `example_3x3/`, `aggregations/` and
`replication/`.

## What this is, in five lines

- A solver, in **Julia only**, for the **standard GTAP model, version 7** — a global computable general
  equilibrium (CGE) model of trade — on databases up to the full GTAP Data Base (163 regions × 65 sectors,
  558,424 unknowns after condensation).
- Method: Gauss–Legendre collocation of order six along the path of the shock, data carried in
  logarithms; the matrix is **factorized once per database** (PARDISO, single precision) and that factor
  preconditions flexible GMRES at every later step, for every scenario and closure.
- Two phases: **prepare** once per database and closure (`prepare.jl`), then **run** scenarios
  (`run_fast.jl`); `compare_runs.jl` judges a run against a finer one; `aggregate.jl` makes smaller
  databases.
- Documented in a published technical paper (ESCAP Working Paper ESCAP/2-WP/177); every number the
  documents quote was measured. Keep it that way.
- Version in `VERSION`; every change that is published bumps it (see [Releasing](#releasing-a-version)).

## Orientation in 60 seconds

```text
run_fast.jl  prepare.jl  compare_runs.jl  aggregate.jl     launchers (what users call); launcher_common.jl = their shared helpers
setup.jl  calibration.jl                                    preparation limits and local timing trials
session.jl                                                  run_fast.jl --session: the solver kept loaded between commands
launcher/                                                   run_fast, prepare and compare_runs as a compiled Julia package (GTAPLauncher); Julia builds it by itself
report_issue.jl                                             drafts a GitHub issue with every detail of a failure (sends nothing; opening its link does)
scripts/                                                    the solver itself (plain Julia files, loaded in order)
package/                                                    the same scripts as the Julia package GTAPFastSolver (compiled once, kept)
packages/PardisoILP64/                                      PARDISO wrapper (MKL, 64-bit integers)
model/                                                      the standard GTAP model v7: gtapv7.tab/.sti + compiled .axt/.axs (byte-exact!)
example_3x3/                                                tiny public database + 2 experiments: the smoke test; changed_model/ = worked model change
aggregations/                                               worked 10x10 aggregation of GTAP 12b (mapping, scope, scenarios)
scenarios/                                                  full-database scenario and scope files (need the licensed GTAP Data Base)
replication/                                                the paper's table-source CSVs and experiment scripts
docs/index.html                                             the installation guide (self-contained HTML, generated; see Releasing)
```

Entry points in code: `run_fast.jl: main` → child process `package/run.jl` →
`scripts/run_gtap_gragg_condensed_batch.jl: batch_main` → `scripts/run_gtap_gragg_condensed.jl: main`
(the collocation is `gauss_collocation_interval`). Preparation: `prepare.jl: main` →
`package/prepare_worker.jl` (`assemble`, then `factor`, two processes) or, for a generic
preparation (setup.jl), `package/prepare_run.jl`
(one process, through the package); the steps of both are in `scripts/gtap_prepare_steps.jl`. A small
database takes a route of its own in several places (ARCHITECTURE.md, "Processes").

## Environment

- **Julia** on PATH: developed and tested on Windows 11 with Julia 1.13.4 (1.11 and 1.12 ran earlier
  versions and are no longer tested). Commands below are PowerShell; they work in bash with `/`
  paths. The launchers' memory guard and power-throttling opt-out work on Windows only; elsewhere
  they do nothing, and the solver is untested there.
- One-time set-up from the repository root (about a minute; downloads pinned packages):

  ```powershell
  julia --project=package -e "using Pkg; Pkg.instantiate()"
  ```

  After that the launchers find the environment themselves: call `julia run_fast.jl ...`, not
  `julia --project=package run_fast.jl ...`.
- Settings: `paths.toml` beside the launchers (copy `paths.example.toml`; it is git-ignored), or
  `--paths FILE` for one call. Two entries matter: `database` (folder with `basedata.har`,
  `default.prm`, `sets.har`) and `work` (where prepared folders, runs and kept code go).
- No GEMPACK, no GTAPAgg, no Python is needed for anything in this repository.
- Your shell is no terminal. A launcher whose estimate carries a warning (ten minutes or more, or memory,
  commit or disk that the machine may be short of) asks at a terminal and, without one, stops at once with
  exit status 2 and `"cancelled": true` in its closing record. Tell the user what it printed.
  `--accept-long-run` goes on: add it when the user has agreed to the job, or when the job is your task.

## Smoke test (under a minute, no licensed data)

Run this before and after any change to code. From the repository root:

```powershell
Set-Content -Encoding ascii paths_3x3.toml "database = 'example_3x3'`nwork = '.work\gtap33'"
julia prepare.jl standard --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia run_fast.jl --name tmsfse --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia run_fast.jl --name tmsfse_ref --setting reference --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia compare_runs.jl .work\gtap33\runs\tmsfse .work\gtap33\runs\tmsfse_ref
```

(Relative folders in a settings file are taken from the folder of that file, so the work folder is
`.work\gtap33` inside the repository; git ignores `.work/` and `paths_*.toml`. Writing inside the
repository keeps the test within the sandbox of agents such as Codex.) Expect: the
preparation ends with a JSON line holding `"assemble_exit": 0`, `"factor_exit": 0`,
`"factor_complete": true`; each run ends with `"exit": 0` and `"needs_refinement": false`; the comparison
prints `no result outside the yardstick (716 compared)` and exits 0. In
`.work\gtap33\runs\tmsfse\results\julia_integrated_solution.csv`, `ev` is about +1,062 (SSA),
−620 (EU), −183 (ROW) US$ million and `qxw` of food from SSA about +27.4 per cent. A prepared folder is
never overwritten: delete `.work\gtap33` (or use another `work`) to prepare again.

Timing on the development laptop: the preparation and every run, the first and the reference run
included, about 4 seconds each from the command to its end. The first call after a change of
`scripts/` or `package/` builds the solver package first, about three minutes, and the first call
after a change of a launcher has Julia compile the launchers again, about 35 seconds.

## Rules

**Never**

- Commit data of the **GTAP Data Base** (licensed): no `basedata.har`, `sets.har`, `default.prm` or
  aggregations of it, no run folders made from it. Only `example_3x3/` (public RunGTAP teaching data)
  and the model files of `model/` (public) are distributed. `paths.toml` stays local.
- Change the files of `model/` by a single byte (`.gitattributes` protects their line endings): every
  prepared closure of every user is tied to them by hash.
- Edit a file listed in `NATIVE_MATRIX_CACHE_CODE_FILES` (`scripts/gtap_native_condensed.jl`) without
  reading "The identity of a prepared folder" in ARCHITECTURE.md first. Most edits there make every
  prepared folder invalid; edits to `gtap_axt_native.jl`, `gtap_condensed_eq4.jl` and
  `gtap_native_condensed.jl` do **not** change the identity (their digests are pinned), so a change of what
  they compute would silently reuse old matrices.
- Quote a time, a count or an accuracy in a document that you did not measure in this repository's
  current state. Every number in the README, the guide and the paper comes from a run; if you cannot
  run it, leave the number out and say what is to be measured.
- Quote a part of the welfare decomposition (`cnt*`, `welfare.har`) or of a group of shocks
  (`subtotals.csv`) without the path of its run: they are sums along the path of the shocks
  (docs/agents/RECIPES.md, "The welfare decomposition", "Results by group of shocks").
- Present a slow or bad measurement as a property of the solver without first finding the cause; the
  maintainer's standing rule is to fix the cause, then measure again.
- Time anything from a process that has not opted out of Windows power throttling
  (`lift_power_throttling` in launcher_common.jl; the launchers do it for the processes they start). A
  job started from an app that is not in the foreground runs at reduced speed, by a different amount
  each time.
- Lower PARDISO's thread count below that of the factorization, or hand PARDISO a matrix whose indices
  are not of its integer type (docs/agents/ARCHITECTURE.md, "The factor").
- Thin the store of kept directions (by age, or by how stale the factor is in them), give it images
  made with another matrix than that of the solve, or let it learn while solves are running
  (ARCHITECTURE.md, "A sweep, and what a run waits for": each was tried and made runs slower, or
  different from run to run).
- Measure the residual of a linear solve in the plain norm again, or change its tolerances, without
  the two comparisons of ARCHITECTURE.md, "What a linear solve is held to". The plain norm does not see
  the small equations of the model, and results in the smallest sectors go wrong without any sign; and
  with the equations of the unknowns that appear in one equation only counted in, one population
  shock drowns all the others.
- Call `jl_gc_safe_enter` or `jl_gc_safe_leave` with a thread argument (ARCHITECTURE.md, "The garbage
  collector and PARDISO": they take none; the wrong call leaves threads marked as safe for the
  collector and the process dies in Julia's own tables).
- Let a run go on past something it does not understand or cannot vouch for. A statement of a
  command file that is not read, a prepared folder of another database, a file of an earlier run in
  the results folder, a result that is not a number, an `Update` statement in a user's model: each was
  once passed over without a word, and each now stops with what is wrong
  (`scripts/gtap_command_file.jl`, `refuse_another_database`, `put_aside`, `compare_runs.jl`,
  `check_model` in `scripts/gtap_model_text.jl`). New code that reads a user's file follows the same
  rule. Look at it from the side of the file: for everything it can say, is it followed or refused?
- Take what a variable is from its name (its unit, whether it is a contribution to EV). A model of the
  user's own names its variables as it likes; the declaration in the model file says what they are
  (ARCHITECTURE.md, "A model of the user's own").
- Delete or write over a file that the solver did not write. A folder is the solver's by its mark, not by
  the names of the files in it: `configuration.json` for a run, `preparation.json` for a prepared folder.
  New output files go into the lists of names (`RESULT_FILES` in `run_fast.jl`, `PREPARED_NAMES` in
  `prepare.jl`), and what may have to go again is made under a name of the call's own (ARCHITECTURE.md, "The
  folder of a run", "What a preparation may touch"). Nothing that failed takes an earlier result with it.
- Put a value of the database into a report meant for others. `report_issue.jl` withholds amounts of
  money and the base-year figures a diagnosis quotes (`withhold_values`); a new message that quotes
  base data needs a rule there, and a test.
- Push, tag on the remote or publish without the maintainer asking for it.

**Always**

- Run the smoke test after a change to `scripts/`, `package/` or a launcher, and say what it gave.
- For a change that touches the numerical method or the matrix: also compare `accurate` against
  `reference` on the 3×3 (as above) and, where a run of the full database is possible, on one of
  `scenarios/` (needs the licensed data and 64 GB; on 32 GB it runs three times slower, README
  "The full database on 32 GB"). Results must stay inside the yardstick.
- After a change to the signature of a solver function that runs in every solve (for example
  `gauss_collocation_interval`), renew the methods compiled ahead: run the smoke test's preparation
  with `--collect-statements`, and its run once at `--setting accurate` and once at `--setting fast`;
  this appends to `package/src/precompile_statements.jl`. `methods_compiled_in_run` in the closing
  line of a run should stay about 80 on the 3×3 (small methods of Julia itself).
- After a change of anything that runs at every linear solve, time a scenario of the full database
  against the published version, the two in turn, and compare `collector_pauses` and
  `collector_seconds` of their `summary.csv`: the stored pattern of the matrix differs from solve to
  solve there, and work that costs nothing on a small database can cost seconds (ARCHITECTURE.md,
  "What a linear solve is held to").
- Keep the documents in step with the code: README (options table), the README of the
  folder you touched, `CHANGELOG.md`, and the guide when a user-visible step changes.
- Say each thing once, where it belongs. The README is the reference and the guide the walk-through:
  neither carries dates, version history ("since version ...") or the story of a test. Those go in
  `CHANGELOG.md`. A figure (a time, a size) is given in one table and referred to, not repeated in every
  section. When you add something, rewrite the passage it belongs to instead of appending a paragraph.
- When a failure needed a fix by hand and you found the cause, add it to `known_errors` in
  `scripts/gtap_failure_diagnosis.jl` (message, cause, what to do), so the launcher explains it next time.
- Write documents in the repository's style: plain British English, short declarative sentences,
  numbers with their units and where they were measured, no marketing words. GEMPACK is mentioned as a
  benchmark or as an optional route, not as something "not needed" in every section (that is said once,
  under the requirements).

## How to check your work

| You changed | Check |
|---|---|
| documents only | links and paths resolve; commands are copied from a run that worked |
| a launcher (`*.jl` at the root, `launcher_common.jl`) | `--help` of every launcher; the smoke test; `julia tests\regression.jl`; `--dry-run` for option parsing; once with `GTAP_LAUNCHER=plain` in the environment (the script as it is) and once without (the compiled launcher); a new path through a launcher goes into the workload of `launcher/src/GTAPLauncher.jl` (ARCHITECTURE.md, "The launchers, compiled") |
| `scripts/` or `package/` | the smoke test (the first call after the change rebuilds the package, about three minutes); accurate vs reference |
| a generator of model code (`gtap_generated_code.jl`, `gtap_tab_formula_codegen.jl`, `gtap_axt_native.jl`, `gtap_axs_native.jl`) | the three checks of RECIPES.md, "Change the code that writes the model's code": databases share their generic code, code as written keeps its hashes, the prepared matrix is the same to the last bit |
| `aggregate.jl`, `gtap_aggregate.jl`, `gtap_har_io.jl` | an aggregation that keeps everything as it is gives back the database array by array; world totals unchanged; a run on an aggregation (RECIPES.md, "Change the aggregation code") |
| the model condensation (`gtap_tab_condenser.jl`) | the standard model from text gives the matrix and results of `model/`'s compiled files on the 3×3 (model/README.md, "What has been tried") |
| how a model file is read (`gtap_model_text.jl`), the welfare block (`gtap_nonlinear_state.jl`) | `julia tests\regression.jl "own model" welfare`: a model of the user's own gives the standard model's results at the exact tolerance, the two ways of solving the welfare block included |

Accuracy has no unit tests: the checks are runs, compared result by result with `compare_runs.jl`
(exit 0 = no result outside the yardstick) and against the expected values above. Faults of handling
do: `julia tests\regression.jl` (about 40 minutes, on the 3×3 example) holds one test for each
that a review or a user found: a statement of a scenario file passed over, a component shocked
twice, a prepared folder used with another database, results of an earlier run left in a run's
folder, a file of the user taken away, parts of groups that do not add up, a variable reported in the
wrong unit, a comparison that passes NaN. Run it after a change of a launcher, of `compare_runs.jl`, of
`report_issue.jl`, of `aggregate.jl` or of the readers of command and model files, and add a test with
every such fault you fix.

## When something goes wrong: help the user report it

Problems found in use are how this solver gets better, so make reporting them easy.

1. **Diagnose first.** Read the message and `docs/agents/RECIPES.md`, "Diagnose a failure". A mistake of
   use (a wrong path, a scope that lacks a shocked element, a full prepared folder) is fixed with the user,
   not reported.
2. **Anything else — tell the user and offer a GitHub issue.** That is: a crash or stack trace from the
   solver, a run that ends `needs refinement` or outside the yardstick where it should not, results that
   contradict the documents, a command in the documents that does not work as written, a check of the
   model folder or the aggregation that refuses a valid input. Say what failed in one or two sentences
   and ask whether to draft a report for <https://github.com/AlexiKravchenko/gtap-fast-solver/issues>.
3. **Draft it with all the details**, from the repository folder:

   ```powershell
   julia report_issue.jl --command "<the command that failed>" --error-file <file with the full error output> --run <work>\runs\<name> --paths <settings file>
   ```

   (`--prepared <work>\prepared\<name>` for a failed preparation; `--error "..."` for a short message;
   `--help` for the rest.) It writes `issue_report.md` — versions, git commit, Julia, machine, the
   command, the error, the settings, the size of the database, the model, the run's configuration and
   the end of its logs — with the user's home folder and name replaced, and prints a link that opens a
   new issue with it filled in. Add to "What happened" what you found while diagnosing: the steps that
   reproduce it, and whether it happens on the 3×3 example.
4. **Show the user the report, then let them open the link and submit it.** The link carries the
   report: opening it already sends its text to GitHub, so never open it yourself, and say so when you
   hand it over. Never submit an issue yourself without the user's explicit yes; if they ask you to and
   the GitHub CLI is set up, run the `gh issue create ... --body-file issue_report.md` line the script
   prints.
   Never put files or values of a licensed GTAP Data Base in a report; `report_issue.jl` gives only the
   number of regions, sectors and endowments.

## Releasing a version

Every change that goes to GitHub is a version. An improvement or a
new measurement is not finished until it is in all three places, in the same version: the Markdown
files (README and whichever of the others state the same fact), the installation guide, and the
change log:

1. `VERSION`: third number for corrections and documents only, second for something added that leaves
   earlier use as it was, first when earlier use has to change (for example prepared folders must be
   made again).
2. `CHANGELOG.md`: a section `## X.Y.Z — D Month YYYY` with Added / Changed / Not changed, on top.
   Dates, machines and the story of a test belong here and nowhere else.
3. `README.md`: the version line near the top, and the reference for the software under "How to cite".
4. `CITATION.cff`: `version` and `date-released`.
5. The installation guide `docs/index.html` shows the version in its header and footer. It is built by
   the maintainer from a source kept outside the repository; for a small text change edit
   `docs/index.html` directly and say so in the commit message, so the source can be brought in line.
6. Commit with a message `Version X.Y.Z: <what>`; an annotated tag `vX.Y.Z`. Push only when asked.

## Where to look next

- Running and options: README "Run a scenario", "Settings and options".
- How the solver works and each file's job: [docs/agents/ARCHITECTURE.md](docs/agents/ARCHITECTURE.md).
- Step-by-step tasks: [docs/agents/RECIPES.md](docs/agents/RECIPES.md).
- Terms: [docs/agents/GLOSSARY.md](docs/agents/GLOSSARY.md).
- Method in full, the benchmark and the accuracy evidence: the technical paper,
  <https://hdl.handle.net/20.500.12870/11090>.
