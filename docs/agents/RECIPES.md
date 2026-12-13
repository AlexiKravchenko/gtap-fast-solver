# Recipes: common tasks, step by step

Each recipe says what to do, which files are involved and how to know it worked. Commands are
PowerShell from the repository root, after the one-time `julia --project=package -e "using Pkg;
Pkg.instantiate()"`. Background: [AGENTS.md](../../AGENTS.md), [ARCHITECTURE.md](ARCHITECTURE.md).

Contents: [Run the smoke test](#run-the-smoke-test) · [Write a scenario](#write-a-scenario) ·
[A closure with swaps](#a-closure-with-swaps) · [Make an aggregation](#make-an-aggregation) ·
[A changed model](#a-changed-model) · [Read the results](#read-the-results) ·
[Judge accuracy](#judge-accuracy) · [Add a launcher option](#add-a-launcher-option) ·
[Change solver code safely](#change-solver-code-safely) ·
[Change the aggregation code](#change-the-aggregation-code) · [Update documents](#update-documents) ·
[Release a version](#release-a-version) · [Diagnose a failure](#diagnose-a-failure) (and report it)

## Run the smoke test

The 3×3 example (public data, `example_3x3/`) exercises preparation, run and comparison in about three
to four minutes; AGENTS.md has the commands and the values to expect. Use a fresh `work` folder each time you
need a fresh preparation: `prepare.jl` refuses to overwrite.

## Write a scenario

A run needs two command files (format of GEMPACK's command files, a subset):

- **Scope file** — the closure and every element that any scenario may shock. Used by `prepare.jl` and
  by every run (`--scope`); the matrix is laid out for it.

  ```text
  Exogenous
           pop psaveslack pfactwld ... qe qesf;      ! the closure: copy from scenarios\scope_standard.cmf
  Rest endogenous;
  Shock tms("Food","SSA","EU") = 1;                 ! one line per element; the value does not matter
  ```

- **Scenario file** — the shocks of one experiment (and the `Swap` lines of a closure with swaps).
  A scenario may shock fewer elements than its scope lists (the launcher pads with zeros), never more.

  ```text
  Shock tms("Food","SSA","EU") = -10;               ! percentage change of the power of the tariff
  ```

Element names are those of `sets.har` (case does not matter). The `Exogenous` block of
`scenarios/scope_standard.cmf` is the standard closure and fits any database. To remove a tariff the shock
to `tms(c,s,d)` is `100 * (VCIF/VMSB - 1)` from `basedata.har` (`aggregations/README.md`, "A free trade
agreement"). A shock of −60 to `tms` where the tariff is 1 per cent is a 59 per cent import subsidy, not a
tariff cut: check what a shock means before calling it a policy.

Then: prepare once for the scope (if the scope is new), run, and check against `reference` (below).
Example sets: `example_3x3/` (3×3), `aggregations/` (10×10), `scenarios/` (full database).

## A closure with swaps

1. Scope file: the standard closure plus `Swap a = b;` lines (for example `Swap qe(ENDWC,REG) =
   qeshift(ENDWC,REG);`), and the shock lines.
2. Prepare its matrix (no factor of its own; a run corrects the standard factor):

   ```powershell
   julia prepare.jl closure --scope my_scope_swapped.cmf --out C:\gtap_work\prepared\closure_mine
   ```

3. Every scenario of that closure repeats the same `Swap` lines; run with `--closure`:

   ```powershell
   julia run_fast.jl --name mine --scenario my_scenario.cmf --scope my_scope_swapped.cmf --closure C:\gtap_work\prepared\closure_mine
   ```

A scenario whose swaps differ from the prepared closure is refused ("Native baseline endogenous closure
differs from the prepared artifact"). Worked example: `example_3x3/changed_model/`; full-database examples: `scenarios/*_rigid.cmf`.

## Make an aggregation

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --write-mapping my.agg            # template: everything kept
# edit my.agg: new names in sections 1, 3, 5; the target after the last "&" in sections 2, 4, 6
julia aggregate.jl --source C:\gtap\gtap12b --mapping my.agg --out C:\gtap\my_agg
```

Then a settings file with `database = 'C:\gtap\my_agg'` and its own `work`, a scope file with the new
names, `prepare.jl standard`, runs. Rules of the mapping file and of the aggregation:
`aggregations/README.md`. The output ends with "world totals of every flow unchanged"; the tool stops with
the offending line if an element is unmapped, mapped twice, if there is no endowment `Capital`, or if a
sluggish endowment's elasticity is not negative.

## A changed model

1. Copy `model/gtapv7.tab` and `model/gtapv7.sti` to a folder of your own; edit `gtapv7.tab` there,
   **above** the comment `END OF GTAP model equations`. Keep the file names.
2. Name the folder: `model = '...'` in a settings file of its own (with its own `work`), or `--model-dir`.
3. `prepare.jl standard` again. The first call prints `model condensed: gtapv7.jct and gtapv7.jcs in ...`
   (about two seconds); after any later edit of the model it condenses again and refuses older closures.

What a changed model may contain, and the checks the solver makes: `model/README.md`. A step-by-step
example with expected results: `example_3x3/changed_model/README.md`. Equations must be linear in the
variables; new sets must have listed elements; new data must come from `basedata.har` or `default.prm`.

## Read the results

`<work>\runs\<name>\results\julia_integrated_solution.csv`, one line per result:

```text
variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change
ev,1,seasia,,,,1540.06,...
qxw,2,meatlstk,seasia,,,30.16,...
```

`value` is the result (per cent, or US$ million for `ev`, `del_tbal*`, `cnt*`). Variables substituted
out by the condensation and not recovered (for example bilateral `qxs`) are not in the file; their totals
(`qxw`, `qiw`) and prices are. In Julia:

```julia
using CSV, DataFrames      # in the package environment: julia --project=package
r = CSV.read(raw"C:\gtap_work\runs\mine\results\julia_integrated_solution.csv", DataFrame)
filter(row -> row.variable == "ev", r)[:, [:dim1, :value]]
```

## Judge accuracy

Run the same scenario at `--setting reference` and compare:

```powershell
julia run_fast.jl --name mine_ref --setting reference --scenario my_scenario.cmf --scope my_scope.cmf
julia compare_runs.jl C:\gtap_work\runs\mine C:\gtap_work\runs\mine_ref
```

Exit code 0 and `no result outside the yardstick (N compared)` = fine. Also read the run's closing JSON
line: `"needs_refinement": true` means an interval ended above the limit (0.005) even after extra sweeps;
do not use the results until `reference` confirms them. The behaviour-check line should show gaps of the
order of 0.0001 per cent or less and `0 above 0.01`. Comparing `accurate` with `fast` says nothing about
whether four intervals carry a shock; only `reference` does.

A run that stops (`GMRES failed`, `Non-finite ...`) or needs refinement with a residual near 1 under a very
large shock: the launcher adds a diagnosis (`--diagnose`, on by default). It names the cells and regions, says which
known pattern fits (investment below depreciation; saving negative and large) and writes the swap to try, also
as `suggested_swaps` in the closing JSON line. Show the user the suggestion and its meaning (the region's real
investment or saving is held fixed) before applying it; do not apply it unasked.

## Add a launcher option

1. In the launcher (`run_fast.jl`, `prepare.jl`, ...): add the name to `OPTIONS` (or to `flags` in the
   `read_options` call), read it with `one`, `one_path` or `choice` (`launcher_common.jl`; in `run_fast.jl`
   inside `settings_of`, which builds `args`), check its value in `main`, and document it in `HELP`.
2. If the solver needs it, map it to a solver option in the runner-argument list `run_fast.jl` builds
   (follow `extra-sweeps`: `args.extra_sweeps` becomes `collocation-refinement-iterations`), which travels
   in `cases.csv` to `scripts/run_gtap_gragg_condensed.jl`, where `main` reads it from its arguments.
3. Record it in `configuration.json` (the `JsonObject` written in `main` of `run_fast.jl`) so a run
   documents its options; add it to the closing JSON line if users need to see it.
4. README "Settings and options" table; CHANGELOG.
5. Check: `--help`, `--dry-run` with and without the option, the smoke test.

## Change solver code safely

1. Read "The identity of a prepared folder" in ARCHITECTURE.md. Decide whether your change touches a
   file in the identity list; prefer a new file or a file outside the list.
2. Make the change. Keep the style of the scripts: comments say why, in plain sentences; mark lines
   added to an identity file only by the established device, and only if values and order are unchanged.
3. Smoke test. The first run after the change rebuilds the package (`solver package ready ...`, about a
   minute) — expected.
4. Accuracy: accurate vs reference on the 3×3 (716 results none outside). If the change could affect the
   matrix or the method, also an existing run before vs after: `compare_runs.jl old new` should show
   differences at the level of the solves' tolerance (≈1e-6 per cent), not more — unless the change is
   meant to alter results, in which case say so and by how much.
5. Performance claims: time the same run before and after on the same machine, alone, and report both.
6. If a function that runs in every solve changed its signature: `--collect-statements` at `accurate` and
   at `fast` (AGENTS.md).

## Change the aggregation code

`aggregate.jl`, `scripts/gtap_aggregate.jl`, `scripts/gtap_har_io.jl` are outside the identity list.
Checks after a change:

1. A template mapping (`--write-mapping`) aggregated back gives the source database: compare every
   array (`read_har` of both files, values and labels equal).
2. `world totals of every flow unchanged` in the output.
3. An aggregation prepares and runs; with the licensed data, the 10×10 of `aggregations/` gives the
   values in its README (EV of the free trade agreement +1,540 / +3,238 US$ million for Southeast Asia /
   Western Europe).
4. Where FlexAgg output for the same mapping exists, every array equal to it (the rules are in GTAP's
   `aggpar.tab` and `aggdat.tab`).

## Update documents

- README is the reference for users; the READMEs of `model/`, `example_3x3/`, `aggregations/`,
  `replication/` cover their folders; CHANGELOG records each version.
- `docs/index.html` (the installation guide on GitHub Pages) is generated by the maintainer from a source
  outside the repository with images embedded. Small text edits may be made directly in the HTML; keep
  the structure (routes A, B, C; steps A1…, B1…, C1…) and say in the commit message what you changed.
- Numbers: only measured; commands: only copied from a run that worked.
- Say each thing once. No dates, version history or accounts of tests in the README or the guide (they go in
  CHANGELOG.md); a figure stands in one table and is referred to. Rewrite the passage a new fact belongs to
  instead of appending a paragraph.

## Release a version

AGENTS.md, "Releasing a version": VERSION, CHANGELOG, README (version line), CITATION.cff,
guide header and footer, commit `Version X.Y.Z: ...`, annotated tag `vX.Y.Z`. Push only when asked.

## Diagnose a failure

The launchers print a diagnosis after a failure (`--diagnose`, on by default; `scripts/gtap_failure_diagnosis.jl`):
read it first, it covers the rows below and names files and lines where it can. When you meet an error it does
not know and you find the cause, add it to `known_errors` in that file with the message, the cause and what to do.

| Symptom | Cause and fix |
|---|---|
| `Native matrix cache identity differs from the compiled model inputs or code` | The prepared folder was made with another model, `sets.har`, Julia minor version or identity code. Prepare again in a new folder. |
| `... already holds a prepared matrix; choose another folder` | `prepare.jl` never overwrites. Use another `--out` or `work`, or delete the old folder. |
| `free commit ... is below ... GB: stopping Julia` | The memory guard (Windows). Close programs, run one solve at a time, `--heap-hint 10G`, or `--guard-gb 1.5`. |
| `Native baseline endogenous closure differs from the prepared artifact` | The scenario's `Swap` lines differ from the scope the closure was prepared with, or `--closure` is missing or wrong. |
| `the scenario shocks a variable outside the scope file` | Add the element to the scope file and prepare again. |
| `needs refinement` in the closing line | The shock is too big for four intervals: compare with `--setting reference`. |
| `The manifest ... was resolved with a different julia version` at instantiate | Expected on Julia newer than 1.11; not an error. |
| The PARDISO wrapper does not load | `packages/PardisoILP64/deps/deps.jl` must exist; then `julia --project=package -e "using Pkg; Pkg.build(\"Pardiso\")"`. |
| First run slow (a minute or two) | Compiling: the package after a change of `scripts/`, the generated code of a new model or database. Kept afterwards. |
| `aggregate.jl: ... must start with a letter and have at most 12 ...` | A name in the mapping file breaks the rules (sections 1, 3, 5), or a line lost its `&`. |

The run's `solve.log` shows each pass (`pass=... residual=...`) and each accepted interval; the
preparation's `assemble.log` and `factor.log` are in the prepared folder.

If the failure is not a mistake of use, offer the user a GitHub issue and draft it with
`report_issue.jl` (AGENTS.md, "When something goes wrong"):

```powershell
julia report_issue.jl --command "julia run_fast.jl --name mine ..." --error-file error.txt --run C:\gtap_work\runs\mine
```

To capture the full error output of a command in PowerShell: `julia run_fast.jl ... 2>&1 | Tee-Object
error.txt`. The user reviews `issue_report.md` and submits it; never submit for them without a yes.
