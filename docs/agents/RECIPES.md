# Recipes: common tasks, step by step

Each recipe says what to do, which files are involved and how to know it worked. Commands are
PowerShell from the repository root, after the one-time `julia --project=package -e "using Pkg;
Pkg.instantiate()"`. Background: [AGENTS.md](../../AGENTS.md), [ARCHITECTURE.md](ARCHITECTURE.md).

Contents: [Run the smoke test](#run-the-smoke-test) · [Write a scenario](#write-a-scenario) ·
[A closure with swaps](#a-closure-with-swaps) · [Make an aggregation](#make-an-aggregation) ·
[A changed model](#a-changed-model) · [Read the results](#read-the-results) ·
[The welfare decomposition](#the-welfare-decomposition) ·
[Results by group of shocks](#results-by-group-of-shocks) ·
[Judge accuracy](#judge-accuracy) · [Compare with GEMPACK](#compare-with-gempack) ·
[Add a launcher option](#add-a-launcher-option) ·
[Change solver code safely](#change-solver-code-safely) ·
[Change the code that writes the model's code](#change-the-code-that-writes-the-models-code) ·
[Change the aggregation code](#change-the-aggregation-code) · [Update documents](#update-documents) ·
[Release a version](#release-a-version) · [Diagnose a failure](#diagnose-a-failure) (and report it)

## Run the smoke test

The 3×3 example (public data, `example_3x3/`) exercises preparation, run and comparison in under a
minute (after a change of the solver's code, three minutes more for the build of its package);
AGENTS.md has the commands and the values to expect. Use a fresh `work` folder each time you
need a fresh preparation: `prepare.jl` refuses to overwrite.

`julia tests\regression.jl` (about 40 minutes, the same example) is the other standing check: one
test for each fault of handling found so far (statements of a scenario file passed over, a component
shocked twice, another database under a prepared folder, files of an earlier run, files of the user
taken away, parts of groups that do not add up, a comparison that passes NaN, base-year values in an
issue report). It runs the three test files beside it too (`stage_accuracy.jl`, `ams_behaviour.jl`,
`windows_exit.jl`). `julia tests\regression.jl database` runs the
tests whose name holds the word.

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

A RunGTAP experiment (`.exp`) needs none of this: name it for `--scope` and `--scenario` (README, "Scenario files and
scope files"). Do not convert it by hand, nor ask for its `tms.shk`.

Then: prepare once for the scope (if the scope is new), run, and check against `reference` (below).
Example sets: `example_3x3/` (3×3), `aggregations/` (10×10), `scenarios/` (full database).

## Run scenarios one after another from a program

A call of `run_fast.jl` on a small database is nearly all start-up. For many scenarios, or one that depends
on the last, open a session once and write one command a line to its standard input (README, "Run a
scenario"):

```powershell
julia run_fast.jl --session --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
```

- A line holds the options of an ordinary call (`--name cut10 --scenario example_3x3\tmsfse.cmf`); a path
  with a blank goes between quotation marks.
- After each command one line on standard output begins with `{"session": "done"` and holds the exit code
  of the command. Wait for it to know that the run has ended. Commands may also be sent ahead.
- `release` lets go of the prepared folder: send it before the folder is prepared again or deleted. `quit`,
  or closing the input, ends the session. Its exit code is 0 if every command ended with 0.
- Results are those of ordinary calls, file for file. A system of 50,000 unknowns or more gets a process of
  its own for every command, so a session gains nothing there.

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

With a file of GTAPAgg (`.agr` or `.agg`) name it for `--mapping` as it is; do not convert it. Without one:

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
3. `prepare.jl standard` again, into a folder that is not in use (`--out`, or a `work` of its own), and so
   after every later edit of the model: a preparation does not write over a prepared folder, and a run refuses
   one of the model as it was. The first call prints `model condensed: gtapv7.jct and gtapv7.jcs in ...` (about
   two seconds).
4. Run it with the change switched off: the results have to be the standard model's.

What a changed model may contain, and the checks the solver makes: `model/README.md`. A step-by-step
example with expected results: `example_3x3/changed_model/README.md`. Equations must be linear in the
variables; new sets must have listed elements; new data must come from `basedata.har` or `default.prm`. What
the solver has of the standard model in its own code (how and from which headers the data move, the standard
sets) is refused when the file changes it.

## Read the results

`<work>\runs\<name>\results\julia_integrated_solution.csv`, one line per result:

```text
variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change
ev,1,seasia,,,,1540.06,...
qxw,2,meatlstk,seasia,,,30.16,...
```

`value` is the result (per cent, or US$ million for `ev`, `del_tbal*`, `cnt*`). Variables substituted
out by the condensation and not recovered (for example bilateral `qxs`) are not in the file; their totals
(`qxw`, `qiw`) and prices are. `--welfare on` adds the substituted variables of the welfare
decomposition, bilateral `qxs` among them, and a scenario with `Subtotal` statements writes
`subtotals.csv` beside it (the two sections below). In Julia:

```julia
using CSV, DataFrames      # in the package environment: julia --project=package
r = CSV.read(raw"C:\gtap_work\runs\mine\results\julia_integrated_solution.csv", DataFrame)
filter(row -> row.variable == "ev", r)[:, [:dim1, :value]]
```

## The welfare decomposition

```powershell
julia run_fast.jl --name mine --scenario my_scenario.cmf --scope my_scope.cmf --welfare on
```

writes `welfare.har` (read it with `GTAPHarIO.read_har` of `scripts\gtap_har_io.jl`), `volume.har`, the 41 `cnt*` variables in the
solution file (those of more than 200,000 cells in `welfare.har` alone), `welfare_by_region.csv` (the
summary as a plain table, with what EV differs by from the sum of its contributions) and
`welfare_checks.csv`.
Before quoting a number from it:

- The parts are sums along the path of the shocks: say which path a number comes from (`shock_path` in
  the closing line). With the option it is `level` unless `--shock-path` says otherwise.
- Read the launcher's line. A total of the file and its parts must differ by rounding (10⁻⁸ of the
  values); EV and EV_ALT by the accuracy of the run (10⁻⁶ of EV at `accurate` in the tests); EV and the
  sum of its seven contributions by little more than that.
- **Where bilateral import-augmenting technical change (`ams`) is shocked the contributions miss EV**, by
  several per cent when the shock is large: a property of the model file, which the run says in a note.
  Tell the user, and do not spread the gap over the other columns: it belongs to `tech_C1`
  (`model\README.md`, "The contribution of a technical change on imports").
- A model file in which a set, a variable or a formula of the welfare section is changed: the option
  stops, because its tables are those of the standard section. The `cnt*` variables that the condensation
  keeps are in the solution file all the same.

## Results by group of shocks

Name the groups in the scenario file and run as usual:

```text
Shock tms("Food","SSA","EU") = -11.5;
Shock txs("Food","EU","SSA") = -6.4;
Subtotal tms = the EU's import tariffs ;
Subtotal txs = the EU's export taxes ;
```

- A group is a list of shocked variables and a description: a whole variable (`tms`), one element
  (`tms("Food","SSA","EU")`, elements in quotation marks) or every element of a set of the model
  (`tms(COMM,"SSA",REG)`). A variable the scenario does not shock is refused.
- `results\subtotals.csv` has every row of the solution file with `total` and `subtotal_1`,
  `subtotal_2`, ... in the unit of the result (for a variable in per cent: points of its percentage
  change); `subtotal_groups.csv` says which number is which. With `--welfare on` each group also has
  a welfare file (`welfare_subtotal_1.har`, ...).
- Read the launcher's line. For groups that take every shock once it gives the largest gap between
  the parts and the results, in per cent and in US$ million (the tolerance of the linear solves: about
  1e-5 of a point at most); groups that leave shocks out or take one twice do not add up, and the line
  says so. `not made` means that a group's linear system could not be solved: the results of the run
  stand, without parts. The line also counts the cases in which a quantity moves too fast within an
  interval for its parts to be settled (`parts_not_settled` in the closing JSON line): confirm those
  with a finer setting.
- That the parts add up does not say how exact each is. Run the scenario at `--setting reference` as
  well and compare ("Judge accuracy"): the parts are compared too. They need it most where a very
  large shock makes a price or a trade flow nearly vanish.
- The parts are sums along the path: with the statement the launcher takes the `level` path unless
  `--shock-path` says otherwise. `--subtotals off` leaves the statements unread.
- `example_3x3\unieussa.cmf` has two groups; the expected parts are in `example_3x3\README.md`.

## Judge accuracy

Run the same scenario at `--setting reference` and compare:

```powershell
julia run_fast.jl --name mine_ref --setting reference --scenario my_scenario.cmf --scope my_scope.cmf
julia compare_runs.jl C:\gtap_work\runs\mine C:\gtap_work\runs\mine_ref
```

Give the reference run the options of the run it judges (`--welfare on`, `--shock-path`): on another path
of the shocks everything added up along the path differs, and the comparison says that the paths differ.
Exit code 0 and `no result outside the yardstick (N compared)` = fine. N counts every result both runs
were asked for: the solution, the parts of the same groups of shocks, every array of the welfare and
volume files (what is in per cent there judged as such), the files of `--integrated-reports on`.
Exit code 1 without a result outside means that something both were asked for could not be compared, or
that of two runs of one model and one closure one has results that the other lacks; 2 that a file cannot
be read, is not complete or has a result twice. The last lines say which. Also read the run's
closing JSON line: `"needs_refinement": true` means an interval ended above the limit (0.005) even after
extra sweeps; do not use the results until `reference` confirms them. The behaviour-check line should show gaps of the
order of 0.0001 per cent or less and `0 above 0.01`. Comparing `accurate` with `fast` says nothing about
whether four intervals carry a shock (the comparison says so); only `reference` does.

A run that stops (`GMRES failed`, `Non-finite ...`) or needs refinement with a residual near 1 under a very
large shock: the launcher adds a diagnosis (`--diagnose`, on by default). It names the cells and regions, says which
known pattern fits (investment below depreciation; saving negative and large) and writes the swap to try, also
as `suggested_swaps` in the closing JSON line. Show the user the suggestion and its meaning (the region's real
investment or saving is held fixed) before applying it; do not apply it unasked.

## Compare with GEMPACK

`compare_runs.jl` takes GEMPACK's files in place of a run: a solution that GEMPACK's SLTOHT wrote as
a header array file (every variable, matched by name and element names), or a welfare or volume file
against the run's `welfare.har` or `volume.har`.

```powershell
julia run_fast.jl --name mine_gempack --setting reference --welfare on --scenario my_scenario.cmf --scope my_scope.cmf
julia compare_runs.jl C:\gtap_work\runs\mine_gempack gempack_80.sol
julia compare_runs.jl C:\gtap_work\runs\mine_gempack gempack_80.sol --tolerance exact --settled gempack_160.sol
julia compare_runs.jl C:\gtap_work\runs\mine_gempack\results\welfare.har gempack_80_welfare.har --tolerance exact --settled gempack_160_welfare.har
```

- The yardstick asks whether two results tell the same story; `--tolerance exact` whether they are
  the same number: outside when they differ by more than 0.00001 + 0.0001 × |second value| (name
  GEMPACK's file second). Both counts are printed; the option says which decides the exit code.
- GEMPACK's own results move by more than the exact tolerance with its number of steps
  (single-precision arithmetic). `--settled` names a second GEMPACK run, with twice the steps: the
  results in which GEMPACK's two runs differ are counted apart and do not decide. An unshocked tax rate
  drifts in GEMPACK as the steps grow, and the contribution of that cell with it; a tax wedge that is
  rounding dust of the database is resolved by neither program beyond a few per cent.
- For a scenario with `Subtotal` statements, have SLTOHT write the cumulative results alone. With "all the
  totals solutions" every array has a further dimension, and the two have no result in common. The
  parts of groups are compared between two runs of the solver, not with GEMPACK's subtotals.
- Run the solver on GEMPACK's path (`--shock-path level`; `--welfare on` and a scenario with groups
  take it by themselves) and at `--setting reference`, and GEMPACK with many steps (Gragg 80 120
  160 and 160 240 320): its 2 4 6 run is further from its fine run than the solver is.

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
3. Smoke test. The first call after the change rebuilds the package (`solver package ready ...`, about
   three minutes) — expected.
4. Accuracy: accurate vs reference on the 3×3 (716 results none outside). If the change could affect the
   matrix or the method, also an existing run before vs after: `compare_runs.jl old new` should show
   differences at the level of the solves' tolerance (≈1e-6 per cent), not more — unless the change is
   meant to alter results, in which case say so and by how much.
5. Performance claims: time the same run before and after on the same machine, alone, and report both.
6. If a function that runs in every solve changed its signature: `--collect-statements` at `accurate` and
   at `fast` (AGENTS.md). An inner function added to `main` of the run script, or taken out of it, gives
   every later one another number, and the lines of the list that name those no longer apply: the log of
   the build counts them as `skipped` (none as the list stands), and a plain run compiles 150 methods
   instead of 80. Lines that only a run of the full database collects need not be made again: rename
   them by the place of each function in the source.
7. If the function runs in every linear solve: look at the variables that Julia keeps in a box
   (assigned more than once and read by an inner function). A loop over an array taken from such a
   variable runs a hundred times slower than it should, and nothing says so:

   ```powershell
   julia --project=package tests\boxed_variables.jl
   ```

   It should name `extraction_vectors` and `extraction_best_inner` only (ARCHITECTURE.md, "A variable
   assigned twice and read by an inner function").

## Change the code that writes the model's code

The generators (`gtap_tab_formula_codegen.jl`, `gtap_axt_native.jl`, `gtap_axs_native.jl`) and
`gtap_generated_code.jl`; ARCHITECTURE.md, "The code of the model", says what must hold. Three checks,
each with a small database of the standard model (the 3×3 example and one aggregation of another
size are enough):

1. **Databases share their generic code.** Prepare each database into a fresh folder with a list of
   the pieces of code asked for, and compare the lists:

   ```powershell
   $env:GTAP_GENERATED_CODE_LIST = "$PWD\.work\list_3x3.txt"
   julia prepare.jl standard --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
   ```

   The first column of every line is a hash; the files of two databases must hold the same hashes
   in the same order, and the log of the preparation (`assemble.log`) must say
   `40 compiled with the solver, 0 from kept packages, 0 compiled in this process`. A piece that is
   compiled in the process has a shape that the package does not hold: something in the code now
   depends on the database or on the process (a loop given to the threads, a part cut by size, a
   tuple whose length is that of a set).
2. **Code as written keeps its hashes.** Every piece kept by an earlier run of a large database is
   hashed again; none may differ, or every user of the full database compiles the model again
   (pieces kept by a version before 1.0.1 do differ: the form of the code changed then):

   ```powershell
   julia --project=package tests\kept_code_hashes.jl D:\gtap_work\kept_code
   ```

3. **The same matrix.** The files of `prepared\standard\matrix\` (all but `metadata.jls`, which
   holds paths) are the same, byte for byte, as those of a preparation with the code before the
   change, and as those of a preparation with `GTAP_SMALL_DATABASE=no` (code as written).

Then the smoke test. A function that Julia takes minutes to compile is a sign of a piece of code
that grew: the generators cut long lists into parts for that reason (`block_parts`).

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
| `The prepared folder ... was made from another database` | `basedata.har`, `default.prm` or `sets.har` is not the file the folder was prepared with (compared by SHA-256), or the matrix of the folder is not the one the solver works out from them (a file of another folder among its files; a folder prepared by a version that worked something out otherwise: README, "Versions"). Prepare this database into a new folder, or name the database the folder belongs to. |
| `... has files of another preparation in it` | The identifier in `matrix\artifact.complete` is not the one of the matrix, or the equations that `structure.jls` holds back are not those of this database: files of two prepared folders were mixed, or one was edited. Prepare again into a new folder. |
| `the solver does not read this Shock statement` (or `Swap`, `Subtotal`), `... shock the same component`, `... stands inside the statement that begins on line ...`, `GEMPACK's ashock statement` | The statement is not `Shock variable("element", ...) = number ;`, a component has two shocks, or the statement before it lacks its semicolon. The message has the line; write one statement for each component, with a number. |
| `the solver does not know this statement` | A word that GEMPACK does not have (`Shok`), a shortened one for a statement that the solver acts on (`Exog`), or text that is not behind an exclamation mark. Correct the line the message gives. |
| `the solver carries no coefficients forward but those of the standard model` | A model of the user's own with an `Update` statement. Make the coefficient by a `Formula` of data that move (`model\README.md`, "What a changed model may contain"); never drop the statement to get past the message, the coefficient would keep its first value. |
| `the solver does not know this statement: is its keyword misspelt?`, with a line of `gtapv7.tab` | A statement of the user's model whose first word is no keyword of TABLO (`Equaton E_X ...`). TABLO would stop there too. |
| `the solver takes ... from where the standard model has it`, `... works out the set ... as the standard model defines it`, `... is declared over ...` | The user's model changes something that the solver has in its own code (ARCHITECTURE.md, "A model of the user's own"). Put other values under the standard header of the database; a new set with listed elements takes the place of a changed one. |
| `cannot work out the elements of a set that is read from a file or made from other sets` | A set of the user's model without listed elements, used by a statement that the solver reads. List them: `Set NAME (one, two);`. |
| `... gets other values further down`, `... has no values yet where this formula uses it`, `write Formula (initial)` | The order of the formulas. All values of a coefficient come before its first use in a formula, and a formula that starts from the coefficient's own value is `(initial)`. |
| `the array ... does not have the elements of the set ... as sets.har has them` | The files of the database have their regions or sectors in different orders, or are not of one database. They can be neither prepared nor aggregated: write them in one order. |
| `the array ... is over (...), and the model has it over (...)`, `the array EFLG has ... for the endowment ...` | `aggregate.jl`: an array of the database has its dimensions in another order than the model, or an endowment has no type of mobility, or two. Correct the file. |
| `the equation of ... has no coefficient at the start of the run` | An equation of the user's model whose coefficients are all zero in the database and grow along the path. Divide it by the coefficient that starts from zero, and prepare again. |
| `... is not a finished factor` | `prepare.jl factor` found files in the folder where it would put the factor, and cannot tell whose they are. Move them away. |
| `the index ... is used as a number` | A formula or an equation of the user's model does arithmetic with an index, or compares it with a number. An index can be compared with another index or an element, by `=` or `ne`. |
| `Non-finite result: ...` | A result overflowed. The run has no results, and those of an earlier run of its name are in `replaced_run`. Try a smaller shock, and look at the cell named. |
| `does not meet what the model file asserts` | A parameter outside what the model allows (a negative elasticity). Correct it in `default.prm`; GEMPACK stops there too. |
| `... has ... in it, which a preparation would write to` | `prepare.jl` writes into no folder that has one of its names and not its mark. Name another folder; what a version before 2.0.0 left when it was stopped is deleted by hand. |
| `those of the earlier run of this name are kept in ...\replaced_run`, `those of the run before it are kept in ...\replaced_attempt` | The new run was refused or stopped, or did not pass its checks (`"passed_checks": false`). The earlier results are there, whole: in `replaced_run` until a run of the name passes its checks, in `replaced_attempt` (a run that ended without passing them) until the next run of the name has its results. |
| `Stopped before starting. For a reviewed run add --accept-long-run.` (exit status 2, `"cancelled": true`) | The estimate carried a warning, printed above the line, and there was no terminal to ask at. Tell the user what it says; `--accept-long-run` goes on. |
| `... is complete, but it could not be renamed to ...` | The factor is made and checked, and another program (a virus scanner, a backup) has kept a file of it open for two minutes. Close it and rename the folder: the factor need not be made again. |
| `the Exogenous list of ... is not the closure of ...` | The scenario carries a closure of its own (a whole GEMPACK command file). Leave the list out and write what differs from `model\standard.cmf` as `Swap` statements, in the scope file too. |
| `a run named ... is in ..., and a dry run would replace ...`, `... was not written by this solver and has ... in it` | A run takes the place of an earlier run of its name and of nothing else, and a dry run of none. Give the dry run, or the run, another `--name`. |
| `line ... of ... has a character outside ASCII` | A curly apostrophe or an accent in the scenario file, often in the description of a `Subtotal`. The command file of a run is plain text: write it without. |
| `... already holds a prepared matrix; choose another folder` | `prepare.jl` never overwrites. Use another `--out` or `work`, or delete the old folder. |
| `free commit ... is below ... GB: stopping Julia` | The memory guard (Windows). Close programs, run one solve at a time, `--heap-hint 10G`, or `--guard-gb 1.5`. |
| `Native baseline endogenous closure differs from the prepared artifact` | The scenario's `Swap` lines differ from the scope the closure was prepared with, or `--closure` is missing or wrong. |
| `the scenario shocks a variable outside the scope file` | Add the element to the scope file and prepare again. |
| `needs refinement` in the closing line | The shock is too big for four intervals: compare with `--setting reference`. |
| `The manifest ... was resolved with a different julia version` at instantiate | Expected; not an error. |
| The PARDISO wrapper does not load | `packages/PardisoILP64/deps/deps.jl` must exist; then `julia --project=package -e "using Pkg; Pkg.build()"` (no inner quotes: PowerShell does not take `\"` as bash does). |
| First run slow (a minute or two) | Compiling: the package after a change of `scripts/`, the generated code of a new model or database. Kept afterwards. |
| `aggregate.jl: ... must start with a letter and have at most 12 ...` | A name in the mapping file breaks the rules (sections 1, 3, 5), or a line lost its `&`. |
| `the coefficients of the model are not all finite` | A formula of the model file divides by a value that is zero in this database. The solver guards a commodity that a region does not export itself (`guarded` in the closing line); anything else needs a Zerodivide default in a copy of the model, or a coarser aggregation. |

The run's `solve.log` shows each pass (`pass=... residual=...`) and each accepted interval; the
preparation's `assemble.log` and `factor.log` are in the prepared folder.

If the failure is not a mistake of use, offer the user a GitHub issue and draft it with
`report_issue.jl` (AGENTS.md, "When something goes wrong"):

```powershell
julia report_issue.jl --command "julia run_fast.jl --name mine ..." --error-file error.txt --run C:\gtap_work\runs\mine
```

To capture the full error output of a command in PowerShell: `julia run_fast.jl ... 2>&1 | Tee-Object
error.txt`. The user reads `issue_report.md` first, then opens the link (which sends its text to GitHub)
and submits the issue; never open the link or submit for them without a yes.
