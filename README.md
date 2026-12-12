# gtap-fast-solver

A fast solver, written in Julia, for the standard GTAP model (version 7) on full-size databases.

The solver follows the path from the old equilibrium to the new one by Gauss–Legendre collocation of
order six, with the data carried in logarithms. The matrix of the model is factorized **once** per
database; that factor then preconditions an iterative linear solver (flexible GMRES) at every later
step, for every scenario and for other closures. Nothing is factorized during a run.

On the full GTAP 12b Data Base (163 regions, 65 sectors), a scenario solves in **about three
minutes** after a one-time preparation of about 10 minutes. GEMPACK with Gragg's method takes 17 to
73 minutes for the same cases on the same machine, depending on its setting. All compared results
(643,184 per case) agree with a finer reference solution within a common yardstick (defined under
[Compare two runs](#compare-two-runs) below). The accompanying technical paper,
[ESCAP Working Paper ESCAP/2-WP/177](https://hdl.handle.net/20.500.12870/11090), documents the
method, the benchmark and the accuracy checks in full.

This is **version 1.4.1** (12 December 2026). [CHANGELOG.md](CHANGELOG.md) says what each version
added and when; `julia run_fast.jl --version` prints the version, and every run records it.

**New here?** A step-by-step visual **installation guide**, with screenshots, expected output and
troubleshooting, is at **<https://alexikravchenko.github.io/gtap-fast-solver/>** (`docs/index.html`
of this repository). It sets the package up once and then takes one of three routes: **A** run the
demo that comes with the package, **B** use the standard GTAP model on your own database (on the
full database or on an aggregation of it made with the solver's own `aggregate.jl`), **C** make a
model of your own.

## How to cite

If you use this solver in your work — a publication, a report, a policy brief or a model of your
own built on it — **please cite the technical paper that documents it**:

> Kravchenko, A. (2026). *A fast Julia solver for the GTAP model: Speed and accuracy on the full
> GTAP 12b Data Base* (Trade, Investment and Innovation Working Paper Series, ESCAP/2-WP/177).
> United Nations Economic and Social Commission for Asia and the Pacific.
> https://hdl.handle.net/20.500.12870/11090

```bibtex
@techreport{kravchenko2026fastjulia,
  author      = {Kravchenko, Alexey},
  title       = {A Fast {Julia} Solver for the {GTAP} Model: Speed and Accuracy on the Full {GTAP} 12b Data Base},
  institution = {United Nations Economic and Social Commission for Asia and the Pacific},
  address     = {Bangkok},
  type        = {Trade, Investment and Innovation Working Paper Series},
  number      = {ESCAP/2-WP/177},
  year        = {2026},
  month       = dec,
  url         = {https://hdl.handle.net/20.500.12870/11090}
}
```

GitHub's **Cite this repository** button (in the right-hand sidebar, from `CITATION.cff`) gives the
paper in APA and BibTeX ready to copy; its converter leaves out the series number, so the reference
above is the complete one. Please cite the GTAP model and Data Base as well, as the Center for
Global Trade Analysis asks; `model/README.md` gives the model's reference.

## Contents

| Folder / file | What it is |
|---|---|
| `run_fast.jl` | The launcher: runs one or more scenarios. |
| `prepare.jl` | One-time preparation of a database and of closures with swaps. |
| `compare_runs.jl` | Compares two runs result by result against the yardstick. |
| `report_issue.jl` | Drafts a problem report for GitHub issues with every detail needed (see [Troubleshooting](#troubleshooting)). |
| `aggregate.jl` | Aggregates a GTAP Data Base to the regions, sectors and endowments you choose (see [Your own aggregation](#your-own-aggregation)). |
| `launcher_common.jl` | Shared helpers of the scripts (standard library only). |
| `AGENTS.md`, `CLAUDE.md`, `docs/agents/` | Guides for AI coding agents (Codex, Claude Code, Copilot and others): orientation, rules, smoke test, architecture, task recipes, glossary, Codex set-up. |
| `paths.example.toml` | Template for the settings file `paths.toml`. |
| `scripts/` | The solver itself, and the aggregation with its reader and writer of header array files. |
| `VERSION`, `CHANGELOG.md` | The version of the solver, and what each version added and when (see [Versions](#versions)). |
| `package/` | The same solver wrapped as a Julia package, so compiled code is kept between runs. |
| `packages/PardisoILP64/` | PARDISO wrapper (Pardiso.jl 1.1.2 for MKL with 64-bit integers, MIT licence). |
| `model/` | The standard GTAP model, version 7, already compiled (`model/README.md` has details and full provenance). |
| `scenarios/` | Example scenario and scope files: three FTAs, each under the standard closure and a closure with swapped factor-market variables. These need the licensed GTAP Data Base. |
| `aggregations/` | A worked aggregation of GTAP 12b to 10 regions × 10 sectors, with its scope and a scenario (`aggregations/README.md`). |
| `example_3x3/` | A complete small example — database included — to test the solver **without** the GTAP Data Base (`example_3x3/README.md`), and in `example_3x3/changed_model/` a changed version of the standard model worked through step by step. |
| `replication/` | The technical paper's replication set: the table-source CSV files behind every number of the paper, and the scripts of the adaptive-GEMPACK and common-shock-path experiments (`replication/README.md`). |
| `docs/` | The step-by-step visual installation guide, served at <https://alexikravchenko.github.io/gtap-fast-solver/>. |
| `CITATION.cff` | How to cite: the technical paper as the preferred citation (see [How to cite](#how-to-cite)). |

## Requirements

- **Julia 1.11 or newer** (from [julialang.org](https://julialang.org/downloads); the current
  stable release is fine). Nothing else has to be installed; the solver's packages, including
  Intel's Math Kernel Library with PARDISO, are fetched by Julia in pinned versions. (For those
  who know GTAP's usual tools: GEMPACK is not needed for any step, and neither is GTAPAgg.) The technical
  paper's benchmark ran on Julia 1.11.3; the solver is checked on the current release, 1.13.4,
  against it: the same results (643,184 results of a full-database run compared, none outside the
  yardstick; the 3×3 example likewise), with set-up as short as on 1.11 and run times the same
  within 3 per cent.
  Prepared work folders are tied to the Julia **minor** version: after a change of Julia (say
  1.13 → 1.14), run `prepare.jl` again — folders prepared under another version are refused with
  "Native matrix cache identity differs from the compiled model inputs or code".
- **A GTAP database**: `basedata.har`, `default.prm` and `sets.har` of the aggregation to solve.
  The GTAP Data Base is licensed by the
  [Center for Global Trade Analysis](https://www.gtap.agecon.purdue.edu/) and is **not part of this
  repository**.
- **Memory**: a solve of the full GTAP 12b database uses roughly 50 GB, so 64 GB of RAM is enough;
  run one solve at a time. Tested on Windows 11 with 64 GB and with 128 GB. It also runs on a
  **32 GB** laptop, about four times slower, as long as Windows can enlarge the pagefile
  ([The full database on 32 GB](#the-full-database-on-32-gb)). **With less memory, or for speed,
  aggregate the database first** ([Your own aggregation](#your-own-aggregation)): a 10×10
  aggregation of GTAP 12b runs in under 4 GB, which any recent laptop has. The solver has also
  been run on the 3×3 example in this repository and on 77 GTAPv7 examples of RunGTAP 3.75's
  course versions (482 to 2,208 unknowns after condensation, against 558,424 for the full database).
- **Disk**: the work folder needs about 25 GB free for a full database, of which the prepared
  matrix and factor take about 18 GB; for a 10×10 aggregation, 20 MB.

## Try it without the GTAP Data Base

The repository carries a complete small example in `example_3x3/`: the classic GTAP short-course
aggregation — Sub-Saharan Africa, the EU and the Rest of the World, with food, manufactures and
services (GTAP Data Base version 4, shipped publicly with RunGTAP) — and two textbook experiments,
among them "10 per cent reduction in the power of the import tariff on food from SSA into the EU".
After [Install](#install) below, follow `example_3x3/README.md`: the preparation and each run take
seconds, and they exercise the whole pipeline — prepare, run, compare. The database is for testing
and learning only, not for analysis.

## Your own aggregation

The full GTAP Data Base asks for a strong machine: 64 GB of memory and 25 GB of disk (32 GB will
do, four times slower: [The full database on 32 GB](#the-full-database-on-32-gb)). Most questions
do not need all 160 regions and 65 sectors, and a database aggregated to the regions and sectors a
question needs runs on an ordinary laptop. `aggregate.jl` makes that aggregation, in Julia:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --write-mapping my_aggregation.agg
```

writes a mapping file that keeps every region, sector and endowment as it is, with its long name.
Edit it — give the new regions, sectors and endowments, and say on each line where each element of
the database goes — then aggregate:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --mapping my_aggregation.agg --out C:\gtap\my_aggregation
```

The mapping file has the layout of GTAPAgg's `.agg` files, so a file made with GTAPAgg, or the
`default.agg` that comes with the GTAP Data Base, works as it is. The flows are summed and the
elasticities averaged with the weights GTAP's own aggregation programs use; on GTAP 12b and its
10×10 `default.agg` every array of the result equals that of GTAP's FlexAgg to the precision of the
files, and a run on it gives the same 5,287 results. It takes about ten seconds.

Then point `database` in the settings file (or `--db` for one call) at the new folder, write a scope
file with the new names, and prepare and run as below. What it costs, measured on GTAP 12b:

| Database | Unknowns after condensation | Preparation | A run (accurate) | Memory of a run | Prepared on disk |
|---|---:|---:|---:|---:|---:|
| Full, 163 regions × 65 sectors | 558,424 | about 10 minutes | about 3 minutes | about 50 GB | 18 GB |
| 10 regions × 10 sectors | 5,287 | about 2 minutes, nearly all of it Julia compiling | 1.4 s solve, 20 s with start-up | under 4 GB | 20 MB |

`aggregations/README.md` works the 10×10 through from start to end, says what the mapping file
holds and lists the aggregation rules.

## Install

```powershell
git clone https://github.com/AlexiKravchenko/gtap-fast-solver.git
cd gtap-fast-solver
julia --project=package -e "using Pkg; Pkg.instantiate()"
```

The last command downloads the pinned Julia packages. It is needed once and is the only step that
needs the Internet. `julia --version` should answer with 1.11 or newer. (On a Julia newer than 1.11 the command first
warns that the manifest "was resolved with a different julia version" — expected, not an error:
the pinned versions are used as they are.) The `--project=package` flag is
needed only here: the launcher scripts pick up that environment themselves, so from here on plain
`julia run_fast.jl ...` is right.

## Set the folders

Copy `paths.example.toml` to `paths.toml` in the repository root (next to `run_fast.jl`) and set
two entries:

```toml
database = 'C:\gtap\gtap12b'    # basedata.har, default.prm, sets.har
work     = 'D:\gtap_work'       # the solver writes here: prepared\, runs\, kept_code\
```

These two are all most installations need. The optional entries (`model`, `base_cmf`, `standard`,
`runs`, `kept_code`, `project`) are described in `paths.example.toml` itself; every folder can also
be given on the command line of one call (`--paths FILE` names another settings file).

## Scenario files and scope files

The solver takes command files in the language GTAP users know from RunGTAP, split in two:

- A **scenario file** holds the shocks of one experiment, one line per shock
  (`Shock tms("cmd","src","dst") = -42.0;`).
- A **scope file** says for which closure and which shocked variables the matrix is laid out. It
  holds the closure statement and one shock line for every variable element that *any* scenario
  will shock (the value there does not matter). One scope file serves many scenarios: a scenario
  may shock fewer elements than its scope file lists, not more.

The `scenarios/` folder has working examples of both; to run your own experiment, copy the pair
closest to it and edit the shock lines.

## Prepare the database (once)

`prepare.jl` takes a mode as its first argument: `standard` (a database under the standard
closure), `closure` (a closure with swaps), or `factor` (one more factor of a prepared standard
closure, with other options).

```powershell
julia prepare.jl standard --scope scenarios\scope_standard.cmf
```

This assembles the matrix of the database under the standard closure and factorizes it: about
10 minutes and 18 GB of disk for GTAP 12b. It is done once per database; nothing prepared is ever
overwritten. For a closure with swaps, prepare its assembled matrix once as well:

```powershell
julia prepare.jl closure --scope scenarios\scope_eu_tha_rigid.cmf --out D:\gtap_work\prepared\closure_eu_tha_rigid
```

## Run a scenario

```powershell
julia run_fast.jl --name eu_tha --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
```

About three minutes on the benchmark machine. The first run after a preparation also compiles the
model's generated code (about a minute, kept afterwards). Results go to `<work>\runs\<name>\results`,
the options of the run to `configuration.json` beside them, the log to `solve.log`.

A closure with swaps names its prepared folder:

```powershell
julia run_fast.jl --name eu_tha_rigid --scenario scenarios\eu_tha_rigid.cmf --scope scenarios\scope_eu_tha_rigid.cmf --closure D:\gtap_work\prepared\closure_eu_tha_rigid
```

Several scenarios can share one Julia process, which saves start-up time: each scenario after the
first costs its solve plus about two seconds. Give several names after `--name` and the same number
of files after `--scenario`; they are paired in order:

```powershell
julia run_fast.jl --name eu_tha gbr_ind --scenario scenarios\eu_tha_standard.cmf scenarios\gbr_ind_standard.cmf --scope scenarios\scope_standard.cmf
```

The launcher ends with two lines to read: the check of the run against the model's demand equations
(see [Accuracy](#accuracy)), and a JSON line with the times, `needs_refinement`, the sweeps taken
beyond the setting (`extra_sweeps`) and the version of the solver.

`julia run_fast.jl --help` lists every option.

## Compare two runs

Two solutions are compared result by result. A result counts as **outside the yardstick** when the
two values differ by more than a floor — 0.01 for percentage changes, 1.0 for results in US$
million — *and* by more than 2 per cent of the larger of the two. The floors are the units in which
results are usually quoted; the relative part keeps a large result from being counted for a
difference in its third digit.

The way to judge a setting is to run the same scenario at a finer one and compare. For a **new kind
of scenario or database**, compare against `reference`: it halves the intervals, so agreement shows
the four intervals carry the shock. Comparing `accurate` against `fast` cannot show this (both use
the same intervals); that comparison only says which of the two cheaper settings to use once the
kind of scenario has passed against `reference`.

```powershell
julia run_fast.jl --name eu_tha_ref --setting reference --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
julia compare_runs.jl D:\gtap_work\runs\eu_tha D:\gtap_work\runs\eu_tha_ref
```

Exit code 0 means no result is outside the yardstick. `--cells` and `--out` write the differing
results and the summary to CSV files.

## Settings and options

| Option | Default | What it does |
|---|---|---|
| `--setting` | `accurate` | `accurate` = 4 intervals × 3 sweeps; `fast` = 4 × 2 (about 25 per cent faster, slightly looser); `reference` = 8 intervals × up to 6 sweeps, the finer run the other two are judged by. |
| `--shock-path` | `geometric` | How a shock moves from 0 to its full size along the path: `geometric` grows the shocked level at a constant rate; `level` moves it in a straight line in levels, as GEMPACK does. The main results agree either way; path-dependent results (the welfare decomposition) match GEMPACK's on `level`. |
| `--factor-precision` | `single` | `double` uses a factor in double precision (prepared with `prepare.jl factor --factor-precision double`). Measured on two machines: the results are the same and the solve is 7 to 15 per cent **slower** — the larger factor moves more data through memory. Keep `single` unless you are measuring. |
| `--acceleration` | off | Brings back the acceleration step at the last sweep of an interval. It was measured to gain nothing. |
| `--extra-sweeps` | `3` | An interval whose stage residual after the sweeps of the setting is still above the limit is swept again, up to this many more times, until it is at or below the limit. An interval at or below the limit is not touched, so ordinary runs take the passes and give the results they did before version 1.2.0. `0` switches it off. |
| `--refine-limit` | `0.005` | That limit. A run that ends an interval above it is marked `needs refinement`. |
| `--behaviour-check` | `on` | After the run, evaluates the demand equations of the standard model in levels at the end state and reports the largest gap (see [Accuracy](#accuracy)). Takes a few seconds. |
| `--heap-hint` | `18G` | Julia's heap-size hint for the solver process. Lower it (for example `--heap-hint 10G`) when memory is tight. |
| `--integrated-reports` | `off` | `on` integrates the reports of the Section 301 study (qfe, and qxs to the region `usa`) along the path and writes them with the run. Needs a region named `usa` in the database; results do not depend on it. |
| `--guard-gb` | `3.0` | The launcher stops a run when free memory (commit charge) falls below this many GB. |
| `--paths` | `paths.toml` | Another settings file for one call. |
| `--model-dir` | `model/` | A model folder of your own for one call. |
| `--dry-run` | — | Writes the command files only, runs nothing. |
| `--version` | — | Prints the version of the solver. |

The launcher also opts its process out of Windows power throttling (without that a run can take
twice as long) and keeps compiled code between runs.

## Using your own model

`model/` holds the standard GTAP model, version 7: GTAP's `gtapv7.tab` and `gtapv7.sti`, the model
compiled (`gtapv7.axt`, `gtapv7.axs`), and the base command file `standard.cmf`. To run a changed
version of the model you need only the two text files:

1. Copy `gtapv7.tab` and `gtapv7.sti` to a folder of your own and change `gtapv7.tab` there,
   above the comment `END OF GTAP model equations`.
2. Name the folder with the `model` entry of the settings file, or with `--model-dir` for one call,
   and prepare the database again for it.

That is all. At the first call the solver condenses the model itself — it leaves out and substitutes
the variables as `gtapv7.sti` says — and writes the result beside the model file (`gtapv7.jct`, `gtapv7.jcs`; about two seconds). After a change of `gtapv7.tab`
or `gtapv7.sti` it does so again and asks for the closures to be prepared again. A model it cannot
condense (an equation that is not linear in the variables, for example) is refused with the equation
named.

A folder that also holds compiled files of the model is run from those (`model/README.md`).

`example_3x3/changed_model/README.md` works a change through on the small example — a supply of
capital that responds to its real rental rate — with the results to expect, checked against an
independent solution. On the full GTAP 12b Data Base the condensed standard model gives the matrix,
the factor and the results of the compiled one. `model/README.md` says what a changed model may contain. `configuration.json` of a run
records which model was used.

## Accuracy

Every linear solve is tested against the current matrix in double precision, so a solve that ends
has met its tolerance whatever the quality of the preconditioning factor. Each run writes its
residuals (`results\collocation_accuracy.csv`) and its iteration counts (`nonlinear_passes.csv`).
When the stage residual after the sweeps of the setting is above 0.005, the interval is swept again
(up to three more times, `--extra-sweeps`) until it is at or below that limit; the launcher says how
many sweeps were added. If an interval still ends above the limit, the launcher prints
`needs refinement` with the interval and the residual (and sets `needs_refinement` in its closing
JSON line): the calculation finished, but do not use the results until a finer setting confirms
them. More sweeps cure sweeps that had not settled; they do not make four intervals enough for a
shock that needs eight, which only the comparison with `reference` shows.

**A check from outside the solver.** The solver follows the linearised equations of the model. The
model behind them is written in levels, with demands of constant elasticity of substitution, and at
the true solution those levels equations hold exactly whatever the size of the shock. After every
run the launcher evaluates them at the end state — the composite of domestic and imported goods for
private households, government, investment and firms, imports by source with their composite price,
and the shares of the endowments in value added — from the database before, the updated database and
the solved price and quantity changes, and prints the largest gap:

```text
behaviour check: 150 values of the demand equations in levels, largest gap -4.3e-5 per cent (imports by source: quantity, mnfcs|row|row), 0 above 0.01
```

`results\behaviour_check.csv` has one line per group. A gap is in per cent of a price or quantity, or
in percentage points of a share; gaps of 0.0001 or less are the precision of the stored data. On the
3×3 example a cut of 90 per cent in the power of a tariff solved at the `fast` setting without the
extra sweeps gives a largest gap of 0.23 with 14 values above 0.01 (and 75 results outside the
yardstick against the reference run); with the extra sweeps the gap is 0.002 and 2 results are
outside. On GTAP 12b the check covers 2.5 million values in a few seconds: the largest gap of an
ordinary run (EU–Thailand) is 0.0004; a cut of 95 per cent solved at `fast` without the extra sweeps
shows 0.08 with 7 values above 0.01 and 80 results outside the yardstick, and with the extra sweeps
(four were taken) no result is outside. The check covers the demand side of the standard model; a group whose names a changed model
lacks, or whose technical-change variables a scenario shocks, is left out and said so. It is a
warning light, not a proof: a run can pass it and still differ from the reference in a few results. For a new kind of shock or database, compare the `accurate` setting against `reference` as
shown under [Compare two runs](#compare-two-runs). The technical paper documents the agreement with
GEMPACK on seven cases and a stress test with tariff cuts of up to 95 per cent.

## The full database on 32 GB

64 GB is the comfortable size for the full GTAP Data Base, but it is not the least: the full GTAP 12b
database was prepared and run on a **32 GB laptop** (12 December 2026: Intel Core i7-6700HQ of 2015,
4 cores, 31.9 GB, Windows 10, Julia 1.11.3, version 1.2.1 of the solver, whose solving code is that of
this version). The commands were those of this README, with no option changed.

| | 32 GB laptop (i7-6700HQ) | Benchmark machine (Core Ultra 9 185H, 64 GB) |
|---|---:|---:|
| Preparation, once per database | 47 minutes (matrix 3.5, factor 43) | about 10 minutes |
| First run (it also compiles the model's code) | 20 minutes | about 4 minutes |
| Later runs, `accurate` | 12.5 minutes (solve 11) | about 3 minutes |
| Most memory in use (commit charge of the machine) | 45.7 GB, of which the solver 37 GB | about 50 GB |

It works, about four times slower. The results are the same: stage residuals of 1e-5, no extra sweeps,
the check against the demand equations at 0.0004 per cent as on the benchmark machine, and two runs
agreeing on all 558,424 results. Less than 32 GB has not been tried.

A run needs more memory than such a machine has, so it fits only because Windows enlarges the pagefile
while it runs (in the test from 5 to 19 GB; only 2 GB of it was really used, so the time lost is the
older processor's, not the disk's). The margin is thin: free memory (commit charge) fell to 4.6 GB, and
the launcher stops a run below 3 GB. **To make it work, and faster**, most important first:

1. **Let the pagefile grow.** Leave it "System managed" (the Windows default) with at least 30 GB free
   on that drive, or give it a fixed size of 32 GB or more (System > Advanced system settings >
   Performance > Advanced > Virtual memory; needs a restart). With a small fixed pagefile the memory
   guard stops the run.
2. **Close other programs**, web browsers first, and run one solve at a time.
3. **Keep the work folder on a local SSD**, never a cloud-synced folder, and the pagefile on an SSD.
4. **Laptops: plug in the power adapter.**
5. **Use `--setting fast`** once a kind of scenario has passed against `reference`: about a quarter
   less time.
6. **If the guard still stops a run**: `--heap-hint 10G` and `--guard-gb 1.5`. Neither was needed in
   the test, so neither was tried there.
7. **Aggregate when the question allows it** ([Your own aggregation](#your-own-aggregation)): a
   10×10 aggregation solves in seconds on any machine.

## Versions

The file `VERSION` holds the version of the solver; [CHANGELOG.md](CHANGELOG.md) lists what each
version added and when, back to the first publication. Each version is a tag of the repository:

| Version | Date | In one line |
|---|---|---|
| 1.4.1 | 12 December 2026 | Documents: the full database tested on a 32 GB laptop (it runs, four times slower), and what helps there |
| 1.4.0 | 12 December 2026 | Guides for AI coding agents, Codex included (`AGENTS.md`, `docs/agents/`); `report_issue.jl` to report problems on GitHub |
| 1.3.0 | 12 December 2026 | Your own aggregation of the GTAP Data Base (`aggregate.jl`) |
| 1.2.1 | 11 December 2026 | Documents: the guide as a set-up and three routes (demo, standard model, your own model) |
| 1.2.0 | 11 December 2026 | A changed model condensed from its text; more sweeps where needed; the check against the demand equations; versions |
| 1.1.0 | 11 December 2026 | Running a changed model, worked example, checks of a model folder |
| 1.0.1 | 10 December 2026 | Julia 1.13: preparation as fast as on 1.11; times measured again; how to cite |
| 1.0.0 | 8 December 2026 | First public version, the state of the technical paper (tag `paper-r1`) |

`julia run_fast.jl --version` and `julia prepare.jl --version` print the version; the closing JSON
line of each call and `configuration.json` of each run carry it as `solver_version`, so a result can
always be traced to the code that made it. `git checkout v1.1.0` gives the solver as it was then.
Closures prepared with an earlier version stay valid.

## Troubleshooting

**Something not listed here, or a result that looks wrong?** Please report it on
[GitHub issues](https://github.com/AlexiKravchenko/gtap-fast-solver/issues). `report_issue.jl` drafts
the report with every detail needed — versions, machine, command, error, settings, the end of the logs —
and prints a link that opens the issue filled in; nothing is sent until you submit it, and no data of
the database goes into it:

```powershell
julia run_fast.jl --name mine ... 2>&1 | Tee-Object error.txt
julia report_issue.jl --command "julia run_fast.jl --name mine ..." --error-file error.txt --run D:\gtap_work\runs\mine
```

AI coding agents working with the solver are asked (in `AGENTS.md`) to offer you such a report when
something fails.

- **The wrapper does not load**: `packages/PardisoILP64/deps/deps.jl` must exist (it is in the
  repository). If Julia still cannot find MKL, run
  `julia --project=package -e "using Pkg; Pkg.build(\"Pardiso\")"`.
- **A run stops with the memory guard**: close other programs, run one solve at a time, or lower
  the heap-size hint, for example `julia run_fast.jl --heap-hint 10G ...` (see `--guard-gb` above).
  On a machine with less than 64 GB the pagefile must be able to grow:
  [The full database on 32 GB](#the-full-database-on-32-gb).
- **A linear solve fails to reach its tolerance** (120 iterations): it is restarted once without a
  starting guess; if it fails again the run stops with an error. Seen so far only far beyond the
  stress-test shocks.
- **Slow first run**: the first run of a new model or database compiles its generated code (about a
  minute) and keeps it; after a change in `scripts/` the launcher rebuilds the package once
  (about two minutes).

## Licence and data

The code of this repository — the launchers, the solver (`scripts/`, `package/`) and the
documentation — is under the **MIT licence** (`LICENSE`). Third-party material distributed with it
keeps its own terms: the model files in `model/` are GTAP's, published by the Center for Global
Trade Analysis as a public download (the resource record and access date are referenced in
`model/README.md`); the small database in `example_3x3/` is the teaching aggregation shipped
publicly with RunGTAP 3.75 (GTAP Data Base version 4; provenance in `example_3x3/README.md`); and
the PARDISO wrapper (`packages/PardisoILP64/`) carries the MIT licence of Pardiso.jl's own authors.
The GTAP Data Base itself is licensed separately by the Center for Global Trade Analysis and is not
included.
