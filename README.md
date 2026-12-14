# gtap-fast-solver

A fast solver, written in Julia, for the standard GTAP model (version 7) on full-size databases.

On the full GTAP 12b Data Base (163 regions, 65 sectors) a scenario solves in **about a minute and
a half**, after a one-time preparation of about nine minutes. GEMPACK with Gragg's method takes 17 to
73 minutes for the same cases on the same machine, depending on its setting. All 643,184 results
compared per case agree with a finer reference solution, within the yardstick defined under
[Check a run](#check-a-run).

The solver follows the path from the old equilibrium to the new one by Gauss–Legendre collocation of
order six, with the data carried in logarithms. The matrix of the model is factorized **once** per
database; that factor then preconditions an iterative linear solver (flexible GMRES) at every later
step, for every scenario and for other closures. Nothing is factorized during a run. The method, the
benchmark and the accuracy checks are documented in
[ESCAP Working Paper ESCAP/2-WP/177](https://hdl.handle.net/20.500.12870/11090); please
[cite it](#how-to-cite) if you use the solver. The paper describes the solver as first published;
what has been added since is summarised [below](#since-the-working-paper).

- **New here?** The [installation guide](https://alexikravchenko.github.io/gtap-fast-solver/) goes
  step by step, with screenshots and the output to expect: a set-up done once, then one of three
  routes — run the demo, use the standard model on your database, or make a model of your own.
- **This page** is the reference: every command and option.
- **Version 1.8.1.** [CHANGELOG.md](CHANGELOG.md) says what each version added.

## Requirements

- **Julia 1.11 or newer** (from [julialang.org](https://julialang.org/downloads); the current stable
  release is fine). It is tested on Julia 1.11, 1.12 and 1.13; a run of the full database takes about
  2 seconds longer on 1.12 and about 6 on 1.11 than on 1.13, where the times of this page were taken.
  Julia fetches the solver's packages itself, in pinned versions, Intel's Math Kernel Library with
  PARDISO among them; nothing else is installed. (For those who know GTAP's usual tools: GEMPACK and
  GTAPAgg are not needed for any step.)
- **Windows 10 or 11.** The commands below are PowerShell. Other systems are untested.
- **A GTAP database**: `basedata.har`, `default.prm` and `sets.har` of the aggregation to solve. The
  GTAP Data Base is licensed by the
  [Center for Global Trade Analysis](https://www.gtap.agecon.purdue.edu/) and is **not part of this
  repository**. The [small example](#try-it-without-the-gtap-data-base) needs no licence.

**Memory and disk** depend on the size of the database:

| Database | Unknowns | Memory of a run | Disk, work folder | Preparation, once | A run |
|---|---:|---:|---:|---:|---:|
| Full GTAP 12b, 163 regions × 65 sectors | 558,424 | about 50 GB (a 64 GB machine) | 25 GB | about 9 minutes | about 1.5 minutes |
| GTAP 12b aggregated to 10 × 10 | 5,287 | under 4 GB | 22 MB | 1.5 minutes | 11 seconds |
| The 3 × 3 example | 716 | under 4 GB | 3 MB | 1.5 minutes | 8 seconds |

Measured on a laptop with an Intel Core Ultra 9 185H and 64 GB, from the command to its end. For the
two small databases nearly all of the time is Julia starting and, in the preparation, compiling the
solver on first use; their solves take about a second. The full database also runs on 32 GB, about
three times slower ([below](#the-full-database-on-32-gb)); with less memory,
[aggregate it](#your-own-aggregation). Run one solve at a time. The solver has also been run on 77
GTAPv7 examples of RunGTAP 3.75's course versions.

## Install

```powershell
git clone https://github.com/AlexiKravchenko/gtap-fast-solver.git
cd gtap-fast-solver
julia --project=package -e "using Pkg; Pkg.instantiate()"
```

The last command downloads the pinned Julia packages. It is needed once and is the only step that
needs the Internet. On a Julia newer than 1.11 it first warns that the manifest "was resolved with a
different julia version": expected, not an error. The `--project=package` flag is needed only here;
the launchers pick up that environment themselves, so from here on plain `julia run_fast.jl ...` is
right.

## Try it without the GTAP Data Base

`example_3x3/` holds a complete small example: the GTAP short-course aggregation of Sub-Saharan
Africa, the EU and the Rest of the World, with food, manufactures and services, and two textbook
experiments. Five commands prepare it, run it and check the run
([example_3x3/README.md](example_3x3/README.md), or route A of the guide). The database is for
testing and learning only, not for analysis.

## Set the folders

Copy `paths.example.toml` to `paths.toml` in the repository root (next to `run_fast.jl`) and set two
entries:

```toml
database = 'C:\gtap\gtap12b'    # basedata.har, default.prm, sets.har
work     = 'D:\gtap_work'       # the solver writes here: prepared\, runs\, kept_code\
```

Keep both on a local disk, not in a cloud-synced folder. The optional entries are described in
`paths.example.toml`; every folder can also be given on the command line of one call, and
`--paths FILE` names another settings file.

## Scenario files and scope files

The solver takes command files in the language GTAP users know from RunGTAP, split in two:

- A **scenario file** holds the shocks of one experiment, one line per shock
  (`Shock tms("cmd","src","dst") = -42.0;`).
- A **scope file** says for which closure and which shocked variables the matrix is laid out. It
  holds the closure and one shock line for every variable element that *any* scenario will shock
  (the value there does not matter). One scope file serves many scenarios: a scenario may shock
  fewer elements than its scope file lists, not more.

A closure other than the standard one is written with `Swap` lines, in the scope file and again in
each scenario file. `scenarios/` has working examples; to run your own experiment, copy the pair
closest to it and edit the shock lines.

## Prepare the database (once)

```powershell
julia prepare.jl standard --scope scenarios\scope_standard.cmf
```

This assembles the matrix of the database under the standard closure and factorizes it. A closure
with swaps has its matrix assembled once as well, into a folder of its own:

```powershell
julia prepare.jl closure --scope scenarios\scope_eu_tha_rigid.cmf --out D:\gtap_work\prepared\closure_eu_tha_rigid
```

A prepared folder belongs to its database, model, scope file, Julia minor version and copy of the
solver: after an update of Julia (say 1.13 to 1.14), or with another download of the solver, prepare
again. Nothing prepared is ever overwritten.

The factor can be made of the matrix by rows or by columns. By rows it is applied on all threads;
which of the two is the better preconditioner depends on the database. The preparation makes it by
rows and, if PARDISO had to perturb a pivot, tries the other form and keeps the better one
(`--factor-form rows` or `columns` decides it by hand). For GTAP 12b the factor by rows is kept.

**A folder prepared with a version before 1.6.0** still works, at the speed of before: its factor is
by columns. One command tries a factor by rows and keeps it if it is the better one, as it is for
GTAP 12b, where runs are then an eighth to a quarter shorter (once: 7 minutes on the benchmark
machine, 30 on a 32 GB laptop, and 15.6 GB of disk):

```powershell
julia prepare.jl factor --scope scenarios\scope_standard.cmf
```

It is written beside the old one, in `factor_rows\`, and runs take it from then on; the folder
`factor\` can then be deleted.

## Run a scenario

```powershell
julia run_fast.jl --name eu_tha --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
```

Results go to `<work>\runs\<name>\results` (`julia_integrated_solution.csv` holds every variable the
condensed model keeps), the options of the run to `configuration.json` beside them, the log to
`solve.log`. The first run after a preparation also compiles the model's generated code, about a
minute, and keeps it.

A closure with swaps names its prepared folder:

```powershell
julia run_fast.jl --name eu_tha_rigid --scenario scenarios\eu_tha_rigid.cmf --scope scenarios\scope_eu_tha_rigid.cmf --closure D:\gtap_work\prepared\closure_eu_tha_rigid
```

Several scenarios can share one Julia process, which saves the start-up: each after the first costs
its solve plus a few seconds. Names and files are paired in order:

```powershell
julia run_fast.jl --name eu_tha gbr_ind --scenario scenarios\eu_tha_standard.cmf scenarios\gbr_ind_standard.cmf --scope scenarios\scope_standard.cmf
```

## Check a run

Three things say whether a run can be used.

**1. The launcher's closing lines.** The last line is a JSON record with `"exit": 0` and
`"needs_refinement": false` for a good run. When the residual of an interval is still above 0.005
after the sweeps of the setting, the interval is swept again, up to three more times
(`--extra-sweeps`). If it still ends above the limit, the launcher prints `needs refinement`: the
calculation finished, but do not use the results until a finer setting confirms them.

**2. The behaviour check**, a test from outside the solver. The solver follows the linearised
equations of the model; the model behind them is written in levels, and at the true solution its
demand equations hold exactly whatever the size of the shock. After every run the launcher evaluates
them at the end state and prints the largest gap:

```text
behaviour check: 150 values of the demand equations in levels, largest gap -4.3e-5 per cent (imports by source: quantity, mnfcs|row|row), 0 above 0.01
```

A gap is in per cent of a price or quantity, or in percentage points of a share; gaps of 0.0001 or
less are the precision of the stored data, and `0 above 0.01` is what a good run shows. On GTAP 12b
an ordinary run has a largest gap of 0.0004, and a run deliberately left unsettled shows 0.08 with
7 values above 0.01. The check covers the demand side of the standard model
(`results\behaviour_check.csv` has one line per group). It is a warning light, not a proof.

**3. A comparison with the `reference` setting**, for every new kind of scenario or database. The
reference setting halves the intervals, so agreement shows that four intervals carry the shock:

```powershell
julia run_fast.jl --name eu_tha_ref --setting reference --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
julia compare_runs.jl D:\gtap_work\runs\eu_tha D:\gtap_work\runs\eu_tha_ref
```

Two runs are compared result by result. A result is **outside the yardstick** when the two values
differ by more than a floor (0.01 for percentage changes, 1.0 for results in US$ million) *and* by
more than 2 per cent of the larger of the two. Exit code 0 means no result is outside; `--cells` and
`--out` write the differing results and the summary to CSV files. Comparing `accurate` with `fast`
cannot replace this: both use the same intervals.

Every linear solve is tested against the current matrix in double precision, with each equation
divided by the size of its row, so that the equations of the smallest flows count like those of the
largest; a solve that ends has met its tolerance in that measure. Each run writes its residuals
(`results\collocation_accuracy.csv`) and iteration counts (`nonlinear_passes.csv`). The technical
paper documents the agreement with GEMPACK on seven cases and a stress test with tariff cuts of up
to 95 per cent.

## Settings and options

| Option | Default | What it does |
|---|---|---|
| `--setting` | `accurate` | `accurate` = 4 intervals × 3 sweeps; `fast` = 4 × 2 with looser linear solves, about a quarter less time and slightly less exact; `reference` = 8 intervals × up to 6 sweeps, the finer run the other two are judged by. |
| `--shock-path` | `geometric` | How a shock moves from 0 to its full size: `geometric` grows the shocked level at a constant rate; `level` moves it in a straight line in levels, as GEMPACK does. The main results agree either way; path-dependent results (the welfare decomposition, price indexes under very large shocks) match GEMPACK's on `level`. |
| `--closure` | — | The prepared folder of a closure with swaps. |
| `--extra-sweeps` | `3` | The most sweeps added to an interval whose residual is still above the limit; `0` adds none. |
| `--refine-limit` | `0.005` | That limit. A run that ends an interval above it is marked `needs refinement`. |
| `--behaviour-check` | `on` | The check of the end state against the demand equations in levels. A few seconds. |
| `--kept-directions` | `on` | The linear solves of a run keep the directions they found, and later solves use them: half the applications of the factor on GTAP 12b, for 3 GB of memory (6 GB when very large shocks fill the store). `off` gives the same results without them; a run on GTAP 12b then takes a fifth to a quarter longer. A model of fewer than 50,000 unknowns never uses them. |
| `--diagnose` | `on` | After a run that stopped or needs refinement: what failed, why, and what to do ([Troubleshooting](#troubleshooting)). A run that ends well is not touched. |
| `--heap-hint` | `18G` | Julia's heap-size hint for the solver process. Lower it (`10G`) when memory is tight. |
| `--guard-gb` | `3.0` | The launcher stops a run when free memory (commit charge) falls below this many GB. |
| `--paths` | `paths.toml` | Another settings file for one call. |
| `--model-dir` | `model/` | A model folder of your own for one call. |
| `--dry-run` | — | Writes the command files only, runs nothing. |
| `--version` | — | Prints the version of the solver. |

`julia run_fast.jl --help` lists every option, among them three kept for measurement and for
replicating the paper: `--factor-precision double` (a factor in double precision, made with
`prepare.jl factor`: the same results, 7 to 15 per cent slower), `--factor-form columns` (the factor
of the form made before version 1.6.0, where a folder has both), `--integrated-reports on` (two more
reports integrated along the path, for a database with a region named `usa`; the paper's benchmark
runs were made with it) and `--acceleration on` (an acceleration step that was measured to gain
nothing).

The launcher opts its process out of Windows power throttling, without which a run can take twice as
long, and keeps compiled code between runs.

## Your own aggregation

Most questions do not need every region and sector, and a database aggregated to what the question
needs runs on an ordinary laptop in seconds. `aggregate.jl` makes the aggregation:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --write-mapping my_aggregation.agg
```

writes a mapping file that keeps every region, sector and endowment as it is. Edit it: name the new
regions, sectors and endowments, and say on each line where each element of the database goes. Then
aggregate, in about ten seconds:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --mapping my_aggregation.agg --out C:\gtap\my_aggregation
```

Point `database` of a settings file at the new folder, write a scope file with the new names, and
prepare and run as above. The mapping file has the layout of GTAPAgg's `.agg` files, so one made
with GTAPAgg, or the `default.agg` that comes with the GTAP Data Base, works as it is. Flows are
summed and elasticities averaged with the weights GTAP's own aggregation programs use: on GTAP 12b
and its 10 × 10 `default.agg` every array equals that of GTAP's FlexAgg to the precision of the
files. [aggregations/README.md](aggregations/README.md) works a 10 × 10 through from start to end
and lists the rules.

## The full database on 32 GB

The full GTAP 12b database runs on a laptop with 32 GB (Intel Core i7-6700HQ, 4 cores, Windows 10,
Julia 1.11), with the commands of this page and no option changed: about three times slower than on
the benchmark machine, with the same results.

| | 32 GB laptop | 64 GB benchmark machine |
|---|---:|---:|
| Preparation, once | 47 minutes | about 9 minutes |
| A run | about 5 minutes | about 1.5 minutes |

The laptop's preparation was timed with an earlier version; with this one, its factor alone took 30
minutes. A folder prepared with an earlier version is accepted as it is.

A run needs more memory than the machine has (52.5 GB were in use at the peak, 41.5 GB of them by
the solver), so it fits only because Windows enlarges the pagefile, to 27 GB in the test. Less than
32 GB has not been tried. What helps, most important first:

1. **Let the pagefile grow.** Leave it "System managed" (the Windows default) with at least 30 GB
   free on that drive, or give it a fixed size of 32 GB or more. With a small fixed pagefile the
   memory guard stops the run.
2. **Close other programs**, web browsers first; run one solve at a time; plug in the power adapter;
   keep the work folder and the pagefile on a local SSD.
3. **Use `--setting fast`** once a kind of scenario has passed against `reference`, and
   **`--kept-directions off`**, which frees 3 GB (the same results, more work for the solver).
4. **If the guard still stops a run**: `--heap-hint 10G` and `--guard-gb 1.5`. Or
   [aggregate](#your-own-aggregation).

## Using your own model

`model/` holds the standard GTAP model, version 7. To run a changed version you need only its two
text files:

1. Copy `model\gtapv7.tab` and `model\gtapv7.sti` to a folder of your own and change `gtapv7.tab`
   there, above the comment `END OF GTAP model equations`.
2. Name the folder with the `model` entry of the settings file, or with `--model-dir` for one call,
   and prepare the database again for it.

At the first call the solver condenses the model itself, leaving out and substituting variables as
`gtapv7.sti` says, in about two seconds; it does so again after every change of either file, and
then asks for the closures to be prepared again. A model it cannot condense (an equation that is not
linear in the variables, for example) is refused with the equation named.

[example_3x3/changed_model/README.md](example_3x3/changed_model/README.md) works a change through
on the small example, a supply of capital that responds to its real rental rate, with the results to
expect. [model/README.md](model/README.md) says what a changed model may contain, what the solver
checks, and how to use files compiled by TABLO instead.

## Troubleshooting

**The launcher explains a failure itself.** After a run or a preparation that failed it prints a
diagnosis: what failed, why, and what to do (also written to `results\diagnosis.txt`;
`--diagnose off` switches it off). It knows these cases:

- a prepared folder that does not belong to this model, database, scope file, Julia minor version or
  copy of the solver (`Native matrix cache ... differs`): prepare again into a new folder;
- `Swap` lines that differ between the scenario and the scope file, which it names, or a scenario
  with swaps run without `--closure`;
- a swap or a shock on a variable the condensed model does not keep, and swaps that make no closure
  the model can solve;
- a shock outside the scope file, with the elements named;
- the memory guard, with what the shocks of the scenario take;
- a changed model with statements where the solver does not read them;
- a region that cannot follow a very large shock (next paragraph).

**A very large shock that one region cannot follow.** The run stops (`GMRES failed`,
`Non-finite ...`) or ends with `needs refinement` and a residual near 1. The diagnosis names the cell
and the region, gives the figures of the base data behind it and writes out the swap that takes the
region out of the mechanism at fault:

```text
Cells that carried the largest stage residual after a sweep (limit 0.005):
  VDIP(ele,lbn)  residual 1.0 (interval 1, sweep 1); base value US$ 6.819 m
...
What is known to cause this, and the swap to try:
  lbn (investment): gross investment is US$ 450.0 m against depreciation of US$ 2.9 bn: net investment is negative, ...
      Swap cgdslack("lbn") = qinv("lbn");
```

Two patterns are known: gross investment below depreciation (`Swap cgdslack("r") = qinv("r");` holds
the region's real investment at its base level) and saving that is negative and large against
consumption (`Swap dpsave("r") = qsave("r");` holds its real saving). In GTAP 12b, United States
tariffs of up to 145 per cent stop on Lebanon for the first reason and then on Kyrgyzstan for the
second; with both swaps the run solves in under four minutes and agrees with the `reference` setting
in every result. Add the lines to the scope file and to each scenario file, prepare the closure and
run with `--closure`. The region's own results then rest on that assumption, which is yours to
accept.

**An error the diagnosis does not know, or a result that looks wrong?** Please report it on
[GitHub issues](https://github.com/AlexiKravchenko/gtap-fast-solver/issues). `report_issue.jl`
drafts the report with every detail needed (versions, machine, command, error, settings, the end of
the logs) and prints a link that opens the issue filled in. Nothing is sent until you submit it, and
no data of the database goes into it:

```powershell
julia run_fast.jl --name mine ... 2>&1 | Tee-Object error.txt
julia report_issue.jl --command "julia run_fast.jl --name mine ..." --error-file error.txt --run D:\gtap_work\runs\mine
```

Three things the diagnosis does not cover:

- **The PARDISO wrapper does not load**: `packages/PardisoILP64/deps/deps.jl` must exist (it is in
  the repository). If Julia still cannot find MKL, run
  `julia --project=package -e "using Pkg; Pkg.build(\"Pardiso\")"`.
- **A slow first run**: the first run of a new model or database compiles its generated code and
  keeps it; after an update of the solver the launcher rebuilds its package once (about two
  minutes).
- **Everything is slow, or stalls reading files**: a laptop on battery, or the package, database or
  work folder in a cloud-synced directory.

## Repository contents

| Folder / file | What it is |
|---|---|
| `run_fast.jl` | The launcher: runs one or more scenarios. |
| `prepare.jl` | One-time preparation of a database and of closures with swaps. |
| `compare_runs.jl` | Compares two runs result by result against the yardstick. |
| `aggregate.jl` | Aggregates a GTAP Data Base to the regions, sectors and endowments you choose. |
| `report_issue.jl` | Drafts a problem report for GitHub issues. |
| `launcher_common.jl`, `paths.example.toml` | Shared helpers of the launchers; the template of the settings file. |
| `scripts/`, `package/` | The solver, and the same code wrapped as a Julia package so that compiled code is kept between runs. |
| `packages/PardisoILP64/` | PARDISO wrapper (Pardiso.jl 1.1.2 for MKL with 64-bit integers). |
| `model/` | The standard GTAP model, version 7 (`model/README.md` has the provenance). |
| `example_3x3/` | The small example with its database, and in `changed_model/` a changed model worked through. |
| `scenarios/` | Full-database scenario and scope files: three FTAs, each under the standard closure and a closure with swapped factor-market variables. |
| `aggregations/` | A worked aggregation of GTAP 12b to 10 regions × 10 sectors, with its scope and scenarios. |
| `replication/` | The technical paper's replication set: the source tables behind its numbers and the scripts of two experiments. |
| `docs/` | The installation guide (`index.html`) and, in `agents/`, guides for AI coding agents. |
| `AGENTS.md`, `CLAUDE.md` | Where AI coding agents (Codex, Claude Code, Copilot and others) start. |
| `VERSION`, `CHANGELOG.md`, `CITATION.cff`, `LICENSE` | The version, what each version added, how to cite, the licence. |

## Since the working paper

The working paper documents the solver as first published, version 1.0. The paper cannot be changed
now; the solver has been upgraded since. The method is the one the paper describes, and the paper's
comparison with GEMPACK stands as measured. What has been added:

| | |
|---|---|
| **Speed** | The stored factor is applied on all threads, the three evaluations of a sweep no longer wait for each other, and a linear solve reuses the search directions of earlier solves, which halves its work. |
| **A stricter rule for the linear solves** | Residuals are measured with each equation divided by the size of its row, so the equations of the smallest flows are solved to the same tolerance as those of the largest. |
| **Your own model without GEMPACK** | The solver condenses a changed `gtapv7.tab` itself ([Using your own model](#using-your-own-model)). |
| **Safeguards** | More sweeps for an interval that has not settled, a check of the end state against the demand equations in levels, and a diagnosis of a failed run with the closure swap to try ([Check a run](#check-a-run), [Troubleshooting](#troubleshooting)). |
| **Smaller machines** | Aggregation of the database in Julia ([Your own aggregation](#your-own-aggregation)); the full database also runs on 32 GB. |
| **For AI coding agents** | `AGENTS.md` and `docs/agents/`. |

The EU–Thailand case of the paper on GTAP 12b, from the command to its end:

| | At the time of the paper | Now |
|---|---:|---:|
| A run at `accurate`, benchmark laptop (the paper's figures) | 184 to 186 seconds | 88 to 90 seconds |
| A run at `fast`, benchmark laptop (the paper's figures) | 131 to 139 seconds | 68 to 71 seconds |
| A run at `accurate`, a 32 GB laptop (not in the paper) | 12.5 minutes | about 5 minutes |

Then and now, no result is outside the yardstick against the reference setting.
[CHANGELOG.md](CHANGELOG.md) says what each version added.

## Versions

The file `VERSION` holds the version of the solver and [CHANGELOG.md](CHANGELOG.md) what each
version added. `julia run_fast.jl --version` prints it, and every run records it as `solver_version`
(in `configuration.json` and in the launcher's closing line), so a result can be traced to the code
that made it. Each version is a tag of the repository: `git checkout v1.1.0` gives the solver as it
was then. Folders prepared with an earlier version stay valid.

## How to cite

If you use this solver in your work, please cite the technical paper that documents it:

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

GitHub's **Cite this repository** button gives the same reference without the series number. Please
cite the GTAP model and Data Base as well, as the Center for Global Trade Analysis asks;
`model/README.md` gives the model's reference.

## Licence and data

The code of this repository (the launchers, the solver and the documentation) is under the **MIT
licence** (`LICENSE`). Third-party material distributed with it keeps its own terms: the model files
in `model/` are GTAP's, published by the Center for Global Trade Analysis as a public download
(`model/README.md`); the small database in `example_3x3/` is the teaching aggregation shipped
publicly with RunGTAP 3.75 (`example_3x3/README.md`); and the PARDISO wrapper carries the MIT licence
of Pardiso.jl's own authors. The GTAP Data Base itself is licensed separately by the Center for
Global Trade Analysis and is not included.
