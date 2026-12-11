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

The compiled standard model comes with the solver, so **no GEMPACK installation is needed** to
prepare a database or run a scenario. GEMPACK's TABLO is needed only to compile a *changed* model
(see [Using your own model](#using-your-own-model)).

**New here?** A step-by-step visual **installation guide** — from download to a full-scale
simulation, with screenshots, expected output and troubleshooting — is at
**<https://alexikravchenko.github.io/gtap-fast-solver/>** (`docs/index.html` of this repository).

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
| `launcher_common.jl` | Shared helpers of the three scripts (standard library only). |
| `paths.example.toml` | Template for the settings file `paths.toml`. |
| `scripts/` | The solver itself (19 Julia files). |
| `package/` | The same solver wrapped as a Julia package, so compiled code is kept between runs. |
| `packages/PardisoILP64/` | PARDISO wrapper (Pardiso.jl 1.1.2 for MKL with 64-bit integers, MIT licence). |
| `model/` | The standard GTAP model, version 7, already compiled (`model/README.md` has details and full provenance). |
| `scenarios/` | Example scenario and scope files: three FTAs, each under the standard closure and a closure with swapped factor-market variables. These need the licensed GTAP Data Base. |
| `example_3x3/` | A complete small example — database included — to test the solver **without** the GTAP Data Base (`example_3x3/README.md`), and in `example_3x3/changed_model/` a changed version of the standard model worked through step by step. |
| `replication/` | The technical paper's replication set: the table-source CSV files behind every number of the paper, and the scripts of the adaptive-GEMPACK and common-shock-path experiments (`replication/README.md`). |
| `docs/` | The step-by-step visual installation guide, served at <https://alexikravchenko.github.io/gtap-fast-solver/>. |
| `CITATION.cff` | How to cite: the technical paper as the preferred citation (see [How to cite](#how-to-cite)). |

## Requirements

- **Julia 1.11 or newer** (from [julialang.org](https://julialang.org/downloads); the current
  stable release is fine). Nothing else has to be installed; the solver's packages, including
  Intel's Math Kernel Library with PARDISO, are fetched by Julia in pinned versions. The technical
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
  run one solve at a time. Tested on Windows 11 with 64 GB and with 128 GB. Smaller aggregations
  need far less, and the solver has been run on them: the 3×3 example in this repository, 77
  GTAPv7 examples of RunGTAP 3.75's course versions (482 to 2,208 unknowns after condensation,
  against 558,424 for the full database), and a 10×10 aggregation of GTAP 12b, on which it was
  benchmarked against the adaptive methods of GEMPACK 12.2 (technical paper, section 8.6).
- **Disk**: the work folder needs about 25 GB free for a full database, of which the prepared
  matrix and factor take about 18 GB.

## Try it without the GTAP Data Base

The repository carries a complete small example in `example_3x3/`: the classic GTAP short-course
aggregation — Sub-Saharan Africa, the EU and the Rest of the World, with food, manufactures and
services (GTAP Data Base version 4, shipped publicly with RunGTAP) — and two textbook experiments,
among them "10 per cent reduction in the power of the import tariff on food from SSA into the EU".
After [Install](#install) below, follow `example_3x3/README.md`: the preparation and each run take
seconds, and they exercise the whole pipeline — prepare, run, compare. The database is for testing
and learning only, not for analysis.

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

The solver takes GEMPACK-style command files, split in two:

- A **scenario file** holds the shocks of one experiment, one line per shock, in GEMPACK's
  command-file language (`Shock tms("cmd","src","dst") = -42.0;`).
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
| `--heap-hint` | `18G` | Julia's heap-size hint for the solver process. Lower it (for example `--heap-hint 10G`) when memory is tight. |
| `--integrated-reports` | `off` | `on` integrates the reports of the Section 301 study (qfe, and qxs to the region `usa`) along the path and writes them with the run. Needs a region named `usa` in the database; results do not depend on it. |
| `--guard-gb` | `3.0` | The launcher stops a run when free memory (commit charge) falls below this many GB. |
| `--paths` | `paths.toml` | Another settings file for one call. |
| `--model-dir` | `model/` | A model folder of your own for one call. |
| `--dry-run` | — | Writes the command files only, runs nothing. |

The launcher also opts its process out of Windows power throttling (without that a run can take
twice as long) and keeps compiled code between runs.

## Using your own model

`model/` holds the standard GTAP model, version 7, already compiled: GTAP's `gtapv7.tab` and
`gtapv7.sti`, and the two files TABLO wrote when it compiled the model (`gtapv7.axt`,
`gtapv7.axs`), plus the base command file `standard.cmf`. To run a changed version of the model:

1. Copy `gtapv7.tab` and `gtapv7.sti` to a folder of your own and change `gtapv7.tab` there,
   above the comment `END OF GTAP model equations`.
2. Compile it there with GEMPACK's TABLO: `tablo -sti gtapv7.sti`. Any GEMPACK licence will do,
   including the free trial (<https://www.copsmodels.com/gpeidl.htm>): with an executable-image
   licence, change the line `wfp` of `gtapv7.sti` to `pgs` first, and TABLO writes `gtapv7.gst` and
   `gtapv7.gss` instead of `gtapv7.axt` and `gtapv7.axs`. The solver reads either pair.
3. Name the folder with the `model` entry of the settings file, or with `--model-dir` for one call,
   and prepare the database again for it.

`example_3x3/changed_model/README.md` works this through on the small example — a supply of capital
that responds to its real rental rate — with the results to expect; on that example the solver and
GEMPACK's GEMSIM agree on every result. `model/README.md` says what a changed model may contain.
`prepare.jl` and `run_fast.jl` check the model folder before anything else, including that its
compiled files were compiled from the `gtapv7.tab` and `gtapv7.sti` beside them;
`configuration.json` of a run records which model was used.

## Accuracy

Every linear solve is tested against the current matrix in double precision, so a solve that ends
has met its tolerance whatever the quality of the preconditioning factor. Each run writes its
residuals (`results\collocation_accuracy.csv`) and its iteration counts (`nonlinear_passes.csv`).
When the stage residual after the last sweep of an interval is above 0.005, the launcher prints
`needs refinement` with the interval and the residual (and sets `needs_refinement` in its closing
JSON line): the calculation finished, but do not use the results until a finer setting confirms
them. For a new kind of shock or database, compare the `accurate` setting against `reference` as
shown under [Compare two runs](#compare-two-runs). The technical paper documents the agreement with
GEMPACK on seven cases and a stress test with tariff cuts of up to 95 per cent.

## Troubleshooting

- **The wrapper does not load**: `packages/PardisoILP64/deps/deps.jl` must exist (it is in the
  repository). If Julia still cannot find MKL, run
  `julia --project=package -e "using Pkg; Pkg.build(\"Pardiso\")"`.
- **A run stops with the memory guard**: close other programs, run one solve at a time, or lower
  the heap-size hint, for example `julia run_fast.jl --heap-hint 10G ...` (see `--guard-gb` above).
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
