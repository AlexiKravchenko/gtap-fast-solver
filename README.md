# gtap-fast-solver

A fast solver, written in Julia, for the standard GTAP model (version 7) on full-size databases.

On the full GTAP 12b Data Base (163 regions, 65 sectors) a scenario solves in **about a minute and
a half**, after a one-time preparation of about nine minutes. GEMPACK with Gragg's method takes 17 to
73 minutes for the same cases on the same machine, depending on its setting. All 643,184 results
compared per case (the 558,424 unknowns of the model and the 84,760 demands for an endowment by a
sector) agree with a finer reference solution, within the yardstick defined under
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
- **Version 3.0.0.** [CHANGELOG.md](CHANGELOG.md) says what each version added, and what version 3 changed
  for the commands of version 2.

## Requirements

- **Julia, the current stable release** (from [julialang.org](https://julialang.org/downloads)). The
  solver is developed and tested on Julia 1.13, where the times of this page were taken. Julia 1.11
  and 1.12 ran its earlier versions and are no longer tested.
  Julia fetches the solver's packages itself, in pinned versions, Intel's Math Kernel Library with
  PARDISO among them; nothing else is installed.
- **Windows 10 or 11.** The commands below are PowerShell. Other systems are untested.
- **A GTAP database**: `basedata.har`, `default.prm` and `sets.har` of the aggregation to solve. The
  GTAP Data Base is licensed by the
  [Center for Global Trade Analysis](https://www.gtap.agecon.purdue.edu/) and is **not part of this
  repository**. The [small example](#try-it-without-the-gtap-data-base) needs no licence.

**Memory and disk** depend on the size of the database:

| Database | Unknowns | Memory of a run | Disk, work folder | Preparation, once | A run |
|---|---:|---:|---:|---:|---:|
| Full GTAP 12b, 163 regions × 65 sectors | 558,424 | about 50 GB (a 64 GB machine) | 25 GB | about 9 minutes | about 1.5 minutes |
| GTAP 12b aggregated to 10 × 10 | 5,287 | under 1 GB | 22 MB | 4 seconds | 4 seconds |
| The 3 × 3 example | 716 | under 1 GB | 3 MB | 4 seconds | 4 seconds |

Measured on a laptop with an Intel Core Ultra 9 185H and 64 GB, from the command to its end. For the
two small databases nearly all of that is Julia starting and loading the solver: the solve itself
takes 0.2 to 0.4 seconds, and a further scenario of the same call 0.04 to 0.2. A session keeps the solver
loaded between scenarios that come one after another ([Run a scenario](#run-a-scenario)). For a small database the launcher normally uses generic code. Most of it
is compiled with the solver. See [Choosing a setup](#choosing-a-setup) for larger batches. The full database
also runs on 32 GB, about three times slower
([below](#the-full-database-on-32-gb)); with less memory, [aggregate it](#your-own-aggregation). Run
one solve at a time.

## Install

```powershell
git clone https://github.com/AlexiKravchenko/gtap-fast-solver.git
cd gtap-fast-solver
julia --project=package -e "using Pkg; Pkg.instantiate()"
```

Without Git: download `gtap-fast-solver-<version>.zip` from the [latest release](https://github.com/AlexiKravchenko/gtap-fast-solver/releases/latest),
unpack it on a local disk and give the last command in the unpacked folder.

The last command downloads the pinned Julia packages. It is needed once and is the only step that
needs the Internet. Julia first warns that the manifest was "resolved with a different julia version"
and may recommend `Pkg.resolve()`: expected, not an error, and nothing to do. The `--project=package`
flag is needed only here; the launchers pick up that environment themselves, so from here on plain
`julia run_fast.jl ...` is right.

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

The solver takes GTAP command files, split in two:

- A **scenario file** holds the shocks of one experiment, one line per shock
  (`Shock tms("cmd","src","dst") = -42.0;`).
- A **scope file** says for which closure and which shocked variables the matrix is laid out. It
  holds the closure and one shock line for every variable element that *any* scenario will shock
  (the value there does not matter). One scope file serves many scenarios: a scenario may shock
  fewer elements than its scope file lists, not more.

A closure other than the standard one is written with `Swap` lines, in the scope file and again in
each scenario file. `scenarios/` has working examples; to run your own experiment, copy the pair
closest to it and edit the shock lines.

**An experiment of RunGTAP** (`.exp`) is a scenario file as it is, and the scope file of itself:

```powershell
julia prepare.jl standard --scope FullTar.exp
julia run_fast.jl --name full_removal --scenario FullTar.exp --scope FullTar.exp
```

Its shocks by sets are written out for the database, and the launcher says how many components each gives:

| Statement | Shock |
|---|---|
| `Shock tms(COMM,REG,REG) = target% 0 from file tms.shk;` | takes the ad valorem rates to 0 per cent |
| `Shock tms(COMM,"USA",REG) = rate% -50 from file tms.shk;` | halves them |
| `Shock tms(COMM,"USA",REG) = select from file my.shk;` | the values in the file (`.shk`, or a header array file with `header "H1"`) |
| `Shock aoall("Food",REG) = uniform 2;` | the same for all; `= 1 2 3;` gives one number for each element of one set |

The file is looked for beside the experiment and in the folder of the database. The one that RunGTAP makes for a tax
(`tms.shk`, `txs.shk`, `tfd.shk` ...) need not be there: the solver works out the same values from the database. An
argument is an element in quotation marks, a set of the model or one of an `xSet` statement with listed elements. The
method, the steps and the accuracy that the experiment asks of GEMPACK are not used.

Other statements have one form: `Shock variable("element", ...) = number ;` for one component,
`Swap a(...) = b(...) ;`, and whole variables in the `Exogenous` list. One of another form
(`ashock`, a missing semicolon) stops the launcher with its line. So do a statement it does not know (`Shok`, or `Exog` for `Exogenous`), a
component shocked twice and a scenario with an `Exogenous` list other than the base closure.
Statements about the solution method and about files are left alone.

## Estimate the wait and check the machine

Add `--estimate-only` to a preparation or a scenario command. The launcher reads the database
dimensions, expanded shocks and available resources. It starts no trial, preparation or solve.
With the paths set for the full database, try

```powershell
julia prepare.jl standard --scope scenarios\scope_standard.cmf --estimate-only
julia run_fast.jl --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --estimate-only
```

A scenario preview needs no run name. Without a prepared factor it includes an allowance for
preparing the standard model. You still run `prepare.jl` separately. The estimated time covers
the requested batch, including any planned calibration. The range is a planning allowance.
The first estimate uses measured reference cases and a short memory copy on this machine.
Repeat estimates can use recent timings of similar runs. First compilation, other work on the
machine, paging, changes to the model and extra sweeps can take the time outside the range.
The first call after an installation is estimated with five minutes and more for building the
solver package, which the installation has done already: it takes under a minute, and that
allowance does not count towards the warning below.

Every preparation and every run prints its estimate first and then goes on by itself, unless the
estimate carries a warning: the central estimate reaches **10 minutes** (`--long-minutes`), there may
be too little free RAM, Windows commit or disk space, or the drive cannot be checked. RAM and commit
are overlapping limits. Keep the guard allowance free in addition to the estimated commit: a run on a
small database is estimated at 2.6 GiB of commit, though the solver has half a gigabyte of memory in
use, and with the 3 GB of the guard it asks for 5.6 GiB free.

With a warning the launcher asks, at a terminal: type **P** and press Enter to proceed, **A** where it
is offered to save `proposal.agg` and stop, or Enter alone to cancel. Where there is no terminal (a
script, a scheduled task, the shell of an AI agent) it does not wait: it stops with exit status 2 and
`"cancelled": true` in its closing record. `--accept-long-run` goes on without the question in both
cases; the memory guard and the numerical checks stay in force. A warning and the question go to the
error stream. An estimate without a warning is ordinary output.

### Fit a scenario into less memory

The default `--memory-mode auto` checks the standard run against available RAM and Windows
commit, including the commit guard. When the standard plan exceeds either budget, the
launcher can use a smaller preconditioner. The first build uses one active stage at a time.
On a later run with a saved reduced factor, automatic mode can overlap the three stages
if the ordinary schedule would also overlap them and the revised RAM and commit estimates
fit. Otherwise it checks the lower-memory sequential plan and warns if capacity is short.

Prepare the standard closure once, using a single-precision factor stored by rows.
For an existing compatible preparation, use the same paths file. To preview the cost of
building the second factor and then run with it, use

```powershell
julia run_fast.jl --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --memory-mode reduced --estimate-only
julia run_fast.jl --name small_memory --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --memory-mode reduced
```

The first reduced run builds a second factor from the prepared matrix. Allow space for
both factors. Once the batch passes its checks the second factor stays in
`reduced_factors\` beside `kept_code\`. Each new worker verifies the saved handle, reconstructs
the omitted variables and checks a residual on the original matrix. The closing JSON record
reports the mode under `setup.memory_mode` and whether the cache was built or reused under
`reduced_cache`. The stored factors contain information from the database. Keep them on
trusted storage with the same access restrictions as the preparation.

For the lowest memory use choose `--memory-mode reduced` (sequential stages, 8G heap
hint). With a saved reduced factor on a large model, try `--memory-mode reduced
--stage-mode batched --estimate-only` to see the cost of overlapping the work (12G hint).
Each stage uses its own current matrix. They share one factor, so a linear solve can run
while the next matrix is assembled. The heap hint guides Julia's garbage collection and
does not cap the process. Override it with `--heap-hint`.

When the solver process fails with the reduced factor, the attempt keeps its diagnostic log and
the launcher tries once more with the standard factor and sequential stages, after checking the
memory for it. Where that does not fit, the call ends with exit status 2 and the record of the
attempt. A run that ended is not solved again: what its checks say does not depend on the factor.
A saved reduced factor that the solver refuses is named in the message; delete its folder and it is
made again. A memory-guard stop ends the call. Use `--memory-mode standard` to bypass the reduced
path.

Automatic reduction is limited to the built-in model, the standard closure and more than
10,000 unknowns. With memory selection on auto, a double-precision or column factor,
an explicit batched schedule or `--calibrate now` keeps the ordinary path.
Explicit reduced mode permits a smaller test
case and reports incompatible settings. The reduced factor does not lower the cost of
initially preparing the standard model. If preparation exceeds the machine's resources,
use an aggregation or prepare on a larger compatible machine.

For a proposed aggregation without a prompt, use

```powershell
julia run_fast.jl --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --suggest-map proposal.agg
```

The map keeps the regions and sectors named by active shocks, swaps and subtotal selectors,
the margin sectors and all endowments separate. A preparation protects the whole scope,
including zero shocks. Remaining places are ranked by equal weights on shares of baseline
value added and trade with the named economies, using world trade if none are named. The
proposal checks space for a fresh standard preparation and the batch. A map marked **For
review only** may still exceed the available resources. A broad shock may leave no reduction.
Review the pooled groups. Aggregation can change the answers, even for the named economies.
Use [Your own aggregation](#your-own-aggregation) to create a separate database. Check the
shock files, rebuild the scope for its labels and preview again before preparing it.

During a run the terminal shows the current phase, percentage, time elapsed and approximate
time left in that phase. For the solve it covers all scenarios in the batch, adjusting the
estimate as sweeps finish. A progress bar ends when its worker exits. Check the final report
for acceptance. `--progress on` prints occasional progress lines in a redirected log. The
closing JSON and the configuration of each run include the initial `estimate`.

## Prepare the database (once)

```powershell
julia prepare.jl standard --scope scenarios\scope_standard.cmf
```

This assembles the matrix of the database under the standard closure and factorizes it. A closure
with swaps has its matrix assembled once as well, into a folder of its own:

```powershell
julia prepare.jl closure --scope scenarios\scope_eu_tha_rigid.cmf --out D:\gtap_work\prepared\closure_eu_tha_rigid
```

A prepared folder belongs to its database, model, scope file and Julia minor version: after a change of
the database or the model, or after an update of Julia (say 1.13 to 1.14), prepare again, into a new folder
(`--out`, or another `work`). Another download of the solver can use it, and a later version too
([Versions](#versions) has the exceptions). A
run checks all of these, the three files of the database by their content, and stops when one differs.

A preparation writes only into a folder that has nothing under the names it uses (`matrix`, `factor*`,
`structure.jls`, `assemble.log`, `guarded.txt`, `preparation.json`); otherwise it stops before it touches
anything. The exception is what a preparation of the solver left when it was stopped, known by its
`preparation.json`: that makes way.

The factor can be made of the matrix by rows or by columns. By rows it is applied on all threads;
which of the two is the better preconditioner depends on the database. The preparation makes it by
rows and, if PARDISO had to perturb a pivot, tries the other form and keeps the better one
(`--factor-form rows` or `columns` decides it by hand). For GTAP 12b the factor by rows is kept. It is made in
single precision, which is enough as a rule; should neither form pass its check, the preparation makes it in
double precision, if that takes less than 4 GB, and the runs take that one.

**A folder prepared with a version before 1.6.0** still works, at the speed of before: its factor is
by columns. One command tries a factor by rows and keeps it if it is the better one, as it is for
GTAP 12b, where runs are then an eighth to a quarter shorter (once: 7 minutes on the benchmark
machine, 30 on a 32 GB laptop, and 15.6 GB of disk):

```powershell
julia prepare.jl factor --scope scenarios\scope_standard.cmf
```

The command says what it kept. A factor by rows that was added is in `factor_rows\`, and runs take it
from then on. If **nothing was added**, the factor in `factor\` is the better one and the only one the
folder has: do not delete it.

**A database in which a region does not export a commodity** (the GTAP Data Base has no such pair; a
database that keeps the zeros of its sources may) makes the standard model divide by
zero. The solver guards such pairs itself: their ratio of world to domestic price is 1 and their
three export summaries (`vxwfob`, `pxw`, `qxw`) do not change. The preparation and every run say so
(`guarded` in the closing line), and `guarded.txt` in the prepared folder lists the pairs.

## Run a scenario

```powershell
julia run_fast.jl --name eu_tha --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
```

Results go to `<work>\runs\<name>\results` (`julia_integrated_solution.csv` holds every variable the
condensed model keeps), the options of the run to `configuration.json` beside them, the log to
`solve.log`. For a large database the first run after a preparation also compiles the code written
for the model, about a minute, and keeps it.

After every scenario in a call finishes and passes its checks, `run_fast.jl` removes the
`stage.har` it created for each scenario and its empty temporary directories. If a run stops,
needs refinement or lacks a complete result, the whole batch keeps its scratch files. Add
`--keep-work` to retain them for debugging. The closing JSON record reports `cleanup.status`
and `cleanup.bytes_removed`. The estimate still includes the disk space needed during the solve.

Cleanup leaves the command files, batch manifest, settings, log, results and any checkpoints
in place. Keep the original database, model and shock files for replication. Later runs can
reuse the preparation, closure corrections, compiled code and machine timings. If a scenario's
`work` folder already contains files, the solver uses a fresh subfolder recorded in `cases.csv`.

A run under the name of an earlier one takes its place, so give a run you want to keep a name of its
own. The earlier files wait in `<name>\replaced_run` until a run of the name has ended and passed its
checks (`"passed_checks": true` in its closing record), through stops and through attempts that still
need refinement. Such an attempt has whole results too: when the next run of the name begins it waits in
`<name>\replaced_attempt`, and goes when that run has its results. A call that fails takes nothing
away. A run that passes releases what waits, even with `--keep-work`. Only files that the solver wrote
are replaced: a file of yours in the folder stays, and a call that would write over files of another
origin stops. A dry run removes nothing.

A closure with swaps names its prepared folder:

```powershell
julia run_fast.jl --name eu_tha_rigid --scenario scenarios\eu_tha_rigid.cmf --scope scenarios\scope_eu_tha_rigid.cmf --closure D:\gtap_work\prepared\closure_eu_tha_rigid
```

The first run of such a closure also works out the correction of the factor for the swapped elements,
and keeps it in `<work>\runs\corrections` for later runs: on GTAP 12b 20 seconds for the 140 elements
of this closure, 3 to 4 for the ten of the other two in `scenarios\`.

Several scenarios can share one Julia process, which saves the start-up: each after the first costs
its solve plus a few seconds on the full database, and its solve alone on a small one. Names and
files are paired in order:

```powershell
julia run_fast.jl --name gbr_ind aus_ind --scenario scenarios\gbr_ind_standard.cmf scenarios\aus_ind_standard.cmf --scope scenarios\scope_standard.cmf
```

**One scenario after another on a small database.** When the next scenario depends on the last one, or
comes from another program, a session keeps the solver loaded between the commands. It reads them from
standard input, one a line, with the options of `run_fast.jl`; options given with `--session` hold for
every command that does not give them itself:

```powershell
julia run_fast.jl --session --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
--name cut10 --scenario example_3x3\tmsfse.cmf
--name cut10_fast --scenario example_3x3\tmsfse.cmf --setting fast
quit
```

The first command takes half a second longer than a call of its own. Those after it are free of the start
of Julia and the loading of the solver: a further command takes 0.15 seconds on the 3 × 3 example, 0.25 on
GTAP 12b at 10 × 10, and 1.4 on GTAP 12b at 10 regions × 65 sectors (29,071 unknowns). Checks, files and
results are those of separate calls; the estimate printed before a run is that of a call too. After each
command a line of JSON says that it is done (`{"session": "done", "exit": 0, "seconds": 0.35}`), which a
program can wait for.

- `quit`, or the end of the input, ends the session. An empty line and a line that begins with `#` are passed
  over. A path with a blank goes between quotation marks.
- A command that is refused, or a run that stops, does not end the session.
- The solver process is started again when a file it has read is no longer as it was, for another database,
  and when it has gone.
- It holds files of the prepared folder open, and memory (2 GB of commit charge at 10 × 10, 0.5 GB of it in
  use). `release` ends it and leaves the session open: do so before you delete a prepared folder, which
  Windows would otherwise delete only in part.
- A model of 50,000 unknowns or more, or a run with `--stage-mode batched` or the reduced factor, gets a process
  of its own for every command, as without a session.

### The welfare decomposition

```powershell
julia run_fast.jl --name eu_tha_welfare --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --welfare on
```

`--welfare on` splits the equivalent variation (EV) of every region into what brought it: allocative
efficiency, endowments, technology, population, terms of trade, investment and saving, preferences.
The run writes:

- **`welfare.har`**: the full decomposition, down to each tax on each flow; **`volume.har`**: the
  changes of volumes at initial prices.
- **Every contribution variable of the model** (`cnt*`, 41 of them) in
  `julia_integrated_solution.csv`, with the quantities they are made from (`qxs`, `qfd`, `qfe` and
  the like). Those of more than 200,000 cells, on the full database the bilateral ones, are left to
  `welfare.har`.
- **`welfare_by_region.csv`**: for every region EV, its seven contributions, their sum, and what EV
  differs by from that sum.

The launcher prints the largest of three gaps (`welfare_checks.csv` has them in detail): **EV and the
sum of its seven contributions**; EV and `ev_alt`, the same change from another equation of the model,
which shows how exactly the path was followed (a millionth of EV in an ordinary run); a total of the
file and its parts, which is rounding.

**With a technical change on imports (`ams`) the contributions do not add up to EV.** The model file
scales that contribution by the factor of the exporting region, and the same term of EV by that of the
importing one. The run says so and by how much: US$ 3,976
million of 88,061 for the EU, with a change of 20 per cent on the 3 × 3 example. The gap belongs to
that contribution (column `tech_C1`). [model/README.md](model/README.md#the-contribution-of-a-technical-change-on-imports)
has the one-word change of the model that closes it.

The parts are sums along the path of the shocks, so they depend on it: with the option on, the shocks
move in a straight line in levels (`--shock-path level`) unless you say otherwise. EV itself is the
same on any path. The option adds about 10 seconds to a run on the full database, and a tenth of a
second or less on a small one.

It also works for [a model of your own](#using-your-own-model), whose contributions are those of its own
equations. The tables add them up as the standard model does, so `--welfare on` stops when a set, a
variable or a formula of the welfare section of the model file is changed. An equation of that section may be
another one, but the solver does not judge it: if the contributions then miss EV, the run names the equations
that differ and leaves the reason to you.

### Results by group of shocks

A scenario file can name groups of its shocks with `Subtotal` statements, and every result is then also
split into what each group brought:

```text
Shock tms("Food","SSA","EU") = -11.5;
Shock txs("Food","EU","SSA") = -6.4;
Subtotal tms = the EU's import tariffs ;
Subtotal txs = the EU's export taxes ;
```

A group lists shocked variables, whole (`tms`), by element (`tms("Food","SSA","EU")`) or by set
(`tms(COMM,"SSA",REG)`), and ends with a description. The run writes:

- **`subtotals.csv`**: every row of the solution file with its result and the part of each group, in
  the unit of the result. The parts of groups that between them take every shock once add up to the
  result; the launcher prints the largest gap.
- **`subtotal_groups.csv`**: the groups by number.
- With `--welfare on`, **`welfare_subtotal_1.har`, ...**: the welfare file of each group.

The results of the run itself are those of a run without the statement. Like the welfare
decomposition, the parts are sums along the path, so such a scenario takes the `level` path unless
`--shock-path` says otherwise; a scenario without groups that runs in the same call keeps its own. A
group costs one more linear solve at every stage of the path: nothing to notice on a small database,
about half a minute a group on GTAP 12b. `--subtotals off` leaves the statements unread.

**A part can be less exact than the result it belongs to**, where a very large shock makes a price or
a trade flow nearly vanish. That the parts add up does not show it; the comparison with the
`reference` setting does, which takes in the parts of both runs (next section). The launcher says so
by itself where a quantity moves too fast within an interval for its parts to be settled.

### Choosing a setup

The launcher chooses how to prepare a standard database from its
dimensions and the memory available. The single-process preparation uses generic code on small and
medium aggregations. For larger databases the matrix and factor are made separately. The code for a
run can be chosen independently of how the database was prepared.

For a series of similar scenarios, pass `--expected-runs N` with the first run. Count that run as well.
If omitted, the launcher uses the number of scenarios on this command. This is a planning hint.
It does not duplicate the requested results. A short job without a profile uses the initial choice.
A long job may pay for a timing trial before producing results. Use `--calibrate off` to exclude
trials and stored profiles or `--setup stock` to use the original file-size rule.

A trial runs the same representative scenario on both code paths in temporary folders. It drops one
warm-up per path and measures three repeats per workload class. Near the stage threshold it also
tries both schedules. This can take a long time and use substantial disk space on the full database.
The launcher checks memory and scratch space first. It keeps the initial setup unless the solutions
pass the exact comparison and the slowest times of the alternative beat the fastest times of the
initial setup by more than 5 per cent across the batch. Calibration is confined to the standard
model and closure with the behaviour check on and ordinary outputs. The single-thread policy and
all numerical checks stay in force. A dry run starts no trial.

The closing JSON and each configuration have a `setup` entry giving the choice and reason.
The timing files in `kept_code/calibration_v1` are local to the machine, database, solver build,
factor and settings. They contain timings, work counts and identifiers, without shock values or
solution arrays. The profiles expire after 30 days. Changing CPU affinity selects a separate
profile. Set `GTAP_RESOURCE_CLASS` to distinguish power modes or quotas that the launcher cannot
detect. Use `--calibrate now` to measure again. See the [implementation notes](docs/agents/ARCHITECTURE.md)
for the scope of the timing rules.

## Check a run

Three things say whether a run can be used.

**1. The launcher's closing lines.** The last line is a JSON record with `"exit": 0` and
`"needs_refinement": false` for a good run; `"passed_checks": true` says in one word that the run
ended, that no interval needs refinement, and that the checks it was asked for (of behaviour, of the
welfare decomposition, of the groups of shocks) found nothing. When the residual of an interval is still above 0.005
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

Two runs are compared in every result both were asked for: the solution, the part of every group of
shocks, and with `--welfare on` every array of the welfare and volume files. (Not the updated
database, which a run works out along with its results.) A result is **outside the yardstick** when
the two values differ by more than a floor *and* by more than 2 per cent of the larger of the two. The
floor is 0.01 for what is in per cent, 1.0 for US$ million and 0.000001 for the changes in ratios
(`del_taxrpc`, `del_tbalry` and the like); a change that a model of your own declares has a
ten-thousandth of its largest value, 1.0 at most. Exit code 0 means no result is outside; `--cells` and
`--out` write the differing results and the summary to CSV files.

**What to expect.** None of the 558,424 results of the trade agreements in `scenarios\` is outside. A
very large shock can leave a few: under the United States tariffs of April 2025, up to 145 per cent,
none on the `geometric` path and 13 on the `level` path. Those results are then to be taken from the
reference run.

A comparison does not pass what it could not look at, and says what that was: a file that the run's
own record calls for and that is missing, not complete or has a result twice, a run that did not end,
groups of shocks that a run could not make the parts of or that take other shocks, one and the same run
given twice. Nor does it pass two runs of one model and one closure of which one has results that the
other lacks. It also says when one of the two needs refinement itself, and when both take the shocks in
the same intervals, as `accurate` and `fast` do: the error that comes from the intervals does not show
then.

Give the reference run the options of the run it judges. A run with `--welfare on` or with groups is
on the `level` path, and against a run on the other path everything added up along the path differs
for that reason alone; the comparison says so when the two paths differ.

**An exact tolerance.** Beside the yardstick the comparison counts results that are more than
0.00001 + 0.0001 × |second value| apart; `--tolerance exact` makes that count decide the exit code. The unit is
that of the result, so for a value near zero it is 0.00001 of a per cent or of a US$ million: a contribution to EV
that is a small difference of large terms can be outside it at `accurate` and mean nothing. A
solution from GEMPACK can take the place of a run (`julia compare_runs.jl --help`). A result that is not
a number is outside by both measures, and a comparison in which nothing could be compared fails.

Every linear solve is tested against the current matrix in double precision, with each equation
divided by the size of its row, so that the equations of the smallest flows count like those of the
largest. A solve that does not meet its tolerance in that measure stops the run, with one exception:
where rounding in double precision alone leaves about as much (within ten times, and not above 10⁻⁵),
the solution is taken, with a line in the log. The solve for a group of shocks may end at 10⁻⁶; how
closely the parts add up shows what that leaves. Each run writes its residuals
(`results\collocation_accuracy.csv`) and iteration counts (`nonlinear_passes.csv`). The technical
paper documents the accuracy on seven cases and a stress test with cuts of up to 95 per cent in the
power of a tariff.

## Settings and options

| Option | Default | What it does |
|---|---|---|
| `--setup` | `auto` | Both launchers. `generic` or `specialized` fixes the code path. `stock` uses the previous rule. Explicit choices bypass profiling. |
| `--estimate-only` | off | Both launchers. Show the time and space estimate and stop. |
| `--long-minutes` | `10` | Both launchers. Warn when the estimate reaches this many minutes. |
| `--accept-long-run` | off | Both launchers. Go on after a warning of time or resources without the question. Where there is no terminal, a call with a warning stops without it. |
| `--progress` | `auto` | Both launchers. Show live terminal progress. Use `on` for logs or `off` to hide the meter. |
| `--suggest-map` | none | Both launchers. Save the proposed aggregation to a new .agg file and stop. |
| `--calibrate` | `auto` | `now` requests a new local timing trial. `off` bypasses trials and setup profiles. Duration estimates can still use local history. |
| `--expected-runs` | batch size | Number of similar scenarios planned including this batch. |
| `--stage-mode` | `auto` | `sequential` or `batched` fixes stage scheduling above the one-thread range. |
| `--memory-mode` | `auto` | Choose by available RAM and commit. `reduced` requests the smaller cached factor. `standard` keeps the ordinary factor. |
| `--session` | off | Read commands from standard input and keep the solver loaded between them ([Run a scenario](#run-a-scenario)). |
| `--setting` | `accurate` | `accurate` = 4 intervals × 3 sweeps; `fast` = 4 × 2 with looser linear solves, about a quarter less time and slightly less exact; `reference` = 8 intervals × up to 6 sweeps, the finer run the other two are judged by. |
| `--shock-path` | `geometric` | How a shock moves from 0 to its full size: `geometric` grows the shocked level at a constant rate; `level` moves it in a straight line in levels. The main results agree either way; what is added up along the path (the welfare decomposition, results by group of shocks, price indexes under very large shocks) depends on it. `--welfare on` and a scenario with groups take `level` unless this option says otherwise. |
| `--welfare` | `off` | `on`: what brought each region's EV: `welfare.har`, `volume.har`, every `cnt*` variable and the check of their sums ([The welfare decomposition](#the-welfare-decomposition)). |
| `--subtotals` | `on` | Results by group of shocks for a scenario file with `Subtotal` statements ([Results by group of shocks](#results-by-group-of-shocks)); `off` leaves the statements unread. |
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
| `--keep-work` | off | Keep the temporary state and stage directories after a successful solve. |
| `--dry-run` | — | Writes the command files and the settings of the run, starts nothing, and makes nothing of a model of your own. Refused under the name of a run that is there. |
| `--version` | — | Prints the version of the solver. |

`julia run_fast.jl --help` lists every option, among them four kept for measurement and for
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
needs runs on an ordinary laptop in seconds. `aggregate.jl` makes the aggregation, in about ten seconds, from a
mapping file: which region, sector and endowment of the database goes where.

**With a file of GTAPAgg**, name it as it is, the `.agr` file that GTAPAgg saves or the older text form `.agg`:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --mapping my_aggregation.agr --out C:\gtap\my_aggregation
```

**Without one**, start from a file that the solver writes:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --write-mapping my_aggregation.agg
```

It keeps every region, sector and endowment as it is (aggregated with it unchanged, the database keeps its flows and
its parameters). Edit it in a text editor, the new names and on each line where each element of the database goes, and name
it with `--mapping` as above.

Then point `database` of a settings file at the new folder, and prepare and run as above, with an experiment of
RunGTAP for that aggregation or a scope file with the new names
([Scenario files and scope files](#scenario-files-and-scope-files)). Flows are summed and elasticities averaged with the weights GTAP's own aggregation programs use: on GTAP 12b
and its 10 × 10 `default.agg` every array equals that of GTAP's FlexAgg to the precision of the
files. [aggregations/README.md](aggregations/README.md) works a 10 × 10 through from start to end
and lists the rules.

## The full database on 32 GB

The full GTAP 12b database runs on a laptop with 32 GB (Intel Core i7-6700HQ, 4 cores, Windows 10;
measured with version 1.8.1 on Julia 1.11), with the commands of this page:
about three times slower than on the benchmark machine, with the same results. The launcher sees
by itself that such a machine is short of memory for that run: it says so, asks, and takes the route
of [Fit a scenario into less memory](#fit-a-scenario-into-less-memory). `--memory-mode standard
--accept-long-run` gives the run that was measured here; the other route is not in the table.

| | 32 GB laptop | 64 GB benchmark machine |
|---|---:|---:|
| Preparation, once | 47 minutes | about 9 minutes |
| A run | about 5 minutes | about 1.5 minutes |

The laptop's preparation was timed with an earlier version; with this one, its factor alone took 30
minutes. A folder prepared with an earlier version is accepted (exceptions: "Versions").

A run needs more memory than the machine has (about 52 GB at the peak), so it fits only because
Windows enlarges the pagefile, to 27 GB in the test. Less than 32 GB has not been tried. What helps, most important first:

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
   and prepare the database for it, into a folder that is not in use (`--out`). Do so again, into
   another new folder, after every change of the model.

At the first call the solver condenses the model itself, leaving out and substituting variables as
`gtapv7.sti` says, in about two seconds, and again after every change of either file. A model it cannot
condense (an equation that is not linear in the variables, for example) is refused with the equation named.

**What the solver takes from your file** are its variables with their units (a change where you declare
it `(change)`), its equations, its formulas and the values they give (once, from the data before the
simulation, where marked `(initial)`), and the parameters and new coefficients it reads. An equation of
yours may read any variable of the model, the equivalent variation and its contributions among them.

**What it has of the standard model in its own code**, and does not take from your file, is how the data
move during the simulation (the `Update` statements and the headers of the data they move) and which
elements the sets of the standard model have. A file that changes one of these is refused, with the line,
and so is an `Update` statement of your own: make a new coefficient that has to move, by a `Formula`, of
coefficients that do. Other things the solver knows it cannot follow are refused in the same way; it reads
the part of the TABLO language that the standard model uses, and does not check all that TABLO checks. So
try a changed model first with the change switched off: the results have to be those of the standard model.

[example_3x3/changed_model/README.md](example_3x3/changed_model/README.md) works a change through
on the small example, a supply of capital that responds to its real rental rate, with the results to
expect. [model/README.md](model/README.md) says what a changed model may contain, what the solver
checks, and how to use files compiled by TABLO instead.

## Troubleshooting

**The launcher explains a failure itself.** After a run that failed it prints a diagnosis, what failed,
why, and what to do, and writes it to `results\diagnosis.txt` (`--diagnose off` switches it off; of
several runs in one call each has its own). After a preparation that failed it prints what it knows of
the error, or the error as the log has it. These cases it knows:

- a prepared folder that does not belong to this model, database, scope file, Julia minor version or
  code of the solver, or that has a file of another folder in it (`Native matrix cache ... differs`; `... was made
  from another database`; `... has files of another preparation in it`): prepare again
  into a new folder;
- `Swap` lines that differ between the scenario and the scope file, which it names, or a scenario
  with swaps run without `--closure`;
- a swap or a shock on a variable the condensed model does not keep, and swaps that make no closure
  the model can solve;
- a shock outside the scope file, with the elements named;
- a shock of -100 per cent, with the shock of the power that does remove a tariff;
- the memory guard, with what the shocks of the scenario take;
- a changed model with statements that the solver does not follow, or where it does not read them;
- a database whose arrays have their elements in another order than `sets.har`, or that does not meet what
  the model file asserts (an elasticity of the wrong sign);
- a database on which a formula of the model divides by zero, with the coefficients and cells named
  (a commodity that a region does not export is guarded by the solver itself and does not stop it);
- a linear solve that stalls above what rounding allows;
- a region that cannot follow a very large shock (next paragraph).

**A very large shock that one region cannot follow.** The run stops (`GMRES failed`,
`Non-finite ...`) or ends with `needs refinement` and a residual near 1. The diagnosis names the cell
and the region, gives the figures of the base data behind it and writes out the swap that takes the
region out of the mechanism at fault:

```text
Cells that carried the largest stage residual after a sweep (limit 0.005):
  VDIP(ele,lbn)  residual 1.0 (interval 1, sweep 1); base value US$ ... m
...
What is known to cause this, and the swap to try:
  lbn (investment): gross investment is US$ ... m against depreciation of US$ ... bn: net investment is negative, ...
      Swap cgdslack("lbn") = qinv("lbn");
```

Two patterns are known: gross investment below depreciation (`Swap cgdslack("r") = qinv("r");` holds
the region's real investment at its base level) and saving that is negative and large against
consumption (`Swap dpsave("r") = qsave("r");` holds its real saving). In GTAP 12b, United States
tariffs of up to 145 per cent stop on Lebanon for the first reason and then on Kyrgyzstan for the
second; with both swaps the run solves in under three minutes and agrees with the `reference` setting
in every result. Add the lines to the scope file and to each scenario file, prepare the closure and
run with `--closure`. The region's own results then rest on that assumption, which is yours to
accept.

**An error the diagnosis does not know, or a result that looks wrong?** Please report it on
[GitHub issues](https://github.com/AlexiKravchenko/gtap-fast-solver/issues). `report_issue.jl`
writes the report, with every detail needed (versions, machine, command, error, settings, the end of
the logs), to `issue_report.md` and prints a link that opens the issue filled in. **Read the report
before you open the link**: the script sends nothing, but the link carries the text, so opening it
sends that to GitHub, and submitting the issue makes it public. No data of the database goes into it:

```powershell
julia run_fast.jl --name mine ... 2>&1 | Tee-Object error.txt
julia report_issue.jl --command "julia run_fast.jl --name mine ..." --error-file error.txt --run D:\gtap_work\runs\mine
```

Five things the diagnosis does not cover:

- **A call that ends at once with exit status 2 and `"cancelled": true`**: its estimate carried a
  warning and there was no terminal to ask at. The warning says what it is; `--accept-long-run` goes
  on ([Estimate the wait and check the machine](#estimate-the-wait-and-check-the-machine)).
- **Folders `building_*` in `<work>\reduced_factors`, or `solve_*` in the `work` folder of a run**: the
  first is left by a run that was stopped from the keyboard while it made the second factor, the others
  hold the temporary files of runs of the name that did not pass their checks. Nothing reads them
  again; delete them when no run is going on.
- **The PARDISO wrapper does not load**: `packages/PardisoILP64/deps/deps.jl` must exist (it is in
  the repository). If Julia still cannot find MKL, run
  `julia --project=package -e "using Pkg; Pkg.build()"` and try again.
- **A slow first call**: the first run of a large database compiles the code written for the model
  and keeps it (about a minute), and so does the first preparation of a small database with a model
  of your own (under two minutes); after an update of the solver the launcher builds its package once
  (about three minutes), and the first run of a large database compiles its kept code for it again (about a
  minute).
- **Everything is slow, or stalls reading files**: a laptop on battery, or the package, database or
  work folder in a cloud-synced directory.

## Repository contents

| Folder / file | What it is |
|---|---|
| `run_fast.jl` | The launcher: runs one or more scenarios. |
| `prepare.jl` | One-time preparation of a database and of closures with swaps. |
| `compare_runs.jl` | Compares two runs, result by result. |
| `aggregate.jl` | Aggregates a GTAP Data Base to the regions, sectors and endowments you choose. |
| `report_issue.jl` | Drafts a problem report for GitHub issues. |
| `launcher_common.jl` and the other `.jl` files beside the launchers, `paths.example.toml` | Parts of the launchers: their shared helpers, and a file for each of their further tasks (`session.jl` is the session); the template of the settings file. |
| `launcher/` | `run_fast.jl`, `prepare.jl` and `compare_runs.jl` as a Julia package, which Julia compiles once, so that a call does not wait for the compiler. |
| `scripts/`, `package/` | The solver, and the same code wrapped as a Julia package so that compiled code is kept between runs. |
| `packages/PardisoILP64/` | PARDISO wrapper (Pardiso.jl 1.1.2 for MKL with 64-bit integers). |
| `model/` | The standard GTAP model, version 7 (`model/README.md` has the provenance). |
| `example_3x3/` | The small example with its database, and in `changed_model/` a changed model worked through. |
| `scenarios/` | Full-database scenario and scope files: three FTAs, each under the standard closure and a closure with swapped factor-market variables. |
| `aggregations/` | A worked aggregation of GTAP 12b to 10 regions × 10 sectors, with its scope and scenarios. |
| `replication/` | The technical paper's replication set: the source tables behind its numbers and the scripts of two experiments. |
| `tests/` | Regression tests on the small example: `julia tests\regression.jl`, about 40 minutes, with the three test files that it runs; two checks for changes of the solver's own code. |
| `docs/` | The installation guide (`index.html`) and, in `agents/`, guides for AI coding agents. |
| `AGENTS.md`, `CLAUDE.md` | Where AI coding agents (Codex, Claude Code, Copilot and others) start. |
| `VERSION`, `CHANGELOG.md`, `CITATION.cff`, `LICENSE` | The version, what each version added, how to cite, the licence. |

## Since the working paper

The working paper documents the solver as first published, version 1.0. The paper cannot be changed
now; the solver has been upgraded since. The method is the one the paper describes. What has been
added:

| | |
|---|---|
| **Speed** | The stored factor is applied on all threads, the three evaluations of a sweep no longer wait for each other, and a linear solve reuses the search directions of earlier solves, which halves its work. |
| **A stricter rule for the linear solves** | Residuals are measured with each equation divided by the size of its row, so the equations of the smallest flows are solved to the same tolerance as those of the largest. |
| **Your own model** | The solver condenses a changed `gtapv7.tab` itself ([Using your own model](#using-your-own-model)). |
| **Safeguards** | More sweeps for an interval that has not settled, a check of the end state against the demand equations in levels, a diagnosis of a failed run with the closure swap to try, and a guard for a database in which a region does not export a commodity ([Check a run](#check-a-run), [Troubleshooting](#troubleshooting)). |
| **What brought a result** | `--welfare on` splits each region's EV into its sources, down to each tax on each flow ([The welfare decomposition](#the-welfare-decomposition)); `Subtotal` statements split every result by group of shocks ([Results by group of shocks](#results-by-group-of-shocks)). |
| **Small databases** | An aggregated database is prepared in four seconds and a scenario on it takes four from the command, 0.2 to 0.4 of them the solve: the code of the standard model is compiled with the solver, not once for every database. A session keeps the solver loaded between scenarios ([Run a scenario](#run-a-scenario)). |
| **Smaller machines** | Aggregation of the database in Julia ([Your own aggregation](#your-own-aggregation)); the full database also runs on 32 GB, and where memory is short the launcher solves a large database with a second, smaller factor ([Fit a scenario into less memory](#fit-a-scenario-into-less-memory)). |
| **Before a long job** | An estimate of time, memory and disk before every preparation and run, and a question before a job of ten minutes or one that the machine may be short for ([Estimate the wait and check the machine](#estimate-the-wait-and-check-the-machine)). |
| **For AI coding agents** | `AGENTS.md` and `docs/agents/`. |

The EU–Thailand case of the paper on GTAP 12b, from the command to its end:

| | At the time of the paper | Now |
|---|---:|---:|
| A run at `accurate`, benchmark laptop (the paper's figures) | 184 to 186 seconds | 90 seconds |
| A run at `fast`, benchmark laptop (the paper's figures) | 131 to 139 seconds | 67 seconds |
| A run at `accurate`, a 32 GB laptop (not in the paper) | 12.5 minutes | about 5 minutes |

Then and now, no result is outside the yardstick against the reference setting.
[CHANGELOG.md](CHANGELOG.md) says what each version added.

## Versions

The file `VERSION` holds the version of the solver and [CHANGELOG.md](CHANGELOG.md) what each
version added. `julia run_fast.jl --version` prints it, and every run records it as `solver_version`
(in `configuration.json` and in the launcher's closing line), so a result can be traced to the code
that made it. Each version is a tag of the repository: `git checkout v1.1.0` gives the solver as it
was then. From 2.1.2 on a version is also a [release](https://github.com/AlexiKravchenko/gtap-fast-solver/releases/latest) with the solver as a zip. Folders prepared with an earlier version stay valid, with two exceptions, which a run finds and
refuses: a database with an `ESBQ` other than zero in which an activity makes more than one commodity, if
prepared before 2.0.0; and a model of your own with a formula that compares two indices over different sets, if
prepared before 2.0.1. Prepare these again.

## How to cite

If you use this solver in your work, please cite the technical paper that documents its method:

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

GitHub's **Cite this repository** button gives the same reference without the series number.

To cite the software itself, with the version you used:

> Kravchenko, A. (2026). *gtap-fast-solver: a fast Julia solver for the standard GTAP model* (version
> 3.0.0) [Computer software]. With the session of `run_fast.jl` (`--session`) contributed by Vincentius
> Kurniawan (vinskrw).

Please cite the GTAP model and Data Base as well, as the Center for Global Trade Analysis asks;
`model/README.md` gives the model's reference.

## Contributors

- **Vincentius Kurniawan** (vinskrw) wrote the session of `run_fast.jl` (`--session`), which keeps the
  solver loaded between commands.

## Licence and data

The code of this repository (the launchers, the solver and the documentation) is under the **MIT
licence** (`LICENSE`). Third-party material distributed with it keeps its own terms: the model files
in `model/` are GTAP's, published by the Center for Global Trade Analysis as a public download
(`model/README.md`); the small database in `example_3x3/` is the teaching aggregation shipped
publicly with RunGTAP 3.75 (`example_3x3/README.md`); and the PARDISO wrapper carries the MIT licence
of Pardiso.jl's own authors. The GTAP Data Base itself is licensed separately by the Center for
Global Trade Analysis and is not included.
