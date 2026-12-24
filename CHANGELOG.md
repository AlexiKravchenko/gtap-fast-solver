# Change log

What each version of the solver added, and when. The version is the first line of the file `VERSION`;
`julia run_fast.jl --version` prints it, and every run (`configuration.json`, the closing line of the
launcher) and every preparation records the version that made it. Each version is a tag of the
repository (`v1.2.0`, ...), so `git checkout v1.1.0` gives the solver as it was then.

The numbers follow the usual rule: the third changes for corrections and documents, the second when
something is added that leaves earlier use as it was, the first when earlier use has to change.
Dates are those of the commit.

## 3.0.0 — 24 December 2026

The launchers look at a job before they start it: they estimate its time, memory and disk, ask before a long one, and
can solve a large database with less memory. A session keeps the solver loaded between scenarios on a small database;
it was contributed by Vincentius Kurniawan (vinskrw). A call on a small database takes 3.6 seconds, 4.0
in 2.1.2. The numerical method is that of 2.1.2, and on the full GTAP 12b
the results are those of before: none of 558,424 outside the exact tolerance of `compare_runs.jl`.

**What changes for a command of 2.1.2**, which is why the first number changes:

- **A call whose estimate carries a warning waits for an answer.** Every preparation and every run prints an
  estimate first (time, RAM, Windows commit, disk). When it reaches ten minutes (`--long-minutes`), when the free RAM,
  commit or disk may not be enough, or when the drive cannot be checked, the launcher asks at a terminal (type P and
  Enter to go on) and, where there is no terminal (a script, a scheduled task, the shell of an AI agent), ends at
  once with exit status 2 and `"cancelled": true` in its closing record. `--accept-long-run` goes on without the
  question; the memory guard and every check stay as they are. On the development laptop the preparation of the full
  GTAP 12b is estimated at 9 minutes 48 seconds, twelve seconds under the limit (it took 8 minutes 48): a machine that
  is a little slower asks. The allowance for a first build of the solver package, which the estimate of the first call
  after an installation carries, does not count towards the ten minutes.
- **Short of memory, the launcher takes another route by itself** (`--memory-mode auto`). For a database of more than
  10,000 unknowns, under the standard model and closure, whose run would exceed the free RAM or commit, it makes a
  second, smaller factor (once; kept in `reduced_factors\` beside the kept code) and solves with the stages in turn.
  The results are those of the standard run within the tolerances of the solver, not digit for digit, and the record
  says which route a run took (`memory_mode`). `--memory-mode standard` is the run of before.
- **The code for a database is chosen by its dimensions and the free memory**, where 2.1.2 went by the size of
  `basedata.har`: generic code up to 210,000 unknowns when memory allows. With `--expected-runs` a timing trial can
  come before the results. `--setup stock --calibrate off` is the choice of before.
- **The temporary `stage.har` of a run goes** once every scenario of the call has passed its checks. `--keep-work`
  keeps it.
- **The results of an earlier run of the name stay until a run has passed its checks** (`"passed_checks": true`),
  where 2.1.2 let them go as soon as the new run had results. An attempt that ended without passing them waits in
  `replaced_attempt\` while the next run of the name is made.
- **Refused, where 2.1.2 went on**: a run folder, or its `work`, that is a link or a junction; a negative
  `--guard-gb`.
- A command behaves as in 2.1.2 with `--accept-long-run --memory-mode standard --setup stock --calibrate off
  --keep-work --progress off`.

**Added**

- **`run_fast.jl --session`** reads commands from standard input, one a line, and keeps the solver process with the
  model, the matrix and the factor loaded between them (contributed by Vincentius Kurniawan, vinskrw). It is for one scenario
  after another on a small database, where the start of a call takes far longer than its solve. From the command to
  its end on the development laptop (Core Ultra 9 185H, 64 GB, Windows 11, Julia 1.13.4), `accurate`, medians of 12
  calls and of 59, 149 and 59 commands:

  | Database (unknowns) | A call | First command of a session | A command after the first |
  |---|---:|---:|---:|
  | 3 × 3 example (716) | 3.6 s | 4.2 s | 0.15 s (0.13 to 0.25) |
  | GTAP 12b at 10 × 10 (5,287) | 3.8 s | 4.3 s | 0.25 s (0.21 to 0.44) |
  | GTAP 12b at 10 × 65 (29,071) | 5.7 s | 6.3 s | 1.4 s (1.1 to 1.7) |

  Every file of results of 123 session runs is byte for byte that of the same run as an ordinary call: the 3 × 3
  example, GTAP 12b at 10 × 10 and at 11 × 10, with the three settings, the welfare decomposition, groups of shocks
  and a closure with a swap, each case in three sessions with the commands in different orders. At 10 × 65, where the
  factor is applied on more than one thread, 24 session runs are within the exact tolerance of `compare_runs.jl` of
  the calls, and as far from them (about 1e-8) as two calls are from each other. The solver process of a session
  holds 2.0 to 2.1 GB of commit charge up to 10 × 10 and 2.5 to 2.6 GB at 10 × 65; over 150 commands neither its
  memory nor the time of a command grows. A system of 50,000 unknowns or more gets a process of its own, as before.
- **The estimate, and what goes with it**: `--estimate-only` prints it and stops; `--long-minutes N` sets the limit
  for the warning; `--suggest-map FILE` writes a proposed aggregation that keeps the regions and sectors a scenario
  names; `--progress auto|on|off` shows the phase, the share done and the time left on a terminal. Estimates draw on
  the timings of earlier runs in the same work folder.
- **`--memory-mode auto|standard|reduced`**, for the route with the second factor; `--stage-mode` and `--heap-hint`
  go with it. For GTAP 12b the launcher estimates 28.6 GiB of RAM and 34.0 GiB of commit with the second factor and
  the stages in turn, against 34.0 and 45.4 for the standard run; the second factor takes 13 GB of disk.
- **`--setup`, `--calibrate`, `--expected-runs`**: the choice of code for a database, and timing trials on the
  machine for a long series of similar scenarios.
- **The closing record** has the estimate (`estimate`), the choices made (`setup`), what was cleared away (`cleanup`)
  and `passed_checks`: the run ended, no interval needs refinement, and the checks it was asked for found nothing.

**Faster**

- **A call on a small database: 3.6 seconds, from 4.0** (3 × 3; 3.8 from 4.0 at 10 × 10). At every call Julia compiled
  again 48 methods of its own library that the launcher reaches with types found only at the call; what is compiled
  while the launcher package is built is now kept, for a terminal, a file and a pipe alike, and a call compiles 35.
  The package takes 35 seconds to build, once after an update, where it took 15.

**Corrected before the release**, in this version's own new work; none touched a result:

- Two faults of the session, found in the review of its pull request: model code that a session was the first to
  compile was kept without its compiled methods (at 10 × 65 every later session then started in 43 to 45 seconds
  until an ordinary call had been made), and a command that reached a solver process that had died failed.
- A call took a second longer than in 2.1.2: the launcher compiled 143 methods at every call.
- With a run waiting in `replaced_run\`, the run that had ended after it was removed as soon as the next run of the
  name began, so that a call that then failed took whole results.
- The estimate was written to the error stream at every call, which Windows PowerShell turns into errors once that
  stream is redirected (`2>&1`). An estimate without a warning is ordinary output.
- The estimate read the `Subtotal` statements of a scenario under `--subtotals off`.
- A run with the reduced factor that ended and needed refinement was solved a second time with the standard factor,
  and its factor was not kept; where the standard factor did not fit, the call ended without a closing record.
- The reduced factor could not be loaded again on Julia 1.11; a folder of kept code named with a separator at its
  end put the second factor inside it.

**The full database**, GTAP 12b on the development laptop, the EU–Thailand example from the command to its end, one
run each: prepared in 528 seconds (matrix 114, factor 413; 552 with version 2.0.0); a run at `accurate` 89.5 seconds, 72
of them the solve (90 to 91), its first run after a preparation 181, of which 42 keep the code of the model; at `fast`
67.1 (68). With the second factor (`--memory-mode reduced`): 405 seconds for the run that makes it, with the stages in
turn (solve 88), and 86.9 for the next with the stages overlapped (`--stage-mode batched`, solve 68). None of the
558,424 results of any of these runs is outside the exact tolerance against the run of version 2.0.0, and none of the
`fast` run outside the yardstick.

**Not changed**: the numerical method, the results of the standard model, and prepared folders, which stay valid. A
folder that 2.1.2 prepared was run as it is, at 3 × 3 and at 10 × 10.

## 2.1.3 — 21 December 2026

Documents only; the solver is that of 2.1.2.

- **A version is a release with the solver as a zip** (`gtap-fast-solver-<version>.zip`, on the
  [releases page](https://github.com/AlexiKravchenko/gtap-fast-solver/releases/latest)). The README and
  the guide give it as the way to download without Git, in place of the **Download ZIP** of the **Code** button.

## 2.1.2 — 18 December 2026

Corrections of what a run says of its own accuracy. The results of the standard model are those of 2.1.1, and prepared
folders stay valid.

**Corrected**
- **A `--refine-limit` below 0.0001 was not reached though sweeps were left.** The solver takes an interval for settled at
  0.0001 and ended its sweeps there, and the launcher then said `needs refinement` of an interval that had not had its
  sweeps. They go on now until the limit is met or the sweeps of the setting and of `--extra-sweeps` are used. At the
  default limit of 0.005 nothing changes.
- **The behaviour check left the imports out when a scenario shocks the efficiency of imports (`ams`)**, two of its ten
  groups, and said so. It checks them now, in effective units (the quantity times `ams`, the price over it), with the shocks
  that the command file of the run holds. With `ams` made endogenous by a swap it reported a gap that was not there (3.3 per
  cent in the 3 × 3 example); there it leaves the two groups out and gives the reason.
- **On Windows a solver process that ended with −1 stopped the launcher at its own exit** (`InexactError: trunc(Int32,
  4294967295)`), and what had stopped the solver was not seen. The launcher passes the code on.
- A database in which `EFLG` makes capital neither mobile nor sluggish stopped the preparation with `AXT set 7 is not a
  subset of target set 11`. The preparation says what is wrong: the model takes capital from the mobile and sluggish
  endowments.

**Added**, for a program that starts the solver itself and not through the launcher:
- **`summary.csv` says whether an interval ended above the limit for refinement** (`stage_refinement_needed`, with the limits
  `collocation_refinement_limit` and `collocation_stage_limit` before it: three columns more, after
  `continuation_complete`), and the log says `needs refinement` of such an interval where it said `accepted`. Of a run of the
  launcher the column says what the launcher's `needs_refinement` says: the launcher gives the solver its limit whatever the
  number of extra sweeps.
- **The solver option `collocation-stage-limit`**: a run stops at an interval that ends above it, before a checkpoint, a
  summary or a solution is written, and a run that is resumed is held to it in the intervals that are there. The launcher
  does not pass it.

## 2.1.1 — 17 December 2026

**Corrected**
- **A prepared folder was refused by another copy of the same solver** ("Native matrix cache identity differs"): git gives a
  clone on Windows other line ends than a ZIP download has, and they counted. They do not now. Folders prepared before stay
  valid, whichever copy made them, and a new clone has the same files on every machine (`.gitattributes`).

Results are those of 2.1.0.

## 2.1.0 — 17 December 2026

Files of GTAPAgg and RunGTAP are taken as they are, and corrections, most of them for a model of your own and for
`aggregate.jl`. The results of the standard model are those of 2.0.1, and prepared folders stay valid.

**Added**
- **`aggregate.jl --mapping` takes the header array file that GTAPAgg saves** (`.agr`), beside its text form (`.agg`).
- **An experiment of RunGTAP (`.exp`) is a scenario file, and a scope file**, as it is. Shocks by sets and by a rule
  (`target% 0 from file tms.shk`, `rate% -50 from file`, `select from file`, `uniform 2`, a list of numbers) are written out for the
  database. Where the file of a tax is not there, its values are worked out from the database as RunGTAP does: the same, to
  0.00002, in the 58 such files of its four versions of the GTAP 7 model that were compared.

**Corrected**
- **`aggregate.jl` stopped on the GTAP Data Base itself** (`InvalidCharError`): 2.0.1 read the long names of the regions,
  among them one with a letter outside ASCII, as if they were elements of a set.
- **An equation of a model of your own whose coefficients are all zero in the database and grow during the run** gave
  wrong results with exit code 0. The solver held its variable unchanged by a coefficient of one, which stayed in the
  equation when the others came to life. The run stops now and names the equation. If `guarded.txt` of a folder prepared
  from a model of your own names a variable of yours, **run that model again**.
- **`aggregate.jl` took arrays by place whatever their dimensions**: a database with `VDPP` by region and commodity came
  out with wrong parameters (`INCP`, `SUBP`). It stops now, and also where `EFLG` gives an endowment no type of mobility, or
  two; one without any became mobile.
- **The results of an earlier run of the same name** were removed when the new run left an empty or cut `summary.csv`. They
  stay until the results of the new run are whole.
- `prepare.jl factor` wrote over a file that lay where the factor goes, and `compare_runs.jl --out` and `--cells` over any
  file but those compared. Both stop.
- With an equation of your own in the welfare section, a gap between EV and its contributions was put down to the accounts
  of the database. The run names the equation.
- A formula of your own with a condition on `PW_PM` did not see the 1 that the solver gives it for a commodity that a region
  does not export.
- An index used as a number is refused in the condition of a formula or an equation too: `(all,c,COMM: c = 1)`.

**Changed**: the last column of `julia_integrated_solution.csv`, `level_percent_change`, is `NaN` for a variable that is a
change (US$ million, a ratio). It had a number without a meaning there, at times an infinite one.

## 2.0.1 — 17 December 2026

Corrections of cases in which something went wrong without a word. The results of the standard model on a folder
as it was prepared are those of 2.0.0.

**Corrected**
- **A formula of a model of your own that compares two indices over different sets** (`sum{m,MARG, IF[c = m, 1, 0]}`)
  compared their places, each in its own set, and not their elements. The standard model has no such formula, and one
  marked `(initial)` was right. **Run such a model again**, after a new preparation.
- **A prepared folder with a file of another prepared folder in it** could give infinite results with exit code 0. The
  solver now compares the matrix of every folder, and the equations that the folder holds back, with what it works out
  from the database of the run, and stops.
- **`aggregate.jl` took arrays by place whatever their labels**: a database with the regions of an array in another order
  than `sets.har` came out with regions exchanged. It stops now, as the preparation did already.
- `compare_runs.jl` took any table of two lines for the `summary.csv` of a run, and then did not miss a welfare file that
  was gone.
- `prepare.jl` wrote over a file `ASSEMBLE.LOG` and the like, which to Windows are its own names, and over
  `preparation.json.new`. It stops before it touches anything.

**Also refused now**: a result that is not a finite number (the run then has no results, and those of an earlier run of
its name are kept), and an index used as a number in a model of your own.

## 2.0.0 — 16 December 2026

Three things: a small aggregation is prepared and run in seconds, a model of your own is solved as its
text says, and `--welfare on` splits the equivalent variation of every region into its sources. On the full
GTAP 12b Data Base the results are those of 1.8.1, and the EU–Thailand case takes 90 to 91 seconds at
`accurate` and 68 at `fast` from the command to its end, about 4 per cent less than 1.8.1 when the two are
timed in turn.

**Why the first number changes.** Where the solver did not understand something it went on; now it stops
and says why. Calls that went through before may not now: see "What may stop now" below.

**Small aggregations** (a `basedata.har` under 1 MB)

From the command to its end, on the benchmark laptop:

| Database (unknowns) | Preparation, 1.8.1 | now | First run, 1.8.1 | now | A later run, 1.8.1 | now |
|---|---:|---:|---:|---:|---:|---:|
| 3 × 3 example (716) | about 90 s | 4 s | about 70 s | 4 s | about 8 s | 4 s |
| GTAP 12b at 10 × 10 (5,287) | 98 s | 4 s | 68 s | 4 s | 9 to 10 s | 4 s |

A further scenario of the same call takes 0.04 to 0.2 seconds.
- **The code of the model is compiled once, with the solver**, not for every database. A changed model's is
  compiled by its first preparation (under two minutes) and kept.
- **The work suits the size**: one process for the preparation; the stages of a sweep one after another
  below 50,000 unknowns; PARDISO on one thread, and one tolerance for every sweep, below 10,000; the tables
  of a run written every two seconds and at its end, not after every pass.
- **The launchers are compiled** (folder `launcher`), for every size of database: 0.6 seconds instead of 3.4
  until the solver starts.
- **The factor is sturdier**: the limit for pivots is that of single precision. A linear solve takes 2 or 3
  iterations instead of 2 to 13.
- **Databases that could not be prepared now are**: one in which a region does not export a commodity (the
  zero divided by zero is guarded, and `guarded.txt` lists the cells), and one without a sluggish or without
  a sector-specific endowment.

**A model of your own**

The solver had rules of the standard model in its code and used them for any other. A model file that is not
the standard one is now taken at its word (`scripts\gtap_model_text.jl`):
- **Units come from the declaration** (`(change)` or per cent), not from the name of a variable.
- **Formulas and reads count in the order of the file**, wherever they stand, those behind the last equation
  too; a formula marked `(initial)` is worked out once, from the data before the simulation.
- **The equivalent variation and its contributions are solved by the model's own equations**, and equations
  of your own may read them.
- **What the solver cannot follow is refused, with its line**: an `Update` statement of your own, sets made
  from other sets, levels equations, complementarities, mappings, and others that the guide lists.

Results of a changed model can differ from those of 1.8.1 where the solver had got them wrong.

**The welfare decomposition** (`--welfare on`, off by default)
- **What it writes**: `welfare.har`, the full decomposition down to each tax on each flow; `volume.har`, the
  changes of volumes; and the 41 contribution variables in the solution file (arrays of more than 200,000
  cells are in `welfare.har` alone).
- **How**: a contribution is a sum along the path of the shocks, so it is added up at every stage of the
  solution, with the scaling factor of the stage. Results of a run are the same with and without it.
- **Checks**: EV against the sum of its contributions and against `ev_alt`, and each total against its parts.
  Where `ams` is shocked the standard model's contributions do not add up to EV; the run says so, and `model\README.md` has the remedy.
- **By group of shocks**: `Subtotal` statements in the scenario file split every result, and the
  decomposition with it, into what each group of shocks brought (`subtotals.csv`).
- **Checked against GEMPACK** on small databases, the parts of the groups too: no cell outside the
  yardstick. A part can be less exact than its result where a price nearly vanishes: compare with the
  `reference` setting there.
- **On GTAP 12b** it adds about 10 seconds to a run, and each group of shocks about half a minute.

**What may stop now**, each with its reason
- a scenario file with a statement that the solver does not read, or with a component shocked twice;
- a changed model with a statement that the solver cannot follow;
- a prepared folder used with another database, and a database whose arrays are in another order than its sets
  or that does not meet what the model file asserts;
- a preparation, a run or a dry run that would write over files that are not its own;
- `compare_runs.jl`, on files that are not complete and on results that are not numbers.

**Corrected**
- `ESBQ` of the database was read and not used. Results change only where it is not zero and an activity makes
  more than one commodity; such a database has to be prepared again. Every other prepared folder stays valid.
- A shock on a variable that only a report reads (population) left the economy solved more loosely than the
  tolerance says, since 1.8.0.
- A linear solve that has reached the rounding floor is taken as solved instead of stopping the run.
- `compare_runs.jl` compares every file that two runs were asked for, and has an exact tolerance (`--tolerance exact`).
- `aggregate.jl` keeps the parameters where regions differ, or where all weights are zero.
- `report_issue.jl` withholds base-year values.

## 1.8.1 — 14 December 2026

A run on Julia 1.11 no longer takes a sixth longer than on Julia 1.13: the loop behind it is rewritten.
The EU–Thailand case on GTAP 12b takes 95 to 96 seconds there from the command to its end (103 to 106
with 1.8.0), 91 on Julia 1.12 (94) and 88 to 90 on Julia 1.13 (90). The results are the same, and
prepared folders stay valid.

Fixed
- **How the arrays of the retained variables are filled.** After every linear solve the variables that
  were substituted out of the system are recovered: an array is made for every variable of the model,
  those of the variables kept in the system are filled from the solution, and the model's backsolves
  give the rest. The filling took one component at a time and asked a dictionary of the shocks for
  every exogenous one. Timers put the step's time there and not in the backsolves: 14 seconds of a
  run on Julia 1.11, where the loop allocated memory as it went, and 3.5 on Julia 1.13, against 1 to
  2 seconds for the backsolves on both. Now the endogenous components are copied in a loop of their
  own, the exogenous ones keep the zero the array is made with, and the shocks are put in one by one:
  3 to 4.5 seconds a run on either version.

Checked
- **The same arrays, bit for bit.** In a copy of the solver the old loop ran beside the new one in
  every call and every component was compared: 292 million components a run and none different, for
  the EU–Thailand case with the standard closure and with a closure with swaps, on Julia 1.11 and on
  Julia 1.13 (55,653 of the components of a run are shocked exogenous ones).
- **The same results.** Against the runs of 1.8.0, on each of the three Julia versions and with both
  closures, the 643,184 results differ by 0.000001 of a percentage point and USD 0.00005 million at
  most, as two runs of one version do (0.000001 and USD 0.00001 million). No result is outside the
  yardstick against the reference run.

Measured on GTAP 12b, benchmark laptop, each run alone (seconds from the command to its end, the solve
in brackets):

| Case | Julia 1.13.4 | Julia 1.12.7 | Julia 1.11.3 |
|---|---:|---:|---:|
| EU–Thailand, `accurate` | 88.3 to 89.9 (71 to 72) | 90.8 to 91.4 (73) | 94.8 to 95.6 (73 to 74) |
| the same with 1.8.0 | 89.8 to 90.0 (71 to 72) | 93.6 to 93.7 (74) | 103.1 to 106.0 (81 to 84) |
| EU–Thailand, `fast` | 68.4 to 70.7 (50 to 52) | 69.8 (51) | 73.4 (52) |
| the same with 1.8.0 | 67.3 (49) | 70.9 (51) | 78.1 (55) |
| EU–Thailand, closure with swaps | 93.2 (74) | 94.9 (75) | 98.9 (76) |
| The 3×3 example, a later run | 7.2 to 7.7 | 9.5 to 9.7 | 11.2 to 11.7 |

Of the 6 seconds that Julia 1.11 still takes longer than 1.13, 2 are in the solve and the rest before
and after it (starting Julia, loading the packages, reading and writing). The list of methods compiled
ahead has the three lines the new code needs.

On the 32 GB laptop (Julia 1.11.3, three runs of the EU–Thailand case, the results those of 1.8.0)
the step takes 38 to 40 seconds instead of 57 to 76. A run takes 285 to 312 seconds from the command
to its end, against 292 to 312 with 1.8.0: two runs of one version differ by as much there, so the
laptop's figure stays at about 5 minutes.

## 1.8.0 — 14 December 2026

The linear solves are held to a rule that sees every equation of the model, and with it the kept
directions of 1.7.0 are safe and on by default. The EU–Thailand case on GTAP 12b takes 92 seconds
from the command to its end (111 in 1.7.0), and what the linear solves leave in the results of a
scenario with very large shocks falls from 0.4 of the yardstick to less than 0.0001. Prepared
folders stay valid.

Changed
- **What a linear solve has to meet.** The equations of the model are written in very different units:
  the rows of the matrix of GTAP 12b differ in size by fifteen orders of magnitude. A solve used to
  end when its residual was small in the plain norm, which is the residual of the largest equations.
  On a tariff scenario with shocks of 145 per cent, solves that had met their tolerance were still
  2 × 10⁻⁷ to 4 × 10⁻⁵ from solved in the small equations, and the linear solves alone put 0.4 of a
  yardstick into a result (a quantity in Panama's coal sector); the run was inside the yardstick
  with little to spare there, and with the kept directions of 1.7.0, which stop a solve earlier, 34
  results fell outside. Every residual of a solve is now that of the system with each equation
  divided by the size of its row: the residual GMRES makes small, the one the tolerance is measured
  on, and the one the kept directions are fitted to. The error of the unknowns then follows the
  residual.
- **Tolerances by sweep**, set by what the results need: 10⁻⁶ in the first sweep of an interval and
  10⁻⁸ in the later ones at `accurate` (10⁻⁶ and 10⁻⁷ at `fast`; 10⁻⁷ and 10⁻⁹ at `reference`, as
  before). The first sweep can be looser because the sweeps after it take out what it leaves. With
  these the linear solves leave less than 0.0001 of a yardstick in the results of either case, and
  the distance of the EU–Thailand run to the reference setting is what it was (0.00003 of a
  percentage point).
- **`--kept-directions` is on by default.** With the rule above a run with them cannot be told from
  one without (at the tightest tolerances the two differ by 0.00001 of a yardstick). 89 applications
  of the factor instead of 177 in the EU–Thailand run, 224 instead of 425 in the tariff scenario.
  The store gets room when a scenario fills it (128 directions, 256 at most: the tariff scenario
  keeps 224), its small algebra runs on all threads, and so do the single products of a solve with
  the matrix. `--kept-directions off` gives the same results with more applications.
- **PARDISO's solves are marked as safe for Julia's garbage collector**, so collections no longer
  wait for an application of the factor to end (3 to 6 seconds of a run).

Fixed
- **A wrong call behind the crash recorded with 1.7.0.** The two functions that mark a foreign call
  for the collector were called with an argument they do not take; a thread could be left marked as
  safe while it ran Julia code. That, not an interplay of three things, crashed runs during the
  development of 1.7.0, and it is why 1.7.0 left the solves unmarked. The same call was still made
  once a run, around the reading of the stored factor. Both places are corrected.

Measured on GTAP 12b, benchmark laptop, Julia 1.13.4, each run alone (seconds: solve / whole process /
by the clock):

| Case | 1.7.0 | 1.8.0 | 1.8.0 with `--kept-directions off` |
|---|---:|---:|---:|
| EU–Thailand, standard closure, `accurate` | 94.2 to 95.0 / 107 / 111 | 73.2 to 73.4 / 87.5 / 91.9 | 93.7 / 107.0 / 111.2 |
| EU–Thailand, standard closure, `fast` | 68.2 / 80.6 / 84.5 | 51.2 / 65.4 / 69.7 | |
| EU–Thailand, standard closure, `reference` | 164.5 / 176.5 / 180 | 138.0 / 152.0 / 156.3 | |
| United States tariffs of April 2025, closure with two swaps, `accurate` | 138.4 / 156.3 / 159.9 | 137.0 / 156.4 / 160.6 | 183.4 / 201.2 / 205.4 |
| The same, `fast` | not run | 100.4 / 116.5 / 120.9 | |
| The same, `reference` | not timed | 306.3 / 321.8 / 326.0 | |
| Three scenarios in one process (by the clock) | 277 | 232 | |
| The 3×3 example, a later run (by the clock) | 7.5 to 7.9 | 7.3 to 8.2 | |

Against the reference setting no result is outside the yardstick at `accurate` in either case, nor
at `fast` for EU–Thailand. On the tariff scenario the `accurate` setting is 0.9 of a yardstick from
the reference in one result (the price of land in coal in Panama), in this version and before: that
is the path with four intervals on shocks of this size, which the linear solves do not touch. At
`fast` three results of that scenario are outside (the price and the quantities of land in the same
sector, 2.2 per cent off), with these tolerances and with the tightest alike: two sweeps do not
carry shocks of this size, which is what the comparison with `reference` is for.

Tested
- **On Julia 1.11.3, 1.12.7 and 1.13.4**, each with the commands of the README in a fresh copy as a
  clone gives it: the 3×3 example, the full GTAP 12b database prepared from nothing (8.4 to 9.0
  minutes: matrix 1.5 to 1.9, factor 6.8 to 7.1), the EU–Thailand case at both settings, and a closure
  with swaps prepared and run. No result is outside the yardstick against the reference run on any of
  the three. From the command to its end the EU–Thailand run takes 90 seconds on Julia 1.13, 94 on
  1.12 and 103 to 106 on 1.11; the 3×3 example 8, 10 and 12 seconds. Julia 1.11 is slower in one
  step, the recovery of the substituted variables after each linear solve (17 seconds of a run
  against 5 to 7), as it was with the first version.
- **The list of methods compiled ahead carries the lines of all three Julia versions.** It had been
  renewed on 1.13 only since 1.6.0, and a line written by one version often does not apply on
  another: a run on 1.11 or 1.12 compiled three times as many methods as one on 1.13 (the 3×3 example
  took 15 seconds on 1.11 instead of 12).
- **On a 32 GB laptop** (Intel Core i7-6700HQ, 4 cores, Julia 1.11.3): three runs of the EU–Thailand
  case, 4.9 to 5.2 minutes from the command to its end (12.5 with version 1.2.1), no result outside
  the yardstick against the run of 1.2.1. A folder prepared with 1.2.1 was accepted as it was; a
  factor by rows took 30 minutes to make there. The peak commit charge is 52.5 GB (45.7 with 1.2.1),
  and Windows enlarged the pagefile to 27 GB.

Added
- README and guide: a section "Since the working paper". The paper documents the first version and
  cannot be changed now; the section says what was added since and gives the run times then and now.
- The note of the launcher and of `prepare.jl` on a factor by rows gives its time as measured on two
  machines (7 and 30 minutes), not the benchmark machine's alone.

Tried and not adopted
- Tolerances ten times looser again (10⁻⁵ and 10⁻⁷): a quarter fewer applications, but the linear
  solves then are the largest part of the distance to the reference in the easy case.
- The stored factor brought up to date for the rescaling of rows and columns along the path: no
  fewer applications.
- A store of kept directions cut to those in which the factor is most stale: twice the applications.

## 1.7.0 — 14 December 2026

A run takes a quarter less time again on a full database (the EU–Thailand case: 111 seconds from the
command to its end, against 154 to 156) and little more than half on a small one (the 3×3 example: 8
seconds against 13). The numerical method and the arithmetic of a run are those of 1.6.0 (the two
versions differ by 2 × 10⁻⁸ at most over the 643,184 results of the EU–Thailand case), and prepared
folders stay valid.

Changed
- **The stages of a sweep no longer wait for each other.** A sweep refreshes the matrix for each of its
  three stages, one after another on the one coefficient engine, and solves three linear systems. Until
  now every stage waited for the other two before it started its solve, so the stored factor stood idle
  for the 2.7 seconds of the three refreshes of every sweep, and again whenever all three solves were at
  their own matrix products. Since the factor by rows is applied to one right-hand side at a time,
  nothing is gained by collecting the three: a stage now starts its solve as soon as its own matrix is
  there, the factor serves the applications in the order they are asked for, and the stage that needs
  the most iterations (the one furthest along the path) refreshes first. With a factor by columns the
  stages wait and solve in lockstep as before.
- **Less time outside the solve.** The stored factor is read from the first moment of a scenario, beside
  the rest of the set-up, instead of after it: the set-up of the solver process takes 7 seconds
  instead of 11. The check against the demand equations is made by the solver process, where its code
  is compiled, and reads only the variables it uses: from the end of the scenario to the launcher's
  last line 4 seconds pass instead of 9 to 13, and a small model no longer waits for the launcher to
  compile the check. The work at the end of a sweep (new stage states, their checks and distances:
  four passes over the database) runs side by side: 0.25 seconds a sweep instead of 0.65.
- **Eight Julia threads for a large database** instead of four (half the logical processors, between 4
  and 8; a database whose stored factor is under 1 GB keeps 4). The solver's generated code is laid out
  for the number of threads, so the first run of a large database after the update compiles six of its
  functions again (about a minute, once).

Added
- **`--kept-directions on`** (off by default). Every iteration of a linear solve applies the factor
  once, and the directions that come out are worth keeping: a later solve of the run can fit its
  residual with their images under its own matrix, at the cost of matrix products, and search only
  outside their span. The factor is stale in few directions, the same all along the path, so the
  solves of the last interval then need no more applications than those of the first: 90 to 93
  applications instead of 184 in the EU–Thailand run, and the run takes 92 to 96 seconds by the
  clock instead of 111. It is off because it is not yet safe for every scenario. A solve ends
  when its residual is below the tolerance in the plain 2-norm, which is blind to the smallest
  equations of the model; they come out right without the store because every application of the
  factor corrects all equations and a solve makes several, and with the store it makes one to three. On
  the EU–Thailand case nothing shows (no result outside the yardstick against the reference setting,
  largest difference 0.00016 of a percentage point). On the United States tariff scenario of April
  2025 (a 145 per cent tariff on China, two closure swaps), 34 of 643,184 results were outside the
  yardstick against the reference run, where the run without the option has none: all of them in
  Panama's oil sector and Venezuela's gas exports. Use the option only for a kind of scenario that you
  have checked against `--setting reference` with it. It takes about 3 GB more memory on GTAP 12b.

Measured on GTAP 12b, benchmark laptop, Julia 1.13.4, each run alone (seconds: solve / whole process /
by the clock):

| Case | 1.6.0 | 1.7.0 | 1.7.0 with `--kept-directions on` |
|---|---:|---:|---:|
| EU–Thailand, standard closure, `accurate` | 119.5 to 122.0 / 133 to 139 / 154 to 156 | 94.2 to 95.0 / 107 / 111 | 75.0 to 77.9 / 88 to 92 / 92 to 96 |
| EU–Thailand, standard closure, `fast` | 85.6 / 100.0 / 124.2 | 68.2 / 80.6 / 84.5 | 58.5 / 72.3 / 76.3 |
| EU–Thailand, standard closure, `reference` (solve / by the clock) | 216.9 / not kept | 164.5 / 180 | 135.3 / 153.9 |
| United States tariffs of April 2025, closure with two swaps, `accurate` | 164.4 to 169.3 / 190 / not kept | 138.4 / 156.3 / 159.9 | 129.9 / 149.9 / 154.0 (34 results outside, see above) |
| Three scenarios in one process (by the clock) | 377 | 277 | 258 |
| The 3×3 example, a later run (by the clock) | 12.9 to 13.6 | 7.5 to 7.9 | the option does nothing below 50,000 unknowns |

- Applications of the factor in the EU–Thailand run: 184 as before, at 0.38 s beside the refreshes
  (0.34 s when nothing else runs); the sweeps of the four intervals take 91 seconds instead of 117.
  Memory: free commit charge fell no lower than in 1.6.0 (30 to 32 GB left of the machine's 88).
- Results: 1.7.0 against 1.6.0, `accurate`, EU–Thailand: largest difference 2 × 10⁻⁸. `accurate` and
  `fast` against `reference`: no result outside the yardstick. The tariff scenario against its
  reference run: none outside. Three scenarios in one process against the same scenarios run singly:
  none outside.
- Not tried: the 32 GB laptop; a database between the 10×10 aggregation and GTAP 12b in size.

Tried and not adopted
- *PARDISO's solves marked as safe for Julia's garbage collector.* While a thread is inside PARDISO the
  collector waits for it, and every thread that needs a collection stands still: 3 seconds of a run.
  Marked solves ran clean in a dozen full-database runs and then crashed a run three times out of
  three (an access violation in Julia's own type tables) when they came together with products on
  several threads and a task feeding the kept directions during the solves. Each two of the three ran
  clean, and a run with bounds checking on found no index out of range. The cause was not found. The
  solves are not marked; the reading of the stored factor, which happens once and before any solve, is.
- *Another choice of iterate in the linear solver.* On recorded systems of a run: a residual with every
  equation divided by the size of its row gave the same errors one iteration later; left
  preconditioning, which makes an estimate of the error small instead of the residual, stalled at an
  error of 0.7 because the factor is in single precision and its first application is never corrected.
- *A cheaper way to the images of the kept directions.* Images kept from the solve that made them
  contradict newer ones (45 to 62 applications against 43 on the first systems of a run). A correction
  of only the rows of the matrix that changed is no cheaper than the whole product: the rows of this
  matrix differ in size by fifteen orders of magnitude, the change that counts for a plain residual is
  in the large rows, and the rows that hold all but 10⁻⁷ of it hold two thirds of the entries.
- *A store of kept directions with a limit.* Cut by age it made solves slower than no store (231 to 275
  applications against 184): the first directions of a run are the important ones. This is what the
  recycling tried for the technical paper ran into. A stricter rule for what counts as new changed
  nothing: nine directions in ten are new.
- *More Julia threads for the refresh alone.* With six or eight threads the second and third refresh of
  a sweep are faster, but without the kept directions the sweep is not: the factor is busy from the
  end of the first refresh to the end of the sweep.

What a run now waits for (EU–Thailand, 95 seconds of solve): 69 seconds in the 184 applications of the
factor, then the first refresh of each sweep and the work on the stage states. The next thing to try is a
stopping rule for the linear solves that sees the small equations, which would let the kept directions
be the default.

## 1.6.0 — 14 December 2026

Faster runs on a full database: about a quarter less time. The numerical method is unchanged, prepared
folders stay valid, and results agree with those of 1.5.0 within the yardstick (643,184 results of each
case compared, none outside).

Changed
- **The stored factor is applied on all threads.** The solver keeps the matrix by columns and PARDISO
  reads rows; handed the column arrays, PARDISO factorized the transpose and applied it with its
  transposed solve, which runs on one core whatever the threads. A factor made of the matrix by rows
  is applied with PARDISO's parallel solve, one right-hand side at a time for the three systems of a
  sweep. For GTAP 12b that factor also has no perturbed pivot where the other has one, so a solve
  needs fewer iterations (the check solve of the preparation: 3 against 16). Which form is the better
  preconditioner depends on the database: for the 3×3 example it is the factor by columns (7
  iterations against 13). So the preparation makes the factor by rows and, if PARDISO had to perturb
  a pivot, the other form as well, and keeps the one whose check solve needs fewer iterations
  (`prepare.jl --factor-form best`, the default; `rows` and `columns` decide it by hand). A folder
  prepared before keeps its factor by columns and its speed; `julia prepare.jl factor --scope FILE`
  tries a factor by rows and keeps it beside the other if it is the better (`factor_rows\`; 8 minutes
  and 15.6 GB of disk for GTAP 12b), and runs take it. `run_fast.jl --factor-form columns` takes the
  old one, for comparisons.
- **The matrix handed to PARDISO keeps its indices in the library's integer type.** The wrapper
  converted 52 million indices at every application of the factor, a tenth of a second each time.
  This part of the gain needs no new factor.
- **The check of a finished run is optimised again.** The compiler settings that 1.5.0 gave the
  launchers' own code were taken over by the modules they load, and the check against the demand
  equations took 26 seconds on a full-database run instead of 8, which is more than the faster start
  had gained on such a run (small models did gain). The modules now get the usual settings back before
  heavy work on a large database: the check takes 11 to 13 seconds, and the start is as fast as in
  1.5.0. The launchers also take themselves out of Windows power throttling, as they did the processes
  they start: started from an application in the background, their own part of a call took about twice
  as long (a run of the 3×3 example 19 seconds by the clock instead of 13 under those conditions).

Measured on GTAP 12b, benchmark laptop, Julia 1.13.4, each run alone (seconds: solve / whole process /
by the clock):

| Case | 1.5.0 | 1.6.0 |
|---|---:|---:|
| EU–Thailand, standard closure, `accurate` | 158.0 to 162.6 / 180 / 214 to 217 | 119.5 to 122.0 / 133 to 139 / 154 to 156 |
| EU–Thailand, standard closure, `fast` | 117.5 / 134.3 / 176.7 | 85.6 / 100.0 / 124.2 |
| United States tariffs of April 2025, closure with two swaps, `accurate` (solve) | 224.7 | 164.4 to 169.3 |
| UK–India, Australia–India, standard closure, `accurate` | not run | 100.8 / 115.8 / 142.3 and 97.0 / 111.2 / 136.0 |

- Applications of the factor in the EU–Thailand run: 219 right-hand sides at 0.46 s each before, 184
  at 0.345 s now; with the old factor and only the index change, 217 at 0.425 s (solve 152.4 s).
- `accurate` against `reference` with the new factor (EU–Thailand): no result outside the yardstick.
- **Three scenarios in one process** (the three agreements, one call of `run_fast.jl` with three
  names): 377 seconds by the clock against 434 for three calls; each scenario after the first costs
  its solve and about a second, and free memory did not fall further than in a single run. (More than
  two scenarios in one process had not been run before.)
- Memory and disk: the factor by rows takes 15.4 GB in memory and 15.6 GB on disk, against 14.5 and
  14.7 GB. Not tried: the 32 GB laptop with the new factor; a factor by rows in double precision; the
  choice between the forms on a full-size database other than GTAP 12b.
- The list of methods compiled ahead (`package/src/precompile_statements.jl`) is renewed for the new
  functions; without that the solve of the 3×3 example took twice as long (1.4 against 0.7 s).

Tried and not adopted (these were the ideas the technical paper lists as not built)
- *Two scenarios advanced together, their linear systems solved as one block.* A block of six
  right-hand sides costs 1.55 s against 0.99 s for three, so a pair of scenarios would save about a
  fifth of the time of the applications while both are solving, an estimated 7 per cent of a run, and
  needs a second scenario's state in memory. Most of what the idea promised is now obtained for a single
  scenario. Not built.
- *A threaded version of the dense part of the solve.* The parallel application above is PARDISO's
  own. The dense part proper is the factor's largest block, 32,516 columns and 42 per cent of the
  factor; applying it to the three right-hand sides in one pass (as a Schur complement, with threaded
  BLAS) should save a further quarter to a third of the application time. It needs a row matching of
  our own first (the matrix has structural non-zeros on a quarter of its diagonal only). Not built.
- PARDISO's two-level factorization and its solve switches for several right-hand sides: no gain.
- Rows and columns numbered in reverse: a factor 8 per cent smaller, with three perturbed pivots and
  31 corrections on the check system. Rejected: a perturbed pivot costs more than the size saves.

## 1.5.0 — 13 December 2026

Added (the solver's numerical code is that of 1.4.0; prepared folders stay valid; a run that ends well
is as before, in time and in results)
- **A failed run is explained** (`run_fast.jl --diagnose on|off`, default `on`; new file
  `scripts/gtap_failure_diagnosis.jl`). After a run that stopped or ended with `needs refinement` the
  launcher reads the log and the database and writes what failed, why, and what to do: printed, written
  to `results\diagnosis.txt`, and in the closing JSON line as `suggested_swaps`. It changes no file,
  starts no run, and takes about 3 seconds.
  - *A region that cannot follow a very large shock*: the cells that carried the largest residual in
    the intervals that did not settle, their regions with four figures of the base data, and the swap
    to try as it has to stand in the scenario and scope files. Two patterns: gross investment below
    depreciation (`Swap cgdslack("r") = qinv("r");`), and saving negative and above 25 per cent of
    consumption (`Swap dpsave("r") = qsave("r");`). A stop on a value that is not finite names no
    cell: up to three candidate regions are then given, most likely first.
  - *Errors of set-up*: a prepared folder that does not belong to the model, database, scope file,
    Julia version or copy of the solver (two copies of one version can differ in the line ends of
    their code files, as a ZIP download and a git clone do: met in the tests of this version); Swap lines that differ between scenario and scope file (they are named), or swaps
    without `--closure`; a variable the condensed model does not keep; swaps that make no closure the
    model can solve; a factor that fails its check; a changed model with statements in the wrong
    place; the memory guard. `prepare.jl` prints the same after a preparation that failed. An error
    the diagnosis does not know is said to be unknown, with a pointer to `report_issue.jl`.
- `the scenario shocks a variable outside the scope file` names the elements and says what to do.

Changed
- **The launchers start in about a second.** Julia compiled the whole of `run_fast.jl` and
  `prepare.jl` with full optimisation before their first line ran: 2.4 s in version 1.0.0, 9.5 s since
  the behaviour check and the condensation came in with 1.2.0 (measured for `--version`). The
  launchers' own code, which only reads options and files and starts the solver's process, is now
  compiled without optimisation; the modules that compute and the solver itself are as before.
  `--version` answers in 1.4 s; a later run of the 3×3 example takes 10 s from the command to its end
  (17 s before), of the 10×10 aggregation 11 s; on a full-database scenario of 2,817 shocks the
  launcher's part falls from 12.9 to 3.7 s, with the same command files. The documents had kept
  quoting the 8 seconds of version 1.0.0; their times are measured again.
- **Without a settings file the launchers say what to set.** They used to fall back on the folders
  of the machine the solver was developed on, and then stopped on a file missing there. Now a folder
  that comes neither from `paths.toml` nor from the command line stops the call with the option to
  give and where to set it.
- README and the installation guide rewritten after a review. Each thing is said once: one table of
  sizes and times, one section on checking a run, troubleshooting that starts from the diagnosis.
  Dates, version history and accounts of tests are left to this change log; the README no longer has
  a table of versions. `model/README.md`, the worked example, the guides for coding agents and the
  comments at the head of the launchers follow.

How it was found and checked
- The United States tariffs of April 2025 (up to 145 per cent on China) on GTAP 12b as shipped: the
  run stops on Lebanon (investment) and, with that fixed, on Kyrgyzstan (saving). With both swaps it
  solves in 228 s and agrees with the `reference` setting in all 643,184 results. GEMPACK (Gragg 2-4-6
  and 8-16-24 in one piece) failed on the same data with and without the swaps, and solved it in four
  and in eight subintervals (2 h 22 min, 4 h 40 min). Run on those scenarios, the diagnosis gives the
  two swaps.
- The errors of set-up were collected from the logs of earlier studies. Each is tested with its
  message; a swap without `--closure`, a shock outside the scope and a forced `needs refinement` as
  real failures on the 3×3 example.

## 1.4.1 — 12 December 2026

Documents only (the solver is that of 1.4.0; prepared folders stay valid)
- **The full GTAP 12b database on a 32 GB laptop**: tested (Intel Core i7-6700HQ, 4 cores, 31.9 GB,
  Windows 10, Julia 1.11.3, solver 1.2.1, default options). It runs: preparation 47 minutes, a run
  12.5 minutes (solve 11), against about 10 and 3 on the 64 GB benchmark machine; most memory in use
  45.7 GB of commit charge, which fits because Windows enlarges the pagefile. The same results. README
  has a new section, "The full database on 32 GB", with the figures and seven steps that help
  (pagefile, other programs, SSD, power, `--setting fast`, the memory options, aggregation); the
  requirements, the troubleshooting entry of the memory guard, the installation guide (step B2),
  `aggregations/README.md`, `AGENTS.md` and `docs/agents/` say the same.
- Not tested there: the `reference` setting, a closure with swaps, Julia 1.13, less than 32 GB.

## 1.4.0 — 12 December 2026

Added (the solver itself is that of 1.3.0; prepared folders stay valid)
- Guides for AI coding agents: `AGENTS.md` (orientation, environment, a smoke test on the 3×3 example
  with the values to expect, rules, how to check a change, releasing), `CLAUDE.md` and
  `.github/copilot-instructions.md` pointing to it, and `docs/agents/`: `ARCHITECTURE.md` (method,
  processes, every file's job, the folders the solver writes, what makes a prepared folder valid),
  `RECIPES.md` (step-by-step tasks and a table of failures) and `GLOSSARY.md`. Every command in them
  was run as written.
- For OpenAI Codex: `docs/agents/CODEX.md` (how Codex finds the instructions, its sandbox and network,
  a Codex Cloud set-up script, not yet tried on Linux) and folder rules that Codex loads by itself:
  `scripts/AGENTS.md`, `model/AGENTS.md`, `docs/AGENTS.md`. The smoke test writes inside the repository
  (`.work\`), within a coding agent's sandbox.
- **Reporting problems**: `report_issue.jl` drafts a GitHub issue with every detail needed (versions,
  git commit, Julia, machine, command, error, settings, size of the database, model, run configuration
  and the end of its logs; home folder and user name replaced; no data of the database) and prints a
  link that opens the issue filled in. The script sends nothing. An issue template
  (`.github/ISSUE_TEMPLATE/bug_report.md`); README "Troubleshooting" asks users to report; AGENTS.md
  asks agents to offer the user a report on any failure that is not a mistake of use, and never to
  submit one without the user's yes.
- `.gitignore` leaves out `paths_*.toml`, `.work/` and `issue_report.md`.

## 1.3.0 — 12 December 2026

Added
- **Your own aggregation of the GTAP Data Base**, for machines without the 64 GB the full database
  needs: `aggregate.jl` aggregates `basedata.har`, `sets.har` and `default.prm` to the regions,
  sectors and endowments of a mapping file in the layout of GTAPAgg's `.agg` files, in Julia
  (`scripts/gtap_aggregate.jl`, with a reader and writer of header array files,
  `scripts/gtap_har_io.jl`). `--write-mapping` writes a file to start from. The rules are those of
  GTAP's own aggregation programs; on GTAP 12b and its 10×10 `default.agg` every array equals that of
  FlexAgg to the precision of the files, and a run on it gives the same 5,287 results.
- `aggregations/`: the worked 10 regions × 10 sectors example (mapping, scope, two scenarios) and
  its README, with the measured cost of the full database against an aggregation.
- README "Your own aggregation"; the installation guide's route B starts with the choice between
  the full database and an aggregation.

Changed
- Documents: that GEMPACK is not needed is said once, under the requirements, instead of in many
  places.

Not changed: the solver. Prepared folders of earlier versions stay valid. After the update the
launcher builds its package once more (about a minute), as after any change in `scripts/`.

## 1.2.1 — 11 December 2026

Changed (documents only; the solver is that of 1.2.0)
- The installation guide is no longer six steps in a row. It is a set-up done once (steps 1 to 3)
  and then three routes that do not build on one another: **A** run the demo, **B** use the standard
  GTAP model on your database, **C** make a model of your own. New flow chart, contents and headings;
  what were steps 4, 5 and 6 (4a ... 6f) are routes A, B and C (A1 ... C6). The old links `#step4`,
  `#step5` and `#step6` still work.
- README and the worked example refer to the routes.

## 1.2.0 — 11 December 2026

Added
- **A changed model is condensed from its text.** The solver condenses a model itself from `gtapv7.tab` and
  `gtapv7.sti` (`scripts/gtap_tab_condenser.jl`): a model folder that holds only these two files is
  prepared and run. The result is written beside them as `gtapv7.jct` and `gtapv7.jcs` and made again
  when either file changes. Files compiled by TABLO in the folder are used as before. Checked on the
  3×3 example (standard and changed model, against TABLO's files and against GEMPACK's GEMSIM) and on
  GTAP 12b (the matrix and its factor are those of TABLO's files; 558,424 results, none outside the
  yardstick).
- **More sweeps where they are needed** (`--extra-sweeps`, default 3; `--refine-limit`, default 0.005).
  An interval whose stage residual after the sweeps of the setting is still above the limit is swept
  again until it is at or below it. A run that did not "need refinement" before takes the passes and
  gives the results it did; `--extra-sweeps 0` is the earlier behaviour.
- **A check that does not rest on the solver's own residuals** (`--behaviour-check`, default on):
  after a run, the demand equations of the standard model are evaluated in levels at the end state
  (domestic and imported goods for each buyer, imports by source, value added) and the largest gap is
  printed and written to `results/behaviour_check.csv`.
- **Versions**: the file `VERSION`, this change log, `--version`, and the version in every record.

Changed
- The messages about a model folder: only `gtapv7.tab` and `gtapv7.sti` are required.
- README, `model/README.md`, the installation guide (step 6, route C since 1.2.1) and the worked example describe the
  route without TABLO first.

Not changed: the prepared folders of earlier versions stay valid (no file that enters their identity
was edited).

## 1.1.0 — 11 December 2026 (commit 430f3ba)

Added
- Running a changed version of the standard GTAP model, compiled with TABLO: installation guide
  step 6, README "Using your own model", the worked example `example_3x3/changed_model`
  (supply of capital that responds to its real rental rate), checked against GEMSIM.
- The solver reads TABLO's files for GEMSIM (`gtapv7.gst`, `gtapv7.gss`) as well as
  `gtapv7.axt` and `gtapv7.axs`.
- Checks of a model folder: compiled files not made from the model file beside them, both pairs in
  one folder, a variable or equation over a set that cannot be filled, a coefficient used by an
  equation whose formula comes after the last equation (it stayed at zero without a word before).

## 1.0.1 — 10 and 11 December 2026 (commits cf3445f to 6691301)

Changed
- Julia 1.13: the static blocks of the matrix are compiled as 16 functions, so the preparation takes
  as long as on Julia 1.11 (it took a quarter of an hour longer); a warning of Julia 1.12 and later
  removed. Results are unchanged.
- Times measured again on Julia 1.13.4; guide, README and replication tables updated.
- How to cite: the ESCAP working paper (ESCAP/2-WP/177), `CITATION.cff`.

## 1.0.0 — 8 and 9 December 2026 (commits f3a4d69 to 7e7b7fc; tag `paper-r1` at bfda46c)

The first public version and the state described in the technical paper: the portable package with
its launchers (`run_fast.jl`, `prepare.jl`, `compare_runs.jl`), the compiled standard model, the
scenarios of the benchmark, the 3×3 example without the GTAP Data Base, the "needs refinement"
status of a run, the replication set of the paper, the MIT licence, the installation guide.
