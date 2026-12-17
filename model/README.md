# The model that comes with the solver

This folder holds the standard GTAP model, version 7, already compiled. `run_fast.jl` and `prepare.jl` use it
unless another model folder is named (section "A changed model" below).

| File | What it is | Where it comes from |
|---|---|---|
| `gtapv7.tab` | The model file: "GTAP Model Version 7, August 2023" (Corong and others, 2017) | Published by the Center for Global Trade Analysis, Purdue University, as a public download: resource "Standard GTAP version 7 (GTAPv7) model files", https://www.gtap.agecon.purdue.edu/resources/res_display.asp?RecordID=6438, linked from the current-model page https://www.gtap.agecon.purdue.edu/models/current.asp (accessed 8 December 2026) |
| `gtapv7.sti` | The condensation of the model: which variables are omitted, substituted out and backsolved, written as stored input for TABLO | Comes with the model file |
| `gtapv7.axt`, `gtapv7.axs` | The compiled model: the two files that TABLO, the compiler of GEMPACK, wrote when it compiled the two files above (TABLO Version 7.0 of GEMPACK Release 12.1.004, on 18 December 2023, as the files themselves say) | TABLO |
| `standard.cmf` | The base command file: the standard closure of the model. The launcher puts it in front of every scenario file | This solver |

The solver reads the equations of the condensed model from `gtapv7.axt` and `gtapv7.axs`, the formulas of the
coefficients and the list of data to read from `gtapv7.tab`, and which variables are condensed out from
`gtapv7.sti`.

SHA-256 of the files (a prepared closure belongs to the model with exactly these files):

```text
bbff19fdfaaed0615f736b377d57c1a534958850de24d328dad1236456243b1c  gtapv7.tab
9e4350511b2afb18f8d59ac5eaac8647915c0f1afd1ef62991a0f104ec85c1cf  gtapv7.sti
4c16c5841c56aabbb66430aa2c1a7960d724ada39eea184d522e40d277da8b28  gtapv7.axt
eb85d58ad8643257870c089e9a96cbb4b54dcdebfe7859f82059792c1f0a69d2  gtapv7.axs
b7561b3e238ed8cef793ba4e7c3090ac7992949f2e875166962f4b92393a47a6  standard.cmf
```

Keep the files as they are, byte for byte: a change in a single byte makes the solver treat every prepared
closure as made for another model. For a git repository, `..\.gitattributes` tells git to leave the line
endings of the five files alone.

## A changed model

To run a changed version of the standard GTAP model, change the model file in a folder of your own and name
the folder; the solver condenses the model itself. A worked example, with the results to expect:
`..\example_3x3\changed_model\README.md`.

1. Copy `gtapv7.tab` and `gtapv7.sti` of this folder to a folder of your own and change `gtapv7.tab` there.
   Keep the file names. The folder needs nothing else.
2. Name the folder, in the settings file or for one call:

   ```toml
   model = 'C:\gtap\my_model'
   ```

   ```powershell
   julia prepare.jl standard --scope scenarios\scope_standard.cmf --model-dir C:\gtap\my_model --out D:\gtap_work\prepared\my_model
   ```

   ```powershell
   julia run_fast.jl --name test --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf --model-dir C:\gtap\my_model --standard D:\gtap_work\prepared\my_model
   ```

   The first call prints `model condensed: gtapv7.jct and gtapv7.jcs in C:\gtap\my_model; ... blocks of the
   matrix, 72 variables substituted` and writes these two files beside the model file (about two seconds).
   The solver also writes and compiles Julia code for the model. The code of the standard model comes compiled
   with the solver; that of a model of your own is compiled where it is first met, and kept: by the first
   preparation of a small database (a `basedata.har` under 1 MB; under two minutes, once for all the small
   databases of that model), by the first run of a large one (about a minute for each database).
3. Prepare again, **into a new folder, after every change of the model**: give `--out` a name that is not in
   use, or delete the folder of the model as it was. A prepared closure belongs to the model it was made with.
   A preparation does not write into a folder that has one, and a run compares the files of the model with
   those the closure was prepared for and stops if they differ. A settings file of its own for the changed
   model (with its own `work` folder) keeps its prepared folders and runs apart from those of the standard
   model.

If the folder has a `standard.cmf` of its own, that is the base command file; otherwise the one of this folder
is used, which fits as long as the changed model keeps the variables of the standard closure. A change that is
switched on by a closure of its own can also use swaps, as the worked example does: the `Swap` lines go in the
scope file (prepared with `prepare.jl closure`) and are repeated in each scenario file.

### What the condensation does

`gtapv7.tab` holds the equations of the model, linear in the variables; `gtapv7.sti` says which variables to
leave out (they are held at zero) and which to substitute, each with the equation that defines it. The solver
(`scripts\gtap_tab_condenser.jl`) writes every equation as a sum of coefficient times variable, drops the
omitted variables, solves each named equation for its variable and puts the result in every other equation,
adds like terms, and writes down the blocks of the matrix of the equations that are left and, for each
substituted variable, how to work it out afterwards. The result goes to `gtapv7.jct` and `gtapv7.jcs`, in the layout of TABLO's files, so that the rest of the solver reads it as
it reads those. The two files hold a copy of the model file and of the condensation file: after a change of
either, the next call condenses the model again (`model condensed again`) and the closures prepared before are
refused.

For the standard model the result is TABLO's: on the 3×3 example and on the full GTAP 12b Data Base the matrix
has the same entries in the same places (values equal to rounding), its factor is the same, and the results
are the same (716 and 558,424 results, none outside the yardstick).

### With files compiled by TABLO

A folder that holds files compiled by TABLO is run from them; the solver's own pair is then not made. Compile in the model folder with the condensation of `gtapv7.sti`:

```powershell
tablo -sti gtapv7.sti
```

- **Source-code licence of GEMPACK:** `gtapv7.sti` as it is. Its option `wfp` writes a program, and TABLO
  writes `gtapv7.axt` and `gtapv7.axs`. It also writes the program itself (`gtapv7.for`), which the solver
  does not use: nothing has to be compiled or linked after TABLO.
- **Executable-image licence**, including the free trial of GEMPACK (<https://www.copsmodels.com/gpeidl.htm>:
  Release 12.2.001, a Limited Executable-Image licence for six months): change the line `wfp` of
  `gtapv7.sti` to `pgs` first. TABLO then prepares the model for GEMSIM and writes `gtapv7.gst` and
  `gtapv7.gss`. The limit on size of that licence applies to simulations with GEMSIM, not to compiling.

The solver reads either pair. For the standard model the two pairs give it the same model: the files of
this folder (TABLO of Release 12.1.004) and the pair `pgs` of TABLO 12.2.001 hold the same 39 sets,
594 coefficients, 268 variables, 218 equations, 618 formulas, 375 blocks of the condensed matrix,
72 backsolves and 495 constant factors. With TABLO's files, compile again after every
change of `gtapv7.tab` or `gtapv7.sti`.

### What the solver checks

Each check stops with a message that says what to do. `prepare.jl` and `run_fast.jl` check the model folder
before anything else:

- The folder holds `gtapv7.tab` and `gtapv7.sti`.
- The model file has nothing that the solver cannot follow (next section). Each statement that the
  standard model does not have is looked at, and the message gives its line.
- Without files of TABLO: the model can be condensed. An equation that is not linear in the variables (two
  variables multiplied, a variable divided by, a constant standing alone), a name in an equation that the
  model file does not declare, a substitution of a variable that the model does not have or that stands
  inside a sum in its equation: each is refused with the equation or the substitution named.
- With files of TABLO: only one pair (a folder with both pairs is refused, since only one of them can come
  from the last compilation), and the pair was compiled from the `gtapv7.tab` and `gtapv7.sti` beside it
  (TABLO keeps a copy of both in the compiled table file; the solver compares it with the two files, line by
  line and without regard to spacing).

The preparation then checks the model together with the database (the message is in `assemble.log` of the
prepared folder):

- Every variable and equation ranges over sets whose elements the solver can work out, and every index of a
  coefficient or a variable runs over the set it is declared for (`SHR(r,c)` for `SHR(c,r)` is refused).
- The arrays of the database have the elements of the sets in the order of `sets.har`. Numbers are taken by
  their places, so with another order they would go to the wrong region or commodity.
- What the model file asserts holds (`Assertion` statements: elasticities of the right sign, one type of
  mobility for each endowment, and any of your own). An assertion that the solver cannot
  look at is named in the log.

### What a changed model may contain

- New coefficients, parameters, formulas, variables and equations over the sets of the model, and changes to
  the existing ones, **above the comment `END OF GTAP model equations`** (line 4379 of `gtapv7.tab`). The
  reports that follow that comment (welfare summary, volumes, data checks) the solver
  does not work out: an equation behind them is refused, with its line. (The welfare summary and
  the volumes of the standard model the solver writes itself, with `--welfare on`.)
- **Formulas and reads count in the order of the file**: the equations have the values that the coefficients have after all
  `Read` and `Formula` statements of the file, wherever these stand. A `Read` replaces what a formula before it
  gave, so a default goes in front of a `Read (ifheaderexists)`. What the solver does not follow it refuses: a
  formula that uses a coefficient before it has all its values, and one that changes a coefficient from its own
  value without being `(initial)`, which would change it again at every point of the path.
- New sets whose elements are listed in the model file, as `ENDWC # capital endowment # (capital)` is, each
  by itself (no range, `a1-a9`). The solver gives elements to the sets of the standard model and to sets with
  listed elements. A new set read from a file, or worked out from data or from other sets, is refused where a
  variable, an equation, a coefficient or a formula uses it.
- Units: a variable is a change, in its own unit, when it is declared `(change)` or `(linear,change)`, and a
  percentage change otherwise. Its results, its shocks and the parts of groups of shocks follow the
  declaration; its name does not matter.
- Data: the solver reads coefficients from the files `GTAPDATA` and `GTAPPARM` of the model, that is,
  `basedata.har` and `default.prm` of the database folder. A new coefficient read from data needs its header
  in one of these two files; a read from another file is refused. A second coefficient read from a header of
  the standard model has the values before the simulation (TABLO does not take this: there, use a
  `Formula (initial)`).
- **What the solver has in its own code has to stay as the standard model has it.** It carries the data of that
  model forward by its `Update` statements, which are written into the code, and works out the sets of the
  standard model itself. So these are refused, with the line, where a model changes them: an `Update` statement;
  the header from which a coefficient with an `Update` statement is read (put other values under that header
  of the database); the sets over which such a coefficient, or a variable of an `Update` statement, is
  declared, and its unit; and the definitions of `REG`, `COMM`, `MARG`, `ACTS`, `ENDW`, `ENDWT`, `NMRG`,
  `ENDWM`, `ENDWS`, `ENDWMS`, `ENDWF` and `DEMD`.
- **No `Update` statements of your own.** A new coefficient with one (a price level, a tax in money terms,
  emissions) would keep its first value during the simulation, so such a model is refused. Where the
  coefficient can be made of data that do move, a `Formula` does it, with a value kept from before the
  simulation:

  ```text
  Coefficient (all,r,REG) BASEINC(r) # income before the simulation #;
  Formula (initial)(all,r,REG) BASEINC(r) = INCOME(r);
  Coefficient (all,r,REG) INCINDEX(r) # index of income, 1 before the simulation #;
  Formula (all,r,REG) INCINDEX(r) = INCOME(r) / BASEINC(r);
  ```

- A formula marked `(initial)` is worked out once, from the data before the simulation; any other at every
  point of the path. A formula for a coefficient that the solver carries forward (`VDPP`, `SAVE`, ...) is
  refused: change the value in the database.
- Linear variables and equations only: `(levels)` is refused, and so are a `Formula & Equation` in one
  statement, a `Complementarity`, a qualifier set for all statements that follow (`(default=change)`), a
  statement whose first word is no keyword (`Equaton`), a name declared twice, an `(integer)` coefficient, a
  default for `(nonzero_by_zero)`, a `Mapping` that the equations need, and strong comments (`![[! ... !]]!`).
- Reports of your own after the last equation (files, reads, formulas, writes): the solver passes them over. A
  formula there for a coefficient that the equations use is none of them and counts.
- The equivalent variation and its contributions (section 11 of `gtapv7.tab`, from the variable `uelasev` to
  the welfare summary) are solved by the equations of your file, and equations of your own may read them.
  `--welfare on` writes its tables as the standard model adds the contributions up. It works as long as the
  section keeps its sets, variables, coefficients and formulas; an equation of it may be another one (next
  section). Whether another equation is right the solver cannot say: when the contributions then miss EV, the run
  names the equations that differ. Statements of your own may stand among them, where the place for them is.
- The solver reads what the standard GTAP model, version 7, uses of the TABLO language. A change that brings in
  other constructs may not be read; the preparation then stops with an error.
- For the condensation by the solver: one declaration for each `Variable`, `Coefficient`, `Equation` and `Set`
  keyword, as in the standard file; equations linear in the variables, without a constant; a substituted
  variable stands in its equation outside sums, with the indices of the equation as its arguments (its own
  coefficient may be any expression: the equation is divided by it). Conditions in equations are
  `IF[condition, ...]` on the values of coefficients, `IF[index in SET, ...]` and
  `IF[index = "element", ...]`, one in another if need be. Not provided for are a condition on an index of an
  equation, `(all,i,SET: condition)`, "or", two indices compared, and an element that no set of the model file
  lists, such as a region: there a coefficient that a `Formula` makes 1 or 0 does the same.
- An equation whose coefficients are all zero in the database says nothing there, and the solver holds the variable
  it is named after unchanged ("A database in which a region does not export a commodity"). If one
  of the coefficients grows along the path of the shocks, as `INCOME(r) - BASEINC(r)` does, the run stops and names
  the equation: divide it by what starts from zero, so that its own variable has a coefficient in the database.
- Two indices may be compared in a formula, over different sets too: `sum{m,MARG, IF[c = m, 1, 0]}` is 1 where the
  commodity `c` is a margin commodity. An index used as a number (`c + 1`, `c > d`) is refused.
- These checks find what the solver cannot follow; they do not show that a change is right. Run the model with the
  change switched off (the results have to be the standard model's) and, for a formula of a new kind, look at a result
  that shows its values.

### The contribution of a technical change on imports

The standard model scales the contribution of a bilateral import-augmenting technical change (`ams`) to
the equivalent variation by the factor of the exporting region, and the same term of `EV_ALT` by that of the
importing one. Where `ams` is shocked the seven contributions therefore miss EV, and a
run with `--welfare on` says how large the gap is. The model that comes with the solver is
left as GTAP publishes it. To have the contributions add up, change one word in a copy, in the equation
`E_CNTtech_ams`:

```text
CNTtech_ams(c,s,d) = [0.01 * EVSCALFACT(d)] * VMSB(c,s,d) * ams(c,s,d);
```

(`EVSCALFACT(s)` in the standard model.) With a change of 20 per cent in the productivity of manufactures
that the EU imports from the rest of the world, on the 3×3 example, the contributions then come to
US$ 88,060.7 million where EV is 88,060.9, instead of 84,084.8. No other result changes.

What has been tried and what has not:

- Tried: the condensation by the solver. Standard model and the worked
  example from their text alone, on the 3×3 example: the results of the route through TABLO's files (716 and
  719 results, none outside the yardstick), the same matrix. On the full GTAP 12b Data Base: the same matrix, the same
  factor and the same results as with the files of this folder (EU–Thailand, 558,424 results, none outside),
  and the worked example under the standard closure. Three checks of the condensation itself, since it
  must not change the solution: no substitution at all, the substitutions in reverse order, and five more
  substitutions through equations whose own coefficient is not a number; all give the standard results (the
  first and the last with the factor in double precision: their single-precision factor fails the solver's
  own check solve).
- Tried: a changed model compiled with TABLO, the worked example of `..\example_3x3\changed_model` (a parameter
  set by a formula, a new variable and a new equation, switched on by a swap), compiled with TABLO
  into the pair for GEMSIM. Under the standard closure the changed model gives the results of the standard
  model.
- Tried: each check of the section before the last, with a model file changed but not compiled
  again, a folder with both pairs, a folder without compiled files, a new set worked out from other sets, an
  equation added at the end of the model file, and everything that the last section says is refused.
- Tried, each on the 3×3 example with GEMPACK as the referee and no result outside the yardstick:
  - 25 equations and 10 formulas in forms that the standard model does not use (conditions, sums in sums
    and in a denominator, an equation solved for its left side, a variable on both sides, a coefficient
    given its values in pieces, indices in another order);
  - a formula behind the last equation for an elasticity that the equations use, and a default in front of
    the `Read` that replaces it;
  - the worked example under each of the two closures;
  - a model with variables of every kind of unit, a base-year value, and equations that read the equivalent
    variation and its contributions, with tariffs of 100 and 150 per cent.
- Tried: a copy of this folder named with `--model-dir` gives the same command files as the
  model that comes with the solver.
- Not tried: the closure of the worked example with its swap on the full GTAP Data Base, and changes that
  bring in constructs of the TABLO language that the standard model does not use.

### A database in which a region does not export a commodity

The standard model divides by the value of the exports of every commodity from every region (the ratio
`PW_PM`, which weighs domestic sales in the world summaries of output). The GTAP Data Base has exports of
every pair; a database that keeps the zeros of its sources may not. The solver runs such a database on the model as it is, and guards the pairs itself:

- `PW_PM(c,r)` is 1 for a commodity `c` that region `r` does not export (the value a modeller would give
  as the Zerodivide default of that formula);
- the three export summaries of the pair, `vxwfob(c,r)`, `pxw(c,r)` and `qxw(c,r)`, do not change. Their
  equations have no coefficient left for such a pair (0 = 0), and the solver holds the variable an
  equation is named after unchanged wherever the equation has none.

Nothing else of the model is touched, and a database with exports of every pair is solved as before. The
preparation says what it guarded and lists the cells in `guarded.txt` of the prepared folder; every run
repeats the first line and has it in its closing line (`guarded`).

Any other formula of the model file that divides by zero on a database still stops the preparation,
with the coefficients and cells named: give that formula a Zerodivide default in a copy of the model,
or aggregate until the value is not zero.

## Why the model files are here

The model file and the compiled files are the work of the Center for Global Trade Analysis and of GEMPACK's
compiler. The Center distributes the model source (the .TAB, .STI and .CMF files of the standard GTAP model
and its variants) publicly at no cost (the resource record above), and the equations are designed to be open
so that researchers can inspect, adapt and replicate model specifications, provided the model documentation
is properly cited. This repository redistributes the files unchanged, with that citation:

Corong, E. L., T. W. Hertel, R. A. McDougall, M. E. Tsigas and D. van der Mensbrugghe (2017). The standard
GTAP model, version 7. *Journal of Global Economic Analysis*, vol. 2, No. 1, pp. 1–119.
https://doi.org/10.21642/JGEA.020101AF
