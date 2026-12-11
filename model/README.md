# The model that comes with the solver

This folder holds the standard GTAP model, version 7, already compiled. `run_fast.jl` and `prepare.jl` use it
unless another model folder is named, so nothing of GEMPACK is needed to prepare a database or run a scenario
— nor, since version 1.2.0, to run a changed model (section "A changed model" below).

| File | What it is | Where it comes from |
|---|---|---|
| `gtapv7.tab` | The model file: "GTAP Model Version 7, August 2023" (Corong and others, 2017) | Published by the Center for Global Trade Analysis, Purdue University, as a public download: resource "Standard GTAP version 7 (GTAPv7) model files", https://www.gtap.agecon.purdue.edu/resources/res_display.asp?RecordID=6438, linked from the current-model page https://www.gtap.agecon.purdue.edu/models/current.asp (accessed 8 December 2026) |
| `gtapv7.sti` | The condensation of the model: which variables are omitted, substituted out and backsolved, written as stored input for TABLO | Comes with the model file |
| `gtapv7.axt`, `gtapv7.axs` | The compiled model: the two files that TABLO, the compiler of GEMPACK, wrote when it compiled the two files above (TABLO Version 7.0 of GEMPACK Release 12.1.004, on 18 December 2023, as the files themselves say) | TABLO |
| `standard.cmf` | The base command file: the standard closure of the model. The launcher puts it in front of every scenario file | This solver |

The solver reads the equations of the condensed model from `gtapv7.axt` and `gtapv7.axs`, the formulas of the
coefficients and the list of data to read from `gtapv7.tab`, and which variables are condensed out from
`gtapv7.sti`. It runs no GEMPACK program.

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
the folder. Nothing of GEMPACK is needed: since version 1.2.0 (11 December 2026) the solver condenses the model
itself. A worked example, with the results to expect and a check against GEMPACK:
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
3. Prepare again. A prepared closure belongs to the model it was made with: the solver compares the files of
   the model with those the closure was prepared for and stops if they differ. A settings file of its own for
   the changed model (with its own `work` folder) keeps its prepared folders and runs apart from those of the
   standard model.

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
substituted variable, how to work it out afterwards. This is the algebra TABLO does for GEMPACK. The result
goes to `gtapv7.jct` and `gtapv7.jcs`, in the layout of TABLO's files, so that the rest of the solver reads it as
it reads those. The two files hold a copy of the model file and of the condensation file: after a change of
either, the next call condenses the model again (`model condensed again`) and the closures prepared before are
refused.

For the standard model the result is TABLO's: on the 3×3 example and on the full GTAP 12b Data Base the matrix
has the same entries in the same places (values equal to rounding), its factor is the same, and the results
are the same (716 and 558,424 results, none outside the yardstick).

### With TABLO, if you prefer

A folder that holds files compiled by TABLO is run from them, as before version 1.2.0; the solver's own pair
is then not made. Compile in the model folder with the condensation of `gtapv7.sti`:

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
72 backsolves and 495 constant factors (11 December 2026). With TABLO's files, compile again after every
change of `gtapv7.tab` or `gtapv7.sti`. One caution on this route: the solver takes the formulas of TABLO's
table file from number 310 on as those TABLO generated, which is right when the model file has the 309
formulas of the standard model or more; a model file with fewer formulas should be run without TABLO's files.

### What the solver checks

Each check stops with a message that says what to do. `prepare.jl` and `run_fast.jl` check the model folder
before anything else:

- The folder holds `gtapv7.tab` and `gtapv7.sti`.
- Without files of TABLO: the model can be condensed. An equation that is not linear in the variables (two
  variables multiplied, a variable divided by, a constant standing alone), a name in an equation that the
  model file does not declare, a substitution of a variable that the model does not have or that stands
  inside a sum in its equation: each is refused with the equation or the substitution named.
- With files of TABLO: only one pair (a folder with both pairs is refused, since only one of them can come
  from the last compilation), and the pair was compiled from the `gtapv7.tab` and `gtapv7.sti` beside it
  (TABLO keeps a copy of both in the compiled table file; the solver compares it with the two files, line by
  line and without regard to spacing).

The preparation then checks the model itself (the message is in `assemble.log` of the prepared folder):

- Every variable and equation ranges over sets whose elements the solver can work out, and the statements of
  the change stand where the solver evaluates them (next section).

### What a changed model may contain

- New coefficients, parameters, formulas, variables and equations over the sets of the model, and changes to
  the existing ones, **above the comment `END OF GTAP model equations`** (line 4379 of `gtapv7.tab`). The
  solver evaluates the formulas of the model file up to its last equation; the reports that follow that
  comment (welfare summary, volumes, data checks) are GEMPACK's and not evaluated by the solver, so an
  equation put after them makes the preparation stop with a message that says to move it. Give a coefficient
  its values (`Read` or `Formula`) before the equations that use it, as TABLO asks: a coefficient that an
  equation uses and that gets its values only after the last equation is refused.
- New sets whose elements are listed in the model file, as `ENDWC # capital endowment # (capital)` is. The
  solver gives elements to the sets read from the database (`REG`, `COMM`, `MARG`, `ACTS`, `ENDW`), to those
  the standard model works out from them (`NMRG`, `ENDWM`, `ENDWS`, `ENDWMS`, `ENDWF`, `DEMD`, `UACT`,
  `UCOM`) and to sets with listed elements. A new set read from a file, or worked out from data or from other
  sets, is not supported: a model with a variable or an equation over such a set is refused at preparation.
- Data: the solver reads coefficients from the files `GTAPDATA` and `GTAPPARM` of the model, that is,
  `basedata.har` and `default.prm` of the database folder. A new coefficient read from data needs its header
  in one of these two files; a read from another file is not supported.
- The solver reads what the standard GTAP model, version 7, uses of the TABLO language. A change that brings in
  other constructs may not be read; the preparation then stops with an error.
- For the condensation by the solver: one declaration for each `Variable`, `Coefficient`, `Equation` and `Set`
  keyword, as in the standard file; equations linear in the variables, without a constant; in equations,
  `IF[condition, ...]` and `IF[index in SET, ...]` as the standard model uses them (a condition on an index of
  an equation, `(all,i,SET: condition)`, and "or" in a condition are not provided for); a substituted variable
  stands in its equation outside sums, with the indices of the equation as its arguments (its own coefficient
  may be any expression: the equation is divided by it).

What has been tried and what has not:

- Tried (11 December 2026, version 1.2.0): the condensation by the solver. Standard model and the worked
  example from their text alone, on the 3×3 example: the results of the route through TABLO's files (716 and
  719 results, none outside the yardstick), the same matrix, and for the worked example agreement with
  GEMSIM 12.2 on all 719 results under each closure. On the full GTAP 12b Data Base: the same matrix, the same
  factor and the same results as with the files of this folder (EU–Thailand, 558,424 results, none outside),
  and the worked example under the standard closure. Three checks that need no GEMPACK, since a condensation
  must not change the solution: no substitution at all, the substitutions in reverse order, and five more
  substitutions through equations whose own coefficient is not a number; all give the standard results (the
  first and the last with the factor in double precision: their single-precision factor fails the solver's
  own check solve).
- Tried (11 December 2026): a changed model compiled with TABLO, the worked example of `..\example_3x3\changed_model` (a parameter
  set by a formula, a new variable and a new equation, switched on by a swap), compiled with TABLO of the free
  trial of GEMPACK 12.2.001 into the pair for GEMSIM. On the 3×3 example the solver and GEMSIM 12.2 (Gragg,
  80/120/160 steps) agree on all 719 results under each of the two closures (largest gaps 0.00002 percentage
  points and US$ 0.005 million), and under the standard closure the changed model gives the results of the
  standard model.
- Tried (11 December 2026): each check of the previous section, with a model file changed but not compiled
  again, a folder with both pairs, a folder without compiled files, a new set worked out from other sets, an
  equation added at the end of the model file, and a formula put after the last equation.
- Tried (3 December 2026): a copy of this folder named with `--model-dir` gives the same command files as the
  model that comes with the solver.
- Not tried: the closure of the worked example with its swap on the full GTAP Data Base, and changes that
  bring in constructs of the TABLO language that the standard model does not use.
- `read_compiled.jl` in the `code` folder of `2026_12_03_003_preloaded_gtap_model` (in the author's records)
  reads two model folders with the solver's own readers and compares them item by item, in a few seconds and
  without GEMPACK; it gave the counts quoted under "With TABLO, if you prefer".

## Why the model files are here

The model file and the compiled files are the work of the Center for Global Trade Analysis and of GEMPACK's
compiler. The Center distributes the model source (the .TAB, .STI and .CMF files of the standard GTAP model
and its variants) publicly at no cost (the resource record above), and the equations are designed to be open
so that researchers can inspect, adapt and replicate model specifications, provided the model documentation
is properly cited. This repository redistributes the files unchanged, with that citation:

Corong, E. L., T. W. Hertel, R. A. McDougall, M. E. Tsigas and D. van der Mensbrugghe (2017). The standard
GTAP model, version 7. *Journal of Global Economic Analysis*, vol. 2, No. 1, pp. 1–119.
https://doi.org/10.21642/JGEA.020101AF
