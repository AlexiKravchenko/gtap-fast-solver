# A changed GTAP model, worked through on the 3×3 example

This folder shows, step by step, how to run a **changed version of the standard GTAP model** instead of the
one that comes compiled in `model\`. The change is small but real: the supply of capital responds to its
real rental rate. The example runs on the database of `..\` (no GTAP Data Base licence needed); the steps
are the same for the full database.

| File | What it is |
|---|---|
| `elastic_capital.tab` | The lines added to `gtapv7.tab`, above the comment `END OF GTAP model equations`: a parameter `ETAK` (the elasticity, 1.0 in every region), a variable `qeshift` and an equation `E_qeshift`: `qe(e,r) = ETAK(r) * pefactreal(e,r) + qeshift(e,r)` for capital. |
| `scope_elastic_capital.cmf` | The standard closure of `..\scope_3x3.cmf` with the change switched on (`Swap qe(ENDWC,REG) = qeshift(ENDWC,REG);`) and the same shock lines. |
| `tmsfse_elastic_capital.cmf` | The experiment of `..\tmsfse.cmf` (the power of the EU's tariff on food from SSA cut by 10 per cent) with the same swap. |

## What you need

The package, and nothing else: the solver condenses a changed model itself from its text. (A model
compiled with TABLO can be used too, see "With TABLO" at the end.)

## Steps

From the package folder (here `C:\gtap-fast-solver`). This is route C of the installation guide.

**1. A model folder of your own**, with the model file and the condensation file of `model\`:

```powershell
New-Item -ItemType Directory C:\gtap\my_model
Copy-Item model\gtapv7.tab, model\gtapv7.sti C:\gtap\my_model
```

**2. Change the model.** New statements go **above the comment `END OF GTAP model equations`** (line 4379 of
`gtapv7.tab`): the reports that follow it (welfare summary, volumes, data checks) are GEMPACK's to write, and
the solver does not work them out. With your own change, edit `gtapv7.tab` in any text editor. Here, the lines
of `elastic_capital.tab` go just above that comment — in a text editor, or with these three lines:

```powershell
$tab = Get-Content C:\gtap\my_model\gtapv7.tab
$at = ($tab | Select-String -SimpleMatch 'END OF GTAP model equations').LineNumber - 3
$tab[0..($at-1)] + (Get-Content example_3x3\changed_model\elastic_capital.tab) + $tab[$at..($tab.Count-1)] | Set-Content C:\gtap\my_model\gtapv7.tab
```

(`$at` is the line `!<` that opens that comment; the new lines go in front of it.)

**3. Point the solver at the folder**, with a settings file of its own, so that the work of the changed
model is kept apart from that of the standard model. `paths_my_model.toml` in the package folder:

```toml
database = 'example_3x3'
work     = 'C:\gtap33_my_model'
model    = 'C:\gtap\my_model'
```

**4. Prepare, and run under the standard closure.** Under the standard closure the change is switched off,
so the run must give the results of the standard model — the check that the changed model was read as it should
be. That check needs the same run of the standard model. If you have not made it
([the example](../README.md), or route A of the guide), make it first:

```powershell
Set-Content paths_3x3.toml "database = 'example_3x3'", "work = 'C:\gtap33_work'"
julia prepare.jl standard --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia run_fast.jl --name tmsfse --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
```

Then the changed model, and the comparison of the two:

```powershell
julia prepare.jl standard --scope example_3x3\scope_3x3.cmf --paths paths_my_model.toml
julia run_fast.jl --name tmsfse --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_my_model.toml
julia compare_runs.jl C:\gtap33_work\runs\tmsfse C:\gtap33_my_model\runs\tmsfse
```

The preparation of the changed model begins with `model condensed: gtapv7.jct and gtapv7.jcs in
C:\gtap\my_model; 873 blocks of the matrix, 72 variables substituted`: the solver has condensed it and
written the result beside the model file (about two seconds). Expect `no result outside the yardstick (716 compared)` and
`variables in one run only: 0 in the first, 1 in the second` (the new variable `qeshift`).

After any later change of `gtapv7.tab` or `gtapv7.sti`, prepare into a new folder: a prepared closure belongs to
the model it was made with, a run refuses it for another one, and `prepare.jl` writes over nothing. Give the
settings file another `work` folder (`work = 'C:\gtap33_my_model_2'`) and repeat the two commands. (The solver
condenses the model again by itself.)

**5. Switch the change on**: prepare the closure with the swap once, then run the scenario that repeats it:

```powershell
julia prepare.jl closure --scope example_3x3\changed_model\scope_elastic_capital.cmf --out C:\gtap33_my_model\prepared\closure_elastic_capital --paths paths_my_model.toml
julia run_fast.jl --name tmsfse_elastic --closure C:\gtap33_my_model\prepared\closure_elastic_capital --scenario example_3x3\changed_model\tmsfse_elastic_capital.cmf --scope example_3x3\changed_model\scope_elastic_capital.cmf --paths paths_my_model.toml
```

**6. Verify**, as for every new kind of scenario: the same run at the `reference` setting, then compare.

```powershell
julia run_fast.jl --name tmsfse_elastic_ref --setting reference --closure C:\gtap33_my_model\prepared\closure_elastic_capital --scenario example_3x3\changed_model\tmsfse_elastic_capital.cmf --scope example_3x3\changed_model\scope_elastic_capital.cmf --paths paths_my_model.toml
julia compare_runs.jl C:\gtap33_my_model\runs\tmsfse_elastic C:\gtap33_my_model\runs\tmsfse_elastic_ref
```

Expect `no result outside the yardstick (719 compared)`.

## What you should find

| Result (experiment `tmsfse`) | Standard model | Elastic capital (`ETAK` = 1) |
|---|---:|---:|
| EV, US$ million: SSA / EU / ROW | +1,062 / −620 / −183 | +990 / −482 / −184 |
| Capital stock `qe("Capital",r)`, %: SSA / EU | 0 / 0 (fixed) | −0.103 / +0.009 |
| Real GDP `qgdp`, SSA, % | +0.021 | −0.016 |
| SSA food exports `qxw("Food","SSA")`, % | +27.4 | +27.4 |

The real rental of capital falls in SSA, so with elastic supply SSA's capital stock shrinks and its welfare
gain is smaller; the EU's loss is smaller because its capital stock grows.

## How it was checked

The changed model was run as above, from a folder that held only `gtapv7.tab` and
`gtapv7.sti`, and compared with three other solutions of the same experiment, each closure on its own:

- the same model compiled with TABLO of the free GEMPACK trial (Release 12.2.001) and run by this solver:
  all 719 results agree (largest gaps 0.00000001 percentage points and US$ 0.00004 million), and the two
  matrices are equal to rounding;
- GEMPACK's GEMSIM (Gragg, 80/120/160 steps) on the model as TABLO compiled it: all 719 results agree within
  the yardstick of the main README (largest gaps 0.00002 percentage points and US$ 0.005 million);
- under the standard closure, the standard model: 716 results agree.

## With TABLO

A model folder that holds files compiled by TABLO is run from them. With a source-code licence of GEMPACK,
`gtapv7.sti` stays as it is (its option `wfp` writes a program; TABLO then writes `gtapv7.axt` and
`gtapv7.axs`). With an executable-image licence, the free trial included
(<https://www.copsmodels.com/gpeidl.htm>), change `wfp` to `pgs` first: TABLO then prepares the model for
GEMSIM and writes `gtapv7.gst` and `gtapv7.gss`, which the solver reads just as well.

```powershell
cd C:\gtap\my_model
(Get-Content gtapv7.sti) -replace '^wfp ', 'pgs ' | Set-Content gtapv7.sti    # executable-image licence only
tablo -sti gtapv7.sti
cd C:\gtap-fast-solver
```

TABLO ends with `Successful completion of TABLO`. With its files in the folder, compile again after every
change of the model file; the solver refuses compiled files that were not made from the files beside them.

## Your own change

See `..\..\model\README.md`, section "A changed model", for what a changed model may contain, what the
solver checks, and when a model folder needs a `standard.cmf` of its own.
