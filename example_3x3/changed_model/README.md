# A changed GTAP model, worked through on the 3×3 example

This folder shows, step by step, how to run a **changed version of the standard GTAP model** instead of the
one that comes compiled in `model\`. The change is small but real: the supply of capital responds to its
real rental rate. The example runs on the database of `..\` (no GTAP Data Base licence needed); the steps
are the same for the full database.

| File | What it is |
|---|---|
| `elastic_capital.tab` | The lines added to `gtapv7.tab`, above the comment `END OF GTAP model equations`: a parameter `ETAK` (the elasticity, 1.0 in every region), a variable `qeshift` and an equation `E_qeshift`: `qe(e,r) = ETAK(r) * pefactreal(e,r) + qeshift(e,r)` for capital. |
| `scope_elastic_capital.cmf` | The standard closure of `..\scope_3x3.cmf` with the change switched on (`Swap qe(ENDWC,REG) = qeshift(ENDWC,REG);`) and the same shock lines. |
| `tmsfse_elastic_capital.cmf` | The experiment of `..\tmsfse.cmf` (EU tariff on SSA food cut by 10 per cent) with the same swap. |

## What you need

GEMPACK's compiler **TABLO**, to compile the changed model, once per change. Any GEMPACK licence will do,
including the free trial: <https://www.copsmodels.com/gpeidl.htm> (Limited Executable-Image version of
GEMPACK, Release 12.2.001, with a licence for six months). Its size limit applies to simulations with
GEMSIM, not to compiling: the solver then runs the compiled model at any size.

## Steps

From the package folder (here `C:\gtap-fast-solver`), after step 4 of the install guide.

**1. A model folder of your own**, with the model file and the condensation file of `model\`:

```powershell
New-Item -ItemType Directory C:\gtap\my_model
Copy-Item model\gtapv7.tab, model\gtapv7.sti C:\gtap\my_model
```

**2. Change the model.** New statements go **above the comment `END OF GTAP model equations`** (line
4379 of `gtapv7.tab`): the solver evaluates the formulas of the model file up to its last equation, and
the reports that follow that comment (welfare summary, volumes, data checks) are not for it. With your
own change, edit `gtapv7.tab` in any text editor. Here, the lines of `elastic_capital.tab` go just above
that comment — in a text editor, or with these three lines:

```powershell
$tab = Get-Content C:\gtap\my_model\gtapv7.tab
$at = ($tab | Select-String -SimpleMatch 'END OF GTAP model equations').LineNumber - 3
$tab[0..($at-1)] + (Get-Content example_3x3\changed_model\elastic_capital.tab) + $tab[$at..($tab.Count-1)] | Set-Content C:\gtap\my_model\gtapv7.tab
```

(`$at` is the line `!<` that opens that comment; the new lines go in front of it.)

**3. Compile it with TABLO**, in the model folder. With a source-code licence of GEMPACK, `gtapv7.sti` stays
as it is (its option `wfp` writes a program; TABLO then writes `gtapv7.axt` and `gtapv7.axs`). With an
executable-image licence, the trial included, change `wfp` to `pgs` first: TABLO then prepares the model for
GEMSIM and writes `gtapv7.gst` and `gtapv7.gss`, which the solver reads just as well.

```powershell
cd C:\gtap\my_model
(Get-Content gtapv7.sti) -replace '^wfp ', 'pgs ' | Set-Content gtapv7.sti    # executable-image licence only
tablo -sti gtapv7.sti
cd C:\gtap-fast-solver
```

TABLO ends with `Successful completion of TABLO`. (A line `'wmic' is not recognized` before it does no harm.)
The folder now holds `gtapv7.tab`, `gtapv7.sti`, `gtapv7.gst` and `gtapv7.gss`, and some files of TABLO's own
that the solver does not use.

**4. Point the solver at the folder**, with a settings file of its own, so that the work of the changed
model is kept apart from that of the standard model. `paths_my_model.toml` in the package folder:

```toml
database = 'example_3x3'
work     = 'C:\gtap33_my_model'
model    = 'C:\gtap\my_model'
```

**5. Prepare, and run under the standard closure.** Under the standard closure the change is switched off,
so the run must give the results of step 4 of the install guide — the check that the changed model was
read as it should be:

```powershell
julia prepare.jl standard --scope example_3x3\scope_3x3.cmf --paths paths_my_model.toml
julia run_fast.jl --name tmsfse --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_my_model.toml
julia compare_runs.jl C:\gtap33_work\runs\tmsfse C:\gtap33_my_model\runs\tmsfse
```

Expect `no result outside the yardstick (716 compared)` and `variables in one run only: 0 in the first, 1 in
the second` (the new variable `qeshift`).

**6. Switch the change on**: prepare the closure with the swap once, then run the scenario that repeats it:

```powershell
julia prepare.jl closure --scope example_3x3\changed_model\scope_elastic_capital.cmf --out C:\gtap33_my_model\prepared\closure_elastic_capital --paths paths_my_model.toml
julia run_fast.jl --name tmsfse_elastic --closure C:\gtap33_my_model\prepared\closure_elastic_capital --scenario example_3x3\changed_model\tmsfse_elastic_capital.cmf --scope example_3x3\changed_model\scope_elastic_capital.cmf --paths paths_my_model.toml
```

**7. Verify**, as for every new kind of scenario: the same run at the `reference` setting, then compare.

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

On 11 December 2026 the changed model was compiled with TABLO of the free GEMPACK trial (Release 12.2.001,
Limited Executable-Image licence) and solved for `tmsfse` both by this solver and by GEMPACK's GEMSIM
(Gragg, 80/120/160 steps), each closure on its own. All 719 results of each closure agree within the
yardstick of the main README; the largest gaps are 0.00002 percentage points and US$ 0.005 million. Under the
standard closure the changed model also agrees with the standard model (716 results).

## Your own change

See `..\..\model\README.md`, section "A changed model", for what a changed model may contain, what the
solver checks, and when a model folder needs a `standard.cmf` of its own.
