# A small example: 3 regions × 3 sectors, no GTAP Data Base licence needed

This folder lets you test the installation and run the solver end to end **without the licensed GTAP
Data Base**. It is the classic teaching aggregation of the GTAP short courses — Sub-Saharan Africa,
the European Union and the Rest of the World, with food, manufactures and services — and the two
textbook experiments on the EU's protection against SSA.

The database is small (3×3×3) and old (GTAP Data Base version 4, reference year 1995). It is for
**testing and learning only**, not for analysis.

## Where these files come from (provenance)

| File | Source |
|---|---|
| `basedata.har`, `default.prm`, `sets.har` | Copied unchanged from the `NCORS3x3` version folder of **RunGTAP 3.75**, the GTAP course application "GTAP Course 3x3 aggregation (SSAEUROW)": standard GTAPv7 model, GTAP Data Base version 4. Originally developed for the African Short Course in Global Trade Analysis (January 1998); files updated for the 26th Short Course (2018). RunGTAP is distributed by the Center for Global Trade Analysis: https://www.gtap.agecon.purdue.edu/products/RunGTAP/ |
| `scope_3x3.cmf` | The standard GE closure of that version (`standard.cls`: psave varies by region, `pfactwld` is the numeraire) plus the shock lines of the two experiments below. |
| `tmsfse.cmf` | The version's experiment **TMSFSE**: "10 percent reduction in power of import tariff on food from SSA into EU" — `Shock tms("Food","SSA","EU") = -10;`. |
| `unieussa.cmf` | The version's experiment **UniEUSSA**: "Unilateral liberalization of EU with respect to SSA" — the EU's import tariffs on SSA goods (`tms`) and its export taxes/subsidies on goods to SSA (`txs`) removed, with the shock values of the version's `tms.shk` and `txs.shk` written out explicitly. |

The experiments are described in GTAP's "Hands-on Document to Introduce GEMPACK, GTAP and RunGTAP"
(on the GTAP website).

## Run it

From the repository root, with Julia installed and `Pkg.instantiate()` done (see the main
README). Point the solver at this folder and at a work folder of its own with a settings file —
copy `paths.example.toml` to, say, `paths_3x3.toml`:

```toml
database = 'C:\path\to\gtap-fast-solver\example_3x3'
work     = 'C:\gtap33_work'
```

Then prepare once and run:

```powershell
julia prepare.jl standard --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia run_fast.jl --name tmsfse --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia run_fast.jl --name unieussa --scenario example_3x3\unieussa.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
```

On this model the matrix has 716 unknowns, so everything is quick: the preparation and each run take
about 4 seconds from the command to its end, 0.2 of them the solve. Nearly all of the rest is Julia
starting and loading the solver.

What the runs give (1995 data — textbook answers, not current analysis):

| Run | SSA food exports | EV, US$ million (SSA / EU / ROW) |
|---|---:|---:|
| `tmsfse` (the power of the EU's tariff on food from SSA cut by 10 per cent) | +27.4% | +1,062 / −620 / −183 |
| `unieussa` (full EU liberalization w.r.t. SSA) | +31.9% | +2,595 / −2,096 / −576 |

The power of a tariff is one plus its rate. A cut of 10 per cent in it is most of this tariff: its rate
falls from 13.0 to 1.7 per cent.

Results land in `<work>\runs\<name>\results` (`julia_integrated_solution.csv` has every variable the
condensed system keeps; `ev` is the equivalent variation). To check a run against a finer setting:

```powershell
julia run_fast.jl --name tmsfse_ref --setting reference --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia compare_runs.jl C:\gtap33_work\runs\tmsfse C:\gtap33_work\runs\tmsfse_ref
```

Checked with the repository as it stands: both runs end with exit code 0, and the `tmsfse` run at
the accurate setting agrees with the reference setting in all 716 results (largest gap
under 0.0001 US$ million, in a trade balance).

## The welfare decomposition

```powershell
julia run_fast.jl --name tmsfse_welfare --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml --welfare on
```

adds `welfare.har` to the results (open it with ViewHAR), every contribution variable (`cnt*`) to the
solution file, and `volume.har`. The summary (header `A`) says what brought the EV of each region, US$
million:

| | Allocative efficiency | Terms of trade | Investment and saving | Total |
|---|---:|---:|---:|---:|
| SSA | 67.27 | 954.54 | 39.79 | 1,061.60 |
| EU | 198.77 | −822.69 | 4.27 | −619.65 |
| Rest of the world | −0.13 | −138.08 | −44.31 | −182.53 |

The other four columns (endowments, technology, population, preferences) are zero: the experiment
shocks a tariff.

## Results by group of shocks

`unieussa.cmf` names its two kinds of shocks as groups:

```text
Subtotal tms = the EU's import tariffs on goods from SSA ;
Subtotal txs = the EU's export taxes and subsidies on goods to SSA ;
```

Its run therefore also writes `subtotals.csv`: every result with the part each group brought. With
`--welfare on` each group has a welfare file as well (`welfare_subtotal_1.har`,
`welfare_subtotal_2.har`). What the two groups bring (US$ million; per cent for the exports):

| | The EU's import tariffs | The EU's export taxes | Together |
|---|---:|---:|---:|
| EV, SSA | 1,733.9 | 860.9 | 2,594.8 |
| EV, EU | −1,171.4 | −924.4 | −2,095.8 |
| EV, Rest of the world | −346.7 | −229.2 | −575.9 |
| SSA food exports | +30.8 | +1.1 | +31.9 |

GEMPACK gives the same figures for both tables, to within US$ 0.01 million.
