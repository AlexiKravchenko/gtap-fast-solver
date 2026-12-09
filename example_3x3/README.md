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

From the repository root, with Julia 1.11 installed and `Pkg.instantiate()` done (see the main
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

On this model the matrix has 734 unknowns, so everything is quick: the preparation takes about two
minutes (nearly all of it Julia compiling the solver on first use, once), the first run compiles the
model's generated code in half a minute, and after that a run is about six seconds, one to two of
them the solve. These are times on Julia 1.11. Julia 1.13 gives the same results, but compiles one
large routine of the model very slowly: there the preparation took 26 minutes and the first run 29,
and later runs about 16 seconds (see Requirements in the main README).

What the runs give (1995 data — textbook answers, not current analysis):

| Run | SSA food exports | EV, US$ million (SSA / EU / ROW) |
|---|---:|---:|
| `tmsfse` (EU food tariff on SSA cut 10%) | +27.4% | +1,062 / −620 / −183 |
| `unieussa` (full EU liberalization w.r.t. SSA) | +31.9% | +2,595 / −2,096 / −576 |

Results land in `<work>\runs\<name>\results` (`julia_integrated_solution.csv` has every variable the
condensed system keeps; `ev` is the equivalent variation). To check a run against a finer setting:

```powershell
julia run_fast.jl --name tmsfse_ref --setting reference --scenario example_3x3\tmsfse.cmf --scope example_3x3\scope_3x3.cmf --paths paths_3x3.toml
julia compare_runs.jl C:\gtap33_work\runs\tmsfse C:\gtap33_work\runs\tmsfse_ref
```

Checked with the repository as it stands: both runs end with exit code 0, and the `tmsfse` run at
the accurate setting agrees with the reference setting in all 716 results (largest gap
0.00007 US$ million, in a trade balance).
