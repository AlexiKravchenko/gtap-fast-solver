# Glossary

Terms of GTAP, of computable general equilibrium (CGE) modelling and of this solver, as used in the
code and the documents. See [AGENTS.md](../../AGENTS.md) for orientation.

## GTAP and its files

| Term | Meaning |
|---|---|
| **GTAP** | Global Trade Analysis Project (Center for Global Trade Analysis, Purdue University): a database of the world economy and the standard model that uses it. |
| **GTAP Data Base** | Input–output tables, trade, protection and parameters for about 160 regions and 65 sectors (release 12b: 163 × 65, reference year 2023 used here). **Licensed**: never committed to this repository. |
| **Standard GTAP model, version 7 (GTAPv7)** | The CGE model of `model/gtapv7.tab` (Corong and others, 2017). Firms, a regional household (private, government, saving), Armington trade, margins, endowments. |
| **`basedata.har`, `sets.har`, `default.prm`** | The three files of a database: flows (US$ million), set elements, parameters (elasticities). |
| **Header array file (.har)** | The binary file format of GTAP data: arrays under four-character headers (`VFOB`, `ESBD`, ...). Read and written natively by `scripts/gtap_har_io.jl`. |
| **Header** | The four-character key of an array in a .har file, for example `VDFB` (domestic purchases by firms at basic prices). |
| **Sets** | `REG` regions, `COMM` commodities, `ACTS` activities (same elements as COMM in GTAP 12b), `MARG` margin commodities (transport), `ENDW` endowments (land, labour types, capital, natural resources). |
| **Endowment mobility** | `EFLG`: mobile (moves freely between sectors), sluggish (moves imperfectly; elasticity `ETRE` < 0), fixed (sector-specific). |
| **Aggregation** | A smaller database: regions, sectors or endowments merged. `aggregate.jl` makes one from a mapping file (`.agg` or `.agr` of GTAPAgg). |
| **GTAPAgg, FlexAgg** | GTAP's own aggregation programs (built on GEMPACK). Not needed here; `aggregate.jl` follows their rules. |
| **GEMPACK, TABLO, GEMSIM** | The usual software for GTAP: TABLO compiles the model file, GEMSIM (or a compiled program) solves it. Used here only as the benchmark and as an optional route for a model compiled by TABLO. |
| **RunGTAP** | A Windows interface to GTAP with GEMPACK; the source of the public 3×3 teaching database in `example_3x3/`. |

## Model files

| Term | Meaning |
|---|---|
| **Model file (`gtapv7.tab`)** | The model in the TABLO language: sets, coefficients, formulas, variables, linearised equations. |
| **Condensation file (`gtapv7.sti`)** | Which variables are omitted (held at zero) and which are substituted out, each by its equation. |
| **Condensation** | Removing variables by substitution to shrink the system. The full GTAP 12b condenses to 558,424 unknowns. Done by TABLO, or by this solver from text (`gtap_tab_condenser.jl`). |
| **Backsolve** | Working out a substituted variable afterwards from the solved ones. |
| **Compiled pair** | The condensed model the solver reads: its own `gtapv7.jct`/`.jcs`, or TABLO's `.axt`/`.axs` (for a program) or `.gst`/`.gss` (for GEMSIM). |
| **Coefficient** | A quantity computed from the data (a share, a value); the entries of the matrix are built from them. |
| **Formula** | A statement of the model file that computes a coefficient. |

## Scenarios and closures

| Term | Meaning |
|---|---|
| **Variable** | An unknown of the model: a percentage change (`qo` output, `pm` market price, `qxw` exports) or, when the model file declares it `(change)`, a change in its own unit (`ev` equivalent variation in US$ million, `del_tbalry` a ratio). |
| **Closure** | Which variables are exogenous (set from outside) and which endogenous (solved). The standard closure is in `model/standard.cmf` and `scenarios/scope_standard.cmf`. |
| **Swap** | `Swap a = b;`: make `a` endogenous and `b` exogenous; a closure with swaps (for example rigid wages). |
| **Shock** | `Shock v(elements) = x;`: a given change of an exogenous variable, in per cent unless the variable is declared `(change)`. |
| **Power of a tax** | One plus its rate. A cut of 10 per cent in the power of a tariff of 13.0 per cent takes the rate to 1.7, not to 11.7. |
| **`tms`, `tm`, `txs`** | Powers of taxes: `tms(c,s,d)` the power of the import tariff on `c` from `s` into `d` (1 + rate); `txs` export taxes by destination. A shock of −10 to `tms` lowers the power by 10 per cent. |
| **Power of a tariff** | 1 + the ad valorem rate. Removing a tariff is a shock of `100 * (VCIF/VMSB − 1)`. |
| **Command file (.cmf)** | Text with the closure, swaps and shocks, in GEMPACK's command-file language (a subset). |
| **Scope file** | The closure plus every element any scenario may shock; the matrix is prepared for it. |
| **Scenario file** | The shocks (and swaps) of one experiment; padded with zero shocks to its scope. |
| **EV** | Equivalent variation: the welfare change, US$ million, by region (`ev`). |
| **Welfare decomposition** | `cnt*` variables: contributions to EV (allocative efficiency, terms of trade, ...), added up along the path, so they depend on the path of the shocks. A run writes the 13 regional parts; `--welfare on` writes all 41 and `welfare.har`. |
| **`welfare.har`** | The full welfare decomposition, down to each tax on each flow. Written by `--welfare on`. |
| **EV_ALT** | EV from one equation of the model with every term of the decomposition in it (`ev_alt`); its gap to `ev` measures how finely the path was followed. Not the sum of the contributions in the welfare file: where `ams` is shocked that sum misses both. |
| **Group of shocks, subtotal** | `Subtotal tms txs = description ;` in a scenario file: every result is also split into the part each group of shocks brought (`subtotals.csv`; with `--welfare on` a welfare file for each group). Sums along the path, like the welfare decomposition. |
| **EVSCALFACT** | The scaling factor of the contributions: one at the base, moving with the EV block along the path. |

## The solver

| Term | Meaning |
|---|---|
| **Prepare** | One-time assembly and factorization for a database and closure (`prepare.jl`). |
| **Assemble** | Build the condensed matrix for a database and closure (`matrix\`, `structure.jls`). |
| **Factor** | The PARDISO LU factorization of the standard closure's matrix, stored once (`factor\`); single precision by default, double optional. |
| **Preconditioner** | The stored factor used to speed up the iterative solves of the matrix as it changes along the path. |
| **FGMRES** | Flexible GMRES, the iterative linear solver used at every step. |
| **Low-rank correction** | How a closure with swaps reuses the standard factor: a small Schur-complement system on the swapped columns. |
| **Path, λ (lambda)** | The share of the shock applied, from 0 to 1. `--shock-path geometric` grows the shocked level at a constant rate; `level` in a straight line. |
| **Interval** | A piece of the path (`accurate`: 4 of 0.25). |
| **Gauss–Legendre collocation** | The integration method: three stages per interval, order six in theory (about five as operated). |
| **Sweep** | One round of solving the stage equations of an interval (`accurate`: 3; `fast`: 2; `reference`: up to 6). Extra sweeps (`--extra-sweeps`) are added where the stage residual stays above 0.005. |
| **Pass** | One evaluation and linear solve at a stage; the unit of work in logs (`pass=...`). |
| **Stage residual** | How far the stage equations of an interval are from holding; above `--refine-limit` (0.005) after the sweeps → `needs refinement`. |
| **Setting** | `accurate` (default), `fast`, `reference` (the finer run others are judged by). |
| **Yardstick** | The test of `compare_runs.jl`: two values differ when the gap exceeds a floor (0.01 for percentages, 1.0 for US$ million) *and* 2 per cent of the larger. |
| **Exact tolerance** | The second test of `compare_runs.jl` (`--tolerance exact`): two values differ when the gap exceeds 0.00001 + 0.0001 × |second value|. For comparisons with GEMPACK cell by cell, with a second GEMPACK run named by `--settled`: GEMPACK's own results move by more than this with its number of steps. |
| **Guard (of missing flows)** | What the solver does by itself for a database in which a region does not export a commodity: the ratio `PW_PM` of the pair is 1, and its export summaries (`vxwfob`, `pxw`, `qxw`), whose equations have no coefficient left, do not change. Said by the preparation and every run (`guarded`). |
| **Behaviour check** | After a run, the CES demand equations in levels evaluated at the end state; largest gap printed. A warning light, not a proof. |
| **Kept code** | Generated model code compiled once into `GTAPKept_<id>` packages in `<work>\kept_code` and loaded by later runs. |
| **Session** | `run_fast.jl --session`: one solver process kept loaded with the model, the matrix and the factor, which takes its commands from standard input, one a line (`session.jl`). |
| **Identity (of a prepared folder)** | The hash of model, sets, Julia minor version and solver code a prepared folder belongs to (ARCHITECTURE.md). |
| **Memory guard** | The launchers stop a child process when free commit charge falls below `--guard-gb` (Windows). |
