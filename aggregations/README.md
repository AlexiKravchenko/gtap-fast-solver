# Your own aggregation of the GTAP Data Base

## Why aggregate

The full GTAP Data Base — about 160 regions and 65 sectors — makes a model of more than half a
million unknowns. The solver handles it in about a minute and a half a scenario, but only on a
strong machine: a solve takes about 50 GB of memory, and the prepared closure 19 GB of disk. (On a
laptop with 32 GB it runs too, about three times slower: "The full database on 32 GB" in the main
README.)

Most questions do not need every region and every sector. A trade agreement between two partners
needs the partners, their main competitors and the rest of the world; a question about one
industry needs that industry and a few broad groups. Aggregated to what the question needs, the
model is small enough for an ordinary laptop, and it prepares and solves in seconds:

| GTAP 12b | Unknowns | Preparation | A run, accurate setting | Memory of a run | Prepared on disk |
|---|---:|---:|---:|---:|---:|
| Full: 163 regions × 65 sectors × 8 endowments | 558,424 | about 9 minutes | about 1.5 minutes | about 50 GB | 19 GB |
| This folder's 10 regions × 10 sectors × 5 endowments | 5,287 | 4 seconds | 0.3 s to solve, 4 s from the command to its end | under 1 GB | 20 MB |

(Measured on the benchmark machine, a laptop with an Intel Core Ultra 9 185H and 64 GB, with
Julia 1.13.4. The preparation and the run of the small aggregation are nearly all Julia starting and
loading the solver, and the memory of its run is nearly all Julia itself.)

An aggregation is a choice about the question, not only about the machine: it merges flows that
the full database keeps apart, so a merged sector responds as the average of its parts. Keep
separate what the question is about.

## What you need

- The solver installed (main README, "Install"). Nothing else: the aggregation is done in Julia by
  `aggregate.jl`, from the files of the database.
- The GTAP Data Base in the layout of the GTAP model, version 7: a folder with `basedata.har`,
  `sets.har` and `default.prm`. The folder of the year in GTAP's package (for GTAP 12b, the
  folder `2023` of `GTAP12b_GTAP_2023.pkg`, a zip file) is such a folder; its `Basedata.har`, with a
  capital B, is found as well.
- A mapping file: which new regions, sectors and endowments, and where each one of the database
  goes.

## Step by step: the 10 × 10 of this folder

The three files here make a complete example on GTAP 12b:

| File | What it is |
|---|---|
| `gtap_10x10.agg` | The mapping: 10 regions, 10 sectors and 5 endowments (the groups of GTAP's own 10×10 default aggregation). |
| `scope_10x10.cmf` | The standard closure, and the import tariffs between Southeast Asia and Western Europe, both ways, as the elements a scenario may shock. |
| `fta_sea_weu.cmf` | Every import tariff between Southeast Asia and Western Europe removed, both ways (see [A free trade agreement](#a-free-trade-agreement)). |
| `stress_grains_m60.cmf` | A stress test, not a policy: the power of Western Europe's tariff on grains and crops from Southeast Asia cut by 60 per cent, which makes an import subsidy of about 59 per cent (the "difficult" shock of the technical paper's 10×10 benchmark, section 8.6). |

From the folder of the repository (`gtap-fast-solver`), in PowerShell; change `C:\gtap\gtap12b` to
the folder of your database and `C:\gtap_work_10x10` to a work folder of your choice:

**1. Aggregate** (about ten seconds):

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --mapping aggregations\gtap_10x10.agg --out C:\gtap\gtap12b_10x10
```

It ends with:

```text
Aggregated C:\gtap\gtap12b to 10 regions x 10 sectors x 5 endowments in 8.4 s.
  margin commodities: TransComm
  mobile: UnSkLab, SkLab, Capital; sluggish: Land; sector-specific: NatRes
  world totals of every flow unchanged (largest relative change 2.0e-8)
Written to C:\gtap\gtap12b_10x10 (basedata.har, sets.har, default.prm, aggregation.json, aggregation.agg).
```

**2. Point the solver at it** — a settings file of its own, say `paths_10x10.toml` beside
`run_fast.jl`, so that the settings of the full database stay as they are:

```toml
database = 'C:\gtap\gtap12b_10x10'
work     = 'C:\gtap_work_10x10'
```

**3. Prepare it once** (4 seconds):

```powershell
julia prepare.jl standard --scope aggregations\scope_10x10.cmf --paths paths_10x10.toml
```

**4. Run the scenarios:**

```powershell
julia run_fast.jl --name fta_sea_weu --scenario aggregations\fta_sea_weu.cmf --scope aggregations\scope_10x10.cmf --paths paths_10x10.toml
julia run_fast.jl --name stress_m60 --scenario aggregations\stress_grains_m60.cmf --scope aggregations\scope_10x10.cmf --paths paths_10x10.toml
```

Each run takes about 4 seconds from the command to its end, of which the solve is 0.3; several
scenarios in one call (main README, "Run a scenario") add 0.1 to 0.2 seconds each. Results are in
`C:\gtap_work_10x10\runs\<name>\results`, as for any run (main README, "Run a scenario"). What the
free trade agreement gives (GTAP 12b, 2023 data, aggregated to 10 × 10):

| Result | Southeast Asia | Western Europe | East Asia | North America |
|---|---:|---:|---:|---:|
| Equivalent variation, US$ million (`ev`) | +1,540 | +3,238 | −2,413 | −664 |
| Real GDP, per cent (`qgdp`) | +0.013 | +0.004 | −0.002 | −0.0001 |

Southeast Asia's exports of livestock and meat products rise by 30 per cent (`qxw`), of textiles and
clothing by 3.7 and of processed food by 1.6.

**5. Check a new kind of scenario against the reference setting** (main README, "Check a
run"):

```powershell
julia run_fast.jl --name fta_sea_weu_ref --setting reference --scenario aggregations\fta_sea_weu.cmf --scope aggregations\scope_10x10.cmf --paths paths_10x10.toml
julia compare_runs.jl C:\gtap_work_10x10\runs\fta_sea_weu C:\gtap_work_10x10\runs\fta_sea_weu_ref
```

## A mapping made with GTAPAgg

Name the file as it is, nothing has to be converted:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --mapping my_aggregation.agr --out C:\gtap\my_aggregation
```

- Both forms are taken: the header array file that GTAPAgg saves (`.agr`) and the text form (`.agg`). Which one it is, is
  seen from the file and not from its name. The two that come with the GTAP Data Base (`default.agr`, `default.agg`) work too.
- The file has to be made for the database that `--source` names: each region, sector and endowment of the one has to be in
  the other. One made for another version of the GTAP Data Base is refused if their lists differ.
- The activities have to be mapped as the commodities are. GTAPAgg can map them apart; the solver has one list of sectors.
- The transformation elasticities that the file gives are used. Which endowments are mobile follows from the database.
- The rules below for names, for `Capital` and for a sluggish endowment hold here too.
- A copy of the file is kept beside the new database (`aggregation.agr` or `aggregation.agg`).

An experiment made in RunGTAP for the same aggregation (`.exp`) goes with it as it is, as scope file and scenario file
(main README, "Scenario files and scope files"). With `paths_mine.toml` pointing at the new database:

```powershell
julia prepare.jl standard --scope my_experiment.exp --paths paths_mine.toml
julia run_fast.jl --name my_experiment --scenario my_experiment.exp --scope my_experiment.exp --paths paths_mine.toml
```

## Write a mapping yourself

Start from a file that keeps everything as it is:

```powershell
julia aggregate.jl --source C:\gtap\gtap12b --write-mapping my_aggregation.agg
```

and edit it in any text editor. The file has six sections, each opened and closed by a line that
starts with `=`; lines that start with `!` are notes:

| Section | Holds | One line |
|---|---|---|
| 1 | the new sectors | `name & description` |
| 2 | the sector mapping: every sector of the database | `code  description  & new sector` |
| 3 | the new regions | `name & description` |
| 4 | the region mapping: every region of the database | `code  description  & new region` |
| 5 | the new endowments | `name & mobility & transformation elasticity &` |
| 6 | the endowment mapping: every endowment of the database | `code  description  & new endowment` |

On a mapping line only the first word (the code) and the name after the last `&` count. This is
the layout of GTAPAgg's `.agg` files.

The rules the file has to keep (`aggregate.jl` stops with the line at fault if one is broken):

- Names start with a letter and have at most 12 letters, digits or underscores.
- Every region, sector and endowment of the database is mapped exactly once, and every new one
  receives at least one.
- The model needs an endowment named `Capital`, and it may hold only the capital of the database.
- In section 5, a number in the third field is the transformation elasticity of that endowment
  across sectors, in every region, used when the endowment is sluggish (it must then be below 0);
  `---` takes in each region the average of the parts there. The file to start from has `---` where the
  regions of the database have different values. Anything else is refused. The mobility written there
  is for the reader: an aggregated endowment is mobile, sluggish or sector-specific as the largest of
  its parts (by world value) is in the database.

A smaller aggregation of the same database is a new database: prepare it once (step 3) in a work
folder of its own, and write a scope file with its names. The `Exogenous` block of
`scope_10x10.cmf` is the standard closure and fits any aggregation; only the `Shock` lines name
elements.

## A free trade agreement

`fta_sea_weu.cmf` removes every import tariff between the two regions. The shock to the power of a
tariff that takes it to zero is

```text
100 × (VCIF / VMSB − 1)
```

(or, in one statement, `Shock tms(COMM,"SEAsia","WEurope") = target% 0 from file tms.shk;`: main README, "Scenario
files and scope files"), per commodity and route, with `VCIF` the imports at world prices and `VMSB` at the importer's
basic prices (after the tariff), both from `basedata.har` of the aggregated database. These change
with the aggregation; compute them again for another one.

## How the database is aggregated

`aggregate.jl` (code in `scripts/gtap_aggregate.jl`, header array files read and written by
`scripts/gtap_har_io.jl`) follows GTAP's own aggregation programs, GTAPAgg and FlexAgg:

- **Flows** are summed: every array of `basedata.har` whose sets are regions, sectors, activities,
  endowments or margin commodities, including the arrays the model does not read. Trade within a
  merged region stays in the data as trade of that region with itself. Two arrays are not flows:
  `DPSM` and, in `default.prm`, `RFLX` are simple averages over the regions merged.
- **Margin commodities** are the new sectors that hold a margin commodity of the database.
- **Elasticities and the CDE parameters** are averages weighted by the flows they govern: household
  purchases for the CDE parameters (`SUBP`, `INCP`); value added (`ESBV`); intermediate purchases
  (`ESBC`); intermediate purchases plus value added (`ESBT`); imports (`ESBM`, `ESMC`); imports plus
  domestic purchases (`ESBD`, `ESDC`); output of an activity (`ETRQ`) and supply of a commodity
  (`ESBQ`); investment (`ESBI`); government purchases (`ESBG`); margin services supplied (`ESBS`);
  endowment supply (`ETRE`, unless section 5 gives a value). An elasticity that is the same in
  every region of the database, as GTAP's are, is averaged with world weights and stays the same in
  every region, as in GTAPAgg; one that differs between regions is averaged region by region. Where all
  the weights are zero (a commodity that a region does not import, say) the simple average of the parts
  is taken; GTAPAgg writes 0 there.
- **Mobility** of each endowment (`EFLG`, and the sets `ENDS`, `ENDM`, `ENDF`, `ENDC`, `ENDL` of
  `sets.har`) is that of its largest part by world value.
- `aggregate.jl` checks that every array of the standard model has the dimensions of the model in their order
  (`VDPP` by commodity and region), that it has the elements of its sets in the order of `sets.har` (it stops
  otherwise: numbers are taken by their places), that `EFLG` gives every endowment one type of mobility, and that the world total of every flow is unchanged, and writes
  `aggregation.json` (what was done) and a copy of the mapping file beside the database.

**Checked.** GTAP 12b aggregated with the `default.agg` of its package to 10 × 10: every array
that GTAP's FlexAgg (the aggregation programs packaged with the GTAP Data Base, GEMPACK Release
12.2) wrote for the same mapping is equal, to the precision of the files (largest difference
5 × 10⁻⁷ in an elasticity), in all 49 arrays of `basedata.har` and in every parameter the model
reads. A run of the solver on it gives the results of a run on FlexAgg's database: 5,287 results,
none outside the yardstick, largest gap 0.001 US$ million. Aggregating with a file that keeps
everything as it is gives back the database, its flows and parameters to the last digit. Five things
differ from FlexAgg on purpose: a parameter whose weights are all zero keeps a value (above); the long
names describe the new elements; the transformation elasticity of a *mobile* endowment, which the
model does not use, is an average where FlexAgg writes −2; FlexAgg's extra parameters for other
models (`ESMS`, `ESPF` and the region-specific copies `SBCR`, `SBVR`, `SBDR`, `SBMR`, `SDRC`,
`SMRC`) are not written; nor are its sets of broad sectors and income classes, which the model
does not read.
