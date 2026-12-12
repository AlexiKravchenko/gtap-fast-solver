# Change log

What each version of the solver added, and when. The version is the first line of the file `VERSION`;
`julia run_fast.jl --version` prints it, and every run (`configuration.json`, the closing line of the
launcher) and every preparation records the version that made it. Each version is a tag of the
repository (`v1.2.0`, ...), so `git checkout v1.1.0` gives the solver as it was then.

The numbers follow the usual rule: the third changes for corrections and documents, the second when
something is added that leaves earlier use as it was, the first when earlier use has to change.
Dates are those of the commit.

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
  link that opens the issue filled in. Nothing is sent. An issue template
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
