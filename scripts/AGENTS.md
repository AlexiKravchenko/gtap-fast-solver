# AGENTS.md — scripts/ (the solver)

Rules for editing the solver code, on top of the repository's root AGENTS.md.

- Before editing, find the file in `NATIVE_MATRIX_CACHE_CODE_FILES` (`gtap_native_condensed.jl`).
  - `gtap_axt_reader.jl`, `gtap_axt_compiler.jl`, `gtap_har_state.jl`, `gtap_tab_compiler.jl`,
    `gtap_axs_reader.jl`: any edit invalidates every user's prepared folders (a major version).
    Put new code in a new file where you can.
  - `gtap_tab_formula_codegen.jl`, `gtap_axs_native.jl`: same, except lines ending in
    `# (change 10)` / `# (change 11)`, which are left out of the digest; use that device only when the
    values and their order stay the same.
  - `gtap_axt_native.jl`, `gtap_condensed_eq4.jl`, `gtap_native_condensed.jl`: digests are pinned, so an
    edit is NOT detected; if it changes the assembled matrix, change the identity on purpose.
  - Other files: free to change; the package is rebuilt once at the next run.
  Details: `docs/agents/ARCHITECTURE.md`, "The identity of a prepared folder".
- The package (`package/src/GTAPFastSolver.jl`) includes `run_gtap_gragg_condensed_batch.jl`, which
  includes `run_gtap_gragg_condensed.jl`, whose first lines `include` the solver's modules in order. A new
  solver file goes into that list, after the modules it uses; `package/prepare_worker.jl` loads the
  preparation's files by name. `gtap_aggregate.jl` and `gtap_har_io.jl` are not part of the solver: only
  `aggregate.jl` loads them.
- After a change: the smoke test of the root AGENTS.md; accurate against reference (716 results, none
  outside the yardstick); for a changed signature of a function used in every solve,
  `run_fast.jl --collect-statements` at `--setting accurate` and at `--setting fast`.
- Comments explain why, in plain sentences; keep the existing names and the module layout
  (`module GTAPXxx ... end`, `using ..GTAPYyy`).
