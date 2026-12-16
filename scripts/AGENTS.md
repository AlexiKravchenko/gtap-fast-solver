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
- The package (`package/src/GTAPFastSolver.jl`) includes `run_gtap_gragg_condensed_batch.jl`, which includes
  `run_gtap_gragg_condensed.jl`, whose first lines `include` the solver's modules in order. A new solver
  file goes into that list, after the modules it uses (`gtap_command_file.jl` is the exception:
  `gtap_condensed_eq4.jl` includes it, and so do the launchers); `package/prepare_worker.jl` loads the
  preparation's files by name. `gtap_model_text.jl` is loaded in all three places, first of the solver's
  modules: what a model file says of units, `(initial)` formulas and what is refused is read there and
  nowhere else. `gtap_database_identity.jl` (which database a prepared folder was made from) is loaded in
  all three places too. `gtap_aggregate.jl` is not part of the solver: only `aggregate.jl` loads it.
  `gtap_har_io.jl` serves three: `aggregate.jl`, the solver (the welfare files) and `compare_runs.jl`
  (GEMPACK's files).
- After a change: the smoke test of the root AGENTS.md; accurate against reference (716 results, none
  outside the yardstick); for a changed signature of a function used in every solve,
  `run_fast.jl --collect-statements` at `--setting accurate` and at `--setting fast`.
- A rule of the standard model (a name, a scaling, a list of variables, where a coefficient is read from) that
  the code relies on needs a question first: what does it do with a model of the user's own?
  `has_own_text(provider)` says whether there is one; a model file that changes what the rule rests on has to
  be refused in `check_model` (docs/agents/ARCHITECTURE.md, "A model of the user's own").
- `evaluate` in `run_gtap_gragg_condensed.jl` is compiled ahead by the list in
  `package/src/precompile_statements.jl`, which names the variables it captures. One more or one fewer
  drops about 240 lines of the list, and a run compiles those methods in the solve. Read what is new from an
  object it holds already (`native_provider`), or renew the list.
- Comments explain why, in plain sentences; keep the existing names and the module layout
  (`module GTAPXxx ... end`, `using ..GTAPYyy`).
