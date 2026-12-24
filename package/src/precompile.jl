# Methods compiled when the package is built, so that a run does not compile them.
#
# precompile_statements.jl is a list written by Julia itself: started with --trace-compile=<file> it writes one
# line for every method it compiles during a run.  The lines of real runs (large and small models, standard and
# swapped closures, the settings, both shock paths, the welfare decomposition, groups of shocks) are replayed here
# by GTAPGeneratedCode.replay_statements (scripts\gtap_generated_code.jl); run_fast.jl --collect-statements adds
# the lines of a further run.  A line that no longer applies (a renamed method, a changed type) is skipped.  Nothing depends on any single line: a
# missing one only means that method is compiled in the run, as it was before the package existed.
#
# The list must exist, even if empty: Julia rebuilds the package whenever the list changes, and would rebuild it
# at every start if the file were missing.

# The main routine is by far the largest single item: 3,000 lines, 23 to 26 s to compile.
precompile(main, (Vector{String},))
precompile(Core.kwcall, (NamedTuple{(:resident_cache,),Tuple{ResidentSolverCache}}, typeof(main), Vector{String}))
precompile(batch_main, (Vector{String},))
precompile(batch_main, (Vector{String}, ResidentSolverCache))
precompile(run_batch, (Vector{String},))
precompile(run_session, (Base.PipeEndpoint,))
precompile(behaviour_check_files, (String, Vector{String}, String, String))
precompile(GTAPBehaviourCheck.check, (String, String, String, String, Set{String}))
precompile(GTAPBehaviourCheck.solution, (String, Set{String}))

include_dependency("precompile_statements.jl")
# (lines replayed, lines skipped) when the package was built
const PRECOMPILE_REPLAY = GTAPGeneratedCode.replay_statements(
    @__MODULE__,
    joinpath(@__DIR__, "precompile_statements.jl"),
)
