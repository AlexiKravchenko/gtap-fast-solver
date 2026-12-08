# Compiles and keeps the model code that runs generated (scripts\gtap_generated_code.jl describes the method).
#
#   julia --project=<this folder> keep.jl <store folder> [--refresh=<package>,<package>] [<trace file> ...]
#
# <store folder> is the folder the runs were given in the environment variable GTAP_COMPILED_CODE; a trace file is
# what Julia wrote for a run started with --trace-compile=<file>.  The code that the runs left in
# <store folder>\pending becomes a package GTAPKept_<id> in that folder, compiled here once; the next process that
# generates the same code loads it compiled.  --refresh names kept packages to load here, which rebuilds them if
# the solver has changed since they were built.  ..\run_fast.py calls this after a run when there is something
# to keep.
using GTAPFastSolver

refresh = String[]
traces = String[]
for argument in ARGS[2:end]
    if startswith(argument, "--refresh=")
        append!(refresh, filter(!isempty, split(argument[11:end], ',')))
    else
        push!(traces, argument)
    end
end
seconds = @elapsed done = GTAPFastSolver.GTAPGeneratedCode.keep(ARGS[1], traces...; refresh=refresh)
for (name, item) in done["packages"]
    println("kept code: package ", name, ": ", item["functions"], " functions, ", item["statements_replayed"],
        " methods compiled ahead (", item["statements_skipped"], " lines skipped), ready in ", item["seconds"], " s")
end
println("kept code: ", done["new_functions"], " new functions, ", done["added_statements"],
    " further methods for code kept earlier, ", round(seconds; digits=1), " s in all")
