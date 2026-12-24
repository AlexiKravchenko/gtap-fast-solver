# The launchers, compiled.
#
# run_fast.jl, prepare.jl and compare_runs.jl are scripts, and Julia compiles a script afresh at every call.  Run with
# the compiler held back the first two still took three to four seconds of every call for themselves, which for a small
# database is as long as the solver process they start, and a comparison four to five.  This package is those three files
# and launcher_common.jl, loaded as they are, so that Julia compiles them once and keeps the result (in the user's Julia
# folder, .julia\compiled); a call then loads it in a fraction of a second.  Each launcher loads the package when it is
# started as a script and hands its arguments to run_fast, prepare or compare_runs below; if the package cannot be
# loaded, the script runs as before.  Julia builds the package again by itself after a change of any of the files it
# loads (the four above and the files of scripts\ that they load).
#
# Nothing here adds to what the launchers do.  The one thing of its own is the workload at the end: the calls a
# user makes, gone through once while Julia builds the package, so that their methods are compiled.  No process
# is started for it: a function stands in for the children (CHILD_STAND_IN, launcher_common.jl).
module GTAPLauncher

using SHA, TOML

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
# the scripts read this name: loaded as parts of this package they neither load themselves again nor start
const COMPILED_LAUNCHER = true

include(joinpath(ROOT, "launcher_common.jl"))

# Each launcher in a module of its own (all have a main, two a HELP and a list of options), with every name of
# launcher_common.jl in reach, as when the script includes that file itself.
function shared_names()
    return [name for name in names(@__MODULE__; all=true)
            if !startswith(String(name), "#") && !(name in (:eval, :include, :GTAPLauncher, :RunFast, :Prepare,
                :CompareRuns, :shared_names, :ROOT))]
end

module RunFast
using SHA, TOML
import ..GTAPLauncher
for name in GTAPLauncher.shared_names()
    Core.eval(@__MODULE__, Expr(:import, Expr(:(:), Expr(:., :., :., :GTAPLauncher), Expr(:., name))))
end
include(joinpath(GTAPLauncher.ROOT, "run_fast.jl"))
end

module Prepare
using SHA, TOML
import ..GTAPLauncher
for name in GTAPLauncher.shared_names()
    Core.eval(@__MODULE__, Expr(:import, Expr(:(:), Expr(:., :., :., :GTAPLauncher), Expr(:., name))))
end
include(joinpath(GTAPLauncher.ROOT, "prepare.jl"))
end

module CompareRuns
import ..GTAPLauncher
for name in GTAPLauncher.shared_names()
    Core.eval(@__MODULE__, Expr(:import, Expr(:(:), Expr(:., :., :., :GTAPLauncher), Expr(:., name))))
end
include(joinpath(GTAPLauncher.ROOT, "compare_runs.jl"))
end

"`julia run_fast.jl ...`: the launcher's own part of the call, then its exit code."
function run_fast(arguments)
    lift_power_throttling(getpid())
    return with_plain_errors(() -> RunFast.main(arguments), "run_fast.jl")
end

"`julia prepare.jl ...`"
function prepare(arguments)
    lift_power_throttling(getpid())
    return with_plain_errors(() -> Prepare.main(arguments), "prepare.jl")
end

"`julia compare_runs.jl ...`"
function compare_runs(arguments)
    lift_power_throttling(getpid())
    return with_plain_errors(() -> CompareRuns.main(arguments), "compare_runs.jl")
end

# --- the workload: the calls of a user, with a function in place of the child processes -------------------------

"The value that follows an option in the command line of a child."
function option_of(parts, name)
    position = findfirst(==(name), parts)
    return position === nothing || position == length(parts) ? nothing : parts[position + 1]
end

"What the preparation of a matrix leaves behind."
function leave_matrix(out)
    mkpath(joinpath(out, "matrix"))
    # (the launcher of a run compares the identifier of the matrix with the files of the database)
    database = joinpath(ROOT, "example_3x3")
    write(joinpath(out, "matrix", "artifact.complete"),
        GTAPDatabaseIdentity.database_identifier(joinpath.(database, GTAPDatabaseIdentity.FILES)...), "\n")
    write(joinpath(out, "structure.jls"), "")
    # what the preparation leaves when it guards a database (both launchers read the first line)
    write(joinpath(out, "guarded.txt"),
        "PW_PM = 1.0 in 9 cells\nPW_PM: 9 cells\n")
    return nothing
end

"What a factor leaves behind, with its check file."
function leave_factor(out, name, form, perturbed, iterations)
    mkpath(joinpath(out, name))
    write(joinpath(out, name, "checkpoint.complete"), "complete\n")
    write(joinpath(out, name, "handle.pds"), "")
    write(joinpath(out, name * ".log"), "factor stored; check solve: relative residual 1.0e-12\n")
    write(joinpath(out, name * "_check.toml"), """
        factor_form = "$form"
        factor_precision = "single"
        iterations = $iterations
        perturbed_pivots = $perturbed
        unknowns = 716
        """)
    return nothing
end

"What a solver process leaves in the results folder of each of its scenarios."
function leave_results(parts, unsettled)
    manifest = option_of(parts, "--batch-manifest")
    manifest === nothing && return nothing
    lines = split(read_lines_text(manifest), '\n')
    header = csv_fields(lines[1])
    column = findfirst(==("out_dir"), header)
    work_column = findfirst(==("work_dir"), header)
    state = read(joinpath(ROOT, "example_3x3", "basedata.har"))
    for line in lines[2:end]
        isempty(strip(line)) && continue
        results = csv_fields(line)[column]
        mkpath(results)
        write(joinpath(csv_fields(line)[work_column], "stage.har"), state)
        write(joinpath(results, "julia_gauss_updated.har"), state)
        write(joinpath(results, "julia_integrated_solution.csv"), "variable,value\nx,1\n")
        write(joinpath(results, "summary.csv"),
            "integrator,total_wall_seconds,solution_rows,continuation_complete,stage_refinement_needed,completed_intervals\n" *
            "gauss,0.0612,1,true,false,4\n")
        # what a run with the welfare decomposition leaves for the launcher (run_fast.jl reads it with --welfare on)
        write(joinpath(results, "welfare_summary.txt"),
            "welfare decomposition: welfare.har and volume.har written, 41 variables added to the solution file\n" *
            "3.7e-6\n2.4e-8\n0.0005\n4.8e-7\n0.002\nlevel\n41\n717\n0.002\n4.8e-7\nnote: a gap of the model file")
        # what a run of a scenario with Subtotal statements leaves for the launcher
        write(joinpath(results, "subtotals_summary.txt"),
            "results by group of shocks: 2 groups (subtotals.csv; subtotal_groups.csv names them)\n" *
            "2\ntrue\n1.0e-5\n1.0e-9\n0.01\n24\n24")
        write(joinpath(results, "collocation_convergence.csv"),
            "interval,iteration,maximum_scaled_stage_residual\n1,1,0.1\n1,2,0.001\n1,3,0.00001\n1,4,0.000001\n")
        write(joinpath(results, "collocation_accuracy.csv"),
            "interval,maximum_scaled_stage_residual\n1,$(unsettled ? 0.2 : 1.0e-7)\n2,1.0e-8\n3,1.0e-8\n4,1.0e-8\n")
        write(joinpath(results, "behaviour_check_summary.txt"),
            "behaviour check: 150 values of the demand equations in levels, largest gap 0.0001 per cent, 0 above 0.01\n" *
            "0.0001\n0\n10\n10\n0.01\n0.04\n")
    end
    trace = findfirst(startswith("--trace-compile="), parts)
    trace === nothing || write(parts[trace][17:end], "precompile(Tuple{typeof(Base.length), Array{Float64, 1}})\n")
    return nothing
end

"""
A run for the comparison, with a group of shocks and the welfare decomposition; `off`: how far its values are from those
of a run with 0.
"""
function leave_run(folder, intervals, off)
    results = joinpath(folder, "results")
    mkpath(results)
    write(joinpath(folder, "configuration.json"), "{\n  \"refine_limit\": 0.005,\n  \"model_sha256\": \"a\",\n" *
        "  \"closure_sha256\": \"b\",\n  \"settings\": {\n" *
        "    \"cge301-integrate-reports\": \"true\"\n  }\n}\n")
    cells = [("qo", "food,ssa,,", 1.0), ("qo", "food,eu,,", 2.0), ("ev", "ssa,,,", 100.0), ("del_tbalry", "ssa,,,", 0.1),
        ("cntqo", "food,ssa,,", 0.5), ("qes", "land,food,ssa,", 1.5), ("qxw", "food,ssa,,", 2.5)]
    write(joinpath(results, "julia_integrated_solution.csv"),
        "variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change\n" *
        join("$name,2,$labels,$(value + off),0,0\n" for (name, labels, value) in cells))
    write(joinpath(results, "summary.csv"),
        "integrator,rows,solution_rows,continuation_complete,shock_path,welfare_decomposition,subtotal_groups,intervals\n" *
        "gauss,7,7,true,level,true,1,\"$intervals\"\n")
    write(joinpath(results, "qfe.csv"), "factor,activity,region,value\nland,food,ssa,$(1.5 + off)\n")
    write(joinpath(results, "qxs.csv"), "commodity,source,pct\nfood,ssa,$(2.5 + off)\n")
    write(joinpath(results, "collocation_accuracy.csv"), "interval,maximum_scaled_stage_residual\n1,1.0e-7\n2,1.0e-8\n")
    write(joinpath(results, "subtotals.csv"), "variable,dim_count,dim1,dim2,dim3,dim4,total,subtotal_1\n" *
        join("$name,2,$labels,$(value + off),$(value + off)\n" for (name, labels, value) in cells))
    write(joinpath(results, "subtotal_groups.csv"),
        "subtotal,description,shocks,shocks_not_zero,variables,components\n1,\"all\",1,1,\"tms\",0123456789abcdef\n")
    write(joinpath(results, "subtotals_summary.txt"), "results by group of shocks: 1 group\n1\ntrue\n0\n0\n0\n0\n0\n0")
    for (name, arrays) in vcat(CompareRuns.WELFARE_FILES, CompareRuns.group_welfare_files(1))
        CompareRuns.GTAPHarIO.write_har(joinpath(results, name), [CompareRuns.GTAPHarIO.har_real("A$number", "an array",
            "ARRAY", ["COMM", "COL"], [["food", "mnfcs"], ["welcnt", "taxrateb"]], fill(1.0 + off, 2, 2))
            for number in 1:arrays])
    end
    return folder
end

"""
Of the methods it compiles while it builds a package, Julia keeps those of other modules (`join`, `vcat`, `show`
for the values of the launcher) only where a method of the package calls them with types that were worked out
ahead.  One that is reached with types found at the call is compiled and dropped, and compiled again at every
start of a launcher: 48 methods and half a second of a call in version 2.1.2.  While the workload runs,
everything Julia compiles is therefore marked to be kept (with the two functions that the package PrecompileTools
uses for the same).  Gives `false` where this Julia does not have them: the package is then built as before.
"""
function keep_compiled(on::Bool)
    ccall(:jl_generating_output, Cint, ()) == 1 || return false
    try
        on ? ccall(:jl_tag_newly_inferred_enable, Cvoid, ()) : ccall(:jl_tag_newly_inferred_disable, Cvoid, ())
        return true
    catch
        return false
    end
end

"""
The methods of Julia's own printing that have been compiled for a stream of the kind `kind` (`print(::kind, ...)`
and the like), each as its tuple of types.
"""
function printing_compiled_for(kind::Type)
    found = Set{Any}()
    for printing in (print, println, write, flush), method in methods(printing),
            compiled in Base.specializations(method)
        types = compiled.specTypes
        types isa DataType && length(types.parameters) >= 2 && types.parameters[2] === kind && push!(found, types)
    end
    return found
end

"""
The printing in `for_a_file`, compiled for a terminal and for a pipe as well.  A launcher writes to one of the
three; the workload can be given a file only, and what it compiled for the file would be compiled for the terminal
of a user at every call (a dozen methods, a tenth of a second).  Returns how many methods were compiled.
"""
function compile_for_other_streams(for_a_file)
    compiled = 0
    for types in for_a_file, kind in (Base.TTY, Base.PipeEndpoint)
        compiled += precompile(Tuple{types.parameters[1], kind, types.parameters[3:end]...}) ? 1 : 0
    end
    return compiled
end

"""
Goes through the calls of a user once.  Returns what could not be gone through (empty when all of it could): a
call that fails here is only not compiled ahead.
"""
function workload()
    failed = String[]
    scratch = mktempdir()
    unsettled = Ref(false)
    kept = try keep_compiled(true) catch; false end
    printing_before = try printing_compiled_for(IOStream) catch; nothing end
    stand_in = function (parts)
        script = findfirst(part -> endswith(part, ".jl"), parts)
        name = script === nothing ? "" : basename(parts[script])
        if name == "prepare_run.jl" || name == "prepare_worker.jl"
            step = parts[script + 1]
            if step == "small"
                out, factor = parts[script + 5], parts[script + 8]
                leave_matrix(out)
                # a factor by rows with a perturbed pivot and the trial by columns beside it
                leave_factor(out, factor, "rows", 1, 5)
                leave_factor(out, factor * "_trial", "columns", 0, 2)
            elseif step == "assemble"
                leave_matrix(parts[script + 5])
            elseif step == "factor"
                leave_factor(parts[script + 3], parts[script + 6], parts[script + 5], 0, 2)
            end
        elseif name == "run.jl"
            leave_results(parts, unsettled[])
            return unsettled[] ? 1 : 0
        end
        return 0
    end
    # The guards of the calls: each is told to end when its call has ended, and sleeps for up to two seconds
    # before it sees that.  Julia does not finish the package while a task still waits on a timer, and says so in
    # words that a user would take for a fault, so that the workload waits for them at its end.
    guards = Guard[]
    attempt = function (label, work)
        try
            work()
        catch problem
            push!(failed, label * ": " * first(sprint(showerror, problem), 200))
        finally
            guard = LAST_GUARD[]
            if guard !== nothing
                guard.active = false
                any(known -> known === guard, guards) || push!(guards, guard)
            end
        end
    end
    try
        database = joinpath(ROOT, "example_3x3")
        scope, scenario = joinpath(database, "scope_3x3.cmf"), joinpath(database, "tmsfse.cmf")
        work = joinpath(scratch, "work")
        settings = joinpath(scratch, "paths.toml")
        write(settings, "database = '$database'\nwork = '$work'\n")
        closure = joinpath(work, "prepared", "closure")
        # a settings file that names the folders of the runs and of the kept code as well
        named = joinpath(scratch, "paths_named.toml")
        write(named, "database = '$database'\nwork = '$work'\nruns = '$(joinpath(scratch, "runs"))'\n" *
            "kept_code = '$(joinpath(scratch, "kept"))'\n")
        CHILD_STAND_IN[] = stand_in
        # What the calls say goes to a file.  A launcher writes to a terminal, a file or a pipe, and some of what
        # Julia compiles for writing is compiled for the kind of stream: here for the file.
        open(joinpath(scratch, "said.txt"), "w") do said; redirect_stdio(; stdout=said, stderr=said) do
            attempt("prepare --version", () -> Prepare.main(["--version"]))
            attempt("prepare --help", () -> Prepare.main(["--help"]))
            attempt("estimate preparation", () -> Prepare.main(["standard","--scope",scope,
                "--paths",settings,"--estimate-only"]))
            attempt("estimate before preparation", () -> RunFast.main(["--scenario",scenario,
                "--scope",scope,"--paths",settings,"--estimate-only"]))
            attempt("prepare standard", () -> Prepare.main(["standard", "--scope", scope, "--paths", settings]))
            attempt("prepare closure", () -> Prepare.main(["closure", "--scope", scope, "--paths", settings,
                "--out", closure]))
            attempt("prepare factor", () -> Prepare.main(["factor", "--scope", scope, "--paths", settings,
                "--factor-precision", "double"]))
            attempt("generic setup", () -> RunFast.main(["--name", "pilot", "--scenario", scenario,
                "--scope", scope, "--paths", settings, "--setup", "generic", "--calibrate", "off",
                "--expected-runs", "5", "--dry-run"]))
            attempt("run --version", () -> RunFast.main(["--version"]))
            attempt("run --help", () -> RunFast.main(["--help"]))
            attempt("estimate prepared batch", () -> RunFast.main(["--scenario",scenario,scenario,
                "--scope",scope,"--paths",settings,"--estimate-only","--long-minutes","1"]))
            attempt("aggregation advice", () -> (RunFast.aggregation_advice(database,[scenario]); 0))
            attempt("run --dry-run", () -> RunFast.main(["--name", "a", "--scenario", scenario, "--scope", scope,
                "--paths", settings, "--dry-run"]))
            attempt("run", () -> RunFast.main(["--name", "a", "--scenario", scenario, "--scope", scope,
                "--paths", settings]))
            attempt("keep work", () -> RunFast.main(["--name", "saved", "--scenario", scenario,
                "--scope", scope, "--paths", settings, "--keep-work"]))
            attempt("reuse a name with retained work", () -> RunFast.main(["--name", "saved",
                "--scenario", scenario, "--scope", scope, "--paths", settings]))
            # the same name again: what the first run left is removed first
            attempt("run again under its name", () -> RunFast.main(["--name", "a", "--scenario", scenario,
                "--scope", scope, "--paths", settings]))
            # two scenarios of which one names groups of its shocks: each has its own path of the shocks
            attempt("run of two, one with groups", () -> RunFast.main(["--name", "h", "i", "--scenario", scenario,
                joinpath(database, "unieussa.cmf"), "--scope", scope, "--paths", settings]))
            attempt("run of two with a closure", () -> RunFast.main(["--name", "b", "c", "--scenario", scenario,
                scenario, "--scope", scope, "--paths", settings, "--closure", closure, "--setting", "fast"]))
            attempt("run with the welfare decomposition", () -> RunFast.main(["--name", "e", "--scenario", scenario,
                "--scope", scope, "--paths", settings, "--welfare", "on"]))
            attempt("run of two with the welfare decomposition", () -> RunFast.main(["--name", "f", "g",
                "--scenario", scenario, scenario, "--scope", scope, "--paths", settings, "--welfare", "on"]))
            attempt("session", () -> RunFast.session(["--session", "--scope", scope, "--paths", settings];
                input=IOBuffer("--name j --scenario \"$scenario\"\nrelease\nquit\n")))
            # with the progress display, which a terminal has by itself, and with the folders named
            attempt("run with the progress display", () -> RunFast.main(["--name", "k", "--scenario", scenario,
                "--scope", scope, "--paths", settings, "--progress", "on"]))
            attempt("run with the folders named", () -> RunFast.main(["--name", "l", "--scenario", scenario,
                "--scope", scope, "--paths", named]))
            attempt("run again with the folders named", () -> RunFast.main(["--name", "l", "--scenario", scenario,
                "--scope", scope, "--paths", named]))
            attempt("prepare a closure with the progress display", () -> Prepare.main(["closure", "--scope", scope,
                "--paths", settings, "--out", closure * "_shown", "--progress", "on"]))
            # the comparison of two runs, with a second run of the reference and with a solution of GEMPACK
            first_run, second_run, finer = (leave_run(joinpath(scratch, name), intervals, off) for (name, intervals, off)
                in (("first", "0.5,0.5", 0.0), ("second", "0.25,0.25,0.25,0.25", 1.0e-7), ("finer", "0.5,0.5", 2.0e-7)))
            table, differing = joinpath(scratch, "table.csv"), joinpath(scratch, "differing.csv")
            attempt("comparison --help", () -> CompareRuns.main(["--help"]))
            attempt("comparison", () -> CompareRuns.main([first_run, second_run, "--out", table, "--cells", differing]))
            attempt("exact comparison", () -> CompareRuns.main([first_run, second_run, "--tolerance", "exact",
                "--settled", finer]))
            solution = joinpath(scratch, "gempack.sol")
            CompareRuns.GTAPHarIO.write_har(solution, [CompareRuns.GTAPHarIO.har_real("0001", "qo # output", "qo",
                ["COMM", "REG"], [["food"], ["ssa", "eu"]], [1.0 2.5])])
            attempt("comparison with GEMPACK's files", () -> CompareRuns.main([first_run, solution, "--cells", differing]))
            unsettled[] = true
            attempt("run that stops", () -> RunFast.main(["--name", "d", "--scenario", scenario, "--scope", scope,
                "--paths", settings, "--setting", "reference"]))
            # The display of progress as a terminal has it, a line drawn over itself, written to the file, with
            # lines of a solver's log, which the display reads while a run goes on.
            attempt("progress display of a terminal", () -> begin
                log = joinpath(scratch, "shown.log")
                write(log, "")
                shown = progress_state(log, [1.0, 2.0], [3, 3], 0.5, :solve, said, true)
                write(log, "batch scenario=1 label=a started\npass=1 interval=1 steps=3 eval=0\n" *
                    "gauss interval=1 iteration=1\naccepted gauss interval=1 lambda=0.25\nsubtotals interval=1\n" *
                    "batch scenario=1 label=a completed seconds=0.5\n")
                progress_tick!(shown)
                progress_tick!(shown; success=true)
                0
            end)
        end; end
        printing_before === nothing || attempt("printing to a terminal and to a pipe", () ->
            compile_for_other_streams(setdiff(printing_compiled_for(IOStream), printing_before)))
    catch problem
        push!(failed, "workload: " * first(sprint(showerror, problem), 200))
    finally
        CHILD_STAND_IN[] = nothing
        try
            timedwait(() -> all(guard -> guard.task === nothing || istaskdone(guard.task), guards), 6.0; pollint=0.1)
        catch
        end
        # (and nothing of them stays behind: Julia cannot keep a task in a package, and fails to build it)
        foreach(guard -> (guard.task = nothing), guards)
        LAST_GUARD[] = nothing
        kept && try keep_compiled(false) catch; end
        try
            rm(scratch; recursive=true, force=true)
        catch
            # a file that another program holds (a virus scanner): the folder is temporary, the package is not to fail
        end
    end
    return failed
end

const WORKLOAD_FAILED = workload()

# the three entries themselves, which the workload does not pass
precompile(run_fast, (Vector{String},))
precompile(prepare, (Vector{String},))
precompile(compare_runs, (Vector{String},))

end
