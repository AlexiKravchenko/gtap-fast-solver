# A session: one command after another, with the solver kept loaded between them (run_fast.jl --session).
#
# On a small database the solve is the least part of a call: Julia starts twice, the launcher and the solver are
# loaded, the model and the factor are read, and a few tenths of a second later all of it is dropped.  A session
# reads the commands from its standard input, one a line, with the options of run_fast.jl, and does with each what a
# call does: the same checks, the same files, the same closing line.  Only the solver process stays
# (package\run_session.jl), with the model, the matrix and the factor in memory (ResidentSolverCache, as between the
# scenarios of one call).
#
# What the process holds is of the files as they were when it read them.  It is started again when one of them has
# changed since (the database, the model, a prepared folder, the code of the solver), when another database is asked
# for, and after a scenario that stopped, which ends it as it ends the process of a call.  A system of
# SMALL_SYSTEM_UNKNOWNS or more, one whose stages are solved side by side (stages_in_turn, launcher_common.jl) and a
# run with the reduced factor get a process of their own, as without a session: a large factor is not to stay in
# memory while nobody uses it.
#
# The solver has files of the prepared folder mapped into memory, and Windows does not delete such a file.  The line
# `release` ends the solver process and leaves the session open: before a folder is deleted to be prepared again.
#
# Two things of a call are kept up for a process that stays.  What Julia compiles is traced, as in a call, but to a
# file of the process's own, and each run is handed the lines that the file gained while it ran: the launcher keeps
# the model code of a run with them, and counts them (keep_code, launcher_common.jl).  And the process says that it
# has taken a request: one that had gone before the request reached it is known by that, and another makes the run.

"The solver process of a session, and what it was started with."
mutable struct SessionSolver
    process::Union{Nothing,Base.Process}
    requests::Pipe
    answers::Pipe
    start::Vector{String}
    environment::Vector{Pair{String,String}}
    database::String
    read::Dict{String,Tuple{Float64,Int}}              # file => time of its last change and size
    trace::String                                      # where Julia writes the methods that the process compiles
    traced::Int                                        # how many bytes of it the runs so far have been handed
end
SessionSolver() = SessionSolver(nothing, Pipe(), Pipe(), String[], Pair{String,String}[], "",
    Dict{String,Tuple{Float64,Int}}(), "", 0)

# between the arguments of a request; where the solver process says that it has taken a request; at the end of the
# output of a run (package\src\GTAPFastSolver.jl has the three)
const SESSION_BETWEEN = '\x1f'
const SESSION_TAKEN = '\x1d'
const SESSION_END = '\x1e'
const TRACE_OPTION = "--trace-compile="

file_state(file) = (entry = stat(file); (entry.mtime, Int(entry.size)))

"The files that the solver keeps in memory after a run with these arguments, each with its time and size."
function session_files(arguments, cases)
    named = Dict(arguments[i][3:end] => arguments[i + 1] for i in 1:2:length(arguments) - 1)
    paths = String[named[key] for key in ("basedata", "parameter", "native-tab", "native-sti", "native-axt", "native-axs",
        "native-sets", "native-matrix-cache", "artifact", "checkpoint", "preconditioner-artifact") if haskey(named, key)]
    # a closure with swaps has its matrix in the options of the scenario
    append!(paths, String(found.captures[1]) for found in eachmatch(r"[;\"](?:artifact|native-matrix-cache)=([^;\"\r\n]+)", cases))
    files = source_files(HERE)
    for path in unique(paths)
        isdir(path) ? append!(files, filter(isfile, readdir(path; join=true))) : push!(files, path)
    end
    return Dict(file => file_state(file) for file in files)
end

"Ends the solver process of a session; it goes by itself when its input is closed."
function stop_solver!(solver::SessionSolver)
    process = solver.process
    solver.process = nothing
    process === nothing && return nothing
    close(solver.requests)
    process_running(process) && wait(process)
    close(solver.answers)
    drop_trace!(solver)
    return nothing
end

"""
Gives a run the lines that the trace of the solver process gained while it ran, in the file where the launcher looks
for the trace of a run (`run_trace`: the file a call would have Julia write).  Whole lines only; Julia writes a line
for each method as it compiles it.
"""
function hand_trace!(solver::SessionSolver, run_trace)
    (run_trace === nothing || isempty(solver.trace)) && return nothing
    gained = UInt8[]
    if isfile(solver.trace)
        gained = open(solver.trace, "r") do stream
            seek(stream, solver.traced)
            read(stream)
        end
        resize!(gained, something(findlast(==(UInt8('\n')), gained), 0))
        solver.traced += length(gained)
    end
    write(run_trace, gained)
    return nothing
end

"Removes the trace of a solver process that has gone, with the folder that was made for it."
function drop_trace!(solver::SessionSolver)
    if !isempty(solver.trace)
        try
            rm(dirname(solver.trace); recursive=true, force=true)
        catch
            # a file that another program holds: the folder is temporary, and Julia removes it when the launcher ends
        end
    end
    solver.trace, solver.traced = "", 0
    return nothing
end

"Is the process there, started as this run would start it, and are the files as they were when it read them?"
still_good(solver::SessionSolver, start, environment, database) =
    solver.process !== nothing && process_running(solver.process) && solver.start == start &&
    solver.environment == environment && solver.database == database &&
    all(file -> file_state(file) == solver.read[file], keys(solver.read))

function start_solver!(solver::SessionSolver, start, environment, database)
    solver.requests, solver.answers = Pipe(), Pipe()
    # A call has what Julia compiles traced to a file in the folder of its run.  A process that stays would hold such a
    # file open, in a folder that the next run of the name takes over: it traces to a file of its own, in a temporary
    # folder, and each run is handed its lines (hand_trace!).
    drop_trace!(solver)
    solver.trace = joinpath(mktempdir(), "compile_trace.txt")
    command = addenv(Cmd(vcat(start[1], TRACE_OPTION * solver.trace, start[2:end])), environment...)
    process = run(pipeline(ignorestatus(command); stdin=solver.requests, stdout=solver.answers, stderr=solver.answers); wait=false)
    close(solver.requests.out)
    close(solver.answers.in)
    solver.process, solver.start, solver.environment, solver.database = process, start, environment, database
    empty!(solver.read)
    pid = getpid(process)
    progress_notice("session: solver process ", pid, " started; power throttling switched off: ", lift_power_throttling(pid))
    flush(stdout)
    return process
end

"""
Stands in for run_child (launcher_common.jl) while a session is open.  Returns the exit code of the run, or nothing
for a command that is to have a process of its own.
"""
function run_in_session(solver::SessionSolver, parts, log, guard, environment)
    script = findfirst(==(joinpath(PACKAGE, "run.jl")), parts)
    script === nothing && return nothing
    arguments = parts[script + 1:end]
    cases = read_lines_text(arguments[findfirst(==("--batch-manifest"), arguments) + 1])
    # by the unknowns, not by the schedule alone: --stage-mode sequential gives a large system that of a small one
    factor = arguments[findfirst(==("--checkpoint"), arguments) + 1]
    unknowns = something(prepared_unknowns(dirname(factor), basename(factor)), SMALL_SYSTEM_UNKNOWNS)
    if unknowns >= SMALL_SYSTEM_UNKNOWNS || !occursin("collocation-stage-batch=false", cases) ||
            !(("GTAP_COMPACT" => "0") in environment)
        stop_solver!(solver)
        println("session: this run gets a process of its own (", SMALL_SYSTEM_UNKNOWNS, " unknowns or more, stages side ",
            "by side, or the reduced factor)")
        return nothing
    end
    # the file a call would have Julia trace to: the launcher looks there after the run (start_solver! has why the
    # process that stays does not write it itself)
    traced_to = findfirst(startswith(TRACE_OPTION), parts[1:script - 1])
    run_trace = traced_to === nothing ? nothing : parts[traced_to][length(TRACE_OPTION) + 1:end]
    start = vcat(filter(!startswith(TRACE_OPTION), parts[1:script - 1]), joinpath(PACKAGE, "run_session.jl"))
    database = arguments[findfirst(==("--basedata"), arguments) + 1]
    files = session_files(arguments, cases)
    kept = still_good(solver, start, environment, database)
    if !kept
        solver.process === nothing || println("session: the solver process is started again")
        stop_solver!(solver)
        start_solver!(solver, start, environment, database)
    end
    merge!(solver.read, files)
    status, taken = ask_solver(solver, arguments, log, guard)
    if !taken && kept
        # The process of an earlier command had gone before it took this one.  It ended, or was ended, since that
        # command, and Julia had not told the launcher yet: it tells of a process at the launcher's next wait, and a
        # command under a name that was not run before gives the launcher nothing to wait for.  Nothing of the run
        # was begun, so another process makes it.  (A process started for this very command that does not get as far
        # as taking it has a fault that a second one would have too: its exit code stands.)
        println("session: the solver process had gone; another is started for this run")
        start_solver!(solver, start, environment, database)
        merge!(solver.read, files)
        status, _ = ask_solver(solver, arguments, log, guard)
    end
    hand_trace!(solver, run_trace)
    # (the process of a run that stopped has gone, and its trace with the run)
    solver.process === nothing && drop_trace!(solver)
    return status
end

"""
Sends one run to the solver process and copies what the process says to the log, up to the mark of the end of the run.
Returns the exit code of the run, and whether the process took the request: one that had gone before says nothing,
and has begun nothing of the run.
"""
function ask_solver(solver::SessionSolver, arguments, log, guard)
    process = solver.process
    guard === nothing || (guard.process = process)
    taken = ended = false
    try
        println(solver.requests, join(arguments, SESSION_BETWEEN))
        for line in eachline(solver.answers; keep=true)
            mark = taken ? nothing : findfirst(SESSION_TAKEN, line)
            if mark !== nothing
                # (what stands before the mark was said before the run)
                taken = true
                write(log, line[1:prevind(line, mark)])
                continue
            end
            stop = findfirst(SESSION_END, line)
            write(log, stop === nothing ? line : line[1:prevind(line, stop)])
            flush(log)
            stop === nothing || (ended = true; break)
        end
    catch problem
        # a process that is gone (the guard, a crash) shows in its exit code
        problem isa Base.IOError || rethrow()
    finally
        guard === nothing || (guard.process = nothing)
        ended || (close(solver.requests); close(solver.answers); solver.process = nothing)
    end
    ended && return (0, true)
    wait(process)
    return (process.exitcode == 0 ? 1 : process.exitcode), taken
end

"The words of a line: parted by blanks; quotation marks, single or double, hold a word together.  A backslash is itself."
function session_words(line::AbstractString)
    words, word, mark, begun = String[], IOBuffer(), nothing, false
    for character in line
        if mark !== nothing
            character == mark ? (mark = nothing) : print(word, character)
        elseif character in ('"', '\'')
            mark, begun = character, true
        elseif isspace(character)
            begun && push!(words, String(take!(word)))
            begun = false
        else
            print(word, character)
            begun = true
        end
    end
    mark === nothing || error("a quotation mark is not closed: ", line)
    begun && push!(words, String(take!(word)))
    return words
end

"""
`run_fast.jl --session [options]`: the commands on standard input, one a line, until `quit` or the end of the input;
`release` ends the solver process, which the next command starts again.  The options given with --session hold for every
command that does not give them itself.  After each line a line of JSON says that it is done, with its exit code.
Returns 0 if every command ended with 0.
"""
function session(arguments; input=stdin)
    flags = ["from-files", "keep-work", "collect-statements", "dry-run", "version", "help", PLAN_FLAGS...]
    options_of(words) = read_options(words; many=["name", "scenario"], flags=flags, known=OPTIONS)
    positional, always = options_of(filter(!=("--session"), arguments))
    isempty(positional) || error("unexpected argument ", positional[1], " (julia run_fast.jl --help)")
    for option in ("name", "scenario", "version", "help", "from-files", "collect-statements")
        haskey(always, option) && error("--session goes with the options that hold for every command; --$option ",
            option in ("name", "scenario") ? "belongs in the line of a command" : "does not go with it")
    end
    solver = SessionSolver()
    KEPT_SOLVER[] = (parts, log, guard, environment) -> run_in_session(solver, parts, log, guard, environment)
    worst = 0
    println("session: one command a line, with the options of run_fast.jl; `release` ends the solver process, `quit` the session")
    flush(stdout)
    try
        for line in eachline(input)
            text = strip(line)
            (isempty(text) || startswith(text, '#')) && continue
            text in ("quit", "exit") && break
            started = time()
            status = try
                text == "release" ? (stop_solver!(solver); 0) : with_plain_errors("run_fast.jl") do
                    words = session_words(text)
                    "--session" in words && error("a session is open already")
                    _, given = options_of(words)
                    for (option, values) in always
                        haskey(given, option) || append!(words, option in flags ? ["--" * option] : ["--" * option; values])
                    end
                    main(words)
                end
            catch problem
                # what would end a call ends this command
                problem isa InterruptException && rethrow()
                showerror(stderr, problem, catch_backtrace())
                println(stderr)
                1
            end
            status == 0 || (worst = status)
            println(json(JsonObject(["session" => "done", "exit" => status, "seconds" => round(time() - started; digits=3)])))
            flush(stdout)
        end
    finally
        KEPT_SOLVER[] = nothing
        stop_solver!(solver)
    end
    return worst
end
