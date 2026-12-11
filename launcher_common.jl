# What run_fast.jl and prepare.jl share: the Julia program to start, a child process with its log, the Windows
# power-throttling opt-out, the guard on free memory, and small helpers for command lines, CSV and JSON.
# Only Julia's standard library is used, so the launchers start in a second and need no package.

using TOML

# The Julia that runs the launcher also runs the solver: same version, same compiled code.
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())

# ---------------------------------------------------------------------------------------------------------------
# Where this installation keeps its files
# ---------------------------------------------------------------------------------------------------------------

const PATH_ENTRIES = ["model", "database", "work", "base_cmf", "standard", "runs", "kept_code", "project"]

# The model comes with the solver: the folder model\ beside the scripts holds the standard GTAP model, version 7,
# already compiled (GTAP's model file and its condensation file, and the two files that TABLO, the compiler of
# GEMPACK, wrote for them), with the base command file of the standard closure.  Nobody needs TABLO to run it.
# Someone who changes the model file compiles it with TABLO and names the folder of the result (entry model of
# paths.toml, or --model-dir); model\README.md says how.  The compiled pair is gtapv7.axt/gtapv7.axs (TABLO's
# output for a program) or gtapv7.gst/gtapv7.gss (its output for GEMSIM); the reader of the solver tells which.
include(joinpath(@__DIR__, "scripts", "gtap_axt_reader.jl"))
include(joinpath(@__DIR__, "scripts", "gtap_model_folder.jl"))
const MODEL_SOURCES = ["gtapv7.tab", "gtapv7.sti"]

"The folder of the model that comes with the solver."
builtin_model(here::AbstractString) = joinpath(here, "model")

"Is this the folder of the model that comes with the solver?"
is_builtin_model(model_dir::AbstractString, here::AbstractString) =
    lowercase(normpath(abspath(model_dir))) == lowercase(normpath(abspath(builtin_model(here))))

"Which model a call uses, for its record: \"built-in\" (the one that comes with the solver) or \"own folder\"."
model_label(model_dir::AbstractString, here::AbstractString) =
    is_builtin_model(model_dir, here) ? "built-in" : "own folder"

"""
The base command file that goes with a model folder: its own `standard.cmf` if it has one, otherwise that of the
model that comes with the solver (a model of the user that keeps the variables of the standard closure needs
none of its own).
"""
function base_cmf_of(model_dir::AbstractString, here::AbstractString)
    own = joinpath(model_dir, "standard.cmf")
    return isfile(own) ? own : joinpath(builtin_model(here), "standard.cmf")
end

"""
The four files of a model folder, checked, as `(tab, sti, table, statements)`: the model file, the condensation
file and the two files TABLO compiled from them (`gtapv7.axt` and `gtapv7.axs`, or `gtapv7.gst` and
`gtapv7.gss`).  Stops with an error that says what a model folder holds if a file is missing, and with one that
says to compile again if the compiled files were not made from the model file and condensation file beside them
(TABLO keeps a copy of both in the table file; lines are compared without regard to spacing).
"""
function model_files(model_dir::AbstractString, here::AbstractString)
    compiled = isdir(model_dir) ? GTAPModelFolder.compiled_model_files(model_dir) : nothing
    absent = [name for name in MODEL_SOURCES if !isfile(joinpath(model_dir, name))]
    compiled === nothing && push!(absent, "gtapv7.axt and gtapv7.axs (or gtapv7.gst and gtapv7.gss)")
    if !isempty(absent)
        is_builtin_model(model_dir, here) && error("the model that comes with the solver is incomplete: ",
            join(absent, ", "), " missing in $model_dir.  Restore the folder model\\ from the repository.")
        error("the model folder $model_dir lacks ", join(absent, ", "), ".  A model folder of your own holds ",
            "gtapv7.tab, gtapv7.sti and the two files that TABLO writes when it compiles them: gtapv7.axt and ",
            "gtapv7.axs (option wfp of gtapv7.sti) or gtapv7.gst and gtapv7.gss (option pgs); see ",
            "model\\README.md.  Without --model-dir, and without the entry model in paths.toml, the solver uses ",
            "the standard GTAP model that comes with it.")
    end
    GTAPModelFolder.check_compiled_sources(model_dir, compiled)
    return (tab=joinpath(model_dir, "gtapv7.tab"), sti=joinpath(model_dir, "gtapv7.sti"), table=compiled.table,
        statements=compiled.statements)
end

"""
The folders of this installation, as a NamedTuple (model_dir, base_cmf, db, standard, out, kept_code, project,
source).  They are read from a small settings file: `paths.toml` beside the scripts (copy `paths.example.toml`
and edit it), or the file named with `--paths`.  Two entries are needed:

    database   basedata.har, default.prm, sets.har
    work       where the solver writes: the prepared closures, the runs and the compiled code it keeps

The model needs no entry: it is the standard GTAP model that comes with the solver (the folder model\\ beside
the scripts).  Six entries are optional: model (a model folder of the user: gtapv7.tab, gtapv7.sti and the
files TABLO wrote for them, gtapv7.axt and gtapv7.axs or gtapv7.gst and gtapv7.gss), base_cmf (standard.cmf of the model folder if it has
one, otherwise that of the model that comes with the solver), standard (work\\prepared\\standard), runs
(work\\runs), kept_code (work\\kept_code) and project (the package folder).
A relative path is taken from the folder of the settings file.  Every one of them can still be given on the
command line of a single call.  Without a settings file the database and the work folders are those of the
machine the solver was developed on.
"""
function installation(here::AbstractString, file=nothing)
    chosen = file === nothing ? joinpath(here, "paths.toml") : file
    if !isfile(chosen)
        file === nothing || error("no settings file at $chosen")
        home, scratch = raw"G:\My Drive\_RAK_\analytics\CGE301\sim2\solver", raw"C:\temp\gtap12b_try"
        model = builtin_model(here)
        return (model_dir=model, base_cmf=joinpath(model, "standard.cmf"),
            db=joinpath(scratch, "db_12b"), standard=joinpath(scratch, "julia_12b", "standard"),
            out=joinpath(scratch, "fast_solver_runs"), kept_code=joinpath(scratch, "kept_code"),
            project=joinpath(home, "native_julia", "packages", "GTAPPreparedRunner"), source="built-in defaults")
    end
    entries = TOML.parsefile(chosen)
    for (key, value) in entries
        key in PATH_ENTRIES || error("$chosen: unknown entry $key (entries: ", join(PATH_ENTRIES, ", "), ")")
        value isa AbstractString || error("$chosen: $key must be a path in quotes")
    end
    for key in ("database", "work")
        haskey(entries, key) || error("$chosen: the entry $key is missing")
    end
    base = dirname(abspath(chosen))
    place(key) = normpath(joinpath(base, entries[key]))        # an absolute path is kept as it is
    optional(key, default) = haskey(entries, key) ? place(key) : default
    model, work = optional("model", builtin_model(here)), place("work")
    return (model_dir=model, base_cmf=optional("base_cmf", base_cmf_of(model, here)), db=place("database"),
        standard=optional("standard", joinpath(work, "prepared", "standard")),
        out=optional("runs", joinpath(work, "runs")), kept_code=optional("kept_code", joinpath(work, "kept_code")),
        project=optional("project", joinpath(here, "package")), source=chosen)
end

# ---------------------------------------------------------------------------------------------------------------
# The factor of the standard closure, in single or in double precision
# ---------------------------------------------------------------------------------------------------------------

# The matrix of the standard closure is factorised once and the factor serves every run as preconditioner.  In
# single precision, the default, the factor of GTAP 12b takes 14.5 GB and a run fits in 64 GB of memory.  In
# double precision it takes about 24.5 GB: fewer iterations for a linear solve, twice the bytes moved in each,
# and a run needs a machine with more memory (not tried on the machine the solver was developed on).  The
# results are the same either way to the tolerance of the linear solves, which are always tested against the
# matrix in double precision.  The two factors are kept side by side in the folder of the prepared closure, so
# that one assembled matrix serves both: factor\ and factor_double\.
const FACTOR_PRECISIONS = ("single", "double")

"Folder of the factor inside a prepared standard closure."
factor_folder(standard::AbstractString, precision::AbstractString) =
    joinpath(standard, precision == "double" ? "factor_double" : "factor")

# ---------------------------------------------------------------------------------------------------------------
# The machine
# ---------------------------------------------------------------------------------------------------------------

struct PowerThrottling
    version::UInt32
    control::UInt32
    state::UInt32
end

"""
Opt one process out of Windows power throttling (per process; no system setting is touched).  Windows halves the
speed of a process whose launching application is not in the foreground; the solver is taken out of that.
"""
function lift_power_throttling(pid::Integer)
    Sys.iswindows() || return false
    handle = ccall((:OpenProcess, "kernel32"), Ptr{Cvoid}, (UInt32, Int32, UInt32), 0x0200, 0, pid)
    handle == C_NULL && return false
    state = Ref(PowerThrottling(1, 0x1, 0x0))
    done = ccall((:SetProcessInformation, "kernel32"), Int32, (Ptr{Cvoid}, Int32, Ref{PowerThrottling}, UInt32),
        handle, 4, state, sizeof(PowerThrottling)) != 0
    ccall((:CloseHandle, "kernel32"), Int32, (Ptr{Cvoid},), handle)
    return done
end

"Free commit charge in GB (memory the system can still promise to programs); Inf where it cannot be read."
function free_commit_gb()
    Sys.iswindows() || return Inf
    status = zeros(UInt64, 8)
    status[1] = 64                                       # length of the structure, in its first four bytes
    ccall((:GlobalMemoryStatusEx, "kernel32"), Int32, (Ptr{UInt64},), status) != 0 || return Inf
    return status[5] / 2^30
end

mutable struct Guard
    limit::Float64
    lowest::Float64
    process::Union{Nothing,Base.Process}
    stopped::Bool
    active::Bool
end

"Background task: reports falling free commit and stops the running child if it falls below the limit."
function start_guard(limit::Real)
    guard = Guard(limit, 1.0e9, nothing, false, true)
    @async while guard.active
        free = free_commit_gb()
        if free < guard.lowest - 2.0
            guard.lowest = free
            println("free commit down to ", round(free; digits=1), " GB")
            flush(stdout)
        end
        if free < guard.limit && guard.process !== nothing && process_running(guard.process)
            println("free commit ", round(free; digits=1), " GB is below ", guard.limit, " GB: stopping Julia")
            flush(stdout)
            guard.stopped = true
            kill(guard.process)
            break
        end
        sleep(2)
    end
    return guard
end

# ---------------------------------------------------------------------------------------------------------------
# Child processes
# ---------------------------------------------------------------------------------------------------------------

"""
Run a command with its output (standard output and errors together) appended to the open log, opted out of power
throttling and watched by the guard.  Returns the exit code; a failing child does not stop the launcher.
"""
function run_child(parts::Vector{String}, log::IO; guard=nothing, environment=nothing)
    flush(log)
    command = Cmd(parts)
    environment === nothing || (command = addenv(command, environment...))
    process = run(pipeline(ignorestatus(command); stdout=log, stderr=log); wait=false)
    pid = getpid(process)
    println("power throttling switched off for ", basename(parts[1]), " ", pid, ": ", lift_power_throttling(pid))
    flush(stdout)
    guard === nothing || (guard.process = process)
    wait(process)
    guard === nothing || (guard.process = nothing)
    return process.exitcode
end

"Run a command and return (exit code, its output as text)."
function run_captured(parts::Vector{String}; guard=nothing)
    buffer = IOBuffer()
    process = run(pipeline(ignorestatus(Cmd(parts)); stdout=buffer, stderr=buffer); wait=false)
    lift_power_throttling(getpid(process))
    guard === nothing || (guard.process = process)
    wait(process)
    guard === nothing || (guard.process = nothing)
    return process.exitcode, String(take!(buffer))
end

# ---------------------------------------------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------------------------------------------

"""
Read `--option value [value ...]`, `--option=value` and `--flag` from the arguments.  `many` names the options
that take several values, `flags` those that take none.  Returns (positional arguments, Dict option => values).
"""
function read_options(arguments; many=String[], flags=String[], known=String[])
    positional, options = String[], Dict{String,Vector{String}}()
    index = 1
    while index <= length(arguments)
        argument = arguments[index]
        if startswith(argument, "--")
            name, value = occursin('=', argument) ? split(argument[3:end], '='; limit=2) : (argument[3:end], nothing)
            name = String(name)
            name in known || error("unknown option --$name (options: ", join("--" .* known, ", "), ")")
            values = get!(options, name, String[])
            if name in flags
                value === nothing || error("--$name takes no value")
            elseif value !== nothing
                push!(values, String(value))
            else
                taken = 0
                while index < length(arguments) && !startswith(arguments[index + 1], "--")
                    index += 1
                    push!(values, arguments[index])
                    taken += 1
                    name in many || break
                end
                taken > 0 || error("--$name needs a value")
            end
        else
            push!(positional, argument)
        end
        index += 1
    end
    return positional, options
end

one(options, name, default) = haskey(options, name) ? only(options[name]) : default
one_path(options, name, default) = haskey(options, name) ? normpath(only(options[name])) : default

function choice(options, name, allowed, default)
    value = one(options, name, default)
    value in allowed || error("--$name must be one of: ", join(allowed, ", "))
    return value
end

# ---------------------------------------------------------------------------------------------------------------
# CSV and JSON, as far as the launchers need them
# ---------------------------------------------------------------------------------------------------------------

csv_field(text) = any(c -> c in (',', '"', '\r', '\n'), text) ? "\"" * replace(text, "\"" => "\"\"") * "\"" : text
csv_line(fields) = join((csv_field(string(field)) for field in fields), ",")

"The fields of one CSV record (quotes understood; a record is one line)."
function csv_fields(line::AbstractString)
    fields, current, quoted, index = String[], IOBuffer(), false, firstindex(line)
    while index <= lastindex(line)
        c = line[index]
        if quoted
            if c == '"'
                following = nextind(line, index)
                if following <= lastindex(line) && line[following] == '"'
                    write(current, '"')
                    index = following
                else
                    quoted = false
                end
            else
                write(current, c)
            end
        elseif c == '"'
            quoted = true
        elseif c == ','
            push!(fields, String(take!(current)))
        else
            write(current, c)
        end
        index = nextind(line, index)
    end
    push!(fields, String(take!(current)))
    return fields
end

function json_text(text::AbstractString)
    out = IOBuffer()
    write(out, '"')
    for c in text
        if c == '"'
            write(out, "\\\"")
        elseif c == '\\'
            write(out, "\\\\")
        elseif c == '\n'
            write(out, "\\n")
        elseif c == '\r'
            write(out, "\\r")
        elseif c == '\t'
            write(out, "\\t")
        elseif c < ' ' || c > '~'
            code = UInt32(c)
            if code > 0xffff
                code -= 0x10000
                write(out, "\\u", string(0xd800 + (code >> 10); base=16, pad=4))
                write(out, "\\u", string(0xdc00 + (code & 0x3ff); base=16, pad=4))
            else
                write(out, "\\u", string(code; base=16, pad=4))
            end
        else
            write(out, c)
        end
    end
    write(out, '"')
    return String(take!(out))
end

const JsonObject = Vector{Pair{String,Any}}             # an object keeps the order in which it was written

json(value::Nothing; indent=nothing, level=0) = "null"
json(value::Bool; indent=nothing, level=0) = value ? "true" : "false"
json(value::Integer; indent=nothing, level=0) = string(value)
json(value::AbstractFloat; indent=nothing, level=0) = isfinite(value) ? string(value) : "null"
json(value::AbstractString; indent=nothing, level=0) = json_text(value)

function json(value::JsonObject; indent=nothing, level=0)
    isempty(value) && return "{}"
    items = [json_text(key) * ": " * json(item; indent=indent, level=level + 1) for (key, item) in value]
    return json_wrap(items, '{', '}', indent, level)
end

function json(value::AbstractVector; indent=nothing, level=0)
    isempty(value) && return "[]"
    return json_wrap([json(item; indent=indent, level=level + 1) for item in value], '[', ']', indent, level)
end

function json_wrap(items, open, close, indent, level)
    indent === nothing && return string(open, join(items, ", "), close)
    inner, outer = " "^(indent * (level + 1)), " "^(indent * level)
    return string(open, "\n", inner, join(items, ",\n" * inner), "\n", outer, close)
end

"Text of a file with every line ending read as a line feed."
read_lines_text(path) = replace(read(path, String), "\r\n" => "\n", "\r" => "\n")

"Write text with the line endings of the system (CR LF on Windows), plain ASCII only."
function write_ascii(path, text; append=false)
    isascii(text) || error("text for $path has characters outside ASCII")
    Sys.iswindows() && (text = replace(text, "\n" => "\r\n"))
    open(io -> write(io, text), path, append ? "a" : "w")
    return nothing
end

seconds_since(started) = round(time() - started; digits=1)

"True when `file` is the script Julia was started with (and not a file that another script included)."
function started_as_script(file)
    isempty(PROGRAM_FILE) && return false
    same(path) = Sys.iswindows() ? lowercase(abspath(path)) : abspath(path)
    return same(PROGRAM_FILE) == same(file)
end

"Run the launcher's main function; a plain mistake (a missing file, a wrong option) is printed in one line."
function with_plain_errors(work, name)
    try
        return work()
    catch problem
        problem isa ErrorException || rethrow()
        println(stderr, name, ": ", problem.msg)
        return 2
    end
end
