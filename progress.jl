# Progress belongs to the launcher. Read just the additions to the worker's log, so the
# solver, its files and the closing JSON line are the same with the display on or off.
Base.@kwdef mutable struct WorkerProgress
    path::String
    io::IO
    tty::Bool
    kind::Symbol
    costs::Vector{Float64}
    sweeps::Vector{Int}
    setup::Float64
    estimated::Bool
    stage::String
    started::UInt64 = time_ns()
    timer::Union{Nothing,Timer} = nothing
    gate::ReentrantLock = ReentrantLock()
    offset::Int64 = 0
    partial::Vector{UInt8} = UInt8[]
    scenario::Int = 1
    done::Int = 0
    extra::Int = 0
    previous::Tuple{Int,Int} = (0,0)
    fraction::Float64 = 0.0
    first_pass::Float64 = -1.0
    last_event::Float64 = 0.0
    events::Int = 0
    percent::Int = -1
    printed::Int = -1
    width::Int = 0
    finished::Bool = false
end

progress_terminal(io) = io isa Base.TTY
progress_terminal(io::IOContext) = progress_terminal(io.io)

# Guard and child-process messages share the console with stderr. Clear the
# current frame before printing one, then allow the next tick to redraw it.
const LIVE_PROGRESS = Ref{Union{Nothing,WorkerProgress}}(nothing)
function progress_notice(parts...)
    p=LIVE_PROGRESS[]
    if p===nothing || !progress_terminal(stdout)
        println(parts...)
        return
    end
    lock(p.gate) do
        if p.width>0 && !p.finished
            print(p.io,'\r',repeat(" ",p.width),'\r')
            flush(p.io)
            p.width=0
        end
        println(parts...)
        flush(stdout)
    end
end

function progress_time(seconds)
    seconds isa Real && isfinite(seconds) && 0 <= seconds < 1e15 || return "--:--"
    h, rem = divrem(floor(Int, seconds), 3600)
    m, s = divrem(rem, 60)
    return (h == 0 ? "" : "$h:") * lpad(m, 2, '0') * ":" * lpad(s, 2, '0')
end

function progress_state(path, costs, sweeps, setup, kind, @nospecialize(io), tty)
    valid(x) = isfinite(x) && x > 0
    prior = filter(valid, costs)
    fallback = isempty(prior) ? 1.0 : sum(prior)/length(prior)
    weights = [valid(x) ? x : fallback for x in costs]
    label = kind === :calibrate ? "Calibrating" : kind === :keep ? "Keeping code" :
        kind === :setup ? "Setup" : kind === :assemble ? "Assembling" :
        kind === :factor ? "Preparing factor" : "Starting"
    return WorkerProgress(path=String(path), io=io, tty=tty, kind=kind, stage=label,
        costs=weights, sweeps=sweeps, estimated=!isempty(prior),
        setup=!isempty(prior) && valid(setup) ? setup : 0.0)
end

# Every stage of a sweep has a pass number. Only the single line for the whole
# sweep counts. Early acceptance can skip sweeps, and refinement can add them.
function progress_event!(p, line, elapsed)
    if p.kind !== :solve
        startswith(line, "assembled:") && (p.stage = "Matrix ready")
        startswith(line, "factorising ") && (p.stage = "Analysing matrix")
        startswith(line, "pardiso_analysis ") && (p.stage = "Factorising")
        startswith(line, "pardiso_numeric_factor ") && (p.stage = "Saving factor")
        startswith(line, "factor stored") && (p.stage = "Factor checked")
        startswith(line, "kept code:") && (p.stage = "Keeping code")
        return
    end
    if startswith(line, "batch scenario=")
        m = match(r"^batch scenario=(\d+) label=.* (started$|completed seconds=)", line)
        m === nothing && return
        n = something(tryparse(Int, m[1]), 0)
        p.scenario <= n <= length(p.costs) || return
        if n > p.scenario
            p.scenario = n
            p.done = p.extra = 0
            p.previous = (0,0)
            p.fraction = 0.0
        end
        if m[2] == "started"
            p.stage = n == 1 ? "Loading model" : "Starting"
            return
        end
        p.stage = "Checking results"
        p.fraction = 1.0
    elseif startswith(line, "pass=")
        m = match(r"^pass=\d+ interval=\d+ steps=\d+ eval=(-?\d+)", line)
        m === nothing && return
        p.first_pass < 0 && (p.first_pass = elapsed)
        if p.stage != "Refining"
            p.stage = something(tryparse(Int, m[1]), 0) <= 0 ? "Predictor" : "Sweep"
        end
        return
    elseif startswith(line, "gauss interval=")
        if occursin("one more sweep", line)
            p.extra += 1
            p.stage = "Refining"
            return
        end
        m = match(r"^gauss interval=(\d+) iteration=(\d+)", line)
        m === nothing && return
        step = (something(tryparse(Int, m[1]), 0), something(tryparse(Int, m[2]), 0))
        step > p.previous && minimum(step) > 0 || return
        p.previous = step
        p.done += 1
        total = p.sweeps[p.scenario] + p.extra
        total > 0 && (p.fraction = max(p.fraction, min(0.98,p.done/total)))
        p.stage == "Refining" || (p.stage = "Sweep")
    elseif startswith(line, "accepted gauss ") || startswith(line, "needs refinement gauss ")
        m = match(r"^.*? interval=\d+ lambda=([0-9.eE+\-]+)", line)
        m === nothing && return
        at = something(tryparse(Float64, m[1]), NaN)
        0 <= at <= 1.000001 || return
        p.fraction = max(p.fraction, min(at,0.98))
        p.stage = at >= 1-1e-10 ? "Writing results" : "Sweep"
        return
    elseif startswith(line, "subtotals interval=")
        p.stage = "Subtotals"
        return
    else
        return
    end
    p.events += 1
    p.last_event = elapsed
end

# Bytes, not characters. A write can split a UTF-8 character or the CR and LF.
# Hold a partial line until it ends. Ignore unbounded diagnostic lines.
function progress_read!(p, elapsed; final=false)
    isempty(p.path) && return
    limit = filesize(p.path)
    if limit < p.offset
        p.offset = 0
        empty!(p.partial)
    end
    if limit > p.offset
        open(p.path, "r") do log
            seek(log, p.offset)
            while p.offset < limit
                bytes = read(log, min(65536,limit-p.offset))
                isempty(bytes) && break
                for b in bytes
                    if b == 0x0a
                        progress_line!(p, elapsed)
                    elseif length(p.partial) <= 65536
                        push!(p.partial,b)
                    end
                end
                p.offset += length(bytes)
            end
        end
    end
    final && progress_line!(p,elapsed)
end

function progress_line!(p, elapsed)
    if 0 < length(p.partial) <= 65536
        line = chomp(String(p.partial))
        isvalid(line) && progress_event!(p,rstrip(line),elapsed)
    end
    empty!(p.partial)
end

# Cost weights allow a short scenario and a long one in the same batch. Once
# sweeps arrive, blend the forecast with the observed pace, excluding start-up.
function progress_estimate(p, elapsed)
    total = sum(p.costs)
    if p.kind !== :solve
        p.estimated || return (-1,NaN)
        return (min(95,floor(Int,100*min(1,elapsed/total))), total-elapsed)
    end
    if p.first_pass < 0 && p.events == 0
        spent = min(p.setup,elapsed)
        return (floor(Int,100*spent/(p.setup+total)), p.estimated ? total+p.setup-spent : NaN)
    end
    n = p.scenario
    work = sum(view(p.costs,1:n-1)) + p.fraction*p.costs[n]
    percent = floor(Int,100*(p.setup+work)/(p.setup+total))
    measured = p.last_event - max(p.first_pass,0)
    if measured > 0 && work > 0
        trust = p.estimated ? p.events/(p.events+3) : 1.0
        pace = (1-trust) + trust*measured/work
    else
        pace = p.estimated ? 1.0 : NaN
    end
    since = elapsed - max(p.last_event,p.first_pass)
    left = (total-work)*pace - since
    return (percent,left)
end

function progress_frame(p, elapsed, width; success=nothing)
    percent, left = progress_estimate(p,elapsed)
    p.percent = success === true ? 100 : clamp(max(p.percent,percent), -1, 99)
    stage = success === false ? "Stopped" : p.stage
    if success === true
        stage = p.kind === :calibrate ? "Calibrated" : p.kind === :keep ? "Code saved" :
            p.kind === :setup ? "Setup complete" : p.kind === :assemble ? "Matrix ready" :
            p.kind === :factor ? "Factor ready" : "Complete"
    end
    if stage == "Sweep" || stage == "Refining"
        count = p.sweeps[p.scenario] + p.extra
        count > 0 && (stage *= " $(min(p.done+1,count))/$count")
    end
    cases = length(p.costs)
    if cases > 1 && success !== true
        stage = "Scenario $(p.scenario)/$cases  " * stage
    end
    pct = p.percent < 0 ? " --%" : lpad("$(p.percent)%",4)
    spent = progress_time(elapsed)
    eta = isfinite(left) && left > 0 ? "~" * progress_time(ceil(left)) : " --:--"
    # Reserve space for the longest stage, so the bar stays in place as labels change.
    reserve = max(length(stage), 16 + (cases > 1 ? length("Scenario $cases/$cases  ") : 0))
    clock = success === nothing ? "$spent elapsed  $eta left" : "$spent elapsed"
    cells = min(24,width-12-reserve-max(26,length(clock)))
    if cells < 8
        clock = success === nothing ? "$spent  $eta left" : spent
        cells = min(24,width-12-reserve-max(18,length(clock)))
    end
    cells >= 8 && (stage = rpad(stage,reserve))
    text = "$pct  $stage  $clock"
    if length(text) > width
        text = "$pct  $clock"
    end
    cells < 8 && return first(text,max(0,width))
    filled = p.percent < 0 ? mod(floor(Int,2*elapsed),cells) : div(cells*p.percent,100)
    bar = repeat(p.percent < 0 ? " " : "=",filled)
    filled < cells && (bar *= ">" * repeat(" ",cells-filled-1))
    return "[$bar]  $text"
end

function progress_tick!(p; success=nothing)
    lock(p.gate) do
        p.finished && return
        p.finished = success !== nothing
        elapsed = (time_ns()-p.started)/1e9
        try
            progress_read!(p,elapsed;final=p.finished)
        catch e
            # A newly opened log may be briefly inaccessible on Windows.
            e isa InterruptException && rethrow()
        end
        width = p.tty ? clamp(displaysize(p.io)[2]-1,1,110) : 96
        line = progress_frame(p,elapsed,width;success)
        if p.tty
            print(p.io,'\r',rpad(line,min(width,p.width)),p.finished ? "\n" : "")
            p.width = length(line)
        elseif p.finished || p.printed < 0 || div(p.percent,25) > div(p.printed,25)
            println(p.io,line)
            p.printed = max(0,p.percent)
        end
        flush(p.io)
    end
    return nothing
end

function start_progress(logpath::AbstractString, case_seconds::Vector{Float64}, sweeps::Vector{Int},
    setup_seconds::Real; mode="auto", @nospecialize(io=stderr), kind=:solve)
    # (io: one compiled method for a terminal, a file and a pipe)
    mode in ("auto","on","off") || error("progress must be auto, on or off")
    mode == "off" && return nothing
    tty = progress_terminal(io)
    mode == "auto" && !tty && return nothing
    isempty(case_seconds) && return nothing
    length(case_seconds) == length(sweeps) || error("One sweep count is needed for each scenario")
    p = progress_state(logpath,case_seconds,sweeps,setup_seconds,kind,io,tty)
    isempty(logpath) || (p.offset = filesize(logpath))
    tty && (LIVE_PROGRESS[]=p)
    # Leave room for the launcher's line reporting the child process ID.
    p.timer = Timer(0.5; interval=0.5) do timer
        try
            progress_tick!(p)
        catch
            close(timer)       # a closed terminal must not stop a running worker
        end
    end
    return p
end

finish_progress(::Nothing, success::Bool) = nothing
function finish_progress(p::WorkerProgress, success::Bool)
    p.timer === nothing || close(p.timer)
    try
        progress_tick!(p; success)
    catch e
        e isa InterruptException && rethrow()
    finally
        LIVE_PROGRESS[]===p && (LIVE_PROGRESS[]=nothing)
    end
    return nothing
end
