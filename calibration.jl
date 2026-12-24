# A launcher-only timing cache. Its contents are data, never Julia code or paths
# to load. A miss, stale entry or failed check keeps the uncalibrated choice.
const PILOT_REPEATS = 3
const PROFILE_DAYS = 30
const ROUTES = ("generic", "specialized")
const STAGE_MODES = ("auto", "sequential", "batched")

function cpu_resources()
    if Sys.iswindows()
        mask=windows_cpu_mask()
        mask!=0 && return string(mask,base=16)
    elseif Sys.islinux() && isfile("/proc/self/status")
        mask = filter(x -> startswith(x,"Cpus_allowed_list:"), readlines("/proc/self/status"))
        length(mask) == 1 && return only(mask) * (isfile("/sys/fs/cgroup/cpu.max") ?
            read("/sys/fs/cgroup/cpu.max",String) : "")
    end
    return "unknown"
end

profile_hash(values) = bytes2hex(sha256(repr(values)))
function calibration_machine()
    env = Tuple(get(ENV,k,"") for k in ("JULIA_CPU_TARGET","MKL_NUM_THREADS","OMP_NUM_THREADS",
        "OMP_THREAD_LIMIT","MKL_DYNAMIC","GTAP_RESOURCE_CLASS"))
    profile_hash((Sys.KERNEL,Sys.ARCH,Sys.cpu_info()[1].model,Sys.CPU_THREADS,
        Sys.total_memory(),cpu_resources(),VERSION,env))
end

# Expanded shocks before scope padding. The bins let nearby scenarios share a
# profile. Keep instrument, sign, support by axis and size of changes separate.
setup_bin(x) = x == 0 ? -1000 : floor(Int,log2(x))
function shock_class(scenario, path)
    shocks = GTAPCommandFile.shock_statements(scenario)
    active = filter(x -> !iszero(x.value),shocks)
    features = Tuple[]
    for variable in sort!(unique([s.variable for s in active]))
        group = filter(x -> x.variable == variable,active)
        axis = [setup_bin(length(unique([x.labels[i] for x in group if length(x.labels)>=i])))
            for i in 1:maximum(length(x.labels) for x in group)]
        # Only true multiplicative instruments use a log measure. A linear
        # change (including a negative change of 100 or more) stays in levels.
        magnitude = [path == "geometric" && variable in ("tms","txs","ams","aoall","afall") &&
            x.value > -100 ? abs(log1p(x.value/100)) : abs(x.value/100) for x in group]
        push!(features,(variable,setup_bin(length(group)),axis,setup_bin(count(x->x.value<0,group)),
            setup_bin(maximum(magnitude)),setup_bin(sqrt(sum(abs2,magnitude)))))
    end
    return profile_hash((path,features)),length(active)
end

function setup_profile(args, factor, model_sum, closures, shape, machines)
    dbid = GTAPDatabaseIdentity.database_identifier(joinpath.(args.db,GTAPDatabaseIdentity.FILES)...)
    scope = args.scope === nothing ? "" : bytes2hex(sha256(read(args.scope)))
    # The source stamp changes even for a locally patched solver with the same version.
    build = (solver_version(HERE),source_stamp(HERE),
        [bytes2hex(sha256(read(joinpath(HERE,file)))) for file in
            ("run_fast.jl","setup.jl","calibration.jl","launcher_common.jl","compare_runs.jl")])
    settings = (args.setting,args.shock_paths[1],args.welfare,args.subtotals,args.acceleration,
        args.kept_directions,args.integrated_reports,args.extra_sweeps,args.refine_limit,
        args.factor_precision,args.heap_hint,solver_threads(factor),args.stage_mode)
    identity = profile_hash((machines,build,shape,dbid,model_sum,first(closures),scope,settings,
        bytes2hex(sha256(read(joinpath(args.standard,basename(factor)*"_check.toml")))),
        filesize(joinpath(factor,"handle.pds")),mtime(joinpath(factor,"handle.pds"))))
    classes = [shock_class(s,path) for (s,path) in zip(args.scenarios,args.shock_paths)]
    ids = [profile_hash((identity,first(x))) for x in classes]
    return ids,last.(classes)
end

function read_profile(file, id, routes; now=time())
    isfile(file) && filesize(file) <= 64_000 || return nothing
    try
        row = TOML.parsefile(file)
        row["id"] == id && 0 <= now-row["time"] <= PROFILE_DAYS*86400 || return nothing
        row["valid"] isa Bool || return nothing
        row["valid"] || return row
        for route in routes
            times = row[route]
            times isa Vector && length(times) == PILOT_REPEATS &&
                all(x -> x isa Float64 && isfinite(x) && x>0,times) || return nothing
        end
        return row
    catch e
        e isa InterruptException && rethrow()
        return nothing
    end
end

function save_profile(file, row)
    mkpath(dirname(file))
    ispath(file) && (!isfile(file) || islink(file) || filesize(file)>64_000 ||
        get(try TOML.parsefile(file) catch; Dict() end,"id","") != row["id"]) &&
        error("unrecognised calibration file")
    tmp,io = mktemp(dirname(file))
    try
        TOML.print(io,row)
        close(io)
        Base.Filesystem.rename(tmp,file)
    finally
        isopen(io) && close(io)
        isfile(tmp) && rm(tmp)
    end
end

# Compare complete plans for a mixed batch. A median is reported for planning,
# while the decision is made against the envelope of the measurements.
function choose_setup(profiles, counts, routes, base; fixed=Dict{String,Float64}())
    any(p->!p["valid"],profiles) && return base,"strict comparison failed"
    cost(r,stat) = get(fixed,r,0.0) + sum(n*stat(p[r]) for (p,n) in zip(profiles,counts))
    incumbent = cost(base,minimum)
    candidate = routes[argmin([cost(r,maximum) for r in routes])]
    if cost(candidate,maximum) < 0.95*incumbent
        return candidate,"validated saving above 5%"
    end
    return base,"within timing range"
end

function read_result(folder)
    results = joinpath(folder,"results")
    lines = readlines(joinpath(results,"summary.csv"))
    row = Dict(zip(csv_fields(lines[1]),csv_fields(lines[2])))
    row["continuation_complete"] == "true" && row["stage_refinement_needed"] == "false" ||
        error("pilot requires refinement")
    checks = readlines(joinpath(results,"behaviour_check_summary.txt"))
    parse(Int,checks[3])==0 && parse(Int,checks[4])==parse(Int,checks[5])>0 &&
        isfinite(parse(Float64,checks[2])) || error("pilot behaviour check incomplete")
    passes = readlines(joinpath(results,"nonlinear_passes.csv"))
    col = findfirst(==("iterations"),csv_fields(first(passes)))
    iterations = sum(parse(Int,csv_fields(line)[col]) for line in passes[2:end] if !isempty(line))
    return parse(Int,row["nonlinear_passes"]),iterations
end

function exact_pair(a,b)
    if @isdefined(COMPILED_LAUNCHER)
        cmp = getfield(parentmodule(@__MODULE__),:CompareRuns)
        result,_,_ = cmp.compare(a,b;tolerance="exact")
        all = result.tallies["all"]
        return isempty(result.failures) && sum(result.cells_alone)==0 &&
            sum(result.variables_alone)==0 && all.cells>0 && all.outside_exact==0
    else
        status,_ = run_captured([julia_program(),"--startup-file=no",joinpath(HERE,"compare_runs.jl"),
            a,b,"--tolerance","exact"])
        return status==0
    end
end

# A paired pilot uses the public launcher, including the normal memory guard,
# with explicit routes and recursion disabled. Isolate the output from user runs.
function pilot(args, options, indices, routes, tmp)
    names = vcat(["prime"],["trial$(i)_$j" for i in eachindex(indices) for j in 1:PILOT_REPEATS])
    files = vcat([args.scenarios[first(indices)]],repeat(args.scenarios[indices];inner=PILOT_REPEATS))
    common = String[]
    for (key,values) in options
        (key in PLAN_OPTIONS || key in ("name","scenario","setup","calibrate","stage-mode","expected-runs","out")) && continue
        append!(common,["--"*key,values...])
    end
    rows = [Dict{String,Any}("valid"=>true,"time"=>time()) for i in indices]
    for route in routes
        code,stages = split(route,'_')
        location = joinpath(tmp,route)
        command = [julia_program(),"--startup-file=no",joinpath(HERE,"run_fast.jl"),
            common...,"--setup",code,"--stage-mode",stages,"--calibrate","off",
            "--accept-long-run","--progress","off","--out",location,"--name",names...,"--scenario",files...]
        progress_notice("calibration: ",route,", ",length(indices)," workload class(es), one warm-up and ",
            PILOT_REPEATS," repeats per class")
        flush(stdout)
        started = time()
        status,output = run_captured(String.(command))
        status == 0 || error("pilot stopped on $route (exit $status): ",first(output,500))
        elapsed = time()-started
        occursin("the keep step failed",output) && error("pilot could not keep generated code")
        log = read(joinpath(location,"prime","solve.log"),String)
        occursin(code=="generic" ? "compiled with the solver" : "from kept packages",log) ||
            error("pilot could not verify the generated code")
        seconds = Dict(String(m[1])=>parse(Float64,m[2]) for m in
            eachmatch(r"label=(\w+) completed seconds=([\d.eE+-]+)",log))
        read_result(joinpath(location,"prime"))
        token = code == "specialized" ? kept_signature(args.kept_code) : "generic"
        isempty(token) && error("pilot did not retain the specialised code")
        for (i,row) in enumerate(rows)
            labels = ["trial$(i)_$j" for j in 1:PILOT_REPEATS]
            times = [seconds[n] for n in labels]
            all(x->isfinite(x) && x>0,times) || error("invalid pilot times")
            row[route] = times
            row[route*"_command_s"] = elapsed
            row[route*"_warmup_s"] = seconds["prime"]
            work = [read_result(joinpath(location,n)) for n in labels]
            row[route*"_passes"] = first.(work)
            row[route*"_iterations"] = last.(work)
            # Compare every repeat, also those of the incumbent, to its first
            # post-prime result. Do not learn from a non-repeatable solution.
            reference = joinpath(tmp,first(routes),first(labels))
            for n in labels
                dst = joinpath(location,n)
                dst == reference || (row["valid"] &= exact_pair(dst,reference))
            end
        end
    end
    return rows
end

function pilot_budget(shape,fact,expected,number,route_count,guard; force=false,
        free=Sys.free_memory(),commit=free_commit_gb())
    # Budget for the factor, copies and Krylov workspace. The child guard
    # remains authoritative. Re-evaluate resources on every call.
    memory = 2^30 + fact["factor_memory_kb"]*1024 + fact["matrix_nonzeros"]*240 +
        shape.rows*8192
    min(free,commit*2^30) >= memory + guard*2^30 || return "memory headroom"
    force && return ""
    # Initial planning prior in seconds. It only starts a pilot, never picks its winner.
    seconds = max(0.1,fact["matrix_nonzeros"]/500_000)
    expected*0.10*seconds >= route_count*(1+PILOT_REPEATS*number)*seconds + 120 ||
        return "short batch"
    return ""
end

function kept_signature(store)
    index = joinpath(store,"index.txt")
    isfile(index) || return ""
    return profile_hash((mtime(index),bytes2hex(sha256(read(index))),Base.DEPOT_PATH))
end

function calibration_choice(args,options,factor,model_sum,closures,stages; preview=false)
    generic = setup_default(args.db,args.model_dir,HERE,args.setup)
    regular = stages.in_turn ? "sequential" : "batched"
    stage = args.stage_mode == "auto" ? regular : args.stage_mode
    unknowns = prepared_unknowns(args.standard,basename(factor))
    if args.calibrate == "now" && (args.setup!="auto" || args.from_files || get(ENV,"GTAP_SMALL_DATABASE","")=="no")
        error("--calibrate now requires automatic package setup")
    end
    if stage != regular && (unknowns === nothing || unknowns < ONE_THREAD_UNKNOWNS)
        error("--stage-mode cannot change the schedule below 10,000 unknowns or without a factor check")
    end
    base = (generic ? "generic" : "specialized") * "_" * stage
    info = JsonObject(["expected_runs"=>args.expected,"mode"=>args.calibrate])
    function finish(route,reason)
        code,schedule = split(route,'_')
        push!(info,"route"=>String(route),"reason"=>reason)
        return code=="generic",schedule=="sequential",info
    end
    args.from_files && return finish("specialized_"*stage,"from files")
    (args.setup != "auto" || args.calibrate == "off" || get(ENV,"GTAP_SMALL_DATABASE","")=="no") &&
        return finish(base,"explicit setting")
    eligible = get(ENV,"GTAP_GENERATED_CODE_GENERIC","") == "" && is_builtin_model(args.model_dir,HERE) && args.closure === nothing &&
        !args.collect && args.behaviour_check == "on" && args.welfare=="off" &&
        args.integrated_reports=="off" && !(args.subtotals=="on" && any(has_subtotals,args.scenarios)) &&
        all(==(first(closures)),closures) && all(==(first(args.shock_paths)),args.shock_paths) &&
        unknowns !== nothing && unknowns >= ONE_THREAD_UNKNOWNS
    eligible || return finish(base,"outside calibration scope")
    shape = setup_shape(args.db)
    shape.valid && unknowns==shape.rows || return finish(small_database(args.db) ?
        "generic_"*stage : "specialized_"*stage,"unrecognised system")
    machine = calibration_machine()
    fact = TOML.parsefile(joinpath(args.standard,basename(factor)*"_check.toml"))
    all(k->get(fact,k,0) isa Integer && get(fact,k,0)>0,
        ("matrix_nonzeros","factor_memory_kb","factor_nonzeros")) || return finish(base,"missing factor statistics")
    ids, active = setup_profile(args,factor,model_sum,closures,shape,machine)
    groups = unique(ids)
    frequencies = Dict{String,Int}()
    for id in ids
        frequencies[id] = get(frequencies,id,0)+1
    end
    counts = [frequencies[id] for id in groups]
    append!(info,JsonObject(["machine"=>machine,"profiles"=>groups,"active_shocks"=>active,
        "regions"=>shape.r,"sectors"=>shape.s,"unknowns"=>unknowns,
        "matrix_nonzeros"=>fact["matrix_nonzeros"],"factor_memory_kb"=>fact["factor_memory_kb"]]))
    other = generic ? "specialized" : "generic"
    routes = [base,other*"_"*stage]
    # In the transition band measure both schedules, leaving the one-thread
    # and numerical policy unchanged. Never extrapolate a stage result to
    # another code path.
    if args.stage_mode == "auto" && 20_000 <= unknowns < 100_000
        alternate = stage=="sequential" ? "batched" : "sequential"
        append!(routes,[r*"_"*alternate for r in ROUTES])
    end
    directory = joinpath(args.kept_code,"calibration_v1")
    file(id) = joinpath(directory,id*".toml")
    prior = kept_signature(args.kept_code)
    rows = map(groups) do id
        row = read_profile(file(id),id,routes)
        row === nothing || isempty(prior) || get(row,"kept",nothing)!=prior ? nothing : row
    end
    missing = args.calibrate=="now" ? collect(eachindex(groups)) : findall(isnothing,rows)
    if !isempty(missing)
        args.dry_run && return finish(base,"dry run, no pilot")
        length(missing)<=3 || return finish(base,"more than three unmeasured classes")
        budget = pilot_budget(shape,fact,args.expected,length(missing),length(routes),args.guard_gb;
            force=args.calibrate=="now")
        isempty(budget) || return finish(base,budget)
        scratch_bytes = (1+PILOT_REPEATS*length(missing))*length(routes)*
            (512*unknowns + 3*filesize(joinpath(args.db,"basedata.har")))
        indices = Int[findfirst(==(groups[i]),ids) for i in missing]
        if preview
            disk_available(directory)*2^30 > scratch_bytes + 2^30 || return finish(base,"scratch space")
            push!(info,"pilot_indices"=>indices,"pilot_routes"=>routes,
                "pilot_scratch_gib"=>scratch_bytes/2^30)
            return finish(base,"pilot planned")
        end
        try
            mkpath(directory)
        catch err
            err isa InterruptException && rethrow()
            return finish(base,"cache not writable")
        end
        room = try
            diskstat(directory).available
        catch err
            err isa InterruptException && rethrow()
            return finish(base,"scratch space could not be checked")
        end
        room > scratch_bytes + 2^30 || return finish(base,"scratch space")
        started = time()
        fresh = try
            mktempdir(directory;prefix="pilot_") do tmp
                pilot(args,options,indices,routes,tmp)
            end
        catch e
            e isa InterruptException && rethrow()
            args.calibrate == "now" && rethrow()
            progress_notice("calibration stopped: ",first(sprint(showerror,e),400))
            return finish(base,"pilot incomplete")
        end
        push!(info,"pilot_seconds"=>round(time()-started;digits=3))
        for (i,row) in zip(missing,fresh)
            row["id"] = groups[i]
            row["machine"] = machine
            row["unknowns"] = unknowns
            row["kept"] = kept_signature(args.kept_code)
            try
                save_profile(file(groups[i]),row)
            catch err
                err isa InterruptException && rethrow()
                return finish(base,"cache not writable")
            end
        end
        rows = [read_profile(file(id),id,routes) for id in groups]
    end
    any(isnothing,rows) && return finish(base,"cache unavailable")
    push!(info,"source"=>(isempty(missing) ? "cache" : "pilot"))
    # Both paths ran during a pilot. A missing or rebuilt index means that
    # one of them may have to pay its cold cost again. Do not extrapolate.
    token = kept_signature(args.kept_code)
    if isempty(token) || any(row -> get(row,"kept",nothing)!=token,rows)
        return finish(base,"compiled code changed")
    end
    winner,reason = choose_setup(rows,counts,routes,base)
    if all(p->p["valid"],rows)
        medians = JsonObject([r=>sum(n*sort(p[r])[2] for (p,n) in zip(rows,counts)) for r in routes])
        push!(info,"resident_batch_seconds"=>medians)
    end
    return finish(winner,reason)
end
