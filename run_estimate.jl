# Reference priors are for the ordinary packaged solver, not the experimental
# reduced factor. Keep predictions separate from route and accuracy decisions.
function plan_interpolate(n, points)
    n<=points[1][1] && return points[1][2]
    i=something(findfirst(x->x[1]>=n,points),length(points))
    a,b=points[i-1],points[i]
    return a[2]*(b[2]/a[2])^(log(n/a[1])/log(b[1]/a[1]))
end

# (subtotals: whether the run asks for results by group of shocks. With --subtotals off the
# Subtotal statements of a file are left unread, here as in the run.)
function plan_shocks(path,policy; base=nothing, subtotals=true)
    files=base===nothing ? [path] : [base,path]
    active=[x for file in files for x in GTAPCommandFile.shock_statements(file) if !iszero(x.value)]
    instruments=length(unique([x.variable for x in active]))
    size_of(x)=policy=="geometric" && x.variable in ("tms","txs","ams","aoall","afall") &&
        x.value > -100 ? abs(log1p(x.value/100)) : abs(x.value/100)
    magnitude=maximum(size_of,active;init=0.0)
    return (active=length(active), instruments=instruments, magnitude=magnitude,
        mixed=any(x->x.value<0,active) && any(x->x.value>0,active),
        swaps=sum(length(GTAPCommandFile.swap_statements(f)) for f in files),
        groups=subtotals ? sum(length(GTAPCommandFile.subtotal_statements(f)) for f in files) : 0)
end

function plan_case(rows,entries,factor_gib,features,route,setting; reports=false,welfare=false,groups=true)
    specialized=startswith(route,"specialized")
    table=specialized ? ((716,0.26),(34792,1.65),(86341,5.8),(133421,6.63),(204451,13.24),(558424,80.0)) :
        ((716,0.26),(34792,1.8),(86341,6.9),(133421,9.47),(204451,21.75),(558424,230.78))
    reference=plan_interpolate(rows,table)
    q=plan_interpolate(rows,((716,4606.),(34792,840131.),(86341,2999985.),
        (133421,5487573.),(204451,10356792.),(558424,51838535.)))
    f=plan_interpolate(rows,((716,0.001),(34792,0.15),(86341,0.53),
        (133421,1.19),(204451,2.41),(558424,14.70)))
    density=clamp((entries/q)^0.40 * (factor_gib/f)^0.22,0.55,2.5)
    breadth=clamp(log1p(features.active)/log1p(min(1500.0,0.013*rows)),0,1.3)
    # A narrow job may finish sweeps early. Extreme changes can drive more
    # linear iterations even when the nominal number of sweeps stays fixed.
    support=rows<10000 ? 1.0 : 0.58+0.42*breadth
    # The full-size reference observation already includes high bilateral tariffs.
    intensity=1+clamp(0.28*(features.magnitude-0.05),-0.02,1.5)/
        (1+min(features.active/200,5.0))
    mix=1+0.05*min(4,max(0,features.instruments-1))+0.03*features.mixed+0.10*(features.swaps>0)
    extras=(welfare ? 1.3 : 1.0)*(reports ? 1.2 : 1.0)*(groups ? 1+0.18*features.groups : 1.0)
    setting_cost=setting=="fast" ? 0.68 : setting=="reference" ? 4.0 : 1.0
    stage=endswith(route,"sequential") && rows>=50000 ? 1.30 : 1.0
    return max(0.01,reference*density*support*intensity*mix*extras*setting_cost*stage)
end

function timing_row(path,id; now=time())
    isfile(path) && !islink(path) && filesize(path)<64000 || return nothing
    try
        t=TOML.parsefile(path)
        t["id"]==id && t["schema"]=="gtap-plan-1" && 0<=now-t["time"]<=30*86400 || return nothing
        for key in ("solve","overhead")
            v=t[key]
            v isa Vector && 1<=length(v)<=7 && all(x->x isa Float64 && isfinite(x) && 0<x<1e8,v) || return nothing
        end
        return t
    catch err
        err isa InterruptException && rethrow()
        return nothing
    end
end

timing_middle(v)=sort(v)[cld(length(v),2)]
function learn_time(folder,id,solve,overhead)
    path=joinpath(folder,id*".toml")
    current=timing_row(path,id)
    if current===nothing && (isfile(path) || islink(path))
        # Do not replace a foreign or corrupt file. A valid expired record can be renewed.
        islink(path) && return
        timing_row(path,id;now=mtime(path))===nothing && return
    end
    update(k,x)=last(vcat(current===nothing ? Float64[] : current[k],Float64(x)),7)
    save_profile(path,Dict{String,Any}("schema"=>"gtap-plan-1","id"=>id,"time"=>time(),
        "solve"=>update("solve",solve),"overhead"=>update("overhead",overhead)))
end

# A generic package can be shared by aggregations with different work folders.
# Julia may need to compile it again if the image points at the other folder.
# Inspect paths in the cache header only. A missing or unfamiliar header is
# weak evidence, and must never prevent the launch.
function generic_reload(store; depots=DEPOT_PATH, dependencies=Base.cache_dependencies)
    index=joinpath(store,"index.txt")
    isfile(index) && filesize(index)<=64000 || return false
    try
        counts=Dict{String,Int}()
        for line in eachline(index)
            fields=split(line)
            length(fields)==2 && occursin(r"^GTAPKept_[0-9a-f]{16}$",fields[2]) || continue
            counts[fields[2]]=get(counts,fields[2],0)+1
        end
        for (name,n) in counts
            # The generic pair can coexist with a larger specialised package.
            n<=2 || continue
            source=joinpath(store,name,"src",name*".jl")
            isfile(source) || continue
            for depot in depots
                folder=joinpath(depot,"compiled","v$(VERSION.major).$(VERSION.minor)",name)
                isdir(folder) || continue
                for path in readdir(folder;join=true)
                    endswith(path,".ji") && isfile(path) && filesize(path)<=2^20 || continue
                    _,files=dependencies(path)
                    any(f->isfile(f) && samefile(f,source),files) && return false
                end
            end
            return true
        end
    catch err
        err isa InterruptException && rethrow()
    end
    return false
end

function reload_seconds(log)
    isfile(log) || return 0.0
    # One line per loaded package, before the first solve. Leave a normal
    # fraction of a second for reading an already compiled package.
    total=0.0
    open(log) do stream
        for line in eachline(stream)
            startswith(line,"pass=") && break
            m=match(r"^generated code: kept package \w+ loaded in ([0-9.]+) s",line)
            m===nothing && continue
            elapsed=something(tryparse(Float64,m[1]),0.0)
            elapsed>2.0 && (total+=elapsed-0.2)
        end
    end
    return total
end

function record_times(plan,solves,seconds; log=nothing)
    # A first run includes factorisation in its overhead. Learning that
    # overhead as checkpoint restore time would inflate every repeat.
    get(plan,:factor_setup,0.0)>0 && return
    all(x->x isa Real && isfinite(x) && x>0,solves) || return
    # The workload of the compiled launcher passes here too, so that what writes a history is
    # compiled with the launcher. Its history goes to its own temporary work folder. The function
    # that stands in for its solver takes no time, which would end the matter at the next line.
    CHILD_STAND_IN[]===nothing || (seconds=sum(solves)+1.0)
    isfinite(seconds) && seconds>0 || return
    try
        startup=seconds-sum(solves)
        reload=log===nothing ? 0.0 : reload_seconds(log)
        overhead=max(0.01,reload<startup ? startup-reload : startup)
        # A single observation of startup per batch, even if repeated 1000 times.
        for id in unique(plan.ids)
            values=Float64[solves[i] for i in eachindex(solves) if plan.ids[i]==id]
            learn_time(plan.folder,id,timing_middle(values),overhead)
        end
    catch err
        err isa InterruptException && rethrow()
        println(stderr,"Timing history was not updated. ",first(sprint(showerror,err),180))
    end
end

# Count changed columns without loading either complete global index into RAM.
function correction_rank(standard,closure)
    closure===nothing && return 0
    a,b=[joinpath(dir,"matrix","global_to_endogenous.i32") for dir in (standard,closure)]
    isfile(a) && isfile(b) && filesize(a)==filesize(b) && filesize(a)%4==0 || return nothing
    left,right=zeros(Int32,65536),zeros(Int32,65536)
    open(a,"r") do x
        open(b,"r") do y
            changed=0
            n=filesize(a)÷4
            while n>0
                len=min(n,length(left))
                read!(x,view(left,1:len))
                read!(y,view(right,1:len))
                changed+=count(i->left[i]>0 && right[i]==0,1:len)
                n-=len
            end
            return changed
        end
    end
end

function run_estimate(args,factor,model_sum,closures,setup; speed=initial_speed(),prepared=true)
    info=Dict(setup)
    route=info["route"]
    reduced=get(args,:reduced_plan,nothing)
    generic=startswith(route,"generic")
    shape=setup_shape(args.db)
    file=joinpath(args.standard,basename(factor)*"_check.toml")
    fact=prepared && isfile(file) ? TOML.parsefile(file) : Dict{String,Any}()
    rows=max(1,Int(get(fact,"unknowns",shape.rows)))
    entries=Float64(get(fact,"matrix_nonzeros",7.0*rows+21.0*shape.bilateral+17.0*shape.inputs))
    f=rows/100000
    gib_factor=get(fact,"factor_memory_kb",0)/2^20
    if gib_factor<=0
        gib_factor=prepared ? filesize(joinpath(factor,"handle.pds"))/2^30 :
            (0.31*f+0.42*f^2)*(args.factor_precision=="double" ? 1.8 : 1.0)
    end
    features=[plan_shocks(s,path;base=args.base_cmf,subtotals=args.subtotals=="on")
        for (s,path) in zip(args.scenarios,args.shock_paths)]
    hints=[shock_class(s,path)[1] for (s,path) in zip(args.scenarios,args.shock_paths)]
    machine=calibration_machine()
    signature=(machine,solver_version(HERE),source_stamp(HERE),model_sum,route,rows,entries,args.setting,
        bytes2hex(sha256(read(args.base_cmf))),
        args.welfare,args.integrated_reports,args.subtotals,args.acceleration,args.kept_directions,
        args.factor_precision,args.heap_hint,args.extra_sweeps,args.refine_limit,args.from_files,
        args.behaviour_check,prepared && isfile(file) ? bytes2hex(sha256(read(file))) : args.db,
        prepared ? mtime(joinpath(factor,"handle.pds")) : 0.0,
        args.scope===nothing ? "" : bytes2hex(sha256(read(args.scope))))
    reduced===nothing || (signature=(signature,"reduced-factor-v1"))
    ids=[profile_hash((signature,generic ? ("warm-v1",hints[i]) : hints[i],closures[i],features[i].groups))
        for i in eachindex(features)]
    folder=joinpath(args.kept_code,"planning_v1")
    timings=Dict{String,Any}()
    history=[get!(() -> timing_row(joinpath(folder,id*".toml"),id),timings,id) for id in ids]
    raw(r)=[plan_case(rows,entries,gib_factor,x,r,args.setting;reports=args.integrated_reports=="on",
        welfare=args.welfare=="on",groups=args.subtotals=="on") for x in features]
    costs=raw(route).*speed
    medians=Dict(get(info,"resident_batch_seconds",JsonObject()))
    calibrated=haskey(medians,route) && medians[route]>0
    if calibrated
        costs .*= medians[route]/sum(costs)
    end
    overheads=Float64[]
    for i in eachindex(history)
        h=history[i]
        h===nothing && continue
        push!(overheads,timing_middle(h["overhead"]))
        # Pilot and local history both cover actual worker calls. Keep the pilot
        # proportions for a heterogeneous batch unless all its classes are known.
        if !calibrated || all(!isnothing,history)
            costs[i]=timing_middle(h["solve"])
        end
    end
    local_count=length(overheads)
    source=local_count==length(costs) ? "local history" : calibrated ? "local pilot" :
        local_count>0 ? "history and model" : "model and machine probe"
    startup=isempty(overheads) ? (4.1+0.65*gib_factor+entries/8000000)*speed : timing_middle(overheads)
    pending=(!args.from_files && package_pending(HERE)) ? 320*speed : 0.0
    index=joinpath(args.kept_code,"index.txt")
    reload=generic && !args.from_files && generic_reload(args.kept_code) ? 15.0*speed : 0.0
    # A generic preparation may have kept just two generic functions. A pilot
    # needs the specialised code as well, whichever route it starts from.
    specialized_candidate=!generic || any(startswith(r,"specialized") for r in get(info,"pilot_routes",String[]))
    uncached=!isfile(index) || countlines(index)<=2 || pending>0
    cold=(args.from_files ? isempty(overheads) : specialized_candidate && uncached) ? 120*speed : 0.0
    pilot=0.0
    if haskey(info,"pilot_indices")
        for r in info["pilot_routes"]
            rcosts=raw(r).*speed
            pilot+=startup+rcosts[first(info["pilot_indices"])]+PILOT_REPEATS*sum(rcosts[info["pilot_indices"]])
        end
        pilot+=cold+reload
        cold=0.0
    else
        startup+=reload
    end
    welfare=args.welfare=="on"
    groups=args.subtotals=="on" ? maximum(f.groups for f in features) : 0
    large_shock=any(f->f.magnitude>0.8,features)
    advice_options=(;speed,precision=args.factor_precision,run=true,welfare,groups,large_shock,
        count=length(features),reports=args.integrated_reports=="on")
    ram,commit=if reduced===nothing
        plan_capacity(rows,entries,gib_factor,endswith(route,"batched") || pilot>0;welfare,groups,large_shock)
    else
        parallel = endswith(route,"batched")
        pilot==0 && prepared && !(parallel && reduced.cold) ||
            error("A reduced factor must be built with sequential stages before a batched run")
        reduced_capacity(rows,entries,gib_factor,reduced.cold;welfare,groups,large_shock,parallel)
    end
    output=length(costs)*(2*filesize(joinpath(args.db,"basedata.har"))+rows*128.0+2^21)/2^30
    output*=(args.welfare=="on" ? 3 : 1)*(args.integrated_reports=="on" ? 2 : 1)
    output+=args.subtotals=="on" ? sum(f.groups for f in features)*rows*160.0/2^30 : 0.0
    rank=correction_rank(args.standard,args.closure)
    correction=8.0*rows*something(rank,maximum(x.swaps for x in features))/2^30
    ram+=correction
    commit+=correction
    output+=correction
    scratch=get(info,"pilot_scratch_gib",0.0)
    prep=prepared ? nothing : preparation_estimate(args.db;speed=speed,generic=generic,precision=args.factor_precision)
    if prep!==nothing
        ram=max(ram,prep.ram_gib)
        commit=max(commit,prep.commit_gib)
        output+=prep.disk_gib
    end
    factor_setup=0.0
    if reduced!==nothing && reduced.cold
        factor_setup=reduced_setup_seconds(rows,gib_factor,speed)
        startup+=factor_setup
        reduced.shared && (output+=reduced.reserve)
    end
    seconds=sum(costs)+startup+pending+cold+pilot+(prepared ? 0.0 : prep.seconds)
    rough=local_count<length(costs) && !calibrated || pilot>0 || pending+cold+reload+factor_setup>0 || !prepared
    width=rough ? 0.50 : 0.25
    label=length(costs)==1 ? "scenario" : "scenarios"
    shocks=sum(x.active for x in features)
    unit=shocks==1 ? "shock" : "shocks"
    notes=String["$(length(costs)) $label, $shocks active $unit, $(replace(route,'_'=>' ')). Estimate from $source."]
    if reduced!==nothing
        push!(notes,"Reduced factor ($(reduced.reason)), heap hint $(args.heap_hint).")
        if reduced.cold
            where_disk=reduced.shared ? "included in the disk estimate" : "on the separate cache drive"
            push!(notes,"First build takes about $(progress_time(factor_setup)) and needs $(gib(reduced.reserve)) $where_disk.")
        else
            push!(notes,"Reuses a saved reduced factor.")
        end
    end
    pilot>0 && push!(notes,"Calibration needs about $(progress_time(pilot)) and $(gib(scratch)) temporary space on the cache drive.")
    args.closure===nothing || push!(notes,"Closure changes may require extra time and storage.")
    pending+cold>0 && push!(notes,"Includes about $(progress_time(pending+cold)) for compilation.")
    reload>0 && push!(notes,"Allows $(progress_time(reload)) to reload code for this work folder.")
    prepared || push!(notes,"Includes preparation of the standard model. No validated factor found.")
    push!(notes,"Refinement and paging can extend the wait.")
    details=JsonObject(["source"=>source,"route"=>route,"machine"=>machine,"time_scale"=>speed,
        "memory_mode"=>(reduced===nothing ? "standard" : "reduced"),
        "unknowns"=>rows,"active_shocks"=>[x.active for x in features],
        "calibration_scratch_gib"=>round(scratch;digits=3),"closure_correction_gib"=>round(correction;digits=3),
        "scenario_seconds"=>round.(costs;digits=3),"startup_seconds"=>round(startup;digits=2),
        "reload_allowance_included_seconds"=>round(reload;digits=2),
        "calibration_seconds"=>round(pilot;digits=2),"compilation_seconds"=>round(pending+cold;digits=2),
        "preparation_seconds"=>prepared ? 0.0 : round(prep.seconds;digits=2)])
    if reduced!==nothing
        push!(details,"reduced_factor_setup_seconds"=>round(factor_setup;digits=2),
            "reduced_factor_cache_ready"=>!reduced.cold,"reduced_factor_disk_gib"=>round(reduced.reserve;digits=3),
            "reduced_factor_disk_included"=>reduced.shared)
    end
    return (; regions=shape.r,sectors=shape.s,seconds,seconds_low=seconds*(1-width),
        seconds_high=seconds*(1+width*1.5),ram_gib=ram,commit_gib=commit,disk_gib=output,
        note=join(notes," "),details,costs,startup,pending,cold,pilot,factor_setup,ids,folder,speed,advice_options)
end
