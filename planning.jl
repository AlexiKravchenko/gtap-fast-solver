# Cost and capacity checks shared by the two launchers. No solver or model changes.
const PLAN_OPTIONS = ["estimate-only","long-minutes","progress","accept-long-run","suggest-map"]
const PLAN_FLAGS = ["estimate-only","accept-long-run"]
const PLAN_HELP = """
  --estimate-only       print a time range and space budget, then stop before any pilot or solver
  --long-minutes N      warn at this estimated duration (default 10 minutes)
  --accept-long-run     continue after a cost or capacity warning, keeping the memory guard
  --suggest-map FILE    preview and write a proposed aggregation to a new .agg file, then stop
  --progress auto|on|off   live meter on a terminal, on also prints milestones in logs
"""

function plan_options(options)
    threshold = tryparse(Float64, one(options,"long-minutes","10"))
    threshold !== nothing && isfinite(threshold) && threshold > 0 ||
        error("--long-minutes needs a positive, finite number")
    mapping = one_path(options,"suggest-map",nothing)
    if mapping !== nothing
        endswith(lowercase(mapping),".agg") || error("--suggest-map requires a new .agg file")
        (ispath(mapping) || islink(mapping)) && error("will not replace the mapping at $mapping")
        isdir(dirname(abspath(mapping))) || error("no folder for mapping $mapping")
    end
    return (; limit=60*threshold, mapping, preview=haskey(options,"estimate-only") || mapping !== nothing,
        accept=haskey(options,"accept-long-run"), mode=choice(options,"progress",("auto","on","off"),"auto"))
end

# A short copy trial normalises a first estimate on a machine without measurements.
# Bound its effect. It measures a memory operation, not the PARDISO kernel.
function initial_speed(; threads=Sys.CPU_THREADS)
    CHILD_STAND_IN[] === nothing || return 1.0
    if Sys.iswindows()
        mask=windows_cpu_mask()
        mask==0 || (threads=min(threads,count_ones(mask)))
    end
    scale = sqrt(8 / clamp(threads,1,8))
    Sys.free_memory() >= 256*2^20 || return max(1.5,scale)
    x = fill(UInt8(0x71),16<<20)
    y = copy(x)
    speeds = Float64[]
    for _ in 1:7
        t = @elapsed copyto!(y,x)
        t > 0 && push!(speeds,length(x)/2^30/t)
    end
    bandwidth = isempty(speeds) ? 20.0 : sort!(speeds)[cld(end,2)]
    # Copy speed is only weak evidence about a sparse solve. Limit its weight,
    # especially for memory contention that may clear before the worker starts.
    return round(scale*clamp((20.0/bandwidth)^0.22,0.80,1.65);digits=3)
end

function windows_cpu_mask()
    mask,system=Ref{UInt}(0),Ref{UInt}(0)
    proc=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
    ok=ccall((:GetProcessAffinityMask,"kernel32"),Cint,
        (Ptr{Cvoid},Ref{UInt},Ref{UInt}),proc,mask,system)
    return ok!=0 ? mask[] : UInt(0)
end

function plan_capacity(rows,nnz,factor_gib,parallel; welfare=false,groups=0,large_shock=false)
    # Includes the restored factor and worker. Commit is a different budget from RSS.
    work=(152.0*nnz+13500.0*rows)/2^30
    ram=1.05+1.1*factor_gib+work*(parallel || rows<50000 ? 1.0 : 0.73)
    ram+=work*(0.22*welfare+0.17*large_shock)
    groups>0 && (ram+=0.13*work+24.0*rows*groups/2^30)
    return ram,ram+1.55+0.67*factor_gib
end

function disk_available(folder)
    path=abspath(folder)
    while !isdir(path)
        next=dirname(path)
        next==path && return Inf
        path=next
    end
    try
        return Float64(diskstat(path).available)/2^30
    catch err
        err isa InterruptException && rethrow()
        return Inf
    end
end

function package_pending(here)
    CHILD_STAND_IN[] === nothing || return false
    isfile(joinpath(here,"package","Manifest.toml")) || return true
    note=built_record(here)
    isfile(note) || return true
    fields=split(read_lines_text(note),'\n';keepempty=false)
    return isempty(fields) || (fields[2:end]!=source_glance(here) && fields[1]!=source_stamp(here))
end

function budgets(out; memory=Sys.free_memory()/2^30, commit=free_commit_gb(),
        disk=disk_available(out))
    return (ram=Float64(memory),commit=Float64(commit),disk=Float64(disk))
end

gib(x)=0<x<0.01 ? string(round(1024x;digits=2)," MiB") : string(round(x;digits=2)," GiB")
function plan_warnings(p, available, limit, guard)
    warnings=String[]
    # The allowance for a first build of the solver package is provisional: the launcher cannot see
    # that the installation has built the package already, as it normally has, and the build then
    # takes seconds. It is part of the estimate that is shown, and does not by itself make a job a
    # long one: the first command of the guide, on the example, would ask or stop on a small machine.
    waited=p.seconds-(hasproperty(p,:pending) ? p.pending : 0.0)
    waited>=limit && push!(warnings,"Estimated time reaches the $(progress_time(ceil(limit))) warning threshold.")
    p.ram_gib>available.ram && push!(warnings,"Estimated RAM $(gib(p.ram_gib)) exceeds $(gib(available.ram)) available. Paging may substantially extend the run.")
    p.commit_gib+guard>available.commit && push!(warnings,"Estimated commit plus the guard needs $(gib(p.commit_gib+guard)), with $(gib(available.commit)) available. The guard may stop the run.")
    p.disk_gib>available.disk && push!(warnings,"Estimated storage $(gib(p.disk_gib)) exceeds $(gib(available.disk)) free on the output drive. Free space or change the output folder.")
    isfinite(available.disk) || push!(warnings,"Output drive capacity could not be checked.")
    return warnings
end

function plan_record(p,available,warnings)
    return JsonObject(["seconds"=>round(p.seconds;digits=2),"lower_seconds"=>round(p.seconds_low;digits=2),
        "upper_seconds"=>round(p.seconds_high;digits=2),"regions"=>p.regions,"sectors"=>p.sectors,
        "ram_gib"=>round(p.ram_gib;digits=3),"commit_gib"=>round(p.commit_gib;digits=3),
        "disk_gib"=>round(p.disk_gib;digits=3),"available_ram_gib"=>round(available.ram;digits=3),
        "available_commit_gib"=>round(available.commit;digits=3),"available_disk_gib"=>round(available.disk;digits=3),
        "note"=>p.note,"warnings"=>warnings])
end

# Require a new regular file even if another process creates it after the first check.
function write_proposed_map(path, mapping)
    isempty(mapping) && error("No aggregation proposed")
    endswith(lowercase(path),".agg") || error("Expected a new .agg file")
    fs=Base.Filesystem
    stream=fs.open(path,fs.JL_O_WRONLY | fs.JL_O_CREAT | fs.JL_O_EXCL,0o600)
    try
        write(stream,mapping)==sizeof(mapping) || error("Incomplete write to $path")
    finally
        close(stream)
    end
end

function select_plan(p,opts,db,scenarios,out,guard; available=budgets(out), scope_only=false,
        model_dir=nothing, @nospecialize(input=stdin), @nospecialize(io=stderr),
        @nospecialize(plain=(io===stderr ? stdout : io)), interactive=input isa Base.TTY && io isa Base.TTY,
        dry=false, extra_warnings=String[], advice_options=(;speed=1.0,precision="single",
            run=false,welfare=false,reports=false,large_shock=false,groups=0,count=1))
    # (input and io: one compiled method for every kind of stream. Compiled for the kind it is given,
    # a terminal for one user and a file or a pipe for another, it was compiled again at every call.)
    isfinite(guard) && guard>=0 || error("--guard-gb must be finite and nonnegative")
    # While the compiled launcher is built its workload passes here, so that this method and what it
    # prints are compiled. What happens to be free on the machine must not decide what it goes through.
    CHILD_STAND_IN[] === nothing || (available=(ram=1.0e6,commit=1.0e6,disk=1.0e6))
    warnings=vcat(plan_warnings(p,available,opts.limit,guard),extra_warnings)
    record=plan_record(p,available,warnings)
    hasproperty(p,:details) && append!(record,p.details)
    risky=!isempty(warnings)
    # An estimate without a warning is ordinary output and goes where the rest of it goes. Only a
    # warning, and the question that follows it, are written to the error stream: a shell that takes
    # what is written there for a failure (Windows PowerShell with 2>&1) is not to be misled by a
    # call that goes well.
    risky || (io=plain)
    if opts.mode!="off" || risky || opts.preview
        println(io,"Estimated ",progress_time(p.seconds),"  (",progress_time(p.seconds_low)," to ",
            progress_time(p.seconds_high),")    ",p.regions," × ",p.sectors,"    RAM ",gib(p.ram_gib),
            "    Commit ",gib(p.commit_gib),"    Disk ",gib(p.disk_gib))
        println(io,p.note)
        for reason in warnings
            println(io,"Warning: ",reason)
        end
    end
    advice=nothing
    if (risky || opts.preview) && !dry
        # A target is a soft size budget. The mapping can grow to honour every protected label.
        fraction=min(0.75,opts.limit/max(1.0,p.seconds),available.ram/max(0.01,p.ram_gib),
            max(0.0,available.commit-guard)/max(0.01,p.commit_gib),available.disk/max(0.01,p.disk_gib))
        ratio=clamp(fraction^0.4,0.12,0.80)
        nr=min(50,max(2,round(Int,p.regions*ratio)))
        ns=min(40,max(2,round(Int,p.sectors*ratio)))
        try
            targets=(rmin,smin,rmax,smax)->begin
                shape=setup_shape(db)
                bytes(name)=filesize(something(GTAPShockRules.in_folder(db,name),joinpath(db,name)))
                files=(data=bytes("basedata.har"), other=bytes("sets.har")+bytes("default.prm"))
                advice_budget(shape,files,advice_options,available,guard,rmin,smin,rmax,smax)
            end
            advice=aggregation_advice(db,scenarios;target_regions=nr,target_sectors=ns,
                preserve_zero=scope_only,model_dir=model_dir,budget_targets=targets)
        catch err
            err isa InterruptException && rethrow()
            println(io,"No automatic recommendation. ",first(sprint(showerror,err),320))
        end
        if advice!==nothing
            details=Pair{String,Any}["regions"=>advice.regions,"sectors"=>advice.sectors,"safe"=>advice.safe,
                "target_regions"=>nr,"target_sectors"=>ns]
            if advice.safe
                b=advice.budget
                append!(details,b.details)
                if !b.fits_budget
                    msg=replace(advice.message,"Consider "=>"For review only, ")
                    advice=merge(advice,(message=msg,map="! Capacity check failed or incomplete. Recheck before running.\n"*advice.map))
                end
            else
                push!(details,"fits_budget"=>false,"budget_reasons"=>[advice.message])
            end
            println(io,advice.message)
            if advice.safe
                println(io,advice.budget.summary)
                for reason in advice.budget.reasons
                    println(io,"Warning for this mapping: ",reason)
                end
            end
            push!(details,"message"=>advice.message)
            push!(record,"aggregation"=>details)
        end
    end
    can_map=advice!==nothing && advice.safe && !isempty(advice.map)
    want_map=opts.mapping
    if risky && !opts.preview && !opts.accept && !dry
        if !interactive
            println(io,"Stopped before starting. For a reviewed run add --accept-long-run.",
                can_map ? " To review an aggregation use --suggest-map proposal.agg." : "")
            return :stop,record
        end
        print(io,can_map ? "[A] Save the proposed aggregation and stop   " : "",
            "[P] Proceed with the wait   [Enter] Cancel  ")
        flush(io)
        response=lowercase(strip(readline(input)))
        if can_map && response=="a"
            want_map="proposal.agg"
            if ispath(want_map) || islink(want_map)
                println(io,"A file proposal.agg is in this folder already. Move it, or name another with --suggest-map FILE.")
                return :stop,record
            end
        elseif response!="p"
            return :stop,record
        end
    end
    if want_map!==nothing
        can_map || error("No safe reduction could be suggested. No map was written.")
        write_proposed_map(want_map,advice.map)
        push!(record,"mapping_file"=>abspath(want_map))
        println(io,"Review the mapping before use. To create a separate database run")
        println(io,"julia aggregate.jl --source \"",db,"\" --mapping \"",want_map,"\" --out NEW_DB")
        println(io,"Rebuild the scope and check rules and shock files for the new labels. Prepare separately.")
        println(io,"This map covers only the selected inputs. Aggregation can change the results.")
        return :preview,record
    end
    return opts.preview ? :preview : :run,record
end

function tracked_setup(f,seconds,mode)
    seconds>0 || return f()
    meter=start_progress("",[Float64(seconds)],[0],0.0;mode=mode,kind=:setup)
    ok=false
    try
        result=f()
        ok=true
        return result
    finally
        finish_progress(meter,ok)
    end
end

function tracked_child(parts,log,path,cases,sweeps,setup,mode,guard,environment;kind=:solve)
    flush(log)
    meter=start_progress(path,cases,sweeps,setup;mode=mode,kind=kind)
    status=1
    try
        status=run_child(parts,log;guard=guard,environment=environment)
        return status
    finally
        finish_progress(meter,status==0)
    end
end

# setup_shape's region-only coefficient is unchanged because advice preserves
# the endowment and margin sets. No reduced database exists yet.
function advice_shape(base,r,s)
    per_cell=27+3*base.f
    per_region=div(base.rows-per_cell*base.r*base.s-12*base.s-2*base.m-15,base.r)
    rows=per_cell*r*s+per_region*r+12*s+2*base.m+15
    return merge(base,(;r,s,rows,bilateral=r*r*s,margins=base.m*r*r*s,inputs=r*s*s))
end

function advice_capacity(base,files,options,regions,sectors)
    shape=advice_shape(base,regions,sectors)
    # Prepare the new database from scratch. Allow for either worker layout,
    # since the size of the new HAR and the free RAM at preparation are unknown.
    prepare(generic,mode="standard")=preparation_estimate(nothing;shape,generic,mode,
        speed=options.speed,precision=options.precision)
    one=prepare(true)
    separate=prepare(false)
    factor=prepare(false,"factor").disk_gib
    entries=7.0*shape.rows+21.0*shape.bilateral+17.0*shape.inputs
    run_ram,run_commit=plan_capacity(shape.rows,entries,factor,true;welfare=options.welfare,
        groups=options.groups,large_shock=options.large_shock)
    ram=max(one.ram_gib,separate.ram_gib,run_ram)
    commit=max(one.commit_gib,separate.commit_gib,run_commit)
    # Allow for the slowest-shrinking array family and a small fixed allowance
    # for labels. The output rates follow run_estimate, including subtotal CSVs.
    share=max(shape.rows/base.rows,shape.bilateral/base.bilateral,shape.inputs/base.inputs)
    data=files.data*share+2^20
    database=(data+files.other)/2^30
    outputs=max(1,options.count)*((2*data+128.0*shape.rows+2^21)*
        (options.welfare ? 3 : 1)*(options.reports ? 2 : 1)+160.0*options.groups*shape.rows)/2^30
    # Second-form scratch is released before scenario results accumulate.
    disk=database+max(one.scratch_gib,one.disk_gib+outputs)
    return (;regions,sectors,ram,commit,disk,database,outputs,prep=one.disk_gib,scratch=one.scratch_gib)
end

function advice_budget(base,files,options,available,guard,rmin,smin,rmax,smax)
    # The size of at least one axis increases by one per step. Search only
    # unprotected places, preserving the proportions of the requested additions.
    steps=max(rmax-rmin,smax-smin)
    at(i)=advice_capacity(base,files,options,rmin+div(i*(rmax-rmin),max(1,steps)),
        smin+div(i*(smax-smin),max(1,steps)))
    exceeds(b)=b.ram>available.ram || b.commit+guard>available.commit || b.disk>available.disk
    b=at(steps)
    if exceeds(b) && steps>0
        lo,hi=0,steps
        b=at(lo)
        if !exceeds(b)
            while hi-lo>1
                mid=div(lo+hi,2)
                candidate=at(mid)
                if exceeds(candidate)
                    hi=mid
                else
                    lo,b=mid,candidate
                end
            end
        end
    end
    reasons=String[]
    for (label,needed,limit) in (("RAM",b.ram,available.ram),
            ("Commit including the guard",b.commit+guard,available.commit),("Disk",b.disk,available.disk))
        if !isfinite(limit)
            push!(reasons,"$label availability could not be checked.")
        elseif needed>limit
            push!(reasons,"$label needs about $(gib(needed)) at the minimum dimensions, with $(gib(limit)) available.")
        end
    end
    fits_budget=isempty(reasons)
    use=options.run ? "the requested batch" : "one ordinary run"
    note="Assumes a fresh standard preparation and $use on the output drive. "*
        "Extra closures and compilation are excluded. Check the new database before running."
    status=fits_budget ? "Estimated to fit" : "Fit unconfirmed"
    summary="$status. RAM $(gib(b.ram)), commit with guard $(gib(b.commit+guard)), disk $(gib(b.disk)). $note"
    rounded(x)=round(x;digits=4)
    details=Pair{String,Any}["fits_budget"=>fits_budget,"budget_reasons"=>reasons,
        "minimum_regions"=>rmin,"minimum_sectors"=>smin,
        "ram_gib"=>rounded(b.ram),"commit_gib"=>rounded(b.commit),
        "commit_with_guard_gib"=>rounded(b.commit+guard),"disk_gib"=>rounded(b.disk),
        "database_gib"=>rounded(b.database),"preparation_disk_gib"=>rounded(b.prep),
        "preparation_scratch_gib"=>rounded(b.scratch),"run_output_gib"=>rounded(b.outputs),
        "budget_note"=>note]
    return (;regions=b.regions,sectors=b.sectors,fits_budget,reasons,details,summary)
end
