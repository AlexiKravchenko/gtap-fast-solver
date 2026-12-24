# Native runs write an initial state to stage.har. It can be reconstructed from
# the database and the model. Nothing in results/ is temporary, including the
# interval checkpoints that other callers use to resume or sample a solution.
struct RunScratch
    dir::String
    nested::Bool
    identity::Tuple{UInt64,UInt64}
    stage::Tuple{UInt64,UInt64}
    lanes::Vector{Pair{String,Tuple{UInt64,UInt64}}}
    configuration::String
end

file_key(st) = (UInt64(st.device), UInt64(st.inode))
ordinary_dir(path) = !islink(path) && isdir(path)

# Test the run paths before putting any previous results aside. A linked work
# directory would let the worker overwrite a file outside the run.
function check_work_path(root)
    work = joinpath(root, "work")
    (islink(root) || islink(work) || (ispath(work) && !isdir(work))) &&
        error("run folder and work must be ordinary directories. Choose a different run name or output folder.")
end

function scenario_work(root, dry)
    work = mkpath(joinpath(root, "work"))
    dry && return work
    # No reuse of an earlier stage, lane, or file of the user. mktempdir's
    # process-exit cleanup must stay off, especially for a run that fails.
    return isempty(readdir(work)) ? work : mktempdir(work; prefix="solve_", cleanup=false)
end

function reserve_scratch(root, dir, parallel)
    # The worker opens the same file with truncation. Exclusive creation and
    # the file ID distinguish our file from another file later given its name.
    fs = Base.Filesystem
    path = joinpath(dir, "stage.har")
    close(fs.open(path, fs.JL_O_WRONLY | fs.JL_O_CREAT | fs.JL_O_EXCL, 0o600))
    lanes = Pair{String,Tuple{UInt64,UInt64}}[]
    if parallel
        for i in 1:3
            lane = joinpath(dir, "trajectory_lane_" * lpad(i, 2, '0'))
            mkdir(lane)
            push!(lanes, lane => file_key(stat(lane)))
        end
    end
    mark = bytes2hex(sha256(read(joinpath(root, "configuration.json"))))
    return RunScratch(dir, dir != joinpath(root, "work"), file_key(stat(dir)),
        file_key(stat(path)), lanes, mark)
end

function scratch_unchanged(root, scratch, bytes)
    ordinary_dir(root) && ordinary_dir(joinpath(root,"work")) && ordinary_dir(scratch.dir) || return false
    scratch.identity[2] != 0 && file_key(stat(scratch.dir)) == scratch.identity || return false
    mark = joinpath(root, "configuration.json")
    !islink(mark) && written_by_launcher(root) && bytes2hex(sha256(read(mark))) == scratch.configuration || return false
    stage = joinpath(scratch.dir, "stage.har")
    islink(stage) && return false
    st = stat(stage)
    return isfile(st) && st.nlink == 1 && st.size == bytes > 0 &&
        scratch.stage[2] != 0 && file_key(st) == scratch.stage
end

function successful_output(root, solve, accuracy_ok, intervals, behaviour, welfare, groups, args, i, bytes)
    # solve was populated only after has_results checked the solution row count.
    solve !== nothing && isfinite(solve) && solve >= 0 && accuracy_ok || return false
    results = joinpath(root, "results")
    complete(file) = isfile(joinpath(results,file)) && filesize(joinpath(results,file)) > 0
    complete("julia_gauss_updated.har") && filesize(joinpath(results,"julia_gauss_updated.har")) == bytes &&
        complete("julia_integrated_solution.csv") || return false
    header, row = readlines(joinpath(results,"summary.csv"))
    info = Dict(zip(csv_fields(header),csv_fields(row)))
    parse(Int, get(info,"solution_rows","0")) > 0 && get(info,"continuation_complete","") == "true" &&
        get(info,"stage_refinement_needed","") == "false" &&
        get(info,"completed_intervals","") == string(intervals) || return false
    if args.behaviour_check == "on"
        behaviour === nothing && return false
        check = Dict(behaviour)
        check["above_tolerance"] == 0 && check["groups_checked"] > 0 || return false
        gap = check["largest_gap"]
        gap isa Real && isfinite(gap) || return false
    end
    if args.welfare == "on"
        welfare !== nothing && complete("welfare.har") && complete("volume.har") || return false
    end
    if args.subtotals == "on" && has_subtotals(args.scenarios[i])
        groups === nothing && return false
        parts = Dict(groups)
        parts["made"] && parts["parts_not_settled"] == 0 && complete("subtotals.csv") || return false
    end
    return true
end

# Never walk a run tree. An empty directory may be removed only if the
# launcher created it in this call and the directory is still the same one.
function drop_empty(path, identity)
    ordinary_dir(path) && identity[2] != 0 && file_key(stat(path)) == identity &&
        isempty(readdir(path)) || return 0
    rm(path; recursive=false)
    return 1
end

function accepted_batch(args, roots, solves, accuracy_ok, intervals, behaviour, welfare, subtotals)
    try
        size = filesize(joinpath(args.db,"basedata.har"))
        return all(i -> successful_output(roots[i], solves[i], accuracy_ok[i], intervals,
            behaviour[i], welfare[i], subtotals[i], args, i, size), eachindex(roots))
    catch err
        err isa InterruptException && rethrow()
        println(stderr, "Results could not be verified for cleanup. ", first(sprint(showerror,err),240))
        return false
    end
end

function cleanup_runs(args, roots, scratch, accepted)
    removed = directories = bytes = 0
    report(state) = JsonObject(["status"=>state, "files_removed"=>removed, "bytes_removed"=>bytes,
        "directories_removed"=>directories])
    args.keep_work && return report("kept")
    accepted && length(roots) == length(scratch) || return report("retained")
    try
        size = filesize(joinpath(args.db,"basedata.har"))
        for (root, job) in zip(roots, scratch)
            if !scratch_unchanged(root, job, size)
                println(stderr, "Cleanup skipped for ", basename(root), ". The work files changed or could not be verified.")
                continue
            end
            rm(joinpath(job.dir, "stage.har"))
            removed += 1
            bytes += size
            for (lane, id) in job.lanes
                directories += drop_empty(lane, id)
            end
            job.nested && (directories += drop_empty(job.dir, job.identity))
        end
    catch err
        err isa InterruptException && rethrow()
        println(stderr, "Cleanup incomplete. The solver results are available. ", first(sprint(showerror,err),240))
        return report("incomplete")
    end
    return report(removed == length(roots) ? "cleaned" : "incomplete")
end
