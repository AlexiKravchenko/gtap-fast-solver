# A second factor belongs to the work folder, never to the standard preparation.
# The worker independently verifies the exact numerical matrix and MKL handle.
function with_pending_factor(run)
    # In particular, incomplete worker output can throw during report parsing,
    # after the child has exited but before its factor is accepted.
    pending = Ref("")
    try
        return run(pending)
    finally
        isempty(pending[]) || finish_reduced_cache(pending[],"",false)
    end
end

function reduced_location(args, factor, model, closures)
    metadata = joinpath(factor, "checkpoint_metadata.jls")
    if !isfile(metadata)
        return nothing
    end
    key = bytes2hex(sha256(join(("singletons-v1", VERSION, Sys.ARCH, Sys.CPU_NAME, model,
        first(closures), bytes2hex(sha256(read(metadata)))), "|")))
    return joinpath(beside(args.kept_code), "reduced_factors", key)
end

function reduced_environment!(environment, mode, target, dry)
    # Do not let a variable inherited from a parent shell switch the worker
    # behind the launcher's back. A cold run writes to a private directory.
    path = ""
    if mode.reduced
        path = target
        if mode.cold && !dry
            parent = dirname(target)
            mkpath(parent)
            path = joinpath(mktempdir(parent; prefix="building_",cleanup=false), "factor")
        end
    end
    append!(environment, ["GTAP_COMPACT" => (mode.reduced ? "1" : "0"),
        "GTAP_REDUCED_FACTOR" => path, "GTAP_BUILD_REDUCED" => (mode.cold ? "1" : "0")])
    return path
end

# The worker has exited, so MKL no longer has the files open. Publish only
# after the real scenario and all requested checks passed. A concurrent
# winner's checkpoint and any pre-existing folder are never overwritten.
function finish_reduced_cache(staged, target, accepted)
    try
        if accepted && isfile(joinpath(staged,"reduced.verified")) && !ispath(target)
            mv(staged,target;force=false)
            isempty(readdir(dirname(staged))) && rm(dirname(staged))
            return "built"
        end
        # Only discard files produced in this call's private staging folder.
        if isdir(staged) && !islink(staged)
            for name in ("reduced.verified","checkpoint.complete","checkpoint_metadata.jls","handle.pds")
                file = joinpath(staged,name)
                !islink(file) && isfile(file) && rm(file)
            end
            isempty(readdir(staged)) && rm(staged)
        end
        isempty(readdir(dirname(staged))) && rm(dirname(staged))
        return accepted ? "not stored" : "rejected"
    catch err
        err isa InterruptException && rethrow()
        println(stderr,"Reduced checkpoint was not finalised. ",first(sprint(showerror,err),200))
        return "incomplete"
    end
end
