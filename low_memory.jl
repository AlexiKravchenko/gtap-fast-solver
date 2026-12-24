# The decision uses the ordinary plan before any pilot or solver runs.
# Probing the cache must also work for --estimate-only on a new work drive.
const MEMORY_MODES = ("auto", "standard", "reduced")

function standard_fits(plan, guard; available=(ram=Sys.free_memory()/2^30, commit=free_commit_gb()))
    return plan.ram_gib <= available.ram && plan.commit_gib + guard <= available.commit
end

function storage_device(folder)
    path = abspath(folder)
    while !isdir(path)
        parent = dirname(path)
        parent == path && return nothing
        path = parent
    end
    id = stat(path).device
    return iszero(id) ? nothing : id
end

function memory_choice(args, options, plan; eligible, ready, factor, available=budgets(args.out))
    warnings = String[]
    ordinary(reason) = (;reduced=false, args, reason, cold=false, warnings)
    mode = args.memory_mode
    mode in MEMORY_MODES || error("Unknown --memory-mode $mode")
    mode == "standard" && return ordinary("standard requested")
    parallel = args.stage_mode == "batched"
    conflict = !eligible ? "a supported prepared standard closure and single precision row factor" :
        parallel && mode == "auto" ? "automatic stage selection" :
        parallel && !ready ? "a saved reduced factor for batched stages. Run --memory-mode reduced once with sequential stages" :
        args.calibrate == "now" ? "automatic calibration or --calibrate off" : ""
    if !isempty(conflict)
        mode == "reduced" && error("--memory-mode reduced requires $conflict")
        return ordinary("reduction requires $conflict")
    end
    if mode == "auto"
        Dict(plan.details)["unknowns"] > 10_000 || return ordinary("small system")
        standard_fits(plan, args.guard_gb; available) && return ordinary("standard fits available memory")
    end
    reason = mode == "reduced" ? "requested" :
        plan.ram_gib > available.ram ? "limited available RAM" : "limited available commit"
    cold = !ready
    reserve = 0.0
    shared = true
    if cold
        # Keep the original factor. Reserve space once per batch for its
        # reduced counterpart, the row map and the cache metadata.
        reserve = 0.02 + 1.10 * filesize(joinpath(factor,"handle.pds")) / 2^30
        cache = joinpath(beside(args.kept_code),"reduced_factors")
        target, store = storage_device(args.out), storage_device(cache)
        shared = target === nothing || store === nothing || target == store
        if !shared || target === nothing || store === nothing
            free = disk_available(cache)
            if !isfinite(free)
                push!(warnings,"Free space for the reduced factor could not be checked at $cache.")
            elseif free < reserve
                push!(warnings,"The reduced factor needs $(gib(reserve)) at $cache with only $(gib(free)) free.")
            end
        end
    end
    hint = haskey(options,"heap-hint") ? args.heap_hint : parallel ? "12G" : "8G"
    reduced_plan = (;cold, reserve, shared, reason)
    effective = merge(args,(;stage_mode=parallel ? "batched" : "sequential", calibrate="off",
        heap_hint=hint, reduced_plan))
    return (;reduced=true, args=effective, reason, cold, warnings)
end

# On a large run that normally overlaps stages, try to keep this scheduling
# with a saved smaller factor. The complete new forecast must fit both budgets.
# A first build or a request for low memory still uses one stage at a time.
function may_overlap_reduced(args, mode, in_turn, plan)
    return mode.reduced && !mode.cold && !in_turn && args.memory_mode == "auto" &&
        args.stage_mode == "auto" && Dict(plan.details)["unknowns"] >= 50_000
end

# One round of column substitution left 0.88, 1.97 and 12.47 GiB of
# estimated factor storage at 50×50, 70×55 and full 12b. Keep the full
# stage matrices and allow for the substitution arrays. A restored handle
# can require appreciably more Windows commit than a fresh factorisation.
function reduced_capacity(rows, entries, factor_gib, cold; welfare=false, groups=0, large_shock=false, parallel=false)
    reduced = 0.87 * factor_gib
    ram,_ = plan_capacity(rows, entries, reduced, parallel; welfare, groups, large_shock)
    ram += (12.0*entries + 24.0*rows)/2^30
    # Building and solving run in sequence, within the same process.
    if cold
        ram = max(ram, 2.0 + 1.25*reduced + 96.0*entries/2^30)
    end
    return ram, ram + 1.55 + (cold ? 0.30 : 0.82)*reduced
end

function reduced_setup_seconds(rows, factor_gib, speed)
    # Analysis plus numerical factorisation, followed by an allowance for
    # packing and writing the checkpoint. No credit for a faster solve.
    seconds = plan_interpolate(rows, ((716,0.01),(133421,4.0),(204451,11.76),(558424,320.24)))
    return speed * (seconds + 1.0 + factor_gib)
end
