using CSV
using DataFrames
using LinearAlgebra
using MKL
using Pardiso
using Serialization
using SparseArrays

include(joinpath(@__DIR__, "gtap_condensed_eq4.jl"))
using .GTAPCondensedEQ4
include(joinpath(@__DIR__, "gtap_axt_reader.jl"))
include(joinpath(@__DIR__, "gtap_axt_compiler.jl"))
include(joinpath(@__DIR__, "gtap_har_state.jl"))
include(joinpath(@__DIR__, "gtap_tab_compiler.jl"))
include(joinpath(@__DIR__, "gtap_model_text.jl"))
include(joinpath(@__DIR__, "gtap_tab_formula_codegen.jl"))
include(joinpath(@__DIR__, "gtap_axt_native.jl"))
include(joinpath(@__DIR__, "gtap_axs_reader.jl"))
include(joinpath(@__DIR__, "gtap_axs_native.jl"))
include(joinpath(@__DIR__, "gtap_native_condensed.jl"))
using .GTAPNativeCondensed
include(joinpath(@__DIR__, "gtap_database_identity.jl"))
using .GTAPDatabaseIdentity
include(joinpath(@__DIR__, "gtap_nonlinear_state.jl"))
using .GTAPNonlinearState
include(joinpath(@__DIR__, "gtap_har_io.jl"))
include(joinpath(@__DIR__, "gtap_welfare_decomposition.jl"))
using .GTAPWelfareDecomposition
include(joinpath(@__DIR__, "gtap_subtotals.jl"))
using .GTAPSubtotals
include(joinpath(@__DIR__, "gtap_pardiso_gmres.jl"))
using .GTAPPardisoGMRES
include(joinpath(@__DIR__, "cge301_closures.jl"))
include(joinpath(@__DIR__, "gtap_closure_lowrank.jl"))
using .GTAPClosureLowRank
include(joinpath(@__DIR__, "vern9_tableau_generated.jl"))

GTAPCondensedEQ4.set_pardiso_module!(Pardiso)

mutable struct ResidentSolverCache
    artifacts::Dict{String,Any}
    factors::Dict{Any,Any}
    contexts::Dict{Any,Any}
    closure_preconditioners::Dict{Any,Any}
    native_providers::Dict{Any,Any}
    native_matrix_caches::IdDict{Any,Dict{String,Any}}
    native_matrix_cache_orders::IdDict{Any,Vector{String}}
end

ResidentSolverCache() = ResidentSolverCache(
    Dict{String,Any}(),
    Dict{Any,Any}(),
    Dict{Any,Any}(),
    Dict{Any,Any}(),
    Dict{Any,Any}(),
    IdDict{Any,Dict{String,Any}}(),
    IdDict{Any,Vector{String}}(),
)

# Starting guess for a first-sweep stage solve (this task's addition): Lagrange extrapolation, in the path
# parameter, of the latest solution known at each earlier parameter value.  Entries of the frozen first predictor
# (collocation_iteration == 0) solve the system at the start of the path; with a geometric shock path their
# right-hand side does not depend on the parameter, so they stand for the solution at the start of the path.
function extrapolate_warm_start(history, lambda, points, frozen_is_path_start)
    latest = Dict{Float64,Any}()
    for entry in history
        position = if entry.collocation_iteration == 0
            (frozen_is_path_start && entry.interval_index == 1) || continue
            0.0
        else
            Float64(entry.lambda)
        end
        position < lambda - 1e-12 || continue
        latest[position] = entry
    end
    isempty(latest) && return nothing
    positions = sort!(collect(keys(latest)))
    selected = positions[max(1, length(positions) - points + 1):end]
    guess = zeros(Float64, length(latest[selected[1]].solution))
    for position in selected
        weight = 1.0
        for other in selected
            other == position && continue
            weight *= (lambda - other) / (position - other)
        end
        guess .+= weight .* latest[position].solution
    end
    all(isfinite, guess) || return nothing
    return (solution=guess, points=length(selected), nearest_lambda=selected[end])
end

function select_nearest_lambda_warm_start(
    history,
    interval_index,
    collocation_iteration,
    collocation_stage,
    lambda,
)
    nearest = nothing
    nearest_rank = nothing
    for entry in history
        eligible = entry.interval_index < interval_index ||
            (
                entry.interval_index == interval_index &&
                entry.collocation_iteration < collocation_iteration
            )
        eligible || continue
        rank = (
            abs(entry.lambda - lambda),
            -entry.interval_index,
            -entry.collocation_iteration,
            abs(entry.collocation_stage - collocation_stage),
            entry.collocation_stage,
        )
        if nearest_rank === nothing || isless(rank, nearest_rank)
            nearest = entry
            nearest_rank = rank
        end
    end
    return nearest
end

function smooth_geometric_tail_parameters(value, switch_lambda, transition_lambda)
    shock = Float64(value)
    switch = Float64(switch_lambda)
    transition = Float64(transition_lambda)
    boundary = 1.0 + switch * shock / 100.0
    target = 1.0 + shock / 100.0
    level_tangent = shock / boundary
    remaining = 1.0 - switch
    total_log_percent = 100.0 * log(target / boundary)
    tail_tangent = (total_log_percent - 0.5 * level_tangent * transition) /
        (remaining - 0.5 * transition)
    return (; boundary, target, level_tangent, tail_tangent, transition)
end

function shock_path_level_ratio(
    value,
    lambda,
    path,
    switch_lambda,
    transition_lambda=0.125,
)
    target = 1.0 + Float64(value) / 100.0
    target > 0.0 || error("A percentage shock reaches or crosses zero")
    fraction = Float64(lambda)
    if path == "level"
        return 1.0 + fraction * Float64(value) / 100.0
    elseif path == "geometric"
        return target^fraction
    elseif path == "piecewise-geometric"
        boundary = 1.0 + Float64(switch_lambda) * Float64(value) / 100.0
        fraction <= switch_lambda && return 1.0 + fraction * Float64(value) / 100.0
        remaining = (fraction - switch_lambda) / (1.0 - switch_lambda)
        return boundary * (target / boundary)^remaining
    elseif path == "piecewise-smooth-geometric"
        fraction <= switch_lambda && return 1.0 + fraction * Float64(value) / 100.0
        parameters = smooth_geometric_tail_parameters(
            value,
            switch_lambda,
            transition_lambda,
        )
        elapsed = fraction - switch_lambda
        log_percent = if elapsed <= parameters.transition
            parameters.level_tangent * elapsed +
                0.5 * (parameters.tail_tangent - parameters.level_tangent) *
                elapsed^2 / parameters.transition
        else
            0.5 * (parameters.level_tangent + parameters.tail_tangent) *
                parameters.transition +
                parameters.tail_tangent * (elapsed - parameters.transition)
        end
        return parameters.boundary * exp(log_percent / 100.0)
    end
    error("Unsupported shock path $path")
end

function shock_path_tangent_percent(
    value,
    lambda,
    path,
    switch_lambda,
    transition_lambda=0.125,
)
    target = 1.0 + Float64(value) / 100.0
    target > 0.0 || error("A percentage shock reaches or crosses zero")
    if path == "level" || (
        path in ("piecewise-geometric", "piecewise-smooth-geometric") &&
        lambda < switch_lambda
    )
        return Float64(value) / (1.0 + Float64(lambda) * Float64(value) / 100.0)
    elseif path == "geometric"
        return 100.0 * log(target)
    elseif path == "piecewise-geometric"
        boundary = 1.0 + Float64(switch_lambda) * Float64(value) / 100.0
        return 100.0 * log(target / boundary) / (1.0 - switch_lambda)
    elseif path == "piecewise-smooth-geometric"
        parameters = smooth_geometric_tail_parameters(
            value,
            switch_lambda,
            transition_lambda,
        )
        elapsed = max(0.0, Float64(lambda) - Float64(switch_lambda))
        elapsed >= parameters.transition && return parameters.tail_tangent
        return parameters.level_tangent +
            (parameters.tail_tangent - parameters.level_tangent) *
            elapsed / parameters.transition
    end
    error("Unsupported shock path $path")
end

function close_resident_cache!(cache::ResidentSolverCache)
    seen = IdDict{Any,Bool}()
    for entry in values(cache.factors)
        factor = entry.factor
        haskey(seen, factor) && continue
        seen[factor] = true
        finalize(factor.solver)
    end
    empty!(cache.factors)
    empty!(cache.artifacts)
    empty!(cache.contexts)
    empty!(cache.closure_preconditioners)
    empty!(cache.native_matrix_caches)
    empty!(cache.native_matrix_cache_orders)
    empty!(cache.native_providers)
    return nothing
end

function activate_resident_native_matrix_cache!(
    cache::ResidentSolverCache,
    provider::NativeCondensedProvider,
    source::String,
    source_limit::Int,
)
    isempty(source) && error("A resident native matrix cache source is required")
    source_limit >= 1 || error("Resident native matrix cache source limit must be positive")
    slots = get!(cache.native_matrix_caches, provider) do
        Dict{String,Any}()
    end
    order = get!(cache.native_matrix_cache_orders, provider) do
        String[]
    end
    touch!(path) = begin
        filter!(!=(path), order)
        push!(order, path)
    end

    current_source = provider.matrix_cache_source
    if provider.matrix_cache !== nothing && !isempty(current_source)
        slots[current_source] = (
            matrix_cache=provider.matrix_cache,
            exogenous_cache=provider.exogenous_cache,
        )
        touch!(current_source)
    end

    state = if current_source == source && provider.matrix_cache !== nothing
        :active
    elseif haskey(slots, source)
        entry = slots[source]
        provider.matrix_cache = entry.matrix_cache
        provider.matrix_cache_source = source
        provider.exogenous_cache = entry.exogenous_cache
        empty!(provider.last_timings)
        :resident
    else
        load_native_condensed_matrix_cache!(provider, source)
        :disk
    end
    slots[source] = (
        matrix_cache=provider.matrix_cache,
        exogenous_cache=provider.exogenous_cache,
    )
    touch!(source)

    while length(order) > source_limit
        victim = popfirst!(order)
        victim == source && error("Resident native matrix cache attempted to evict its active source")
        delete!(slots, victim)
    end
    return state, length(slots)
end

function resident_file_key(paths...)
    return Tuple((abspath(path), filesize(path), stat(path).mtime) for path in paths)
end

function same_condensed_closure(left, right)
    return size(left.matrix) == size(right.matrix) &&
        left.global_to_endogenous == right.global_to_endogenous &&
        left.global_to_exogenous == right.global_to_exogenous &&
        left.exogenous_names == right.exogenous_names
end

struct IntegratedState
    data::Dict{String,Vector{Float64}}
    endogenous_log_percent::Vector{Float64}
end

struct IntegratedDerivative
    data::Dict{String,Vector{Float64}}
    endogenous_rate::Vector{Float64}
end

struct IntegratedLogDerivative
    data::Dict{String,Vector{Float64}}
    endogenous_rate::Vector{Float64}
end

struct ModifiedMidpointTrajectory
    previous::IntegratedState
    current::IntegratedState
    step::Float64
    endpoint_derivative::Union{Nothing,IntegratedDerivative,IntegratedLogDerivative}
    recent_derivatives::Union{Vector{IntegratedDerivative},Vector{IntegratedLogDerivative}}
end

mutable struct CondensedSecantHistory
    matrix_template
    exogenous_template
    lambdas::Vector{Float64}
    matrix_values::Vector{Vector{Float32}}
    exogenous_values::Vector{Vector{Float32}}
    latest_system
end

coefficient_history_key(lane_dir, collocation_stage) = collocation_stage > 0 ?
    (:collocation_stage, collocation_stage) : (:trajectory_lane, abspath(lane_dir))

function canonical_sparse_values(template::SparseMatrixCSC, candidate::SparseMatrixCSC)
    size(template) == size(candidate) || error("Secant sparse matrix dimensions changed")
    values = zeros(Float32, nnz(template))
    for column in axes(template, 2)
        template_index = Int(template.colptr[column])
        template_stop = Int(template.colptr[column + 1]) - 1
        candidate_index = Int(candidate.colptr[column])
        candidate_stop = Int(candidate.colptr[column + 1]) - 1
        while candidate_index <= candidate_stop
            candidate_row = Int(candidate.rowval[candidate_index])
            while template_index <= template_stop &&
                Int(template.rowval[template_index]) < candidate_row
                template_index += 1
            end
            template_index <= template_stop &&
                Int(template.rowval[template_index]) == candidate_row || error(
                "Secant candidate introduced a nonzero outside the template pattern",
            )
            values[template_index] = Float32(candidate.nzval[candidate_index])
            candidate_index += 1
        end
    end
    return values
end

function union_sparse_template(first::SparseMatrixCSC, second::SparseMatrixCSC)
    size(first) == size(second) || error("Cannot union sparse matrices with different dimensions")
    IndexType = promote_type(eltype(first.colptr), eltype(second.colptr))
    rowval = IndexType[]
    sizehint!(rowval, nnz(first) + max(0, nnz(second) - nnz(first)))
    colptr = Vector{IndexType}(undef, size(first, 2) + 1)
    colptr[1] = 1
    for column in axes(first, 2)
        first_index = Int(first.colptr[column])
        first_stop = Int(first.colptr[column + 1]) - 1
        second_index = Int(second.colptr[column])
        second_stop = Int(second.colptr[column + 1]) - 1
        while first_index <= first_stop || second_index <= second_stop
            first_row = first_index <= first_stop ? Int(first.rowval[first_index]) : typemax(Int)
            second_row = second_index <= second_stop ? Int(second.rowval[second_index]) : typemax(Int)
            row = min(first_row, second_row)
            push!(rowval, IndexType(row))
            first_row == row && (first_index += 1)
            second_row == row && (second_index += 1)
        end
        colptr[column + 1] = IndexType(length(rowval) + 1)
    end
    return SparseMatrixCSC(
        size(first)...,
        colptr,
        rowval,
        zeros(promote_type(eltype(first), eltype(second)), length(rowval)),
    )
end

function expand_secant_template(template, snapshots, candidate)
    expanded = union_sparse_template(template, candidate)
    nnz(expanded) == nnz(template) && return template, snapshots
    remapped = Vector{Vector{Float32}}(undef, length(snapshots))
    for index in eachindex(snapshots)
        old_matrix = SparseMatrixCSC(
            size(template)...,
            template.colptr,
            template.rowval,
            snapshots[index],
        )
        remapped[index] = canonical_sparse_values(expanded, old_matrix)
    end
    return expanded, remapped
end

function CondensedSecantHistory(template_system, first_system, lambda)
    matrix_template = first_system.matrix
    exogenous_template = first_system.exogenous_matrix
    return CondensedSecantHistory(
        matrix_template,
        exogenous_template,
        Float64[lambda],
        [canonical_sparse_values(matrix_template, first_system.matrix)],
        [canonical_sparse_values(exogenous_template, first_system.exogenous_matrix)],
        first_system,
    )
end

function record_exact_system!(history::CondensedSecantHistory, system, lambda)
    history.matrix_template, history.matrix_values = expand_secant_template(
        history.matrix_template,
        history.matrix_values,
        system.matrix,
    )
    history.exogenous_template, history.exogenous_values = expand_secant_template(
        history.exogenous_template,
        history.exogenous_values,
        system.exogenous_matrix,
    )
    exact_lambda = Float64(lambda)
    matrix_values = canonical_sparse_values(history.matrix_template, system.matrix)
    exogenous_values = canonical_sparse_values(
        history.exogenous_template,
        system.exogenous_matrix,
    )
    same_anchor = !isempty(history.lambdas) && isapprox(
        exact_lambda,
        history.lambdas[end];
        rtol=0.0,
        atol=8eps(Float64) * max(abs(exact_lambda), 1.0),
    )
    if same_anchor
        history.lambdas[end] = exact_lambda
        history.matrix_values[end] = matrix_values
        history.exogenous_values[end] = exogenous_values
    else
        push!(history.lambdas, exact_lambda)
        push!(history.matrix_values, matrix_values)
        push!(history.exogenous_values, exogenous_values)
    end
    history.latest_system = system
    while length(history.lambdas) > 2
        popfirst!(history.lambdas)
        popfirst!(history.matrix_values)
        popfirst!(history.exogenous_values)
    end
    return history
end

function remap_exogenous_anchor(source_system, target_system)
    source = source_system.exogenous_matrix
    target = target_system.exogenous_matrix
    size(source, 1) == size(target, 1) || error(
        "Cannot remap exogenous matrices with different equation counts",
    )
    length(source_system.global_to_exogenous) ==
        length(target_system.global_to_exogenous) || error(
            "Cannot remap exogenous matrices with different global column counts",
        )

    TargetIndex = eltype(target.colptr)
    target_to_source = zeros(Int, size(target, 2))
    for global_column in eachindex(target_system.global_to_exogenous)
        target_column = Int(target_system.global_to_exogenous[global_column])
        target_column == 0 && continue
        target_to_source[target_column] = Int(
            source_system.global_to_exogenous[global_column],
        )
    end

    colptr = Vector{TargetIndex}(undef, size(target, 2) + 1)
    colptr[1] = one(TargetIndex)
    rowval = TargetIndex[]
    values = Float32[]
    sizehint!(rowval, nnz(target))
    sizehint!(values, nnz(target))
    source_rows = rowvals(source)
    source_values = nonzeros(source)
    for target_column in axes(target, 2)
        source_column = target_to_source[target_column]
        if source_column > 0
            for pointer in nzrange(source, source_column)
                push!(rowval, TargetIndex(source_rows[pointer]))
                push!(values, Float32(source_values[pointer]))
            end
        end
        colptr[target_column + 1] = TargetIndex(length(rowval) + 1)
    end
    return SparseMatrixCSC(size(target)..., colptr, rowval, values)
end

function seed_collocation_system_history(base_system, refreshed_system, refreshed_lambda)
    history = CondensedSecantHistory(base_system, base_system, 0.0)

    # A scenario refresh retains only shock-bearing exogenous columns. Map the
    # same global columns out of the wider prepared artifact before predicting.
    history.exogenous_template = remap_exogenous_anchor(
        base_system,
        refreshed_system,
    )
    history.exogenous_values = [canonical_sparse_values(
        history.exogenous_template,
        history.exogenous_template,
    )]
    record_exact_system!(history, refreshed_system, refreshed_lambda)
    return history
end

function secant_system(history::CondensedSecantHistory, lambda)
    length(history.lambdas) == 2 || error("Two exact systems are required for secant prediction")
    lambda_gap = history.lambdas[2] - history.lambdas[1]
    abs(lambda_gap) > eps(Float64) || error("Secant anchors have the same lambda")
    scale = (Float64(lambda) - history.lambdas[2]) / lambda_gap
    previous_matrix, latest_matrix = history.matrix_values
    matrix_values = Vector{Float64}(undef, length(latest_matrix))
    @inbounds @simd for index in eachindex(matrix_values)
        matrix_values[index] = latest_matrix[index] +
            scale * (latest_matrix[index] - previous_matrix[index])
    end
    previous_exogenous, latest_exogenous = history.exogenous_values
    exogenous_values = Vector{Float32}(undef, length(latest_exogenous))
    @inbounds @simd for index in eachindex(exogenous_values)
        exogenous_values[index] = latest_exogenous[index] +
            Float32(scale) * (latest_exogenous[index] - previous_exogenous[index])
    end
    matrix = SparseMatrixCSC(
        size(history.matrix_template)...,
        history.matrix_template.colptr,
        history.matrix_template.rowval,
        matrix_values,
    )
    exogenous_matrix = SparseMatrixCSC(
        size(history.exogenous_template)...,
        history.exogenous_template.colptr,
        history.exogenous_template.rowval,
        exogenous_values,
    )
    source = history.latest_system
    return GTAPCondensedEQ4.CondensedEquationSystem(
        matrix,
        exogenous_matrix,
        source.variables,
        source.endogenous_variables,
        source.global_to_endogenous,
        source.global_to_exogenous,
        source.set_names,
        source.set_elements,
        source.exogenous_names,
        "secant:$(history.lambdas[1]),$(history.lambdas[2])->$(Float64(lambda))",
    )
end

function parse_args(args)
    parsed = Dict{String,String}()
    index = 1
    while index <= length(args)
        startswith(args[index], "--") || error("Expected an option, got $(args[index])")
        index == length(args) && error("Missing value for $(args[index])")
        parsed[args[index][3:end]] = args[index + 1]
        index += 2
    end
    return parsed
end

parse_int_list(value) = parse.(Int, filter(!isempty, strip.(split(value, ','))))
parse_float_list(value) = parse.(Float64, filter(!isempty, strip.(split(value, ','))))
parse_int_schedules(value) = parse_int_list.(filter(!isempty, strip.(split(value, ';'))))
parse_float_schedules(value) = parse_float_list.(
    filter(!isempty, strip.(split(replace(String(value), '|' => ';'), ';'))),
)
parse_string_list(value) = lowercase.(filter(!isempty, strip.(split(value, ';'))))

function replace_cmf_statement(text, pattern, replacement; required=true)
    expression = Regex("(?im)^\\s*" * pattern * "\\s*=.*?;")
    if occursin(expression, text)
        terminated = endswith(strip(replacement), ";") ? replacement : replacement * ";"
        return replace(text, expression => terminated; count=1)
    end
    required && error("CMF statement not found: $pattern")
    return text
end

function configure_refresh_mmnz(text, refresh_mmnz)
    refresh_mmnz === nothing && return text
    refresh_mmnz >= 0 || error("Refresh MMNZ must be nonnegative")
    expression = r"(?im)^\s*start\s+with\s+MMNZ\s*=.*?;\s*(?:\r?\n)?"
    if refresh_mmnz == 0
        return replace(text, expression => ""; count=1)
    end
    statement = "start with MMNZ = $refresh_mmnz;\n"
    return occursin(expression, text) ?
        replace(text, expression => statement; count=1) :
        statement * text
end

function configure_refresh_quiet_mode(text)
    for (pattern, statement) in (
        ("CPU", "CPU = no"),
        ("EAA", "EAA = no"),
        ("range\\s+test\\s+initial\\s+values", "range test initial values = no"),
        ("range\\s+test\\s+updated\\s+values", "range test updated values = no"),
        ("check-on-read\\s+all", "check-on-read all = no"),
    )
        expression = Regex("(?im)^\\s*" * pattern * "\\s*=.*?;")
        if occursin(expression, text)
            text = replace(text, expression => statement * ";"; count=1)
        else
            text = statement * ";\n" * text
        end
    end
    return text
end

function prepare_refresh_cmf(source_path, destination_path; refresh_mmnz=nothing)
    text = read(source_path, String)
    text = replace_cmf_statement(text, "file\\s+GTAPSETS", "file GTAPSETS = sets.har")
    text = replace_cmf_statement(text, "file\\s+GTAPDATA", "file GTAPDATA = stage.har")
    text = replace_cmf_statement(text, "updated\\s+file\\s+GTAPDATA", "updated file GTAPDATA = unused_updated.har")
    text = replace_cmf_statement(text, "file\\s+gtapPARM", "file gtapPARM = default.prm")
    text = replace_cmf_statement(text, "file\\s+GTAPSUM", "file GTAPSUM = unused_summary.har"; required=false)
    text = replace_cmf_statement(text, "file\\s+WELVIEW", "file WELVIEW = unused_welfare.har"; required=false)
    text = replace_cmf_statement(text, "file\\s+GTAPVOL", "file GTAPVOL = unused_volume.har"; required=false)
    text = replace_cmf_statement(text, "Equations\\s+file", "Equations file = stage.eq4"; required=false)
    occursin(r"(?im)^\s*Equations\s+file\s*=", text) || (text = "Equations file = stage.eq4;\n" * text)
    text = configure_refresh_mmnz(text, refresh_mmnz)
    text = configure_refresh_quiet_mode(text)
    write(destination_path, text)
end

function copy_model_assets(model_dir, work_dir)
    mkpath(work_dir)
    assets = Dict(
        "GTAPV7.exe" => "GTAPV7.exe",
        "gtapv7.axs" => "gtapv7.axs",
        "gtapv7.axt" => "gtapv7.axt",
        "gtapv7.sti" => "gtapv7.sti",
        "sets.har" => "sets.har",
        "default.prm" => "default.prm",
    )
    for (source_name, destination_name) in assets
        source = joinpath(model_dir, source_name)
        isfile(source) || error("Missing model asset $source")
        destination = joinpath(work_dir, destination_name)
        abspath(source) == abspath(destination) || cp(source, destination; force=true)
    end
end

function set_windows_process_controls(process; affinity_cpu=nothing, high_priority=false)
    Sys.iswindows() || return
    (affinity_cpu === nothing && !high_priority) && return
    process_set_information = UInt32(0x0200)
    process_query_information = UInt32(0x0400)
    handle = ccall(
        (:OpenProcess, "kernel32"),
        Ptr{Cvoid},
        (UInt32, Cint, UInt32),
        process_set_information | process_query_information,
        0,
        UInt32(getpid(process)),
    )
    handle == C_NULL && error("OpenProcess failed for GTAP refresh process $(getpid(process))")
    try
        if affinity_cpu !== nothing
            mask = UInt(1) << affinity_cpu
            ok = ccall(
                (:SetProcessAffinityMask, "kernel32"),
                Cint,
                (Ptr{Cvoid}, UInt),
                handle,
                mask,
            )
            ok != 0 || error("SetProcessAffinityMask failed for CPU $affinity_cpu")
        end
        if high_priority
            high_priority_class = UInt32(0x00000080)
            ok = ccall(
                (:SetPriorityClass, "kernel32"),
                Cint,
                (Ptr{Cvoid}, UInt32),
                handle,
                high_priority_class,
            )
            ok != 0 || error("SetPriorityClass failed for GTAP refresh process")
        end
    finally
        ccall((:CloseHandle, "kernel32"), Cint, (Ptr{Cvoid},), handle)
    end
end

const REFRESH_WRITE_RETRY_LOCK = ReentrantLock()

function execute_refresh_process(
    command,
    stdin_path,
    stdout_path,
    stderr_path;
    affinity_cpu=nothing,
    high_priority=false,
)
    process = open(stdin_path, "r") do input
        open(stdout_path, "w") do output
            open(stderr_path, "w") do errors
                child = run(
                    pipeline(command; stdin=input, stdout=output, stderr=errors);
                    wait=false,
                )
                set_windows_process_controls(
                    child;
                    affinity_cpu=affinity_cpu,
                    high_priority=high_priority,
                )
                wait(child)
                child
            end
        end
    end
    return process.exitcode
end

function run_nsm(
    work_dir,
    pass_number;
    affinity_cpu=nothing,
    high_priority=false,
)
    eq4_path = joinpath(work_dir, "stage.eq4")
    isfile(eq4_path) && rm(eq4_path; force=true)
    stdin_path = joinpath(work_dir, "refresh.stdin")
    # Each option is an individual response at the generated program's menu.
    # Refresh passes need equations only; model writes, displays, assertions,
    # and final updates are unrelated to the EQ4 coefficients.
    write(stdin_path, "nsm\nnwr\nnds\nnas\nnud\nbpr\ncmf\nrefresh.cmf\n")
    stdout_path = joinpath(work_dir, "refresh_$(lpad(pass_number, 3, '0')).stdout.log")
    stderr_path = joinpath(work_dir, "refresh_$(lpad(pass_number, 3, '0')).stderr.log")
    command = Cmd(Cmd([joinpath(work_dir, "GTAPV7.exe")]); dir=work_dir)
    exit_code = 0
    seconds = @elapsed exit_code = execute_refresh_process(
        command,
        stdin_path,
        stdout_path,
        stderr_path;
        affinity_cpu=affinity_cpu,
        high_priority=high_priority,
    )
    if exit_code != 0
        retryable_write_failure = isfile(stdout_path) && occursin(
            "E-Error in write",
            read(stdout_path, String),
        )
        retryable_write_failure || error(
            "GTAP refresh process failed with exit code $exit_code",
        )
        retry_stdout_path = replace(stdout_path, ".stdout.log" => ".retry.stdout.log")
        retry_stderr_path = replace(stderr_path, ".stderr.log" => ".retry.stderr.log")
        retry_seconds = @elapsed lock(REFRESH_WRITE_RETRY_LOCK) do
            isfile(eq4_path) && rm(eq4_path; force=true)
            exit_code = execute_refresh_process(
                command,
                stdin_path,
                retry_stdout_path,
                retry_stderr_path;
                affinity_cpu=affinity_cpu,
                high_priority=high_priority,
            )
        end
        seconds += retry_seconds
        exit_code == 0 || error(
            "GTAP refresh write retry failed with exit code $exit_code",
        )
    end
    isfile(eq4_path) || error("NSM pass $pass_number did not produce $eq4_path")
    return eq4_path, seconds
end

function advance(state::IntegratedState, derivative::IntegratedDerivative, scale)
    data = Dict{String,Vector{Float64}}()
    for header in keys(state.data)
        data[header] = state.data[header] .+ scale .* derivative.data[header]
    end
    return IntegratedState(
        data,
        state.endogenous_log_percent .+ scale .* derivative.endogenous_rate,
    )
end

function advance_log(state::IntegratedState, derivative::IntegratedLogDerivative, scale)
    data = Dict{String,Vector{Float64}}()
    for header in keys(state.data)
        values = state.data[header]
        rates = derivative.data[header]
        advanced = similar(values)
        @inbounds for index in eachindex(values)
            advanced[index] = values[index] > 0.0 ?
                values[index] * exp(scale * rates[index]) :
                values[index] + scale * rates[index]
        end
        data[header] = advanced
    end
    return IntegratedState(
        data,
        state.endogenous_log_percent .+ scale .* derivative.endogenous_rate,
    )
end

function weighted_advance(
    state::IntegratedState,
    derivatives::Vector{IntegratedDerivative},
    weights::Vector{Float64},
    scale::Float64,
)
    length(derivatives) == length(weights) || error("Derivative/weight length mismatch")
    data = Dict{String,Vector{Float64}}()
    for header in keys(state.data)
        values = copy(state.data[header])
        for index in eachindex(weights)
            weight = scale * weights[index]
            iszero(weight) || BLAS.axpy!(weight, derivatives[index].data[header], values)
        end
        data[header] = values
    end
    endogenous = copy(state.endogenous_log_percent)
    for index in eachindex(weights)
        weight = scale * weights[index]
        iszero(weight) || BLAS.axpy!(weight, derivatives[index].endogenous_rate, endogenous)
    end
    return IntegratedState(data, endogenous)
end

function to_log_derivative!(state::IntegratedState, derivative::IntegratedDerivative)
    for header in keys(state.data)
        levels = state.data[header]
        rates = derivative.data[header]
        @inbounds for index in eachindex(levels)
            level = levels[index]
            level > 0.0 && (rates[index] /= level)
        end
    end
    return IntegratedLogDerivative(derivative.data, derivative.endogenous_rate)
end

function weighted_log_advance(
    state::IntegratedState,
    derivatives::Vector{IntegratedLogDerivative},
    weights::Vector{Float64},
    scale::Float64,
)
    length(derivatives) == length(weights) || error("Derivative/weight length mismatch")
    compact = GTAPPardisoGMRES.compact_enabled()
    data = Dict{String,Vector{Float64}}()
    for header in keys(state.data)
        initial = state.data[header]
        increment = zeros(Float64, length(initial))
        for index in eachindex(weights)
            weight = scale * weights[index]
            iszero(weight) || BLAS.axpy!(weight, derivatives[index].data[header], increment)
        end
        # Each increment has its last use at its own position in the output.
        values = compact ? increment : similar(initial)
        @inbounds for index in eachindex(initial)
            values[index] = initial[index] > 0.0 ?
                initial[index] * exp(increment[index]) :
                initial[index] + increment[index]
        end
        data[header] = values
    end
    endogenous = copy(state.endogenous_log_percent)
    for index in eachindex(weights)
        weight = scale * weights[index]
        iszero(weight) || BLAS.axpy!(weight, derivatives[index].endogenous_rate, endogenous)
    end
    return IntegratedState(data, endogenous)
end

function smooth_endpoint(current, previous, derivative, step)
    data = Dict{String,Vector{Float64}}()
    for header in keys(current.data)
        data[header] = 0.5 .* (
            current.data[header] .+ previous.data[header] .+ step .* derivative.data[header]
        )
    end
    return IntegratedState(
        data,
        0.5 .* (
            current.endogenous_log_percent .+ previous.endogenous_log_percent .+
            step .* derivative.endogenous_rate
        ),
    )
end

function smooth_endpoint_log(current, previous, derivative, step)
    data = Dict{String,Vector{Float64}}()
    for header in keys(current.data)
        current_values = current.data[header]
        previous_values = previous.data[header]
        rates = derivative.data[header]
        values = similar(current_values)
        @inbounds for index in eachindex(current_values)
            values[index] = current_values[index] > 0.0 && previous_values[index] > 0.0 ?
                sqrt(current_values[index] * previous_values[index]) * exp(0.5 * step * rates[index]) :
                0.5 * (current_values[index] + previous_values[index] + step * rates[index])
        end
        data[header] = values
    end
    return IntegratedState(
        data,
        0.5 .* (
            current.endogenous_log_percent .+ previous.endogenous_log_percent .+
            step .* derivative.endogenous_rate
        ),
    )
end

function extrapolate(fine, coarse, denominator)
    data = Dict{String,Vector{Float64}}()
    for header in keys(fine.data)
        data[header] = fine.data[header] .+
            (fine.data[header] .- coarse.data[header]) ./ denominator
    end
    return IntegratedState(
        data,
        fine.endogenous_log_percent .+
            (fine.endogenous_log_percent .- coarse.endogenous_log_percent) ./ denominator,
    )
end

function extrapolate_log(fine, coarse, denominator)
    data = Dict{String,Vector{Float64}}()
    for header in keys(fine.data)
        fine_values = fine.data[header]
        coarse_values = coarse.data[header]
        values = similar(fine_values)
        @inbounds for index in eachindex(fine_values)
            values[index] = fine_values[index] > 0.0 && coarse_values[index] > 0.0 ?
                fine_values[index] * exp(log(fine_values[index] / coarse_values[index]) / denominator) :
                fine_values[index] + (fine_values[index] - coarse_values[index]) / denominator
        end
        data[header] = values
    end
    return IntegratedState(
        data,
        fine.endogenous_log_percent .+
            (fine.endogenous_log_percent .- coarse.endogenous_log_percent) ./ denominator,
    )
end

function extrapolate_derivative(fine, coarse, denominator)
    typeof(fine) == typeof(coarse) || error("Derivative coordinate mismatch during extrapolation")
    data = Dict{String,Vector{Float64}}()
    for header in keys(fine.data)
        data[header] = fine.data[header] .+
            (fine.data[header] .- coarse.data[header]) ./ denominator
    end
    return typeof(fine)(
        data,
        fine.endogenous_rate .+
            (fine.endogenous_rate .- coarse.endogenous_rate) ./ denominator,
    )
end

function combine_derivatives(derivatives, coefficients)
    length(derivatives) == length(coefficients) || error("Derivative coefficient mismatch")
    isempty(derivatives) && error("At least one derivative is required")
    derivative_type = typeof(first(derivatives))
    all(derivative -> typeof(derivative) == derivative_type, derivatives) || error(
        "Derivative coordinate mismatch during combination",
    )
    data = Dict{String,Vector{Float64}}()
    for header in keys(first(derivatives).data)
        values = zeros(Float64, length(first(derivatives).data[header]))
        for (derivative, coefficient) in zip(derivatives, coefficients)
            @views @. values = values + coefficient * derivative.data[header]
        end
        data[header] = values
    end
    rates = zeros(Float64, length(first(derivatives).endogenous_rate))
    for (derivative, coefficient) in zip(derivatives, coefficients)
        @. rates = rates + coefficient * derivative.endogenous_rate
    end
    return derivative_type(data, rates)
end

function predict_endpoint_derivative(recent_derivatives, method)
    coefficients, offsets = if method == 1
        (Float64[-1.0, 2.0], Int[-1, 0])
    elseif method == 2
        (Float64[1.0, -3.0, 3.0], Int[-2, -1, 0])
    elseif method == 3
        (Float64[-1.0, 4.0, -6.0, 4.0], Int[-3, -2, -1, 0])
    elseif method == 4
        (Float64[1.0, -5.0, 10.0, -10.0, 5.0], Int[-4, -3, -2, -1, 0])
    elseif method == :even_linear
        (Float64[-1.0, 2.0], Int[-3, -1])
    elseif method == :odd_quadratic
        (Float64[3 / 8, -5 / 4, 15 / 8], Int[-4, -2, 0])
    else
        error("Unsupported endpoint derivative prediction method $method")
    end
    length(recent_derivatives) >= 1 - minimum(offsets) || error(
        "Insufficient modified-midpoint stages for endpoint derivative prediction",
    )
    selected = [recent_derivatives[end + offset] for offset in offsets]
    return combine_derivatives(selected, coefficients)
end

function penultimate_prediction_order(mode)
    mode in ("linear", "linear-corrected") && return 1
    mode in ("quadratic", "quadratic-corrected") && return 2
    mode == "none" && return 0
    error("Unsupported Gragg penultimate predictor $mode")
end

function correct_penultimate_derivative(recent_derivatives, endpoint_derivative, order)
    if order == 1
        length(recent_derivatives) >= 1 || error(
            "Linear penultimate correction requires the preceding derivative",
        )
        return combine_derivatives(
            [recent_derivatives[end], endpoint_derivative],
            [0.5, 0.5],
        )
    elseif order == 2
        length(recent_derivatives) >= 2 || error(
            "Quadratic penultimate correction requires two preceding derivatives",
        )
        return combine_derivatives(
            [recent_derivatives[end - 1], recent_derivatives[end], endpoint_derivative],
            [-1 / 3, 1.0, 1 / 3],
        )
    end
    error("Unsupported penultimate derivative correction order $order")
end

function corrected_finest_endpoint_derivative(
    donor_trajectory,
    fine_trajectory,
    predictor;
    correction_power=nothing,
)
    donor_direct = donor_trajectory.endpoint_derivative
    donor_direct === nothing && error("Donor endpoint derivative is missing")
    fine_prediction = predict_endpoint_derivative(fine_trajectory.recent_derivatives, predictor)
    correction_power === nothing && return fine_prediction
    donor_prediction = predict_endpoint_derivative(donor_trajectory.recent_derivatives, predictor)
    correction_scale = (fine_trajectory.step / donor_trajectory.step)^correction_power
    return combine_derivatives(
        [fine_prediction, donor_direct, donor_prediction],
        [1.0, correction_scale, -correction_scale],
    )
end

function corrected_middle_endpoint_derivative(
    middle_trajectory,
    fine_trajectory,
    predictor;
    correction_power=nothing,
)
    fine_direct = fine_trajectory.endpoint_derivative
    fine_direct === nothing && error("Fine endpoint derivative is missing")
    middle_prediction = predict_endpoint_derivative(
        middle_trajectory.recent_derivatives,
        predictor,
    )
    correction_power === nothing && return middle_prediction
    fine_prediction = predict_endpoint_derivative(fine_trajectory.recent_derivatives, predictor)
    correction_scale = (middle_trajectory.step / fine_trajectory.step)^correction_power
    return combine_derivatives(
        [middle_prediction, fine_direct, fine_prediction],
        [1.0, correction_scale, -correction_scale],
    )
end

function finest_endpoint_prediction_config(mode)
    mode == "predict-finest-linear" && return (predictor=1, history=2, correction_power=nothing)
    mode == "predict-finest-quadratic" && return (predictor=2, history=3, correction_power=nothing)
    mode == "predict-finest-quadratic-h2" && return (predictor=2, history=3, correction_power=2)
    mode == "predict-finest-quadratic-h3" && return (predictor=2, history=3, correction_power=3)
    mode == "predict-finest-quadratic-anchor" && return (predictor=2, history=3, correction_power=0)
    mode == "predict-finest-cubic" && return (predictor=3, history=4, correction_power=nothing)
    mode == "predict-finest-quartic" && return (predictor=4, history=5, correction_power=nothing)
    mode == "predict-finest-even-linear" && return (
        predictor=:even_linear,
        history=4,
        correction_power=nothing,
    )
    mode == "predict-finest-odd-quadratic" && return (
        predictor=:odd_quadratic,
        history=5,
        correction_power=nothing,
    )
    return nothing
end


function middle_endpoint_prediction_config(mode)
    mode == "predict-middle-quadratic" && return (
        predictor=2,
        history=3,
        correction_power=nothing,
    )
    mode == "predict-middle-quadratic-h2" && return (
        predictor=2,
        history=3,
        correction_power=2,
    )
    mode == "predict-middle-quadratic-h3" && return (
        predictor=2,
        history=3,
        correction_power=3,
    )
    mode == "predict-middle-quadratic-anchor" && return (
        predictor=2,
        history=3,
        correction_power=0,
    )
    return nothing
end

function gragg_extrapolation_denominator(
    fine_steps,
    coarse_steps,
    column;
    mode="legacy",
)
    mode in ("legacy", "polynomial") || error("Unsupported Gragg extrapolation mode $mode")
    ratio = fine_steps / coarse_steps
    return mode == "legacy" ? ratio^(2 * (column - 1)) - 1.0 : ratio^2 - 1.0
end

function endpoint_derivative_reconstruction_correction(
    coarse_steps,
    donor_steps,
    fine_steps;
    order=2,
)
    order > 0 || error("Endpoint derivative reconstruction order must be positive")
    0 < coarse_steps < donor_steps < fine_steps || error(
        "Endpoint derivative reconstruction requires increasing positive step counts",
    )
    coarse_inverse = Float64(coarse_steps)^(-order)
    donor_inverse = Float64(donor_steps)^(-order)
    fine_inverse = Float64(fine_steps)^(-order)
    return (coarse_inverse - donor_inverse) / (donor_inverse - fine_inverse)
end

# (welfare decomposition) The rates of the decomposition's recovered variables ride behind the unknowns of the
# system (gtap_welfare_decomposition.jl).  The measures that decide how many sweeps an interval takes, and those
# a run reports, look at the unknowns only, so that a run with the decomposition takes the steps and gives the
# figures of a run without it.  Zero: the whole vector.
const MEASURED_SOLUTION = Ref(0)
function measured(vector)
    count = MEASURED_SOLUTION[]
    return 0 < count < length(vector) ? view(vector, 1:count) : vector
end

function state_gap(first, second)
    count = 0
    absolute_sum = 0.0
    squared_sum = 0.0
    maximum_gap = 0.0
    maximum_header = ""
    maximum_component = 0
    for header in keys(first.data)
        left = first.data[header]
        right = second.data[header]
        for index in eachindex(left)
            gap = abs(left[index] - right[index])
            count += 1
            absolute_sum += gap
            squared_sum += gap * gap
            if gap > maximum_gap
                maximum_gap = gap
                maximum_header = header
                maximum_component = index
            end
        end
    end
    solution_gap = maximum(abs.(measured(first.endogenous_log_percent) .- measured(second.endogenous_log_percent)))
    return (
        cells=count,
        mean_absolute=absolute_sum / count,
        root_mean_squared=sqrt(squared_sum / count),
        maximum=maximum_gap,
        maximum_header=maximum_header,
        maximum_component=maximum_component,
        maximum_solution_log_percent=solution_gap,
    )
end

function embedded_state_gap(first, second)
    count = 0
    absolute_sum = 0.0
    squared_sum = 0.0
    scaled_squared_sum = 0.0
    maximum_gap = 0.0
    maximum_scaled_gap = 0.0
    maximum_header = ""
    maximum_component = 0
    maximum_scaled_header = ""
    maximum_scaled_component = 0
    for header in keys(first.data)
        left = first.data[header]
        right = second.data[header]
        for index in eachindex(left)
            gap = abs(left[index] - right[index])
            scaled_gap = gap / max(abs(left[index]), abs(right[index]), 1.0)
            count += 1
            absolute_sum += gap
            squared_sum += gap * gap
            scaled_squared_sum += scaled_gap * scaled_gap
            if gap > maximum_gap
                maximum_gap = gap
                maximum_header = header
                maximum_component = index
            end
            if scaled_gap > maximum_scaled_gap
                maximum_scaled_gap = scaled_gap
                maximum_scaled_header = header
                maximum_scaled_component = index
            end
        end
    end
    first_solution = measured(first.endogenous_log_percent)
    second_solution = measured(second.endogenous_log_percent)
    solution_difference = first_solution .- second_solution
    solution_maximum, solution_maximum_component = findmax(abs.(solution_difference))
    solution_scaled_difference = abs.(solution_difference) ./ max.(
        abs.(first_solution),
        abs.(second_solution),
        1.0,
    )
    solution_maximum_scaled, solution_maximum_scaled_component = findmax(
        solution_scaled_difference,
    )
    return (
        cells=count,
        mean_absolute=absolute_sum / count,
        root_mean_squared=sqrt(squared_sum / count),
        root_mean_squared_scaled=sqrt(scaled_squared_sum / count),
        maximum=maximum_gap,
        maximum_header=maximum_header,
        maximum_component=maximum_component,
        maximum_scaled=maximum_scaled_gap,
        maximum_scaled_header=maximum_scaled_header,
        maximum_scaled_component=maximum_scaled_component,
        solution_root_mean_squared=sqrt(sum(abs2, solution_difference) / length(solution_difference)),
        solution_maximum=solution_maximum,
        solution_maximum_component=solution_maximum_component,
        solution_root_mean_squared_scaled=sqrt(
            sum(abs2, solution_scaled_difference) / length(solution_scaled_difference),
        ),
        solution_maximum_scaled=solution_maximum_scaled,
        solution_maximum_scaled_component=solution_maximum_scaled_component,
    )
end

function state_isfinite(state)
    for (header, values) in state.data
        all(isfinite, values) || return false
    end
    return all(isfinite, state.endogenous_log_percent)
end

function validate_state(state)
    for (header, values) in state.data
        all(isfinite, values) || error("Non-finite extrapolated data in $header")
    end
    all(isfinite, state.endogenous_log_percent) || error("Non-finite integrated solution")
end

function modified_midpoint(
    initial,
    lambda_start,
    interval,
    steps,
    initial_derivative,
    evaluate,
    interval_index;
    state_coordinate="level",
    evaluate_endpoint=true,
    prediction_history=0,
    penultimate_predictor="none",
)
    state_coordinate in ("level", "log") || error("Unsupported state coordinate $state_coordinate")
    predictor_order = penultimate_prediction_order(penultimate_predictor)
    state_coordinate == "level" || predictor_order == 0 || error(
        "Penultimate derivative prediction currently requires level state coordinates",
    )
    predictor_order == 0 || evaluate_endpoint || error(
        "Penultimate derivative prediction requires a direct endpoint evaluation",
    )
    required_history = predictor_order == 0 ? 0 : predictor_order + 1
    prediction_history >= required_history || error(
        "Penultimate derivative prediction requires history=$required_history",
    )
    step = interval / steps
    previous = initial
    current = state_coordinate == "log" ?
        advance_log(initial, initial_derivative, step) :
        advance(initial, initial_derivative, step)
    recent_derivatives = state_coordinate == "log" ? IntegratedLogDerivative[] : IntegratedDerivative[]
    penultimate_anchor = nothing
    penultimate_exact_history = nothing
    for midpoint in 1:(steps - 1)
        predict_penultimate = predictor_order > 0 && midpoint == steps - 1
        derivative = if predict_penultimate
            penultimate_anchor = previous
            penultimate_exact_history = copy(recent_derivatives)
            predict_endpoint_derivative(recent_derivatives, predictor_order)
        else
            evaluate(
                current.data,
                lambda_start + midpoint * step,
                interval_index,
                steps,
                midpoint,
            )
        end
        if state_coordinate == "log"
            derivative = to_log_derivative!(current, derivative)
            following = advance_log(previous, derivative, 2.0 * step)
        else
            following = advance(previous, derivative, 2.0 * step)
        end
        if prediction_history > 0
            push!(recent_derivatives, derivative)
            length(recent_derivatives) > prediction_history && popfirst!(recent_derivatives)
        end
        previous = current
        current = following
    end
    converted_endpoint_derivative = nothing
    if evaluate_endpoint
        endpoint_derivative = evaluate(
            current.data,
            lambda_start + interval,
            interval_index,
            steps,
            steps,
        )
        converted_endpoint_derivative = state_coordinate == "log" ?
            to_log_derivative!(current, endpoint_derivative) : endpoint_derivative
        if endswith(penultimate_predictor, "-corrected")
            penultimate_anchor === nothing && error("Penultimate correction anchor is missing")
            corrected_derivative = correct_penultimate_derivative(
                penultimate_exact_history,
                converted_endpoint_derivative,
                predictor_order,
            )
            current = advance(penultimate_anchor, corrected_derivative, 2.0 * step)
        end
    end
    return ModifiedMidpointTrajectory(
        previous,
        current,
        Float64(step),
        converted_endpoint_derivative,
        recent_derivatives,
    )
end

function smooth_modified_midpoint(trajectory, endpoint_derivative; state_coordinate="level")
    return state_coordinate == "log" ?
        smooth_endpoint_log(
            trajectory.current,
            trajectory.previous,
            endpoint_derivative,
            trajectory.step,
        ) :
        smooth_endpoint(
            trajectory.current,
            trajectory.previous,
            endpoint_derivative,
            trajectory.step,
        )
end

function gragg_interval(
    initial,
    lambda_start,
    interval,
    step_counts,
    evaluate,
    interval_index;
    initial_system=nothing,
    initial_derivative_override=nothing,
    trajectory_lanes=String[],
    trajectory_scheduling="eager",
    state_coordinate="level",
    extrapolation_mode="legacy",
    endpoint_evaluations="all",
    penultimate_predictor="none",
)
    state_coordinate in ("level", "log") || error("Unsupported state coordinate $state_coordinate")
    trajectory_scheduling in ("eager", "balanced") || error(
        "Unsupported trajectory scheduling mode $trajectory_scheduling",
    )
    extrapolation_mode in ("legacy", "polynomial") || error(
        "Unsupported Gragg extrapolation mode $extrapolation_mode",
    )
    endpoint_evaluations in (
        "all",
        "two-finest",
        "two-finest-order1",
        "two-finest-order2",
        "finest",
        "predict-finest-linear",
        "predict-finest-quadratic",
        "predict-finest-quadratic-h2",
        "predict-finest-quadratic-h3",
        "predict-finest-quadratic-anchor",
        "predict-finest-cubic",
        "predict-finest-quartic",
        "predict-finest-even-linear",
        "predict-finest-odd-quadratic",
        "predict-middle-quadratic",
        "predict-middle-quadratic-h2",
        "predict-middle-quadratic-h3",
        "predict-middle-quadratic-anchor",
    ) || error(
        "Unsupported Gragg endpoint evaluation mode $endpoint_evaluations",
    )
    penultimate_prediction_order(penultimate_predictor)
    initial_derivative = if initial_derivative_override === nothing
        derivative = evaluate(
            initial.data,
            lambda_start,
            interval_index,
            0,
            0;
            system_override=initial_system,
        )
        state_coordinate == "log" ? to_log_derivative!(initial, derivative) : derivative
    else
        initial_derivative_override
    end
    expected_derivative = state_coordinate == "log" ? IntegratedLogDerivative : IntegratedDerivative
    initial_derivative isa expected_derivative || error(
        "Initial derivative does not match $state_coordinate state coordinates",
    )
    table = Vector{Vector{IntegratedState}}()
    raw = Vector{IntegratedState}(undef, length(step_counts))
    trajectories = Vector{ModifiedMidpointTrajectory}(undef, length(step_counts))
    raw_derivatives = state_coordinate == "log" ?
        Vector{IntegratedLogDerivative}(undef, length(step_counts)) :
        Vector{IntegratedDerivative}(undef, length(step_counts))
    prediction_config = finest_endpoint_prediction_config(endpoint_evaluations)
    middle_prediction_config = middle_endpoint_prediction_config(endpoint_evaluations)
    has_endpoint_prediction = prediction_config !== nothing || middle_prediction_config !== nothing
    prediction_config === nothing || penultimate_predictor == "none" || error(
        "Penultimate prediction cannot be combined with a predicted finest endpoint",
    )
    !has_endpoint_prediction || length(step_counts) >= 3 || error(
        "Endpoint prediction requires at least three Gragg trajectories",
    )
    prediction_history = prediction_config !== nothing ? prediction_config.history :
        (middle_prediction_config !== nothing ? middle_prediction_config.history : 0)
    uses_two_finest = startswith(endpoint_evaluations, "two-finest")
    endpoint_start_row = endpoint_evaluations == "all" ? 1 :
        (uses_two_finest ? max(1, length(step_counts) - 1) : length(step_counts))
    if isempty(trajectory_lanes)
        for (row_index, steps) in enumerate(step_counts)
            trajectories[row_index] = modified_midpoint(
                initial,
                lambda_start,
                interval,
                steps,
                initial_derivative,
                evaluate,
                interval_index,
                state_coordinate=state_coordinate,
                evaluate_endpoint=!has_endpoint_prediction ? row_index >= endpoint_start_row :
                    (prediction_config !== nothing ?
                        row_index == length(step_counts) - 1 : row_index == length(step_counts)),
                prediction_history=max(
                    prediction_history,
                    row_index == length(step_counts) && penultimate_predictor != "none" ? 3 : 0,
                ),
                penultimate_predictor=row_index == length(step_counts) ?
                    penultimate_predictor : "none",
            )
        end
    else
        active_lanes = trajectory_lanes[1:min(length(trajectory_lanes), length(step_counts))]
        job_order = sortperm(step_counts; rev=true)
        balanced_start = trajectory_scheduling == "balanced" &&
            length(active_lanes) >= length(step_counts)
        lead_row = first(job_order)
        lead_steps = step_counts[lead_row]
        lead_progress = Threads.Atomic{Int}(0)
        next_job = Ref(1)
        job_lock = ReentrantLock()
        tasks = map(active_lanes) do lane
            Threads.@spawn begin
                while true
                    row_index = lock(job_lock) do
                        next_job[] > length(job_order) && return nothing
                        selected = job_order[next_job[]]
                        next_job[] += 1
                        selected
                    end
                    row_index === nothing && break
                    steps = step_counts[row_index]
                    start_after = balanced_start ? lead_steps - steps : 0
                    while lead_progress[] < start_after
                        sleep(0.01)
                    end
                    lane_evaluate = function (
                        state,
                        lambda,
                        worker_interval,
                        trajectory_steps,
                        trajectory_eval,
                    )
                        derivative = evaluate(
                            state,
                            lambda,
                            worker_interval,
                            trajectory_steps,
                            trajectory_eval;
                            lane_dir=lane,
                        )
                        row_index == lead_row && Threads.atomic_add!(lead_progress, 1)
                        return derivative
                    end
                    try
                        trajectories[row_index] = modified_midpoint(
                            initial,
                            lambda_start,
                            interval,
                            steps,
                            initial_derivative,
                            lane_evaluate,
                            interval_index,
                            state_coordinate=state_coordinate,
                            evaluate_endpoint=!has_endpoint_prediction ? row_index >= endpoint_start_row :
                                (prediction_config !== nothing ?
                                    row_index == length(step_counts) - 1 :
                                    row_index == length(step_counts)),
                            prediction_history=max(
                                prediction_history,
                                row_index == length(step_counts) &&
                                    penultimate_predictor != "none" ? 3 : 0,
                            ),
                            penultimate_predictor=row_index == length(step_counts) ?
                                penultimate_predictor : "none",
                        )
                    catch exception
                        print(stdout, "gragg trajectory failed: row=$row_index steps=$steps error=")
                        showerror(stdout, exception, catch_backtrace())
                        println(stdout)
                        flush(stdout)
                        row_index == lead_row && (lead_progress[] = typemax(Int))
                        rethrow()
                    end
                end
            end
        end
        for task in tasks
            fetch(task)
        end
    end
    predicted_finest_derivative = prediction_config === nothing ? nothing :
        corrected_finest_endpoint_derivative(
            trajectories[end - 1],
            trajectories[end],
            prediction_config.predictor;
            correction_power=prediction_config.correction_power,
        )
    predicted_middle_derivative = middle_prediction_config === nothing ? nothing :
        corrected_middle_endpoint_derivative(
            trajectories[end - 1],
            trajectories[end],
            middle_prediction_config.predictor;
            correction_power=middle_prediction_config.correction_power,
        )
    for row_index in eachindex(step_counts)
        donor_row = has_endpoint_prediction ? max(row_index, length(step_counts) - 1) :
            max(row_index, endpoint_start_row)
        endpoint_derivative = if prediction_config !== nothing && row_index == length(step_counts)
            predicted_finest_derivative
        elseif middle_prediction_config !== nothing && row_index <= length(step_counts) - 1
            predicted_middle_derivative
        else
            trajectories[donor_row].endpoint_derivative
        end
        if row_index < endpoint_start_row && endpoint_evaluations in (
            "two-finest-order1",
            "two-finest-order2",
        )
            fine_derivative = trajectories[end].endpoint_derivative
            fine_derivative === nothing && error("Finest Gragg endpoint derivative is missing")
            order = endpoint_evaluations == "two-finest-order1" ? 1 : 2
            correction = endpoint_derivative_reconstruction_correction(
                step_counts[row_index],
                step_counts[endpoint_start_row],
                step_counts[end];
                order=order,
            )
            endpoint_derivative = extrapolate_derivative(
                endpoint_derivative,
                fine_derivative,
                inv(correction),
            )
        elseif has_endpoint_prediction && row_index < length(step_counts) - 1
            fine_endpoint_derivative = prediction_config !== nothing ?
                predicted_finest_derivative : trajectories[end].endpoint_derivative
            correction = endpoint_derivative_reconstruction_correction(
                step_counts[row_index],
                step_counts[end - 1],
                step_counts[end];
                order=2,
            )
            endpoint_derivative = extrapolate_derivative(
                endpoint_derivative,
                fine_endpoint_derivative,
                inv(correction),
            )
        end
        endpoint_derivative === nothing && error(
            "No endpoint derivative is available for Gragg trajectory row $row_index",
        )
        raw_derivatives[row_index] = endpoint_derivative
        raw[row_index] = smooth_modified_midpoint(
            trajectories[row_index],
            endpoint_derivative;
            state_coordinate=state_coordinate,
        )
    end
    derivative_table = state_coordinate == "log" ?
        Vector{Vector{IntegratedLogDerivative}}() :
        Vector{Vector{IntegratedDerivative}}()
    for (row_index, steps) in enumerate(step_counts)
        estimate = raw[row_index]
        row = IntegratedState[estimate]
        derivative_row = [raw_derivatives[row_index]]
        for column in 2:row_index
            coarse = table[row_index - 1][column - 1]
            coarse_derivative = derivative_table[row_index - 1][column - 1]
            denominator = gragg_extrapolation_denominator(
                steps,
                step_counts[row_index - column + 1],
                column;
                mode=extrapolation_mode,
            )
            push!(
                row,
                state_coordinate == "log" ?
                    extrapolate_log(row[column - 1], coarse, denominator) :
                    extrapolate(row[column - 1], coarse, denominator),
            )
            push!(
                derivative_row,
                extrapolate_derivative(
                    derivative_row[column - 1],
                    coarse_derivative,
                    denominator,
                ),
            )
        end
        push!(table, row)
        push!(derivative_table, derivative_row)
    end
    endpoint = table[end][end]
    validate_state(endpoint)
    return endpoint, raw, table, derivative_table[end][end]
end

function dopri54_tableau()
    return (
        c=Float64[0.0, 1 / 5, 3 / 10, 4 / 5, 8 / 9, 1.0, 1.0],
        a=Vector{Float64}[
            Float64[],
            Float64[1 / 5],
            Float64[3 / 40, 9 / 40],
            Float64[44 / 45, -56 / 15, 32 / 9],
            Float64[19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729],
            Float64[9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656],
            Float64[35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84],
        ],
        fifth=Float64[35 / 384, 0.0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84, 0.0],
        fourth=Float64[5179 / 57600, 0.0, 7571 / 16695, 393 / 640, -92097 / 339200, 187 / 2100, 1 / 40],
    )
end

function dopri54_step(
    initial,
    lambda_start,
    interval,
    evaluate,
    step_index;
    initial_derivative=nothing,
    initial_system=nothing,
)
    tableau = dopri54_tableau()
    derivatives = IntegratedDerivative[]
    first_derivative = initial_derivative
    if first_derivative === nothing
        first_derivative = evaluate(
            initial.data,
            lambda_start,
            step_index,
            7,
            1;
            system_override=initial_system,
        )
    end
    push!(derivatives, first_derivative)

    fifth = nothing
    for stage in 2:7
        stage_state = weighted_advance(
            initial,
            derivatives,
            tableau.a[stage],
            Float64(interval),
        )
        validate_state(stage_state)
        derivative = evaluate(
            stage_state.data,
            lambda_start + tableau.c[stage] * interval,
            step_index,
            7,
            stage,
        )
        push!(derivatives, derivative)
        stage == 7 && (fifth = stage_state)
    end
    fifth === nothing && error("Dormand-Prince fifth-order endpoint was not constructed")
    fourth = weighted_advance(initial, derivatives, tableau.fourth, Float64(interval))
    validate_state(fifth)
    validate_state(fourth)
    return fifth, fourth, derivatives[end], embedded_state_gap(fifth, fourth)
end

# Hairer's DOP853 8(5,3) coefficients, as distributed in SciPy's
# scipy.integrate._ivp.dop853_coefficients module.
const DOP853_C = Float64[
    0.0,
    0.0526001519587677318785587544488,
    0.0789002279381515978178381316732,
    0.118350341907227396726757197510,
    0.281649658092772603273242802490,
    1 / 3,
    0.25,
    4 / 13,
    0.651282051282051282051282051282,
    0.6,
    6 / 7,
    1.0,
]

const DOP853_A = Vector{Float64}[
    Float64[],
    Float64[0.0526001519587677318785587544488],
    Float64[0.0197250569845378994544595329183, 0.059175170953613698363685987549],
    Float64[0.0295875854768068491816892993775, 0.0, 0.0887627564304205475450678981324],
    Float64[0.241365134159266685502369798665, 0.0, -0.884549479328286085344864962717, 0.924834003261792003115737966543],
    Float64[0.037037037037037037037037037037, 0.0, 0.0, 0.170828608729473871279604482173, 0.125467687566822425016691814123],
    Float64[0.037109375, 0.0, 0.0, 0.170252211019544039314978060272, 0.0602165389804559606850219397283, -0.017578125],
    Float64[0.0370920001185047927108779319836, 0.0, 0.0, 0.170383925712239993810214054705, 0.107262030446373284651809199168, -0.0153194377486244017527936158236, 0.00827378916381402288758473766002],
    Float64[0.624110958716075717114429577812, 0.0, 0.0, -3.36089262944694129406857109825, -0.868219346841726006818189891453, 27.592099699441603247288949897, 20.1540675504778934086186788979, -43.4898841810699588477366255144],
    Float64[0.477662536438264365890433908527, 0.0, 0.0, -2.48811461997166764192642586468, -0.590290826836842996371446475743, 21.2300514481811942347288949897, 15.2792336328824635832596922938, -33.2882109689848629194453265587, -0.0203312017085086258322928529],
    Float64[-0.93714243008598732571704021658, 0.0, 0.0, 5.18637242884406370830023853209, 1.09143734899672957818500254654, -8.14978701074692612513997267357, -18.520065659996951961766979301, 22.7394870993505042818970056734, 2.49360555267965238987089396762, -3.0467644718982195003823669022],
    Float64[2.27331014751653820792359768449, 0.0, 0.0, -10.5344954667372501984066689879, -2.00087205822486249909675718444, -17.9589318631187961972765950534, 27.9488845294199600508499808837, -2.85899827713502369474065508674, -8.87285693353062954433549289258, 12.3605671753043030648708594266, 0.643392746015763530355970484046],
]

const DOP853_B = Float64[
    0.0542937341165687622380535766363,
    0.0,
    0.0,
    0.0,
    0.0,
    4.45031289275240888144113950566,
    1.89151789931450038304281599044,
    -5.8012039600105847814672114227,
    0.31116436695781989440891606237,
    -0.152160949662516078556178806805,
    0.201365400804030348374776537501,
    0.0447106157277725905176885569043,
]

const DOP853_E3 = Float64[
    DOP853_B[1] - 0.244094488188976377952755905512,
    DOP853_B[2],
    DOP853_B[3],
    DOP853_B[4],
    DOP853_B[5],
    DOP853_B[6],
    DOP853_B[7],
    DOP853_B[8],
    DOP853_B[9] - 0.733846688281611857341361741547,
    DOP853_B[10],
    DOP853_B[11],
    DOP853_B[12] - 0.0220588235294117647058823529412,
]

const DOP853_E5 = Float64[
    0.01312004499419488073250102996,
    0.0,
    0.0,
    0.0,
    0.0,
    -1.22515644637620444072056955253,
    -0.4957589496572501915214079952,
    1.66437718245498653696153041415,
    -0.350328848749973681688648729,
    0.3341791187130174790297318841,
    0.0819232064851157124657074995213,
    -0.02235530786388629525884427845,
]

function dop853_error_gap(endpoint, derivatives, interval; state_coordinate="level")
    length(derivatives) == 12 || error("DOP853 requires 12 stage derivatives")
    count = 0
    absolute_sum = 0.0
    squared_sum = 0.0
    scaled_squared_sum = 0.0
    maximum_gap = 0.0
    maximum_scaled_gap = 0.0
    maximum_header = ""
    maximum_component = 0
    maximum_scaled_header = ""
    maximum_scaled_component = 0
    for header in keys(endpoint.data)
        fifth_error = zeros(Float64, length(endpoint.data[header]))
        third_error = similar(fifth_error)
        fill!(third_error, 0.0)
        for stage in eachindex(derivatives)
            iszero(DOP853_E5[stage]) || BLAS.axpy!(DOP853_E5[stage], derivatives[stage].data[header], fifth_error)
            iszero(DOP853_E3[stage]) || BLAS.axpy!(DOP853_E3[stage], derivatives[stage].data[header], third_error)
        end
        values = endpoint.data[header]
        for index in eachindex(values)
            denominator = hypot(abs(fifth_error[index]), 0.1 * abs(third_error[index]))
            correction = iszero(denominator) ? 0.0 : abs(fifth_error[index]) / denominator
            coordinate_gap = abs(interval * fifth_error[index] * correction)
            gap = state_coordinate == "log" && values[index] > 0.0 ?
                values[index] * abs(expm1(coordinate_gap)) :
                coordinate_gap
            scaled_gap = gap / max(abs(values[index]), 1.0)
            count += 1
            absolute_sum += gap
            squared_sum += gap * gap
            scaled_squared_sum += scaled_gap * scaled_gap
            if gap > maximum_gap
                maximum_gap = gap
                maximum_header = header
                maximum_component = index
            end
            if scaled_gap > maximum_scaled_gap
                maximum_scaled_gap = scaled_gap
                maximum_scaled_header = header
                maximum_scaled_component = index
            end
        end
    end

    fifth_solution_error = zeros(Float64, length(endpoint.endogenous_log_percent))
    third_solution_error = similar(fifth_solution_error)
    fill!(third_solution_error, 0.0)
    for stage in eachindex(derivatives)
        iszero(DOP853_E5[stage]) || BLAS.axpy!(DOP853_E5[stage], derivatives[stage].endogenous_rate, fifth_solution_error)
        iszero(DOP853_E3[stage]) || BLAS.axpy!(DOP853_E3[stage], derivatives[stage].endogenous_rate, third_solution_error)
    end
    solution_squared_sum = 0.0
    solution_maximum = 0.0
    for index in eachindex(fifth_solution_error)
        denominator = hypot(abs(fifth_solution_error[index]), 0.1 * abs(third_solution_error[index]))
        correction = iszero(denominator) ? 0.0 : abs(fifth_solution_error[index]) / denominator
        gap = abs(interval * fifth_solution_error[index] * correction)
        solution_squared_sum += gap * gap
        solution_maximum = max(solution_maximum, gap)
    end
    return (
        cells=count,
        mean_absolute=absolute_sum / count,
        root_mean_squared=sqrt(squared_sum / count),
        root_mean_squared_scaled=sqrt(scaled_squared_sum / count),
        maximum=maximum_gap,
        maximum_header=maximum_header,
        maximum_component=maximum_component,
        maximum_scaled=maximum_scaled_gap,
        maximum_scaled_header=maximum_scaled_header,
        maximum_scaled_component=maximum_scaled_component,
        solution_root_mean_squared=sqrt(solution_squared_sum / length(fifth_solution_error)),
        solution_maximum=solution_maximum,
    )
end

function dop853_step(
    initial,
    lambda_start,
    interval,
    evaluate,
    step_index;
    initial_system=nothing,
    state_coordinate="level",
)
    state_coordinate in ("level", "log") || error("Unsupported state coordinate $state_coordinate")
    derivatives = state_coordinate == "log" ? IntegratedLogDerivative[] : IntegratedDerivative[]
    first_derivative = evaluate(
        initial.data,
        lambda_start,
        step_index,
        12,
        1;
        system_override=initial_system,
    )
    push!(derivatives, state_coordinate == "log" ?
        to_log_derivative!(initial, first_derivative) : first_derivative)
    for stage in 2:12
        stage_state = state_coordinate == "log" ?
            weighted_log_advance(initial, derivatives, DOP853_A[stage], Float64(interval)) :
            weighted_advance(initial, derivatives, DOP853_A[stage], Float64(interval))
        validate_state(stage_state)
        stage_derivative = evaluate(
            stage_state.data,
            lambda_start + DOP853_C[stage] * interval,
            step_index,
            12,
            stage,
        )
        push!(derivatives, state_coordinate == "log" ?
            to_log_derivative!(stage_state, stage_derivative) : stage_derivative)
    end
    endpoint = state_coordinate == "log" ?
        weighted_log_advance(initial, derivatives, DOP853_B, Float64(interval)) :
        weighted_advance(initial, derivatives, DOP853_B, Float64(interval))
    validate_state(endpoint)
    return endpoint, dop853_error_gap(
        endpoint,
        derivatives,
        Float64(interval);
        state_coordinate=state_coordinate,
    )
end

function embedded_rk_error_gap(
    endpoint,
    derivatives,
    error_weights,
    interval;
    state_coordinate="level",
)
    length(derivatives) == length(error_weights) || error("Embedded RK derivative count mismatch")
    count = 0
    absolute_sum = 0.0
    squared_sum = 0.0
    scaled_squared_sum = 0.0
    maximum_gap = 0.0
    maximum_scaled_gap = 0.0
    maximum_header = ""
    maximum_component = 0
    maximum_scaled_header = ""
    maximum_scaled_component = 0
    for header in keys(endpoint.data)
        coordinate_error = zeros(Float64, length(endpoint.data[header]))
        for stage in eachindex(derivatives)
            weight = error_weights[stage]
            iszero(weight) || BLAS.axpy!(weight, derivatives[stage].data[header], coordinate_error)
        end
        values = endpoint.data[header]
        for index in eachindex(values)
            coordinate_gap = abs(interval * coordinate_error[index])
            gap = state_coordinate == "log" && values[index] > 0.0 ?
                values[index] * abs(expm1(coordinate_gap)) :
                coordinate_gap
            scaled_gap = gap / max(abs(values[index]), 1.0)
            count += 1
            absolute_sum += gap
            squared_sum += gap * gap
            scaled_squared_sum += scaled_gap * scaled_gap
            if gap > maximum_gap
                maximum_gap = gap
                maximum_header = header
                maximum_component = index
            end
            if scaled_gap > maximum_scaled_gap
                maximum_scaled_gap = scaled_gap
                maximum_scaled_header = header
                maximum_scaled_component = index
            end
        end
    end

    solution_error = zeros(Float64, length(endpoint.endogenous_log_percent))
    for stage in eachindex(derivatives)
        weight = error_weights[stage]
        iszero(weight) || BLAS.axpy!(weight, derivatives[stage].endogenous_rate, solution_error)
    end
    solution_error .*= interval
    return (
        cells=count,
        mean_absolute=absolute_sum / count,
        root_mean_squared=sqrt(squared_sum / count),
        root_mean_squared_scaled=sqrt(scaled_squared_sum / count),
        maximum=maximum_gap,
        maximum_header=maximum_header,
        maximum_component=maximum_component,
        maximum_scaled=maximum_scaled_gap,
        maximum_scaled_header=maximum_scaled_header,
        maximum_scaled_component=maximum_scaled_component,
        solution_root_mean_squared=sqrt(sum(abs2, solution_error) / length(solution_error)),
        solution_maximum=maximum(abs.(solution_error)),
    )
end

function vern9_step(
    initial,
    lambda_start,
    interval,
    evaluate,
    step_index;
    initial_system=nothing,
    state_coordinate="level",
)
    state_coordinate in ("level", "log") || error("Unsupported state coordinate $state_coordinate")
    length(VERN9_C) == 16 || error("Invalid Vern9 stage count")
    length(VERN9_A) == length(VERN9_C) || error("Invalid Vern9 tableau")
    abs(sum(VERN9_B) - 1.0) <= 1e-14 || error("Invalid Vern9 endpoint weights")
    derivatives = state_coordinate == "log" ? IntegratedLogDerivative[] : IntegratedDerivative[]
    first_derivative = evaluate(
        initial.data,
        lambda_start,
        step_index,
        length(VERN9_C),
        1;
        system_override=initial_system,
    )
    push!(derivatives, state_coordinate == "log" ?
        to_log_derivative!(initial, first_derivative) : first_derivative)
    for stage in 2:length(VERN9_C)
        stage_state = state_coordinate == "log" ?
            weighted_log_advance(initial, derivatives, VERN9_A[stage], Float64(interval)) :
            weighted_advance(initial, derivatives, VERN9_A[stage], Float64(interval))
        validate_state(stage_state)
        stage_derivative = evaluate(
            stage_state.data,
            lambda_start + VERN9_C[stage] * interval,
            step_index,
            length(VERN9_C),
            stage,
        )
        push!(derivatives, state_coordinate == "log" ?
            to_log_derivative!(stage_state, stage_derivative) : stage_derivative)
    end
    endpoint = state_coordinate == "log" ?
        weighted_log_advance(initial, derivatives, VERN9_B, Float64(interval)) :
        weighted_advance(initial, derivatives, VERN9_B, Float64(interval))
    validate_state(endpoint)
    return endpoint, embedded_rk_error_gap(
        endpoint,
        derivatives,
        VERN9_E,
        Float64(interval);
        state_coordinate=state_coordinate,
    )
end

function gauss_legendre_tableau(stages::Int)
    stages in 2:8 || error("Gauss-Legendre collocation supports two through eight stages")
    off_diagonal = [index / sqrt(4.0 * index^2 - 1.0) for index in 1:(stages - 1)]
    decomposition = eigen(SymTridiagonal(zeros(Float64, stages), off_diagonal))
    nodes = (decomposition.values .+ 1.0) ./ 2.0

    vandermonde = Matrix{Float64}(undef, stages, stages)
    for row in 1:stages, power in 0:(stages - 1)
        vandermonde[row, power + 1] = nodes[row]^power
    end
    coefficients = vandermonde \ Matrix{Float64}(I, stages, stages)
    a = zeros(Float64, stages, stages)
    b = vec(decomposition.vectors[1, :] .^ 2)
    for basis in 1:stages
        for row in 1:stages
            a[row, basis] = sum(
                coefficients[power + 1, basis] * nodes[row]^(power + 1) / (power + 1)
                for power in 0:(stages - 1)
            )
        end
    end
    for row in 1:stages
        a[row, end] += nodes[row] - sum(@view(a[row, :]))
    end
    return (c=nodes, a=a, b=b)
end

struct GaussDenseOutput{TDerivative}
    interval::Float64
    nodes::Vector{Float64}
    derivatives::Vector{TDerivative}
end

function lagrange_integral_weights(nodes, lower, upper)
    count = length(nodes)
    vandermonde = Matrix{Float64}(undef, count, count)
    for row in 1:count, power in 0:(count - 1)
        vandermonde[row, power + 1] = Float64(nodes[row])^power
    end
    moments = [
        (Float64(upper)^power - Float64(lower)^power) / power
        for power in 1:count
    ]
    return transpose(vandermonde) \ moments
end

function lagrange_interpolation_weights(nodes, target)
    count = length(nodes)
    vandermonde = Matrix{Float64}(undef, count, count)
    for row in 1:count, power in 0:(count - 1)
        vandermonde[row, power + 1] = Float64(nodes[row])^power
    end
    powers = [Float64(target)^power for power in 0:(count - 1)]
    return transpose(vandermonde) \ powers
end

function extrapolated_gauss_stage_states(
    endpoint,
    history::GaussDenseOutput,
    next_interval,
    next_nodes;
    state_coordinate="log",
    method="dense",
)
    ratio = Float64(next_interval) / history.interval
    states = Vector{IntegratedState}(undef, length(next_nodes))
    endpoint_weights = method == "endpoint" ?
        lagrange_interpolation_weights(history.nodes, 1.0) : nothing
    method in ("dense", "endpoint") || error("Unsupported Gauss stage predictor $method")
    for (stage_index, node) in enumerate(next_nodes)
        weights, scale = if method == "endpoint"
            endpoint_weights, Float64(next_interval) * Float64(node)
        else
            target = 1.0 + ratio * Float64(node)
            lagrange_integral_weights(history.nodes, 1.0, target), history.interval
        end
        states[stage_index] = state_coordinate == "log" ?
            weighted_log_advance(endpoint, history.derivatives, weights, scale) :
            weighted_advance(endpoint, history.derivatives, weights, scale)
        validate_state(states[stage_index])
    end
    return states
end

function relaxed_state(
    current::IntegratedState,
    mapped::IntegratedState,
    relaxation::Float64;
    state_coordinate="level",
)
    relaxation == 1.0 && return mapped
    data = Dict{String,Vector{Float64}}()
    for header in keys(current.data)
        old_values = current.data[header]
        new_values = mapped.data[header]
        values = similar(old_values)
        @inbounds for index in eachindex(old_values)
            old_value = old_values[index]
            new_value = new_values[index]
            values[index] = if state_coordinate == "log" && old_value > 0.0 && new_value > 0.0
                old_value * exp(relaxation * log(new_value / old_value))
            else
                old_value + relaxation * (new_value - old_value)
            end
        end
        data[header] = values
    end
    return IntegratedState(
        data,
        current.endogenous_log_percent .+ relaxation .* (
            mapped.endogenous_log_percent .- current.endogenous_log_percent
        ),
    )
end

function normalized_fixed_point_dot(first, second, scale_entry)
    length(first.stage_states) == length(second.stage_states) || error(
        "Anderson residual stage count mismatch",
    )
    data_total = 0.0
    data_count = 0
    extreme_data_total = 0.0
    extreme_data_count = 0
    solution_total = 0.0
    solution_count = 0
    extreme_solution_total = 0.0
    extreme_solution_count = 0
    for stage_index in eachindex(first.stage_states)
        first_current = first.stage_states[stage_index]
        first_mapped = first.mapped_states[stage_index]
        second_current = second.stage_states[stage_index]
        second_mapped = second.mapped_states[stage_index]
        scale_current = scale_entry.stage_states[stage_index]
        scale_mapped = scale_entry.mapped_states[stage_index]
        for header in keys(first_current.data)
            first_old = first_current.data[header]
            first_new = first_mapped.data[header]
            second_old = second_current.data[header]
            second_new = second_mapped.data[header]
            scale_old = scale_current.data[header]
            scale_new = scale_mapped.data[header]
            extreme_scale_residual = -1.0
            extreme_product = 0.0
            @inbounds for index in eachindex(first_old)
                use_log = first_old[index] > 0.0 && first_new[index] > 0.0 &&
                    second_old[index] > 0.0 && second_new[index] > 0.0 &&
                    scale_old[index] > 0.0 && scale_new[index] > 0.0
                denominator = max(abs(scale_new[index]), abs(scale_old[index]), 1.0)
                first_residual = use_log ?
                    log(first_new[index] / first_old[index]) :
                    (first_new[index] - first_old[index]) / denominator
                second_residual = use_log ?
                    log(second_new[index] / second_old[index]) :
                    (second_new[index] - second_old[index]) / denominator
                data_total += first_residual * second_residual
                data_count += 1
                scale_residual = scale_old[index] > 0.0 && scale_new[index] > 0.0 ?
                    log(scale_new[index] / scale_old[index]) :
                    (scale_new[index] - scale_old[index]) / denominator
                if abs(scale_residual) > extreme_scale_residual
                    extreme_scale_residual = abs(scale_residual)
                    extreme_product = first_residual * second_residual
                end
            end
            extreme_data_total += extreme_product
            extreme_data_count += 1
        end
        first_old = first_current.endogenous_log_percent
        first_new = first_mapped.endogenous_log_percent
        second_old = second_current.endogenous_log_percent
        second_new = second_mapped.endogenous_log_percent
        scale_old = scale_current.endogenous_log_percent
        scale_new = scale_mapped.endogenous_log_percent
        extreme_scale_residual = -1.0
        extreme_product = 0.0
        @inbounds for index in eachindex(first_old)
            denominator = max(abs(scale_new[index]), abs(scale_old[index]), 1.0)
            first_residual = (first_new[index] - first_old[index]) /
                denominator
            second_residual = (second_new[index] - second_old[index]) /
                denominator
            solution_total += first_residual * second_residual
            solution_count += 1
            scale_residual = (scale_new[index] - scale_old[index]) / denominator
            if abs(scale_residual) > extreme_scale_residual
                extreme_scale_residual = abs(scale_residual)
                extreme_product = first_residual * second_residual
            end
        end
        extreme_solution_total += extreme_product
        extreme_solution_count += 1
    end
    data_mean = data_count == 0 ? 0.0 : data_total / data_count
    extreme_data_mean = extreme_data_count == 0 ?
        0.0 : extreme_data_total / extreme_data_count
    solution_mean = solution_count == 0 ? 0.0 : solution_total / solution_count
    extreme_solution_mean = extreme_solution_count == 0 ?
        0.0 : extreme_solution_total / extreme_solution_count
    return data_mean + solution_mean + extreme_data_mean + extreme_solution_mean
end

function should_safeguard_anderson(
    current_data_residual,
    current_solution_residual,
    previous_data_residual,
    previous_solution_residual;
    relative_slack=1e-12,
)
    current = max(current_data_residual, current_solution_residual)
    previous = max(previous_data_residual, previous_solution_residual)
    return current > previous * (1.0 + relative_slack)
end

function bounded_affine_coefficients(gram, coefficient_limit)
    count = size(gram, 1)
    size(gram, 2) == count || error("Anderson Gram matrix must be square")
    coefficient_limit >= 1.0 || error("Anderson coefficient limit must be at least one")
    best = nothing
    best_objective = Inf
    for statuses in Iterators.product(ntuple(_ -> (-1:1), count)...)
        fixed = findall(!=(0), statuses)
        free = findall(==(0), statuses)
        candidate = zeros(Float64, count)
        for index in fixed
            candidate[index] = statuses[index] * coefficient_limit
        end
        if isempty(free)
            isapprox(sum(candidate), 1.0; atol=1e-10, rtol=0.0) || continue
        else
            free_count = length(free)
            system = zeros(Float64, free_count + 1, free_count + 1)
            system[1:free_count, 1:free_count] .= gram[free, free]
            system[1:free_count, end] .= 1.0
            system[end, 1:free_count] .= 1.0
            rhs = zeros(Float64, free_count + 1)
            isempty(fixed) || (
                rhs[1:free_count] .= -gram[free, fixed] * candidate[fixed]
            )
            rhs[end] = 1.0 - sum(candidate[fixed])
            solution = try
                system \ rhs
            catch
                continue
            end
            all(isfinite, solution) || continue
            candidate[free] .= solution[1:free_count]
        end
        all(abs.(candidate) .<= coefficient_limit * (1.0 + 1e-10)) || continue
        isapprox(sum(candidate), 1.0; atol=1e-9, rtol=0.0) || continue
        objective = dot(candidate, gram * candidate)
        if isfinite(objective) && objective < best_objective
            best = candidate
            best_objective = objective
        end
    end
    best === nothing && error("No feasible bounded Anderson coefficients")
    return best
end

function affine_state_combination(states, coefficients; state_coordinate="level")
    length(states) == length(coefficients) || error("State coefficient count mismatch")
    abs(sum(coefficients) - 1.0) <= 1e-8 || error("State coefficients must sum to one")
    data = Dict{String,Vector{Float64}}()
    for header in keys(first(states).data)
        source_values = [state.data[header] for state in states]
        values = similar(first(source_values))
        @inbounds for index in eachindex(values)
            use_log = state_coordinate == "log" && all(source[index] > 0.0 for source in source_values)
            values[index] = use_log ?
                exp(sum(coefficient * log(source[index]) for (source, coefficient) in zip(source_values, coefficients))) :
                sum(coefficient * source[index] for (source, coefficient) in zip(source_values, coefficients))
        end
        data[header] = values
    end
    endogenous = zeros(Float64, length(first(states).endogenous_log_percent))
    for (state, coefficient) in zip(states, coefficients)
        BLAS.axpy!(coefficient, state.endogenous_log_percent, endogenous)
    end
    return IntegratedState(data, endogenous)
end

function affine_derivative_combination(derivative_sets, coefficients)
    length(derivative_sets) == length(coefficients) || error(
        "Derivative-history coefficient count mismatch",
    )
    abs(sum(coefficients) - 1.0) <= 1e-8 || error(
        "Derivative-history coefficients must sum to one",
    )
    stage_count = length(first(derivative_sets))
    all(length(set) == stage_count for set in derivative_sets) || error(
        "Derivative-history stage count mismatch",
    )
    DerivativeType = typeof(first(first(derivative_sets)))
    all(
        derivative -> typeof(derivative) == DerivativeType,
        Iterators.flatten(derivative_sets),
    ) || error("Derivative-history coordinate type mismatch")

    combined = Vector{DerivativeType}(undef, stage_count)
    for stage_index in 1:stage_count
        sources = [set[stage_index] for set in derivative_sets]
        data = Dict{String,Vector{Float64}}()
        for header in keys(first(sources).data)
            values = zeros(Float64, length(first(sources).data[header]))
            for (source, coefficient) in zip(sources, coefficients)
                BLAS.axpy!(coefficient, source.data[header], values)
            end
            data[header] = values
        end
        endogenous = zeros(Float64, length(first(sources).endogenous_rate))
        for (source, coefficient) in zip(sources, coefficients)
            BLAS.axpy!(coefficient, source.endogenous_rate, endogenous)
        end
        combined[stage_index] = DerivativeType(data, endogenous)
    end
    return combined
end

function plain_stage_update(entry; relaxation=1.0, state_coordinate="level")
    return [
        relaxed_state(
            entry.stage_states[index],
            entry.mapped_states[index],
            Float64(relaxation);
            state_coordinate=state_coordinate,
        )
        for index in eachindex(entry.stage_states)
    ]
end

function anderson_stage_update(
    history;
    depth=3,
    relaxation=1.0,
    regularization=1e-12,
    coefficient_limit=10.0,
    state_coordinate="level",
    states_needed=true,
)
    selected = history[max(1, length(history) - depth + 1):end]
    history_count = length(selected)
    fallback = plain_stage_update(
        last(history);
        relaxation=relaxation,
        state_coordinate=state_coordinate,
    )
    history_count >= 2 || return fallback, false, Float64[1.0]

    gram = Matrix{Float64}(undef, history_count, history_count)
    # (change 8) the entries of the table side by side; each is computed by the same function as before
    gram_pairs = [(row, column) for row in 1:history_count for column in row:history_count]
    gram_values = Vector{Float64}(undef, length(gram_pairs))
    Threads.@threads :dynamic for pair_index in eachindex(gram_pairs)
        row, column = gram_pairs[pair_index]
        gram_values[pair_index] = normalized_fixed_point_dot(
            selected[row],
            selected[column],
            first(selected),
        )
    end
    for (pair_index, (row, column)) in enumerate(gram_pairs)
        gram[row, column] = gram_values[pair_index]
        gram[column, row] = gram_values[pair_index]
    end
    scale = max(maximum(abs, diag(gram)), eps(Float64))
    for index in 1:history_count
        gram[index, index] += regularization * scale
    end
    coefficients = try
        bounded_affine_coefficients(gram, coefficient_limit)
    catch
        return fallback, false, Float64[1.0]
    end
    all(isfinite, coefficients) || return fallback, false, coefficients
    # (change 8) at the last sweep of an interval only the weights are used, not the combined states
    states_needed || return fallback, true, coefficients

    stage_count = length(last(history).stage_states)
    accelerated = Vector{IntegratedState}(undef, stage_count)
    for stage_index in 1:stage_count
        mapped = affine_state_combination(
            [entry.mapped_states[stage_index] for entry in selected],
            coefficients;
            state_coordinate=state_coordinate,
        )
        accelerated[stage_index] = if relaxation == 1.0
            mapped
        else
            current = affine_state_combination(
                [entry.stage_states[stage_index] for entry in selected],
                coefficients;
                state_coordinate=state_coordinate,
            )
            relaxed_state(
                current,
                mapped,
                Float64(relaxation);
                state_coordinate=state_coordinate,
            )
        end
        state_isfinite(accelerated[stage_index]) || return fallback, false, coefficients
    end
    return accelerated, true, coefficients
end

mutable struct FactorRefreshBatch
    expected::Int
    arrivals::Threads.Atomic{Int}
    ready::Base.Event
    restore_factor::Function
    error_lock::ReentrantLock
    error::Base.RefValue{Any}
    release::Function
end

function FactorRefreshBatch(expected, restore_factor, release=(_ -> nothing))
    expected >= 1 || error("Factor refresh batch must contain at least one evaluation")
    return FactorRefreshBatch(
        expected,
        Threads.Atomic{Int}(0),
        Base.Event(),
        restore_factor,
        ReentrantLock(),
        Ref{Any}(nothing),
        release,
    )
end

function fail_factor_refresh_batch!(batch::FactorRefreshBatch, exception)
    lock(batch.error_lock) do
        batch.error[] === nothing && (batch.error[] = exception)
    end
    notify(batch.ready)
    return nothing
end

function wait_for_factor_refresh_batch!(batch::FactorRefreshBatch)
    arrival = Threads.atomic_add!(batch.arrivals, 1) + 1
    arrival <= batch.expected || error("Too many evaluations entered a factor refresh batch")
    if arrival == batch.expected
        if batch.error[] === nothing
            try
                batch.restore_factor()
            catch exception
                fail_factor_refresh_batch!(batch, exception)
            end
        end
        notify(batch.ready)
    else
        wait(batch.ready)
    end
    batch.error[] === nothing || throw(batch.error[])
    return nothing
end

function collocation_derivatives(
    stage_states,
    lambdas,
    evaluate,
    interval_index,
    iteration;
    trajectory_lanes=String[],
    state_coordinate="level",
    prepare_factor_refresh_batch=nothing,
    linear_tolerance=nothing,
    system_override=nothing,
    stage_order=nothing,
    after_evaluations=nothing,
)
    stage_count = length(stage_states)
    length(lambdas) == stage_count || error("Collocation state/lambda count mismatch")
    derivatives = state_coordinate == "log" ?
        Vector{IntegratedLogDerivative}(undef, stage_count) :
        Vector{IntegratedDerivative}(undef, stage_count)

    factor_refresh_batch = prepare_factor_refresh_batch === nothing ? nothing :
        prepare_factor_refresh_batch(stage_count, interval_index, iteration)
    evaluate_stage = function (stage_index, lane_dir, on_refresh_start=nothing)
        raw = try
            keywords = (;)
            lane_dir === nothing || (keywords = merge(keywords, (; lane_dir)))
            on_refresh_start === nothing || (keywords = merge(keywords, (; on_refresh_start)))
            factor_refresh_batch === nothing || (
                keywords = merge(keywords, (; factor_refresh_batch))
            )
            linear_tolerance === nothing || (
                keywords = merge(keywords, (; solve_tolerance=linear_tolerance))
            )
            system_override === nothing || (
                keywords = merge(keywords, (; system_override))
            )
            evaluate(
                stage_states[stage_index].data,
                lambdas[stage_index],
                interval_index,
                stage_count,
                iteration * stage_count + stage_index;
                keywords...,
            )
        catch exception
            factor_refresh_batch === nothing || fail_factor_refresh_batch!(
                factor_refresh_batch,
                exception,
            )
            rethrow()
        finally
            factor_refresh_batch === nothing || factor_refresh_batch.release(stage_index)
        end
        derivatives[stage_index] = state_coordinate == "log" ?
            to_log_derivative!(stage_states[stage_index], raw) : raw
    end

    if isempty(trajectory_lanes)
        for stage_index in 1:stage_count
            evaluate_stage(stage_index, nothing)
        end
    elseif stage_order !== nothing && system_override === nothing && length(trajectory_lanes) >= stage_count
        # (pipeline) The stages take the engine in the given order.  A stage is started when the one before it
        # has the engine (or has ended), so the order in which they queue for it is the order asked for.
        sort(stage_order) == collect(1:stage_count) || error("The stage order must name every stage once")
        tasks = Task[]
        for (position, stage_index) in enumerate(stage_order)
            has_engine = Base.Event()
            lane = trajectory_lanes[position]
            push!(tasks, Threads.@spawn begin
                try
                    evaluate_stage(stage_index, lane, () -> notify(has_engine))
                finally
                    notify(has_engine)
                end
            end)
            wait(has_engine)
        end
        foreach(fetch, tasks)
    else
        active_lanes = trajectory_lanes[1:min(length(trajectory_lanes), stage_count)]
        next_stage = Ref(1)
        stage_lock = ReentrantLock()
        tasks = map(active_lanes) do lane
            Threads.@spawn begin
                while true
                    stage_index = lock(stage_lock) do
                        next_stage[] > stage_count && return nothing
                        selected = next_stage[]
                        next_stage[] += 1
                        selected
                    end
                    stage_index === nothing && break
                    evaluate_stage(stage_index, lane)
                end
            end
        end
        foreach(fetch, tasks)
    end
    after_evaluations === nothing || after_evaluations()
    return derivatives
end

# The shortcut for a settled interval must also meet the requested refinement
# target. Both the Anderson update and the loop must make the same decision.
function gauss_early_stop(iteration, minimum_iterations, stage, solution, scaled_solution,
                          tolerance, scaled_tolerance, adaptive_gate, refinement_limit)
    iteration >= minimum_iterations || return false
    refinement_limit > 0.0 && stage > refinement_limit && return false
    scaled = max(stage, scaled_solution)
    return (scaled_tolerance > 0.0 && scaled <= scaled_tolerance) ||
        (tolerance > 0.0 && stage <= tolerance && solution <= tolerance) ||
        (adaptive_gate > 0.0 && scaled <= adaptive_gate)
end

# A refinement target requests extra sweeps. A separate, optional hard limit
# lets a caller stop before using a failed endpoint to start another interval.
function check_gauss_stage(interval, residual, limit, header)
    isfinite(residual) && residual >= 0 && (limit == 0 || residual <= limit) && return
    error("Gauss interval $interval rejected: scaled stage residual $residual ($header), ",
          "required finite and nonnegative", limit > 0 ? " and at most $limit" : "",
          ". Retry with shorter intervals or more sweeps.")
end

function gauss_collocation_interval(
    initial,
    lambda_start,
    interval,
    evaluate,
    interval_index;
    stages=3,
    iterations=4,
    relaxation=1.0,
    tolerance=0.0,
    scaled_tolerance=0.0,
    adaptive_gate=0.0,
    minimum_iterations=1,
    acceleration="none",
    anderson_depth=3,
    anderson_start=3,
    anderson_regularization=1e-12,
    anderson_coefficient_limit=10.0,
    accelerated_endpoint=false,
    initial_predictor="euler",
    frozen_secant_correction=0.0,
    initial_system=nothing,
    initial_stage_states=nothing,
    dense_output_sink=nothing,
    trajectory_lanes=String[],
    state_coordinate="log",
    prepare_factor_refresh_batch=nothing,
    linear_tolerance_schedule=Float64[],
    frozen_predictor_lanes=trajectory_lanes,
    frozen_predictor_tolerance=nothing,
    refinement_limit=0.0,
    refinement_iterations=0,
    stage_order=nothing,
    after_evaluations=nothing,
)
    # (version 1.2.0) Sweeps beyond those of the setting: when the stage residual after the last sweep of the
    # setting is still above `refinement_limit` (the limit above which the launcher says "needs refinement"), the
    # interval is swept again, up to `refinement_iterations` more times, until the residual is at or below the
    # limit.  An interval that is below the limit after the sweeps of the setting is not touched.
    last_iteration = iterations + (refinement_limit > 0.0 ? max(refinement_iterations, 0) : 0)
    tableau = gauss_legendre_tableau(stages)
    lambdas = lambda_start .+ interval .* tableau.c
    frozen_derivatives = nothing
    stage_states = if initial_stage_states === nothing
        if initial_predictor == "frozen-gauss"
            initial_system === nothing && error(
                "The frozen Gauss predictor requires an initial coefficient system",
            )
            frozen_derivatives = collocation_derivatives(
                fill(initial, stages),
                lambdas,
                evaluate,
                interval_index,
                -1;
                trajectory_lanes=frozen_predictor_lanes,
                linear_tolerance=frozen_predictor_tolerance,
                state_coordinate=state_coordinate,
                system_override=initial_system,
                after_evaluations=after_evaluations,
            )
            [
                state_coordinate == "log" ?
                    weighted_log_advance(
                        initial,
                        frozen_derivatives,
                        collect(@view(tableau.a[stage_index, :])),
                        Float64(interval),
                    ) :
                    weighted_advance(
                        initial,
                        frozen_derivatives,
                        collect(@view(tableau.a[stage_index, :])),
                        Float64(interval),
                    )
                for stage_index in 1:stages
            ]
        else
            initial_predictor == "euler" || error(
                "Unsupported Gauss initial predictor $initial_predictor",
            )
            raw_initial_derivative = evaluate(
                initial.data,
                lambda_start,
                interval_index,
                stages,
                0;
                system_override=initial_system,
            )
            initial_derivative = state_coordinate == "log" ?
                to_log_derivative!(initial, raw_initial_derivative) : raw_initial_derivative
            [
                state_coordinate == "log" ?
                    advance_log(initial, initial_derivative, interval * node) :
                    advance(initial, initial_derivative, interval * node)
                for node in tableau.c
            ]
        end
    else
        length(initial_stage_states) == stages || error(
            "Gauss initial stage predictor count does not match the tableau",
        )
        copy(initial_stage_states)
    end
    foreach(validate_state, stage_states)
    compact = GTAPPardisoGMRES.compact_enabled()
    compact && iszero(frozen_secant_correction) && (frozen_derivatives = nothing)
    convergence = NamedTuple[]
    acceleration_history = NamedTuple[]
    final_derivatives = nothing
    final_gap = nothing
    previous_endpoint_estimate = nothing

    for iteration in 1:last_iteration
        linear_tolerance = isempty(linear_tolerance_schedule) ? nothing :
            linear_tolerance_schedule[min(iteration, length(linear_tolerance_schedule))]
        derivatives = collocation_derivatives(
            stage_states,
            lambdas,
            evaluate,
            interval_index,
            iteration - 1;
            trajectory_lanes=trajectory_lanes,
            state_coordinate=state_coordinate,
            prepare_factor_refresh_batch=prepare_factor_refresh_batch,
            linear_tolerance=linear_tolerance,
            stage_order=stage_order,
        )
        # (sweep end) The new state of each stage, its check and its distance to the old one, and the estimate
        # of the end point: four pieces of work on the whole database that do not depend on each other, each
        # in a task of its own.  A failed check is raised as it was (not wrapped by the task).
        plain_fetch = task -> try
            fetch(task)
        catch problem
            problem isa TaskFailedException ? throw(problem.task.exception) : rethrow()
        end
        # (kept directions) beside them, the store takes in what the solves of this sweep found; it is done
        # before the next sweep begins (no solve runs meanwhile)
        learning_task = after_evaluations === nothing ? nothing : Threads.@spawn after_evaluations()
        advance_with = weights -> state_coordinate == "log" ?
            weighted_log_advance(initial, derivatives, weights, Float64(interval)) :
            weighted_advance(initial, derivatives, weights, Float64(interval))
        endpoint_task = Threads.@spawn begin
            estimate = advance_with(tableau.b)
            validate_state(estimate)
            estimate
        end
        stage_tasks = map(1:stages) do stage_index
            Threads.@spawn begin
                mapped = advance_with(collect(@view(tableau.a[stage_index, :])))
                validate_state(mapped)
                (mapped, embedded_state_gap(mapped, stage_states[stage_index]))
            end
        end
        advanced = map(plain_fetch, stage_tasks)
        mapped_states = [first(item) for item in advanced]
        gaps = [last(item) for item in advanced]
        maximum_scaled_gap_index = argmax([gap.maximum_scaled for gap in gaps])
        maximum_scaled = gaps[maximum_scaled_gap_index].maximum_scaled
        maximum_scaled_header = gaps[maximum_scaled_gap_index].maximum_scaled_header
        maximum_scaled_component =
            gaps[maximum_scaled_gap_index].maximum_scaled_component
        # the sweeps of the setting are done and no further one is called for (version 1.2.0)
        sweeps_done = iteration == last_iteration ||
            (iteration >= iterations && maximum_scaled <= refinement_limit)
        iteration_endpoint_estimate = plain_fetch(endpoint_task)
        learning_task === nothing || plain_fetch(learning_task)
        solution_gap = if previous_endpoint_estimate === nothing
            gaps[argmax([gap.solution_maximum_scaled for gap in gaps])]
        else
            embedded_state_gap(iteration_endpoint_estimate, previous_endpoint_estimate)
        end
        maximum_solution = solution_gap.solution_maximum
        maximum_solution_scaled = solution_gap.solution_maximum_scaled
        rms_scaled = maximum(gap.root_mean_squared_scaled for gap in gaps)
        history_entry = accelerated_endpoint ? (
            stage_states=stage_states,
            mapped_states=mapped_states,
            derivatives=derivatives,
        ) : (
            stage_states=stage_states,
            mapped_states=mapped_states,
        )
        previous_history_entry = isempty(acceleration_history) ?
            nothing : last(acceleration_history)
        # Only Anderson uses past states. The diagnostic table still needs the count.
        push!(acceleration_history, compact && acceleration != "anderson" ? NamedTuple() : history_entry)
        length(acceleration_history) > anderson_depth && popfirst!(acceleration_history)
        acceleration_safeguarded = acceleration == "anderson" &&
            iteration >= anderson_start &&
            !isempty(convergence) &&
            last(convergence).acceleration_accepted &&
            should_safeguard_anderson(
                maximum_scaled,
                maximum_solution_scaled,
                last(convergence).maximum_scaled_stage_residual,
                last(convergence).maximum_scaled_solution_stage_residual,
            )
        if acceleration_safeguarded
            empty!(acceleration_history)
        end
        tolerance_reached = gauss_early_stop(iteration, minimum_iterations, maximum_scaled,
            maximum_solution, maximum_solution_scaled, tolerance, scaled_tolerance, adaptive_gate,
            refinement_limit)
        final_iteration = tolerance_reached || sweeps_done
        next_states, acceleration_accepted, acceleration_coefficients = if acceleration == "anderson" &&
            iteration >= anderson_start && !acceleration_safeguarded
            anderson_stage_update(
                acceleration_history;
                states_needed=!final_iteration,
                depth=anderson_depth,
                relaxation=relaxation,
                regularization=anderson_regularization,
                coefficient_limit=anderson_coefficient_limit,
                state_coordinate=state_coordinate,
            )
        elseif acceleration_safeguarded && previous_history_entry !== nothing
            (
                plain_stage_update(
                    previous_history_entry;
                    relaxation=relaxation,
                    state_coordinate=state_coordinate,
                ),
                false,
                Float64[1.0],
            )
        else
            (
                plain_stage_update(
                    history_entry;
                    relaxation=relaxation,
                    state_coordinate=state_coordinate,
                ),
                false,
                Float64[1.0],
            )
        end
        endpoint_accelerated = accelerated_endpoint && acceleration_accepted && final_iteration
        effective_derivatives = if endpoint_accelerated
            selected_history = acceleration_history[
                max(1, length(acceleration_history) - anderson_depth + 1):end
            ]
            affine_derivative_combination(
                [entry.derivatives for entry in selected_history],
                acceleration_coefficients,
            )
        else
            derivatives
        end
        push!(convergence, (
            iteration=iteration,
            maximum_scaled_stage_residual=maximum_scaled,
            maximum_scaled_stage_residual_header=maximum_scaled_header,
            maximum_scaled_stage_residual_component_index=maximum_scaled_component,
            maximum_solution_log_percent_stage_residual=maximum_solution,
            maximum_scaled_solution_stage_residual=maximum_solution_scaled,
            maximum_scaled_solution_stage_residual_component_index=
                solution_gap.solution_maximum_scaled_component,
            solution_residual_basis="endpoint-iteration",
            maximum_rms_scaled_stage_residual=rms_scaled,
            acceleration=acceleration,
            acceleration_history=length(acceleration_history),
            acceleration_accepted=acceleration_accepted,
            acceleration_safeguarded=acceleration_safeguarded,
            acceleration_maximum_coefficient=maximum(abs, acceleration_coefficients),
            endpoint_accelerated=endpoint_accelerated,
            frozen_secant_correction=0.0,
            linear_tolerance=linear_tolerance === nothing ? NaN : linear_tolerance,
        ))
        iteration >= iterations && !sweeps_done && !tolerance_reached && println(
            "gauss interval=$interval_index: stage residual $maximum_scaled after sweep $iteration is above ",
            "$refinement_limit; one more sweep (at most $last_iteration)",
        )
        println(
            "gauss interval=$interval_index iteration=$iteration " *
            "max_scaled_stage_residual=$maximum_scaled " *
            "max_scaled_stage_residual_header=$maximum_scaled_header " *
            "max_scaled_stage_residual_component_index=$maximum_scaled_component " *
            "solution_endpoint_gap=$maximum_solution " *
            "solution_scaled_endpoint_gap=$maximum_solution_scaled " *
            "solution_scaled_endpoint_component_index=" *
            "$(solution_gap.solution_maximum_scaled_component) " *
            "acceleration_accepted=$acceleration_accepted " *
            "acceleration_safeguarded=$acceleration_safeguarded " *
            "acceleration_maximum_coefficient=$(maximum(abs, acceleration_coefficients))",
        )
        flush(stdout)
        final_derivatives = effective_derivatives
        data_gap = gaps[maximum_scaled_gap_index]
        final_gap = merge(data_gap, (
            solution_root_mean_squared=solution_gap.solution_root_mean_squared,
            solution_maximum=solution_gap.solution_maximum,
            solution_maximum_component=solution_gap.solution_maximum_component,
            solution_root_mean_squared_scaled=solution_gap.solution_root_mean_squared_scaled,
            solution_maximum_scaled=solution_gap.solution_maximum_scaled,
            solution_maximum_scaled_component=solution_gap.solution_maximum_scaled_component,
        ))
        previous_endpoint_estimate = iteration_endpoint_estimate
        stage_states = next_states
        if tolerance_reached || sweeps_done
            break
        end
        iteration < last_iteration && collect_between_steps()
    end

    final_derivatives === nothing && error("No Gauss collocation sweep was completed")
    if frozen_secant_correction > 0.0 && frozen_derivatives !== nothing &&
        length(convergence) == 1
        final_derivatives = affine_derivative_combination(
            [frozen_derivatives, final_derivatives],
            [-Float64(frozen_secant_correction), 1.0 + Float64(frozen_secant_correction)],
        )
        convergence[end] = merge(
            convergence[end],
            (; frozen_secant_correction=Float64(frozen_secant_correction)),
        )
    end
    # The endpoint task already advanced and checked this state. Either correction
    # changes the derivatives, in which case the new endpoint needs its own check.
    if compact && !last(convergence).endpoint_accelerated && iszero(last(convergence).frozen_secant_correction)
        endpoint = previous_endpoint_estimate
    else
        endpoint = state_coordinate == "log" ?
            weighted_log_advance(initial, final_derivatives, tableau.b, Float64(interval)) :
            weighted_advance(initial, final_derivatives, tableau.b, Float64(interval))
        validate_state(endpoint)
    end
    dense_output_sink === nothing || (dense_output_sink[] = GaussDenseOutput(
        Float64(interval),
        copy(tableau.c),
        final_derivatives,
    ))
    return endpoint, final_gap, convergence
end

# Whether a variable is a change, in its own unit, and not a percentage change: as the model file declares it
# (gtap_model_text.jl).  Without a provider, for a matrix read from files of GEMPACK, the names of the standard model have
# to say it.
is_change_variable(name, provider::NativeCondensedProvider) = name in provider.changes
is_change_variable(name, ::Nothing) = startswith(name, "del_") || startswith(name, "cnt") ||
    name in ("ev", "wev", "ev_alt", "wev_alt")
# whether the run solves a model of the user's own, by its own equations throughout
has_own_text(provider::NativeCondensedProvider) = provider.own_text
has_own_text(::Nothing) = false

function endogenous_component_label(system, endogenous_column)
    for variable in system.endogenous_variables
        for component in 1:variable.component_count
            global_column = variable.global_offset + component - 1
            system.global_to_endogenous[global_column] == endogenous_column || continue
            labels = component_labels(system, variable, component)
            return isempty(labels) ? variable.name : "$(variable.name)($(join(labels, ',')))"
        end
    end
    return "endogenous_column_$endogenous_column"
end

function write_integrated_solution(path, system, values; provider=nothing, recovered=nothing)
    open(path, "w") do io
        println(io, "variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change")
        for variable in system.endogenous_variables
            for component in 1:variable.component_count
                global_column = variable.global_offset + component - 1
                endogenous_column = system.global_to_endogenous[global_column]
                endogenous_column == 0 && continue
                labels = component_labels(system, variable, component)
                padded = vcat(labels, fill("", max(0, 4 - length(labels))))
                integrated = values[endogenous_column]
                # a change has no percentage: NaN in the last column, so that it stays one of numbers
                is_change = is_change_variable(variable.name, provider)
                level_change = 100.0 * expm1(integrated / 100.0)
                reported_value = is_change ? integrated : level_change
                isfinite(reported_value) || error("Non-finite result: $(variable.name)($(join(labels, ','))) is ",
                    "$reported_value, from a sum of the rates along the path of $integrated.  The run has no results")
                println(
                    io,
                    join((
                        variable.name,
                        length(labels),
                        padded[1], padded[2], padded[3], padded[4],
                        repr(reported_value), repr(integrated), is_change ? "NaN" : repr(level_change),
                    ), ','),
                )
            end
        end
        # (welfare decomposition) the substituted variables it recovered, in the same columns
        recovered === nothing || recovered(io)
    end
end

function write_integrated_solution_limitations(path)
    write(
        path,
        """Primary level and percentage-change outputs carry the evolving GTAPDATA state.

The refresh runner also carries GTAP's formula-initialized UPDATE coefficients
for the regional utility and equivalent-variation blocks. EV, WEV, EV_ALT,
WEV_ALT, and CNT* are evaluated from that persistent auxiliary state at every
integration stage. The auxiliary coefficients are numerical state carried by
the checkpoint files; they are not written to the GTAPDATA HAR.
""",
    )
end

# (early restore) Reading the stored factor takes 5 to 10 seconds, and nothing else in the set-up of a scenario
# needs it.  It is started as the first thing a scenario does, on a thread of its own, and collected where the
# set-up used to read it; the call into PARDISO is marked as safe for the garbage collector, so the rest of the
# set-up is not held up by it.  There is one reading for a stored factor in a process: a scenario that stops
# before it has collected the factor leaves the reading to the next one.
const EARLY_FACTOR_RESTORES = Dict{Any,Task}()
# (kept directions) the smallest system for which the linear solves keep their directions
const KEPT_DIRECTIONS_FROM_ROWS = 50_000

# Full collections between the steps of a run keep the memory of a large model down.  For a small system they
# free nothing that matters and take about 30 ms each: 0.3 of the 0.6 seconds of a solve of a 7 x 6 database.
# Set for every run from the size of its system: none below KEPT_DIRECTIONS_FROM_ROWS unknowns.
const COLLECT_BETWEEN_STEPS = Ref(true)
collect_between_steps() = (COLLECT_BETWEEN_STEPS[] && GC.gc(); nothing)
# the same for the collections of the set-up of a scenario, before the switch above is set
large_system(system) = system === nothing || size(system.matrix, 1) >= KEPT_DIRECTIONS_FROM_ROWS

# The tables a scenario writes as it goes (the passes, the sweeps, the intervals) are written whole each time.
# After every pass that is a file opened, written and closed for each linear solve: on a 7 x 6 database half the
# time of a run, with the three stages of a sweep queueing for it.  A table is written when its last writing is
# TABLE_SECONDS old (a run of the full database: about every other pass) and when the scenario has ended or
# stopped (write_waiting_tables); until then its rows wait here.
const TABLE_SECONDS = 2.0
const TABLES_START = Ref(0.0)
const TABLES_WRITTEN = Dict{String,Float64}()     # file => time of its last writing
const TABLES_WAITING = Dict{String,Any}()         # file => rows that it does not hold yet
const TABLES_LOCK = ReentrantLock()
function start_tables()
    lock(TABLES_LOCK)
    try
        empty!(TABLES_WRITTEN)
        empty!(TABLES_WAITING)
        TABLES_START[] = time()
    finally
        unlock(TABLES_LOCK)
    end
    return nothing
end
"Notes the rows of a table as waiting and says whether the file is due."
function table_due(path, rows)
    lock(TABLES_LOCK)
    try
        TABLES_WAITING[path] = rows
        return time() - get(TABLES_WRITTEN, path, TABLES_START[]) >= TABLE_SECONDS
    finally
        unlock(TABLES_LOCK)
    end
end
function table_written(path)
    lock(TABLES_LOCK)
    try
        TABLES_WRITTEN[path] = time()
        delete!(TABLES_WAITING, path)
    finally
        unlock(TABLES_LOCK)
    end
    return nothing
end
pass_of_row(row) = row.pass
"Writes the tables whose rows are waiting: at the end of a scenario, also of one that stopped."
function write_waiting_tables()
    lock(TABLES_LOCK)
    try
        for path in sort!(collect(keys(TABLES_WAITING)))
            rows = TABLES_WAITING[path]
            isempty(rows) && continue
            CSV.write(path, DataFrame(basename(path) == "nonlinear_passes.csv" ? sort(rows; by=pass_of_row) : rows))
        end
        empty!(TABLES_WAITING)
    finally
        unlock(TABLES_LOCK)
    end
    return nothing
end

# A linear solve that ends above its tolerance is taken as solved when its residual is within this multiple of
# what rounding leaves (linear_solve_rounding_floor), and not above the second number: beyond that the run stops
# as before.
const ROUNDING_FLOOR_MULTIPLE = 10.0
const ROUNDING_FLOOR_MOST = 1e-5
# the residual up to which the solution for a group of shocks is taken when its solve ends above its tolerance
const SUBTOTAL_RESIDUAL_MOST = 1e-6

"""
What rounding in double precision alone leaves of the residual of `matrix * solution = rhs`, on the measure the
tolerance of a solve is held to (relative to the right-hand side; with `scale`, every equation times its
weight): eps * | |A||x| + |b| | / |b|.  A shock that enters only small equations of a model whose other
equations carry large terms has a small right-hand side beside those terms, and this number is then above a
tight tolerance: 9e-9 in the plain norm for a shock to the capital stock on a 7 x 6 database, where a direct
solve in double precision reaches 3e-9.
"""
function linear_solve_rounding_floor(matrix::SparseMatrixCSC, rhs::Vector{Float64}, solution::Vector{Float64}, scale)
    terms = Vector{Float64}(undef, length(rhs))
    @inbounds for row in eachindex(rhs)
        terms[row] = abs(rhs[row])
    end
    rows = rowvals(matrix)
    entries = nonzeros(matrix)
    @inbounds for column in 1:size(matrix, 2)
        size_of_unknown = abs(solution[column])
        size_of_unknown == 0.0 && continue
        for position in nzrange(matrix, column)
            terms[rows[position]] += abs(entries[position]) * size_of_unknown
        end
    end
    return eps(Float64) * floor_measure(terms, scale) / max(floor_measure(rhs, scale), eps(Float64))
end

floor_measure(vector::Vector{Float64}, ::Nothing) = norm(vector)
function floor_measure(vector::Vector{Float64}, scale::Vector{Float64})
    total = 0.0
    @inbounds for row in eachindex(vector, scale)
        total += abs2(vector[row] * scale[row])
    end
    return sqrt(total)
end

"""
Called for a linear solve that ended above its tolerance.  Says so and returns when the residual is at the
rounding floor; stops the run otherwise, with the message the diagnosis reads.  Written without a closure, so
that the names Julia gives the closures of this file stay what the list of methods compiled ahead knows.
"""
function taken_at_rounding_floor(console_lock, matrix, rhs, solution, residual, tolerance, scale, pass)
    rounding_floor = linear_solve_rounding_floor(matrix, rhs, solution, scale)
    at_floor = isfinite(residual) && all(isfinite, solution) &&
        residual <= ROUNDING_FLOOR_MULTIPLE * rounding_floor && residual <= ROUNDING_FLOOR_MOST
    at_floor || error(
        "GMRES failed at nonlinear pass $pass: $residual (tolerance $tolerance; rounding alone leaves $rounding_floor)",
    )
    lock(console_lock)
    try
        println(
            "linear solve at the rounding floor: pass=$pass residual=$residual tolerance=$tolerance " *
            "rounding_floor=$rounding_floor: taken as solved",
        )
        flush(stdout)
    finally
        unlock(console_lock)
    end
    return true
end
const EARLY_FACTOR_LOCK = ReentrantLock()

"""
(database of a prepared folder, gtap_database_identity.jl) Stops when the matrix in `matrix_folder` (`prepared`, with its
`metadata`) was made from another database than that of the run: by its identifier, and entry by entry against the matrix
that the run has worked out from its own (`own`), which also finds a file of another folder among its files.
"""
function refuse_prepared_for_another(matrix_folder, prepared, metadata, own, basedata, parameters, sets)
    folder = dirname(matrix_folder)
    prepared_identifier(matrix_folder, metadata.artifact_id)
    refuse_another_database(folder, metadata.artifact_id, basedata, parameters, sets)
    refuse_another_matrix(folder, prepared, own)
    return nothing
end

function early_factor_restore(args, resident_cache)
    Threads.nthreads() > 1 || return nothing
    (haskey(args, "checkpoint") && haskey(args, "artifact")) || return nothing
    lowercase(get(args, "backend", "pardiso-gmres")) == "pardiso-gmres" || return nothing
    lowercase(get(args, "factor-refresh-cycling", "false")) in ("false", "0", "no") || return nothing
    isempty(strip(get(args, "secondary-checkpoint", ""))) || return nothing
    checkpoint_dir = abspath(args["checkpoint"])
    artifact_dir = abspath(get(args, "preconditioner-artifact", args["artifact"]))
    threads = parse(Int, get(args, "threads", "4"))
    resident_cache !== nothing && any(key -> key isa Tuple && first(key) == checkpoint_dir,
        keys(resident_cache.factors)) && return nothing
    key = (checkpoint_dir, artifact_dir, threads)
    return lock(EARLY_FACTOR_LOCK) do
        # A restore left by a failed scenario still needs the new scenario's
        # independent read. Share a read only within the call that started it.
        if haskey(EARLY_FACTOR_RESTORES,key)
            return (;task=EARLY_FACTOR_RESTORES[key], artifact=nothing, artifact_dir)
        end
        artifact = Threads.@spawn load_condensed_artifact(artifact_dir)
        task = Threads.@spawn begin
            system, metadata = await_artifact(artifact)
            factor, restore_call, checkpoint_metadata = nothing, 0.0, nothing
            seconds = @elapsed begin
                factor, restore_call, checkpoint_metadata = restore_factor_checkpoint(
                    system,
                    checkpoint_dir;
                    artifact_id=metadata.artifact_id,
                    threads=threads,
                )
            end
            (
                checkpoint_dir=checkpoint_dir,
                artifact_id=metadata.artifact_id,
                factor=factor,
                restore_call=restore_call,
                checkpoint_metadata=checkpoint_metadata,
                seconds=seconds,
            )
        end
        EARLY_FACTOR_RESTORES[key] = task
        return (;task, artifact, artifact_dir)
    end
end

function await_artifact(task)
    try
        return fetch(task)
    catch problem
        problem isa TaskFailedException ? throw(problem.task.exception) : rethrow()
    end
end

# Factor restore reads the immutable prepared matrix. Its consumer checks
# those same entries against the freshly assembled native equations and
# then detaches its own mutable baseline. No waiting on the factor itself.
function setup_artifact(folder, early)
    if early !== nothing && early.artifact !== nothing && early.artifact_dir == folder
        return await_artifact(early.artifact)
    end
    return load_condensed_artifact(folder)
end

"What an early reading of the factor gave; if it failed, its error is raised as it was."
function collect_early_factor(task)
    try
        return fetch(task)
    catch problem
        problem isa TaskFailedException ? throw(problem.task.exception) : rethrow()
    finally
        lock(EARLY_FACTOR_LOCK) do
            for (key, stored) in collect(EARLY_FACTOR_RESTORES)
                stored === task && delete!(EARLY_FACTOR_RESTORES, key)
            end
        end
    end
end

"""
Lets every early reading of a factor come to its end; what it read, or its error, is dropped.  For a scenario
that stopped while its factor was still being read: with the reading left to run while the process was taken
down, the stop ended in an access violation that buried its message (met with an option the set-up refuses, on
the full database, where the reading takes seconds).
"""
function settle_early_factor_restores()
    tasks = lock(EARLY_FACTOR_LOCK) do
        found = collect(values(EARLY_FACTOR_RESTORES))
        empty!(EARLY_FACTOR_RESTORES)
        found
    end
    for task in tasks
        try
            wait(task)
        catch
        end
    end
    return nothing
end

function main(cli_args=ARGS; resident_cache=nothing)
    args = parse_args(cli_args)
    early_restore = early_factor_restore(args, resident_cache)
    track_cge301_reports = get(args,"cge301-integrate-reports","false") == "true"
    # (welfare decomposition) every contribution variable added up along the path, the welfare and volume files
    welfare_decomposition = get(args, "welfare-decomposition", "false") == "true"
    cge301_closure = get(args,"cge301-closure","standard")
    cge301_closure in ("standard","fixed_trade","duty_saving") || error("Unknown US closure")
    cge301_fiscal = cge301_closure != "standard"
    cge301_fiscal && !track_cge301_reports && error("Fiscal closure requires report-state integration")
    cge301_saving_change = parse(Float64,get(args,"cge301-standard-saving-change","0"))
    cge301_prior_unit = Ref{Union{Nothing,Vector{Float64}}}(nothing)
    model_dir = abspath(args["model-dir"])
    basedata_path = abspath(get(args, "basedata", joinpath(model_dir, "basedata.har")))
    parameter_path = abspath(get(args, "parameter", joinpath(model_dir, "default.prm")))
    scenario_path = abspath(args["scenario-cmf"])
    work_dir = abspath(args["work-dir"])
    output_dir = abspath(get(args, "out-dir", joinpath(work_dir, "results")))
    resume_requested = lowercase(get(args, "resume", "false")) in ("1", "true", "yes")
    resume_checkpoint_prefix = 0
    if resume_requested
        for interval_index in eachindex(parse_float_list(get(args, "intervals", "0.5,0.3,0.2")))
            isfile(joinpath(output_dir, "checkpoint_interval_$(interval_index).jls")) || break
            resume_checkpoint_prefix = interval_index
        end
    end
    coefficient_provider = lowercase(get(args, "coefficient-provider", "gempack"))
    coefficient_provider in ("gempack", "native") || error(
        "Unsupported coefficient provider $coefficient_provider",
    )
    native_tab_path = abspath(get(
        args,
        "native-tab",
        joinpath(@__DIR__, "..", "tools", "gtapv7_current", "extracted", "gtapv7.tab"),
    ))
    native_axt_path = abspath(get(args, "native-axt", joinpath(model_dir, "gtapv7.axt")))
    native_axs_path = abspath(get(args, "native-axs", joinpath(model_dir, "gtapv7.axs")))
    native_sti_path = abspath(get(args, "native-sti", joinpath(model_dir, "gtapv7.sti")))
    native_sets_path = abspath(get(args, "native-sets", joinpath(model_dir, "sets.har")))
    native_matrix_cache_text = strip(get(args, "native-matrix-cache", ""))
    native_matrix_cache_path = isempty(native_matrix_cache_text) ? "" :
        abspath(native_matrix_cache_text)
    native_matrix_cache_rebuild_value = lowercase(get(
        args,
        "native-matrix-cache-rebuild",
        "false",
    ))
    native_matrix_cache_rebuild_value in ("true", "false", "1", "0", "yes", "no") ||
        error("Invalid native-matrix-cache-rebuild value $native_matrix_cache_rebuild_value")
    native_matrix_cache_rebuild = native_matrix_cache_rebuild_value in ("true", "1", "yes")
    native_matrix_cache_rebuild && isempty(native_matrix_cache_path) && error(
        "Rebuilding the native matrix cache requires a cache path",
    )
    resident_native_matrix_cache_sources = parse(
        Int,
        get(args, "resident-native-matrix-cache-sources", "1"),
    )
    1 <= resident_native_matrix_cache_sources <= 8 || error(
        "Resident native matrix cache sources must be between one and eight",
    )
    resident_native_lane_matrix_cache_sources = parse(
        Int,
        get(args, "resident-native-lane-matrix-cache-sources", "1"),
    )
    1 <= resident_native_lane_matrix_cache_sources <= 8 || error(
        "Resident native lane matrix cache sources must be between one and eight",
    )
    native_expected_nnz = parse(Int, get(args, "native-expected-nnz", "55000000"))
    native_expected_nnz >= 0 || error("Native expected nonzeros must be nonnegative")
    refresh_mmnz = haskey(args, "refresh-mmnz") ? parse(Int, args["refresh-mmnz"]) : nothing
    refresh_mmnz === nothing || refresh_mmnz >= 0 || error("Refresh MMNZ must be nonnegative")
    backend = lowercase(get(args, "backend", haskey(args, "checkpoint") ? "pardiso-gmres" : "direct-lu"))
    eq4_parser = lowercase(get(
        args,
        "eq4-parser",
        backend == "pardiso-gmres" ? "selected" : "full",
    ))
    eq4_parser in ("selected", "full") || error("Unsupported EQ4 parser $eq4_parser")
    integrator = lowercase(get(args, "integrator", "gragg"))
    integrator in ("gragg", "dopri54", "dop853", "vern9", "gauss") || error(
        "Unsupported integrator $integrator",
    )
    state_coordinate = lowercase(get(args, "state-coordinate", "level"))
    state_coordinate in ("level", "log") || error("Unsupported state coordinate $state_coordinate")
    state_coordinate == "level" || integrator in ("gragg", "dop853", "vern9", "gauss") || error(
        "Log state coordinates currently require the Gragg, DOP853, Vern9, or Gauss integrator",
    )
    gragg_extrapolation = lowercase(get(
        args,
        "gragg-extrapolation",
        integrator == "gragg" ? "polynomial" : "legacy",
    ))
    gragg_extrapolation in ("legacy", "polynomial") || error(
        "Unsupported Gragg extrapolation mode $gragg_extrapolation",
    )
    integrator == "gragg" || gragg_extrapolation == "legacy" || error(
        "Non-default Gragg extrapolation applies only to the Gragg integrator",
    )
    gragg_endpoint_evaluations = lowercase(get(args, "gragg-endpoint-evaluations", "all"))
    gragg_endpoint_evaluations in (
        "all",
        "two-finest",
        "two-finest-order1",
        "two-finest-order2",
        "finest",
        "predict-finest-linear",
        "predict-finest-quadratic",
        "predict-finest-quadratic-h2",
        "predict-finest-quadratic-h3",
        "predict-finest-quadratic-anchor",
        "predict-finest-cubic",
        "predict-finest-quartic",
        "predict-finest-even-linear",
        "predict-finest-odd-quadratic",
        "predict-middle-quadratic",
        "predict-middle-quadratic-h2",
        "predict-middle-quadratic-h3",
        "predict-middle-quadratic-anchor",
    ) || error(
        "Unsupported Gragg endpoint evaluation mode $gragg_endpoint_evaluations",
    )
    integrator == "gragg" || gragg_endpoint_evaluations == "all" || error(
        "Reduced endpoint evaluations apply only to the Gragg integrator",
    )
    gragg_penultimate_predictor = lowercase(get(args, "gragg-penultimate-predictor", "none"))
    penultimate_prediction_order(gragg_penultimate_predictor)
    integrator == "gragg" || gragg_penultimate_predictor == "none" || error(
        "Penultimate derivative prediction applies only to the Gragg integrator",
    )
    reuse_derivative_value = lowercase(get(args, "reuse-gragg-endpoint-derivative", "false"))
    reuse_derivative_value in ("true", "false", "1", "0", "yes", "no") || error(
        "Invalid endpoint derivative reuse value $reuse_derivative_value",
    )
    reuse_gragg_endpoint_derivative = reuse_derivative_value in ("true", "1", "yes")
    integrator == "gragg" || !reuse_gragg_endpoint_derivative || error(
        "Endpoint derivative reuse applies only to the Gragg integrator",
    )
    step_counts = parse_int_list(get(args, "steps", "2,4,6"))
    intervals = parse_float_list(get(args, "intervals", "0.5,0.3,0.2"))
    abs(sum(intervals) - 1.0) <= 1e-12 || error("Intervals must sum to one")
    collocation_stages = parse(Int, get(args, "collocation-stages", "3"))
    collocation_iterations = parse(Int, get(args, "collocation-iterations", "4"))
    collocation_relaxation = parse(Float64, get(args, "collocation-relaxation", "1.0"))
    collocation_tolerance = parse(Float64, get(args, "collocation-tolerance", "0.0"))
    collocation_scaled_tolerance = parse(
        Float64,
        get(args, "collocation-scaled-tolerance", "0.0"),
    )
    collocation_adaptive_gate = parse(
        Float64,
        get(args, "collocation-adaptive-gate", "0.0"),
    )
    collocation_adaptive_gate >= 0.0 || error(
        "Collocation adaptive gate must be nonnegative",
    )
    require_collocation_scaled_tolerance_value = lowercase(get(
        args,
        "require-collocation-scaled-tolerance",
        "false",
    ))
    require_collocation_scaled_tolerance_value in (
        "true",
        "false",
        "1",
        "0",
        "yes",
        "no",
    ) || error(
        "Invalid required collocation scaled-tolerance value " *
        require_collocation_scaled_tolerance_value,
    )
    require_collocation_scaled_tolerance =
        require_collocation_scaled_tolerance_value in ("true", "1", "yes")
    rk_scaled_tolerance = parse(Float64, get(args, "rk-scaled-tolerance", "0.0"))
    require_rk_scaled_tolerance = lowercase(get(
        args,
        "require-rk-scaled-tolerance",
        "false",
    )) in ("true", "1", "yes")
    gragg_scaled_tolerance = parse(Float64, get(args, "gragg-scaled-tolerance", "0.0"))
    require_gragg_scaled_tolerance = lowercase(get(
        args,
        "require-gragg-scaled-tolerance",
        "false",
    )) in ("true", "1", "yes")
    collocation_minimum_iterations = parse(
        Int,
        get(args, "collocation-minimum-iterations", "1"),
    )
    # (version 1.2.0) sweeps beyond the schedule while the stage residual is above the limit; 0: none
    collocation_refinement_limit = parse(Float64, get(args, "collocation-refinement-limit", "0.0"))
    collocation_stage_limit = parse(Float64, get(args, "collocation-stage-limit", "0.0"))
    isfinite(collocation_stage_limit) && collocation_stage_limit >= 0 ||
        error("The collocation stage limit must be finite and nonnegative")
    collocation_stage_limit > 0 && integrator != "gauss" &&
        error("The collocation stage limit requires the Gauss integrator")
    collocation_refinement_iterations = parse(Int, get(args, "collocation-refinement-iterations", "0"))
    isfinite(collocation_refinement_limit) && collocation_refinement_limit >= 0.0 ||
        error("The refinement limit must be finite and nonnegative")
    # Give a stricter hard limit the benefit of all configured sweeps, too.
    sweep_limit = collocation_stage_limit > 0 &&
        (collocation_refinement_limit == 0 || collocation_stage_limit < collocation_refinement_limit) ?
        collocation_stage_limit : collocation_refinement_limit
    collocation_refinement_iterations >= 0 || error("The number of refinement sweeps must be nonnegative")
    collocation_acceleration = lowercase(get(args, "collocation-acceleration", "none"))
    collocation_anderson_depth = parse(Int, get(args, "collocation-anderson-depth", "3"))
    collocation_anderson_start = parse(Int, get(args, "collocation-anderson-start", "3"))
    collocation_anderson_regularization = parse(
        Float64,
        get(args, "collocation-anderson-regularization", "1e-12"),
    )
    collocation_anderson_coefficient_limit = parse(
        Float64,
        get(args, "collocation-anderson-coefficient-limit", "10.0"),
    )
    collocation_system_reuse_iterations = Set(parse_int_list(get(
        args,
        "collocation-system-reuse-iterations",
        "",
    )))
    collocation_system_predict_iterations = Set(parse_int_list(get(
        args,
        "collocation-system-predict-iterations",
        "",
    )))
    collocation_system_prediction_fraction = parse(
        Float64,
        get(args, "collocation-system-prediction-fraction", "1.0"),
    )
    -1.0 <= collocation_system_prediction_fraction <= 1.0 || error(
        "The collocation system prediction fraction must be in [-1, 1]",
    )
    collocation_iteration_schedules = haskey(args, "collocation-iteration-schedules") ?
        parse_int_list(args["collocation-iteration-schedules"]) :
        fill(collocation_iterations, length(intervals))
    collocation_dense_predictor_value = lowercase(get(
        args,
        "collocation-dense-predictor",
        "false",
    ))
    collocation_dense_predictor_value in ("true", "false", "1", "0", "yes", "no") || error(
        "Invalid collocation dense predictor value $collocation_dense_predictor_value",
    )
    collocation_dense_predictor = collocation_dense_predictor_value in ("true", "1", "yes")
    collocation_accelerated_endpoint_value = lowercase(get(
        args,
        "collocation-accelerated-endpoint",
        "false",
    ))
    collocation_accelerated_endpoint_value in ("true", "false", "1", "0", "yes", "no") ||
        error("Invalid collocation accelerated endpoint value $collocation_accelerated_endpoint_value")
    collocation_accelerated_endpoint = collocation_accelerated_endpoint_value in (
        "true",
        "1",
        "yes",
    )
    collocation_stage_predictor = lowercase(get(args, "collocation-stage-predictor", "dense"))
    collocation_stage_predictor in ("dense", "endpoint") || error(
        "Unsupported collocation stage predictor $collocation_stage_predictor",
    )
    collocation_initial_predictor = lowercase(get(
        args,
        "collocation-initial-predictor",
        "euler",
    ))
    collocation_initial_predictor in ("euler", "frozen-gauss") || error(
        "Unsupported collocation initial predictor $collocation_initial_predictor",
    )
    collocation_frozen_secant_correction = parse(
        Float64,
        get(args, "collocation-frozen-secant-correction", "0.0"),
    )
    0.0 <= collocation_frozen_secant_correction <= 0.25 || error(
        "The frozen Gauss secant correction must be in [0, 0.25]",
    )
    collocation_frozen_secant_correction == 0.0 ||
        collocation_initial_predictor == "frozen-gauss" || error(
            "The frozen secant correction requires the frozen Gauss initial predictor",
        )
    collocation_stages in 2:8 || error("Collocation stages must be between two and eight")
    collocation_iterations >= 1 || error("Collocation iterations must be positive")
    length(collocation_iteration_schedules) == length(intervals) || error(
        "Collocation iteration schedules must match the number of intervals",
    )
    all(>=(1), collocation_iteration_schedules) || error(
        "Collocation iteration schedules must be positive",
    )
    0.0 < collocation_relaxation <= 1.0 || error(
        "Collocation relaxation must be in (0, 1]",
    )
    collocation_tolerance >= 0.0 || error("Collocation tolerance must be nonnegative")
    collocation_scaled_tolerance >= 0.0 || error(
        "Collocation scaled tolerance must be nonnegative",
    )
    !require_collocation_scaled_tolerance || collocation_scaled_tolerance > 0.0 || error(
        "A positive collocation scaled tolerance is required when enforcement is enabled",
    )
    rk_scaled_tolerance >= 0.0 || error("RK scaled tolerance must be nonnegative")
    !require_rk_scaled_tolerance || rk_scaled_tolerance > 0.0 || error(
        "A positive RK scaled tolerance is required when enforcement is enabled",
    )
    gragg_scaled_tolerance >= 0.0 || error("Gragg scaled tolerance must be nonnegative")
    !require_gragg_scaled_tolerance || gragg_scaled_tolerance > 0.0 || error(
        "A positive Gragg scaled tolerance is required when enforcement is enabled",
    )
    collocation_minimum_iterations >= 1 || error(
        "Collocation minimum iterations must be positive",
    )
    collocation_acceleration in ("none", "anderson") || error(
        "Unsupported collocation acceleration $collocation_acceleration",
    )
    collocation_anderson_depth >= 2 || error("Anderson depth must be at least two")
    collocation_anderson_start >= 2 || error("Anderson start iteration must be at least two")
    collocation_anderson_regularization >= 0.0 || error(
        "Anderson regularization must be nonnegative",
    )
    collocation_anderson_coefficient_limit >= 1.0 || error(
        "Anderson coefficient limit must be at least one",
    )
    all(
        iteration -> 2 <= iteration < collocation_iterations,
        collocation_system_reuse_iterations,
    ) || error(
        "Collocation system reuse iterations must be after the first and before the final sweep",
    )
    integrator == "gauss" || isempty(collocation_system_reuse_iterations) || error(
        "Collocation system reuse applies only to the Gauss integrator",
    )
    all(
        iteration -> 2 <= iteration <= collocation_iterations,
        collocation_system_predict_iterations,
    ) || error(
        "Collocation system prediction iterations must follow the first sweep and not exceed the configured sweep count",
    )
    isempty(intersect(
        collocation_system_reuse_iterations,
        collocation_system_predict_iterations,
    )) || error("A collocation sweep cannot both reuse and predict coefficient systems")
    isempty(collocation_system_predict_iterations) || !(2 in collocation_system_reuse_iterations) ||
        error("The second collocation sweep cannot both reuse and predict its system")
    integrator == "gauss" || isempty(collocation_system_predict_iterations) || error(
        "Collocation system prediction applies only to the Gauss integrator",
    )
    integrator == "gauss" || !collocation_dense_predictor || error(
        "The collocation dense predictor applies only to the Gauss integrator",
    )
    integrator == "gauss" || collocation_initial_predictor == "euler" || error(
        "The collocation initial predictor applies only to the Gauss integrator",
    )
    integrator == "gauss" || !collocation_accelerated_endpoint || error(
        "The accelerated collocation endpoint applies only to the Gauss integrator",
    )
    !collocation_accelerated_endpoint || collocation_acceleration == "anderson" || error(
        "The accelerated collocation endpoint requires Anderson acceleration",
    )
    !collocation_accelerated_endpoint || collocation_relaxation == 1.0 || error(
        "The accelerated collocation endpoint requires unit relaxation",
    )
    gragg_endpoint_schedules = haskey(args, "gragg-endpoint-schedules") ?
        parse_string_list(args["gragg-endpoint-schedules"]) :
        fill(gragg_endpoint_evaluations, length(intervals))
    length(gragg_endpoint_schedules) == length(intervals) || error(
        "Gragg endpoint schedules must match the number of intervals",
    )
    all(
        mode -> mode in (
            "all",
            "two-finest",
            "two-finest-order1",
            "two-finest-order2",
            "finest",
            "predict-finest-linear",
            "predict-finest-quadratic",
            "predict-finest-quadratic-h2",
            "predict-finest-quadratic-h3",
            "predict-finest-quadratic-anchor",
            "predict-finest-cubic",
            "predict-finest-quartic",
            "predict-finest-even-linear",
            "predict-finest-odd-quadratic",
            "predict-middle-quadratic",
            "predict-middle-quadratic-h2",
            "predict-middle-quadratic-h3",
            "predict-middle-quadratic-anchor",
        ),
        gragg_endpoint_schedules,
    ) || error("Unsupported mode in Gragg endpoint schedules")
    gragg_penultimate_schedules = haskey(args, "gragg-penultimate-schedules") ?
        parse_string_list(args["gragg-penultimate-schedules"]) :
        fill(gragg_penultimate_predictor, length(intervals))
    length(gragg_penultimate_schedules) == length(intervals) || error(
        "Gragg penultimate schedules must match the number of intervals",
    )
    foreach(penultimate_prediction_order, gragg_penultimate_schedules)
    integrator == "gragg" || all(==("none"), gragg_penultimate_schedules) || error(
        "Penultimate derivative schedules apply only to the Gragg integrator",
    )
    step_schedules = haskey(args, "step-schedules") ?
        parse_int_schedules(args["step-schedules"]) :
        [copy(step_counts) for _ in intervals]
    if integrator == "gragg"
        length(step_schedules) == length(intervals) || error(
            "Gragg step schedules must match the number of intervals",
        )
        for (interval_index, schedule) in enumerate(step_schedules)
            length(schedule) >= 2 || error(
                "Gragg interval $interval_index requires at least two step counts",
            )
            issorted(schedule) && length(unique(schedule)) == length(schedule) || error(
                "Gragg interval $interval_index step counts must be unique and increasing",
            )
            all(iseven, schedule) || error(
                "Modified-midpoint Gragg interval $interval_index step counts must be even",
            )
        end
    elseif haskey(args, "step-schedules")
        error("Step schedules apply only to the Gragg integrator")
    end
    threads = parse(Int, get(args, "threads", "4"))
    blas_threads = parse(Int, get(args, "blas-threads", string(BLAS.get_num_threads())))
    blas_threads >= 1 || error("BLAS thread count must be positive")
    BLAS.set_num_threads(blas_threads)
    gmres_tolerance = parse(Float64, get(args, "gmres-tolerance", "1e-7"))
    gmres_tolerance > 0.0 || error("GMRES tolerance must be positive")
    has_common_collocation_gmres_schedule = haskey(
        args,
        "collocation-gmres-tolerance-schedule",
    )
    has_interval_collocation_gmres_schedules = haskey(
        args,
        "collocation-gmres-tolerance-schedules",
    )
    !(has_common_collocation_gmres_schedule && has_interval_collocation_gmres_schedules) ||
        error("Specify either a common or interval-specific collocation GMRES schedule")
    collocation_gmres_tolerance_schedules = if has_interval_collocation_gmres_schedules
        parse_float_schedules(args["collocation-gmres-tolerance-schedules"])
    elseif has_common_collocation_gmres_schedule
        common_schedule = parse_float_list(args["collocation-gmres-tolerance-schedule"])
        length(common_schedule) == maximum(collocation_iteration_schedules) || error(
            "The common collocation GMRES tolerance schedule must match the maximum sweep count",
        )
        [common_schedule[1:iterations] for iterations in collocation_iteration_schedules]
    else
        [fill(gmres_tolerance, iterations) for iterations in collocation_iteration_schedules]
    end
    length(collocation_gmres_tolerance_schedules) == length(intervals) || error(
        "Collocation GMRES tolerance schedules must match the number of intervals",
    )
    for (interval_index, schedule) in enumerate(collocation_gmres_tolerance_schedules)
        length(schedule) == collocation_iteration_schedules[interval_index] || error(
            "Collocation GMRES tolerance schedule $interval_index must match its sweep count",
        )
        all(tolerance -> isfinite(tolerance) && tolerance > 0.0, schedule) || error(
            "Collocation GMRES tolerances must be finite and positive",
        )
        if interval_index > resume_checkpoint_prefix
            all(tolerance -> tolerance >= gmres_tolerance, schedule) || error(
                "Active collocation GMRES tolerances cannot be tighter than the final tolerance",
            )
            all(eachindex(schedule)) do iteration
                accepted_sweep = iteration == length(schedule) ||
                    iteration >= collocation_minimum_iterations
                !accepted_sweep || schedule[iteration] == gmres_tolerance
            end || error(
                "Every active collocation sweep eligible for acceptance must use the final GMRES tolerance",
            )
        end
    end
    integrator == "gauss" || !(
        has_common_collocation_gmres_schedule || has_interval_collocation_gmres_schedules
    ) || error("Collocation GMRES tolerance schedules apply only to the Gauss integrator")
    collocation_gmres_tolerance_schedules_string = join(
        (join(schedule, ',') for schedule in collocation_gmres_tolerance_schedules),
        ';',
    )
    gmres_restart = parse(Int, get(args, "gmres-restart", "20"))
    gmres_maxiter = parse(Int, get(args, "gmres-maxiter", "40"))
    pardiso_batch_size = parse(Int, get(args, "pardiso-batch-size", "1"))
    pardiso_batch_wait_ms = parse(Float64, get(args, "pardiso-batch-wait-ms", "2.0"))
    pardiso_batch_thread_counts = parse_int_list(get(
        args,
        "pardiso-batch-thread-counts",
        "",
    ))
    pardiso_preconditioner_refinement = parse(
        Int,
        get(args, "pardiso-preconditioner-refinement", "1"),
    )
    secondary_preconditioner_artifact = strip(get(
        args,
        "secondary-preconditioner-artifact",
        "",
    ))
    secondary_checkpoint = strip(get(args, "secondary-checkpoint", ""))
    secondary_switch_lambda = parse(
        Float64,
        get(args, "secondary-switch-lambda", "0.5"),
    )
    isempty(secondary_preconditioner_artifact) == isempty(secondary_checkpoint) || error(
        "Secondary preconditioner artifact and checkpoint must be supplied together",
    )
    0.0 <= secondary_switch_lambda <= 1.0 || error(
        "Secondary preconditioner switch lambda must be between zero and one",
    )
    closure_low_rank_batch_size = parse(
        Int,
        get(args, "closure-low-rank-batch-size", "8"),
    )
    closure_low_rank_validation_tolerance = parse(
        Float64,
        get(args, "closure-low-rank-validation-tolerance", "1e-3"),
    )
    closure_low_rank_block_solve = lowercase(get(
        args,
        "closure-low-rank-block-solve",
        "false",
    )) in ("1", "true", "yes")
    closure_low_rank_cache_path = strip(get(args, "closure-low-rank-cache", ""))
    closure_low_rank_cache_rebuild = lowercase(get(
        args,
        "closure-low-rank-cache-rebuild",
        "false",
    )) in ("1", "true", "yes")
    pardiso_batch_size >= 1 || error("PARDISO batch size must be positive")
    pardiso_batch_wait_ms >= 0.0 || error("PARDISO batch wait must be nonnegative")
    isempty(pardiso_batch_thread_counts) ||
        length(pardiso_batch_thread_counts) == pardiso_batch_size || error(
            "PARDISO batch thread counts must match the batch size",
        )
    all(>=(1), pardiso_batch_thread_counts) || error(
        "PARDISO batch thread counts must be positive",
    )
    pardiso_preconditioner_refinement >= 0 || error(
        "PARDISO preconditioner refinement must be nonnegative",
    )
    closure_low_rank_batch_size >= 1 || error(
        "Closure low-rank batch size must be positive",
    )
    closure_low_rank_validation_tolerance > 0.0 || error(
        "Closure low-rank validation tolerance must be positive",
    )
    closure_low_rank_cache_rebuild && isempty(closure_low_rank_cache_path) && error(
        "Closure low-rank cache rebuild requires a cache path",
    )
    gmres_warm_start = lowercase(get(args, "gmres-warm-start", "false")) in (
        "true",
        "1",
        "yes",
    )
    gmres_warm_start_rejection_factor = parse(
        Float64,
        get(args, "gmres-warm-start-rejection-factor", "1.0"),
    )
    gmres_warm_start_rejection_factor > 0.0 || error(
        "GMRES warm-start rejection factor must be positive",
    )
    gmres_warm_start_mode = lowercase(get(args, "gmres-warm-start-mode", "stage"))
    gmres_warm_start_mode in ("stage", "nearest-lambda", "polynomial") || error(
        "GMRES warm-start mode must be stage, nearest-lambda or polynomial",
    )
    gmres_warm_start_points = parse(Int, get(args, "gmres-warm-start-points", "3"))
    1 <= gmres_warm_start_points <= 6 || error("GMRES warm-start points must be between one and six")
    gmres_warm_start_mode == "stage" || gmres_warm_start || error(
        "Nearest-lambda GMRES warm starts require warm starts to be enabled",
    )
    gmres_reuse_workspace = lowercase(get(args, "gmres-reuse-workspace", "false")) in (
        "true",
        "1",
        "yes",
    )
    gmres_flexible = lowercase(get(args, "gmres-flexible", "false")) in (
        "true",
        "1",
        "yes",
    )
    gmres_recycle_depth = parse(Int, get(args, "gmres-recycle-depth", "0"))
    # (kept directions) room in the store of directions that the linear solves of a run leave for later ones; 0: none
    gmres_kept_directions = parse(Int, get(args, "gmres-kept-directions", "0"))
    gmres_kept_directions >= 0 || error("gmres-kept-directions takes a number from 0 up")
    # a store that is full gets room for as many again, up to this many in all (default: no more room)
    gmres_kept_directions_most = parse(Int, get(args, "gmres-kept-directions-most", string(gmres_kept_directions)))
    gmres_kept_directions_most >= gmres_kept_directions || error(
        "gmres-kept-directions-most cannot be below gmres-kept-directions",
    )
    # (every equation by its size, gtap_pardiso_gmres.jl) the norm in which the residual of a linear solve is
    # measured and made small: plain, or with every equation divided by the size of its row
    gmres_residual_norm = lowercase(get(args, "gmres-residual-norm", "plain"))
    gmres_residual_norm in ("plain", "rows") || error("gmres-residual-norm is plain or rows")
    gmres_recycle_scope = lowercase(get(args, "gmres-recycle-scope", "stage"))
    gmres_recycle_coefficient_limit = parse(
        Float64,
        get(args, "gmres-recycle-coefficient-limit", "2.0"),
    )
    0 <= gmres_recycle_depth <= 4 || error("GMRES recycle depth must be between zero and four")
    gmres_recycle_scope in ("stage", "global") || error(
        "GMRES recycle scope must be stage or global",
    )
    gmres_recycle_coefficient_limit > 0.0 || error(
        "GMRES recycle coefficient limit must be positive",
    )
    gmres_recycle_depth == 0 || gmres_warm_start || error(
        "GMRES solution recycling requires GMRES warm starts",
    )
    gmres_deflation_count = parse(Int, get(args, "gmres-deflation-count", "0"))
    gmres_deflation_scope = lowercase(get(args, "gmres-deflation-scope", "global"))
    0 <= gmres_deflation_count <= 16 || error(
        "GMRES deflation count must be between zero and sixteen",
    )
    gmres_deflation_scope in ("stage", "global") || error(
        "GMRES deflation scope must be stage or global",
    )
    gmres_deflation_count == 0 || gmres_flexible || error(
        "GMRES Krylov deflation requires flexible GMRES",
    )
    gmres_lock_scope = lowercase(get(args, "gmres-lock-scope", "full"))
    gmres_lock_scope in ("full", "preconditioner") || error(
        "Unsupported GMRES lock scope $gmres_lock_scope",
    )
    coefficient_prediction_evals = Set(parse_int_list(get(args, "coefficient-prediction-evals", "")))
    all(evaluation -> evaluation >= 1, coefficient_prediction_evals) || error(
        "Coefficient prediction evaluations must be positive",
    )
    trajectory_workers = parse(Int, get(args, "trajectory-workers", "1"))
    trajectory_scheduling = lowercase(get(args, "trajectory-scheduling", "eager"))
    trajectory_scheduling in ("eager", "balanced") || error(
        "Unsupported trajectory scheduling mode $trajectory_scheduling",
    )
    trajectory_workers >= 1 || error("Trajectory workers must be at least one")
    stage_batch = lowercase(get(args, "collocation-stage-batch", "false")) in ("true", "1", "yes")
    # the stages of a sweep one behind the other instead of side by side: "auto" is on for a factor by rows
    stage_pipeline_request = lowercase(get(args, "collocation-stage-pipeline", "auto"))
    stage_pipeline_request in ("auto", "true", "false") || error(
        "collocation-stage-pipeline takes auto, true or false",
    )
    stage_pipeline = false
    # tolerance of the linear solve of the frozen first predictor (default: the tolerance of every other solve)
    collocation_frozen_predictor_tolerance = haskey(args, "collocation-frozen-predictor-tolerance") ?
        parse(Float64, args["collocation-frozen-predictor-tolerance"]) : nothing
    collocation_frozen_predictor_tolerance === nothing ||
        0.0 < collocation_frozen_predictor_tolerance < 1.0 || error(
            "The frozen-predictor tolerance must be between zero and one",
        )
    refresh_cpu_ids = parse_int_list(get(args, "refresh-cpu-ids", ""))
    all(cpu -> 0 <= cpu < Sys.CPU_THREADS, refresh_cpu_ids) || error(
        "Refresh CPU IDs must be between zero and $(Sys.CPU_THREADS - 1)",
    )
    !isempty(refresh_cpu_ids) && length(refresh_cpu_ids) < trajectory_workers && error(
        "Refresh CPU IDs must provide at least one CPU per trajectory worker",
    )
    refresh_high_priority_value = lowercase(get(args, "refresh-high-priority", "false"))
    refresh_high_priority_value in ("true", "false", "1", "0", "yes", "no") || error(
        "Invalid refresh high-priority value $refresh_high_priority_value",
    )
    refresh_high_priority = refresh_high_priority_value in ("true", "1", "yes")
    factor_refresh_cycling_value = lowercase(get(args, "factor-refresh-cycling", "false"))
    factor_refresh_cycling_value in ("true", "false", "1", "0", "yes", "no") || error(
        "Invalid factor refresh cycling value $factor_refresh_cycling_value",
    )
    factor_refresh_cycling = factor_refresh_cycling_value in ("true", "1", "yes")
    synchronize_parallel_solves_value = lowercase(get(
        args,
        "synchronize-parallel-solves",
        "false",
    ))
    synchronize_parallel_solves_value in ("true", "false", "1", "0", "yes", "no") ||
        error("Invalid synchronize-parallel-solves value $synchronize_parallel_solves_value")
    synchronize_parallel_solves = synchronize_parallel_solves_value in ("true", "1", "yes")
    synchronize_parallel_solves && trajectory_workers < collocation_stages && error(
        "Synchronized parallel solves require at least one trajectory worker per collocation stage",
    )
    has_secondary_preconditioner = !isempty(secondary_preconditioner_artifact)
    has_secondary_preconditioner && backend != "pardiso-gmres" && error(
        "A secondary preconditioner requires the PARDISO-GMRES backend",
    )
    has_secondary_preconditioner && pardiso_batch_size > 1 && error(
        "A secondary preconditioner is incompatible with batched PARDISO",
    )
    has_secondary_preconditioner && factor_refresh_cycling && error(
        "A secondary preconditioner is incompatible with factor refresh cycling",
    )
    has_secondary_preconditioner && haskey(args, "preconditioner-artifact") && error(
        "A secondary preconditioner is not yet compatible with closure low-rank preconditioning",
    )
    haskey(args, "preconditioner-artifact") && factor_refresh_cycling && error(
        "Closure low-rank preconditioning is incompatible with factor refresh cycling",
    )
    if trajectory_workers > 1
        integrator in ("gragg", "gauss") || error(
            "Trajectory workers apply only to the Gragg and Gauss integrators",
        )
        Threads.nthreads() >= trajectory_workers || error(
            "Julia has $(Threads.nthreads()) threads but $trajectory_workers trajectory workers were requested",
        )
    end
    if factor_refresh_cycling
        backend == "pardiso-gmres" || error(
            "Factor refresh cycling requires the PARDISO-GMRES backend",
        )
        integrator == "gauss" || error("Factor refresh cycling currently requires Gauss collocation")
        trajectory_workers >= collocation_stages || error(
            "Factor refresh cycling requires at least one trajectory worker per collocation stage",
        )
        pardiso_batch_size == 1 || error(
            "Factor refresh cycling is incompatible with the batched PARDISO broker",
        )
    end
    if stage_batch
        integrator == "gauss" || error("Stage batching requires Gauss collocation")
        backend == "pardiso-gmres" || error("Stage batching requires the PARDISO-GMRES backend")
        coefficient_provider == "native" || error(
            "Stage batching requires the native coefficient provider",
        )
        trajectory_workers == collocation_stages || error(
            "Stage batching requires trajectory-workers equal to the number of collocation stages",
        )
        pardiso_batch_size == collocation_stages || error(
            "Stage batching requires pardiso-batch-size equal to the number of collocation stages",
        )
        cge301_fiscal && error("Stage batching is not available with the fiscal closure")
        factor_refresh_cycling && error("Stage batching is incompatible with factor refresh cycling")
        (isempty(coefficient_prediction_evals) && isempty(collocation_system_reuse_iterations) &&
            isempty(collocation_system_predict_iterations)) || error(
            "Stage batching is incompatible with coefficient prediction and system reuse",
        )
    end
    resume = resume_requested
    allow_integrator_change_on_resume = lowercase(get(
        args,
        "allow-integrator-change-on-resume",
        "false",
    )) in ("1", "true", "yes")
    write_interval_checkpoints = lowercase(get(
        args,
        "write-interval-checkpoints",
        "true",
    )) in ("1", "true", "yes")
    stop_after_interval = parse(Int, get(args, "stop-after-interval", "0"))
    0 <= stop_after_interval <= length(intervals) || error(
        "Stop-after interval must be zero or an interval index between one and $(length(intervals))",
    )
    stop_after_interval == 0 || write_interval_checkpoints || error(
        "Stopping at an interval boundary requires interval checkpoints",
    )

    mkpath(work_dir)
    mkpath(output_dir)
    if coefficient_provider == "gempack"
        copy_model_assets(model_dir, work_dir)
        prepare_refresh_cmf(
            scenario_path,
            joinpath(work_dir, "refresh.cmf");
            refresh_mmnz=refresh_mmnz,
        )
    end
    trajectory_lanes = String[]
    refresh_cpu_by_lane = Dict{String,Union{Nothing,Int}}(
        abspath(work_dir) => (isempty(refresh_cpu_ids) ? nothing : refresh_cpu_ids[1]),
    )
    if trajectory_workers > 1
        for lane_index in 1:trajectory_workers
            lane = joinpath(work_dir, "trajectory_lane_$(lpad(lane_index, 2, '0'))")
            if coefficient_provider == "gempack"
                copy_model_assets(model_dir, lane)
                prepare_refresh_cmf(
                    scenario_path,
                    joinpath(lane, "refresh.cmf");
                    refresh_mmnz=refresh_mmnz,
                )
            else
                mkpath(lane)
            end
            push!(trajectory_lanes, lane)
            refresh_cpu_by_lane[abspath(lane)] = isempty(refresh_cpu_ids) ?
                nothing : refresh_cpu_ids[lane_index]
        end
        println(
            "parallel $integrator evaluations: workers=$trajectory_workers " *
            "julia_threads=$(Threads.nthreads()) scheduling=$trajectory_scheduling",
        )
    end
    context_key = resident_file_key(basedata_path, parameter_path)
    context = if resident_cache !== nothing && haskey(resident_cache.contexts, context_key)
        resident_cache.contexts[context_key]
    else
        loaded_context = StateContext(basedata_path, parameter_path)
        resident_cache === nothing || (resident_cache.contexts[context_key] = loaded_context)
        loaded_context
    end
    track_cge301_reports && !any(==("usa"), lowercase.(context.regions)) && error(
        "the integrated reports hold the imports of the region usa by source, and this database has no region of that name")
    initial_data = state_values(context.data_template)
    initialize_auxiliary_welfare_state!(context, initial_data)
    write_har_state(context.data_template, initial_data, joinpath(work_dir, "stage.har"))
    exogenous_names = parse_cmf_exogenous(scenario_path)
    closure_swaps = parse_cmf_swaps(scenario_path)
    original_shocks = parse_cmf_shocks(scenario_path)
    if cge301_fiscal
        any(s->s.variable=="dpsave", original_shocks) && error("US saving parameter is selected endogenously by the fiscal closure")
        push!(original_shocks,(variable="dpsave",labels=["USA"],value=0.0))
    end
    shock_path = lowercase(get(args, "shock-path", "level"))
    shock_path in (
        "level",
        "geometric",
        "piecewise-geometric",
        "piecewise-smooth-geometric",
    ) || error(
        "Unsupported shock path $shock_path",
    )
    shock_path_switch_lambda = parse(Float64, get(args, "shock-path-switch-lambda", "0.25"))
    shock_path_transition_lambda = parse(
        Float64,
        get(args, "shock-path-transition-lambda", "0.125"),
    )
    if shock_path in ("piecewise-geometric", "piecewise-smooth-geometric")
        0.0 < shock_path_switch_lambda < 1.0 || error(
            "A piecewise shock-path switch must be strictly between zero and one",
        )
    end
    if shock_path == "piecewise-smooth-geometric"
        0.0 < shock_path_transition_lambda <= 1.0 - shock_path_switch_lambda || error(
            "The smooth shock-path transition must be positive and end by lambda one",
        )
    end

    base_system = nothing
    refresh_template = nothing
    factor = nothing
    secondary_factor = nothing
    secondary_preconditioner_system = nothing
    secondary_preconditioner_metadata = nothing
    factor_broker = nothing
    closure_preconditioner = nothing
    closure_low_rank_cache_status = "not_applicable"
    closure_low_rank_cache_seconds = 0.0
    artifact_metadata = nothing
    preconditioner_artifact_metadata = nothing
    preconditioner_artifact_mode = "same_artifact"
    factor_checkpoint_dir = ""
    setup_rows = NamedTuple[]
    native_provider = nothing
    native_provider_by_lane = Dict{String,Any}()
    native_provider_locks = IdDict{Any,ReentrantLock}()
    if coefficient_provider == "native"
        native_prepare_timings = Dict{Symbol,Float64}()
        native_key = resident_file_key(
            native_axt_path,
            native_axs_path,
            native_tab_path,
            native_sti_path,
            native_sets_path,
            basedata_path,
            parameter_path,
        )
        native_cache_hit = resident_cache !== nothing && haskey(
            resident_cache.native_providers,
            native_key,
        )
        seconds = @elapsed begin
            if native_cache_hit
                native_provider = resident_cache.native_providers[native_key]
            else
                native_provider = prepare_native_condensed_provider(
                    native_axt_path,
                    native_axs_path,
                    native_tab_path,
                    native_sti_path,
                    native_sets_path,
                    basedata_path,
                    parameter_path,
                    timings=native_prepare_timings,
                )
                resident_cache === nothing || (
                    resident_cache.native_providers[native_key] = native_provider
                )
            end
        end
        # (own text) what the run carries of the welfare block starts from the initial formulas of the model file
        first_welfare_values!(initial_data, native_provider)
        native_prepare_detail = isempty(native_prepare_timings) ? "" :
            " phases=" * join((
                "$(name):$(round(native_prepare_timings[name]; digits=3))"
                for name in sort!(collect(keys(native_prepare_timings)); by=String)
            ), ';')
        push!(setup_rows, (
            stage="prepare_native_coefficients",
            seconds=seconds,
            note="blocks=$(native_provider.static_pass.block_count + native_provider.submatrix_pass.block_count) " *
                "submatrix_partitions=$(length(native_provider.submatrix_pass.partition_runs)) " *
                "threaded_formulas=$(native_provider.state.generated_formula_pass.threaded_formula_count) " *
                "formula_partitions=$(length(native_provider.state.generated_formula_pass.partition_runs)) " *
                "julia_threads=$(Threads.nthreads()) resident_hit=$native_cache_hit " *
                "gempack_runtime=false$native_prepare_detail",
        ))
        requested_native_cache = isempty(native_matrix_cache_path) ? "" :
            abspath(native_matrix_cache_path)
        if !native_matrix_cache_rebuild && !isempty(requested_native_cache) &&
            isfile(requested_native_cache)
            native_cache_state = :disk
            retained_native_sources = 1
            cache_seconds = @elapsed begin
                if resident_cache === nothing
                    native_cache_state = native_provider.matrix_cache !== nothing &&
                        native_provider.matrix_cache_source == requested_native_cache ?
                        :active : :disk
                    native_cache_state == :active || load_native_condensed_matrix_cache!(
                        native_provider,
                        requested_native_cache,
                    )
                else
                    native_cache_state, retained_native_sources =
                        activate_resident_native_matrix_cache!(
                            resident_cache,
                            native_provider,
                            requested_native_cache,
                            resident_native_matrix_cache_sources,
                        )
                end
            end
            push!(setup_rows, (
                stage="load_native_matrix_cache",
                seconds=cache_seconds,
                note="path=$requested_native_cache bytes=$(filesize(requested_native_cache)) " *
                    "resident_source_hit=$(native_cache_state != :disk) " *
                    "resident_source_state=$native_cache_state " *
                    "retained_sources=$retained_native_sources",
            ))
        end
        native_baseline_system = nothing
        seconds = @elapsed native_baseline_system = evaluate_native_condensed_system(
            native_provider,
            initial_data;
            exogenous_names=exogenous_names,
            closure_swaps=closure_swaps,
            required_exogenous_shocks=original_shocks,
            expected_nnz=native_expected_nnz,
            at_start=true,
        )
        # (guard) the structure was read from a prepared folder: what it holds back has to be that of this database
        isempty(native_provider.matrix_cache_source) ||
            refuse_another_guard(native_provider, native_baseline_system, native_provider.matrix_cache_source)
        native_warm_detail = join((
            "$(name):$(round(native_provider.last_timings[name]; digits=3))"
            for name in sort!(collect(keys(native_provider.last_timings)); by=String)
        ), ';')
        push!(setup_rows, (
            stage="warm_native_coefficients",
            seconds=seconds,
            note="rows=$(size(native_baseline_system.matrix, 1)) " *
                "nnz=$(nnz(native_baseline_system.matrix)) " *
                "shock_columns=$(size(native_baseline_system.exogenous_matrix, 2)) " *
                "raw_entries=$(length(native_provider.matrix_cache.selected.raw_values)) " *
                "duplicate_entries=$(native_provider.matrix_cache.selected.has_duplicate_entries) " *
                "phases=$native_warm_detail",
        ))
        if !native_cache_hit && native_matrix_cache_rebuild
            cache_bytes = 0
            cache_seconds = @elapsed cache_bytes = save_native_condensed_matrix_cache(
                native_provider,
                native_matrix_cache_path,
            )
            push!(setup_rows, (
                stage="save_native_matrix_cache",
                seconds=cache_seconds,
                note="path=$native_matrix_cache_path bytes=$cache_bytes",
            ))
        end
        native_provider_by_lane[abspath(work_dir)] = native_provider
        native_provider_locks[native_provider] = ReentrantLock()
        if trajectory_workers > 1
            lane_pool_key = (:native_lane_pool, native_key, trajectory_workers, stage_batch)
            lane_pool_hit = resident_cache !== nothing && haskey(
                resident_cache.native_providers,
                lane_pool_key,
            )
            lane_pool_hit || GC.gc(true)
            lane_providers = Any[]
            lane_cache_loads = 0
            lane_cache_restores = 0
            clone_seconds = @elapsed begin
                lane_providers = if lane_pool_hit
                    resident_cache.native_providers[lane_pool_key]
                else
                    providers = Any[native_provider]
                    append!(providers, (
                        # stage batching: every worker uses the one provider, in turn
                        (stage_batch ? native_provider : clone_native_condensed_provider(native_provider))
                        for _ in 2:trajectory_workers
                    ))
                    resident_cache === nothing || (
                        resident_cache.native_providers[lane_pool_key] = providers
                    )
                    providers
                end
                length(lane_providers) == trajectory_workers || error(
                    "Resident native lane pool has the wrong worker count",
                )
                lane_providers[1] === native_provider || error(
                    "Resident native lane pool does not share the base provider",
                )
                if !isempty(native_provider.matrix_cache_source)
                    for lane_provider in lane_providers[2:end]
                        lane_provider === native_provider && continue
                        if resident_cache === nothing
                            lane_provider.matrix_cache_source ==
                                native_provider.matrix_cache_source && continue
                            load_native_condensed_matrix_cache!(
                                lane_provider,
                                native_provider.matrix_cache_source,
                            )
                            lane_cache_loads += 1
                        else
                            state, _ = activate_resident_native_matrix_cache!(
                                resident_cache,
                                lane_provider,
                                native_provider.matrix_cache_source,
                                resident_native_lane_matrix_cache_sources,
                            )
                            state == :disk && (lane_cache_loads += 1)
                            state == :resident && (lane_cache_restores += 1)
                        end
                    end
                end
                for (lane, lane_provider) in zip(trajectory_lanes, lane_providers)
                    native_provider_by_lane[abspath(lane)] = lane_provider
                    get!(native_provider_locks, lane_provider) do
                        ReentrantLock()
                    end
                end
            end
            push!(setup_rows, (
                stage="clone_native_coefficient_lanes",
                seconds=clone_seconds,
                note="workers=$trajectory_workers independent_clones=$(stage_batch ? 0 : trajectory_workers - 1) " *
                    "resident_hit=$lane_pool_hit matrix_cache_loads=$lane_cache_loads " *
                    "matrix_cache_restores=$lane_cache_restores " *
                    "matrix_cache_source=$(native_provider.matrix_cache_source)",
            ))
        end
        if backend == "direct-lu"
            base_system = native_baseline_system
        end
    end
    for shock in original_shocks
        is_change_variable(shock.variable, native_provider) || shock.value > -100.0 ||
            error("A percentage shock reaches or crosses zero")
    end
    if backend == "pardiso-gmres"
        artifact_dir = abspath(args["artifact"])
        checkpoint_dir = abspath(args["checkpoint"])
        metadata = nothing
        artifact_cache_hit = resident_cache !== nothing && haskey(
            resident_cache.artifacts,
            artifact_dir,
        )
        seconds = @elapsed begin
            if artifact_cache_hit
                base_system, metadata = resident_cache.artifacts[artifact_dir]
            else
                base_system, metadata = coefficient_provider == "native" ?
                    setup_artifact(artifact_dir,early_restore) : load_condensed_artifact(artifact_dir)
                # (database of a prepared folder) once for a folder in a process
                coefficient_provider == "native" && refuse_prepared_for_another(artifact_dir, base_system, metadata,
                    native_baseline_system, basedata_path, parameter_path, native_sets_path)
                resident_cache === nothing || (
                    resident_cache.artifacts[artifact_dir] = (base_system, metadata)
                )
            end
        end
        artifact_load_seconds = seconds
        artifact_metadata = metadata
        factor_checkpoint_dir = checkpoint_dir
        if coefficient_provider == "native"
            size(native_baseline_system.matrix) == size(base_system.matrix) || error(
                "Native baseline dimensions differ from the prepared artifact",
            )
            native_baseline_system.global_to_endogenous ==
                base_system.global_to_endogenous || error(
                "Native baseline endogenous closure differs from the prepared artifact",
            )
            seconds = @elapsed base_system = detach_native_condensed_system(
                native_baseline_system,
            )
            native_baseline_system = nothing
            large_system(base_system) && GC.gc(true)
            push!(setup_rows, (
                stage="detach_native_baseline",
                seconds=seconds,
                note="matrix_eltype=$(eltype(base_system.matrix)) " *
                    "exogenous_columns=$(size(base_system.exogenous_matrix, 2)) " *
                    "artifact_used_for_checkpoint_identity=true",
            ))
        end
        push!(setup_rows, (
            stage="load_artifact",
            seconds=artifact_load_seconds,
            note="nnz=$(nnz(base_system.matrix)) resident_hit=$artifact_cache_hit",
        ))
        if eq4_parser == "selected"
            seconds = @elapsed refresh_template = CondensedRefreshTemplate(
                base_system;
                required_exogenous_shocks=original_shocks,
            )
            push!(setup_rows, (
                stage="prepare_selected_eq4_parser",
                seconds=seconds,
                note="endogenous_columns=$(length(refresh_template.endogenous_global_columns)) " *
                    "exogenous_columns=$(length(refresh_template.exogenous_global_columns))",
            ))
        end
        preconditioner_system = base_system
        preconditioner_metadata = metadata
        if haskey(args, "preconditioner-artifact")
            preconditioner_dir = abspath(args["preconditioner-artifact"])
            preconditioner_cache_hit = resident_cache !== nothing && haskey(
                resident_cache.artifacts,
                preconditioner_dir,
            )
            seconds = @elapsed begin
                if preconditioner_cache_hit
                    preconditioner_system, preconditioner_metadata =
                        resident_cache.artifacts[preconditioner_dir]
                else
                    preconditioner_system, preconditioner_metadata =
                        coefficient_provider == "native" ? setup_artifact(preconditioner_dir,early_restore) :
                        load_condensed_artifact(preconditioner_dir)
                    coefficient_provider == "native" && refuse_prepared_for_another(preconditioner_dir,
                        preconditioner_system, preconditioner_metadata, base_system, basedata_path, parameter_path,
                        native_sets_path)
                    resident_cache === nothing || (
                        resident_cache.artifacts[preconditioner_dir] = (
                            preconditioner_system,
                            preconditioner_metadata,
                        )
                    )
                end
            end
            size(preconditioner_system.matrix) == size(base_system.matrix) || error(
                "Preconditioner dimensions differ from the target system",
            )
            if same_condensed_closure(base_system, preconditioner_system)
                preconditioner_artifact_mode = "direct_same_closure"
            else
                isempty(closure_swaps) && error(
                    "A different-closure preconditioner requires at least one CMF closure swap",
                )
                preconditioner_artifact_mode = "closure_low_rank"
            end
            push!(setup_rows, (
                stage="load_preconditioner_artifact",
                seconds=seconds,
                note="nnz=$(nnz(preconditioner_system.matrix)) " *
                    "mode=$preconditioner_artifact_mode resident_hit=$preconditioner_cache_hit",
            ))
        end
        preconditioner_artifact_metadata = preconditioner_metadata
        restore_call = 0.0
        early_restore_seconds = -1.0
        checkpoint_metadata = nothing
        factor_cache_key = (
            checkpoint_dir,
            preconditioner_metadata.artifact_id,
            threads,
        )
        factor_cache_hit = resident_cache !== nothing && !factor_refresh_cycling && haskey(
            resident_cache.factors,
            factor_cache_key,
        )
        seconds = @elapsed begin
            if factor_cache_hit
                cached = resident_cache.factors[factor_cache_key]
                factor = cached.factor
                checkpoint_metadata = cached.metadata
                restore_call = 0.0
            else
                # (early restore) the reading that was started when the scenario began, if it is of this factor
                early = early_restore === nothing ? nothing : collect_early_factor(early_restore.task)
                if early !== nothing && early.checkpoint_dir == checkpoint_dir &&
                    early.artifact_id == preconditioner_metadata.artifact_id
                    factor, restore_call, checkpoint_metadata =
                        early.factor, early.restore_call, early.checkpoint_metadata
                    early_restore_seconds = early.seconds
                else
                    early === nothing || finalize(early.factor.solver)
                    factor, restore_call, checkpoint_metadata = restore_factor_checkpoint(
                        preconditioner_system,
                        checkpoint_dir;
                        artifact_id=preconditioner_metadata.artifact_id,
                        threads=threads,
                    )
                end
                resident_cache === nothing || factor_refresh_cycling || (
                    resident_cache.factors[factor_cache_key] = (
                        factor=factor,
                        metadata=checkpoint_metadata,
                    )
                )
            end
        end
        push!(setup_rows, (
            stage="restore_factor",
            seconds=seconds,
            note="restore_call=$restore_call factor_nnz=$(checkpoint_metadata.factor_nonzeros) " *
                "factor_precision=$(checkpoint_metadata.factor_eltype) resident_hit=$factor_cache_hit " *
                "read_beside_the_set_up=$(early_restore_seconds >= 0.0) read_seconds=$(max(early_restore_seconds, 0.0))",
        ))
        if has_secondary_preconditioner
            secondary_artifact_dir = abspath(secondary_preconditioner_artifact)
            secondary_checkpoint_dir = abspath(secondary_checkpoint)
            secondary_artifact_cache_hit = resident_cache !== nothing && haskey(
                resident_cache.artifacts,
                secondary_artifact_dir,
            )
            seconds = @elapsed begin
                if secondary_artifact_cache_hit
                    secondary_preconditioner_system, secondary_preconditioner_metadata =
                        resident_cache.artifacts[secondary_artifact_dir]
                else
                    secondary_preconditioner_system, secondary_preconditioner_metadata =
                        load_condensed_artifact(secondary_artifact_dir)
                    resident_cache === nothing || (
                        resident_cache.artifacts[secondary_artifact_dir] = (
                            secondary_preconditioner_system,
                            secondary_preconditioner_metadata,
                        )
                    )
                end
            end
            size(secondary_preconditioner_system.matrix) == size(base_system.matrix) || error(
                "Secondary preconditioner dimensions differ from the target system",
            )
            secondary_preconditioner_system.global_to_endogenous ==
                base_system.global_to_endogenous || error(
                "Secondary preconditioner closure mapping differs from the target system",
            )
            push!(setup_rows, (
                stage="load_secondary_preconditioner_artifact",
                seconds=seconds,
                note="nnz=$(nnz(secondary_preconditioner_system.matrix)) " *
                    "switch_lambda=$secondary_switch_lambda " *
                    "resident_hit=$secondary_artifact_cache_hit",
            ))
            secondary_factor_key = (
                secondary_checkpoint_dir,
                secondary_preconditioner_metadata.artifact_id,
                threads,
            )
            secondary_factor_cache_hit = resident_cache !== nothing && haskey(
                resident_cache.factors,
                secondary_factor_key,
            )
            secondary_checkpoint_metadata = nothing
            secondary_restore_call = 0.0
            seconds = @elapsed begin
                if secondary_factor_cache_hit
                    cached = resident_cache.factors[secondary_factor_key]
                    secondary_factor = cached.factor
                    secondary_checkpoint_metadata = cached.metadata
                else
                    secondary_factor, secondary_restore_call, secondary_checkpoint_metadata =
                        restore_factor_checkpoint(
                            secondary_preconditioner_system,
                            secondary_checkpoint_dir;
                            artifact_id=secondary_preconditioner_metadata.artifact_id,
                            threads=threads,
                        )
                    resident_cache === nothing || (
                        resident_cache.factors[secondary_factor_key] = (
                            factor=secondary_factor,
                            metadata=secondary_checkpoint_metadata,
                        )
                    )
                end
            end
            push!(setup_rows, (
                stage="restore_secondary_factor",
                seconds=seconds,
                note="restore_call=$secondary_restore_call " *
                    "factor_nnz=$(secondary_checkpoint_metadata.factor_nonzeros) " *
                    "factor_precision=$(secondary_checkpoint_metadata.factor_eltype) " *
                    "resident_hit=$secondary_factor_cache_hit",
            ))
        end
        if preconditioner_artifact_mode == "closure_low_rank"
            _, expanded_swaps = resolve_component_closure(
                preconditioner_system.variables,
                preconditioner_system.set_names,
                preconditioner_system.set_elements,
                preconditioner_system.exogenous_names,
                closure_swaps,
            )
            standard_to_target, update_positions = closure_correspondence(
                base_system,
                preconditioner_system,
                expanded_swaps,
            )
            build_refinement = max(1, pardiso_preconditioner_refinement)
            build_solve_workspace = PardisoSolveWorkspace(factor)
            # The acceptance test of the correction compares a residual with the norm of a synthetic right-hand
            # side.  A single-precision factor cannot meet such a bound on this matrix (the ratio is about 1e3
            # even for the factor on its own matrix), so with one the number only has to be finite; it is
            # recorded, not enforced.  Every stage solve is still held to the GMRES tolerance on the
            # double-precision matrix, and a GMRES failure stops the run.
            closure_low_rank_validation_enforced = eltype(factor.pardiso_matrix) === Float64
            closure_low_rank_validation_limit = closure_low_rank_validation_enforced ?
                closure_low_rank_validation_tolerance : floatmax(Float64)
            solve_standard! = (output, rhs) -> GTAPPardisoGMRES.factor_solve!(
                output,
                factor,
                rhs;
                refinement_steps=build_refinement,
                workspace=build_solve_workspace,
                block=closure_low_rank_block_solve,
            )
            cache_path = isempty(closure_low_rank_cache_path) ? "" :
                abspath(closure_low_rank_cache_path)
            cache_hit = !isempty(cache_path) && isfile(cache_path) &&
                !closure_low_rank_cache_rebuild
            progress_callback = (stage, stage_seconds, note) -> push!(
                setup_rows,
                (stage=stage, seconds=stage_seconds, note=note),
            )
            resident_closure_key = isempty(cache_path) ? nothing : (
                cache_path,
                metadata.artifact_id,
                preconditioner_metadata.artifact_id,
            )
            resident_closure_hit = resident_cache !== nothing &&
                resident_closure_key !== nothing &&
                haskey(resident_cache.closure_preconditioners, resident_closure_key)
            if resident_closure_hit
                seconds = @elapsed closure_preconditioner =
                    resident_cache.closure_preconditioners[resident_closure_key]
                closure_low_rank_cache_status = "resident_hit"
                closure_low_rank_cache_seconds = seconds
                push!(setup_rows, (
                    stage="load_closure_low_rank_cache",
                    seconds=seconds,
                    note="resident_hit=true path=$cache_path rank=$(length(update_positions))",
                ))
            elseif cache_hit
                seconds = @elapsed closure_preconditioner =
                    load_low_rank_preconditioner_cache(
                        cache_path,
                        base_system.matrix,
                        standard_to_target,
                        update_positions,
                        solve_standard!;
                        target_artifact_id=metadata.artifact_id,
                        standard_artifact_id=preconditioner_metadata.artifact_id,
                        validation_tolerance=closure_low_rank_validation_limit,
                        progress_callback=progress_callback,
                    )
                closure_low_rank_cache_status = "hit"
                closure_low_rank_cache_seconds = seconds
                push!(setup_rows, (
                    stage="load_closure_low_rank_cache",
                    seconds=seconds,
                    note="path=$cache_path rank=$(length(update_positions)) " * (closure_preconditioner === nothing ?
                        "of another matrix" :
                        "validation=$(closure_preconditioner.validation_relative_residual) " *
                        "validation_enforced=$(closure_low_rank_validation_enforced)"),
                ))
                # (nothing: the stored correction is of another matrix, and a new one takes its place)
                resident_cache === nothing || resident_closure_key === nothing || closure_preconditioner === nothing || (
                    resident_cache.closure_preconditioners[resident_closure_key] =
                        closure_preconditioner
                )
            end
            if closure_preconditioner === nothing
                seconds = @elapsed closure_preconditioner = build_low_rank_preconditioner(
                    preconditioner_system.matrix,
                    base_system.matrix,
                    standard_to_target,
                    update_positions,
                    solve_standard!;
                    batch_size=closure_low_rank_batch_size,
                    validation_tolerance=closure_low_rank_validation_limit,
                    progress_callback=progress_callback,
                )
                push!(setup_rows, (
                    stage="build_closure_low_rank_preconditioner",
                    seconds=seconds,
                    note="rank=$(length(update_positions)) " *
                        "condition=$(closure_preconditioner.schur_condition) " *
                        "validation=$(closure_preconditioner.validation_relative_residual) " *
                        "validation_enforced=$(closure_low_rank_validation_enforced)",
                ))
                if isempty(cache_path)
                    closure_low_rank_cache_status = "disabled"
                else
                    cache_bytes = 0
                    cache_seconds = @elapsed cache_bytes =
                        save_low_rank_preconditioner_cache(
                            cache_path,
                            closure_preconditioner;
                            target_artifact_id=metadata.artifact_id,
                            standard_artifact_id=preconditioner_metadata.artifact_id,
                        )
                    closure_low_rank_cache_status = closure_low_rank_cache_rebuild ?
                        "rebuilt" : "miss_saved"
                    closure_low_rank_cache_seconds = cache_seconds
                    push!(setup_rows, (
                        stage="save_closure_low_rank_cache",
                        seconds=cache_seconds,
                        note="path=$cache_path bytes=$cache_bytes",
                    ))
                    resident_cache === nothing || resident_closure_key === nothing || (
                        resident_cache.closure_preconditioners[resident_closure_key] =
                            closure_preconditioner
                    )
                end
            end
        end
        if pardiso_batch_size > 1
            trajectory_workers > 1 || error(
                "Batched PARDISO requires more than one trajectory worker",
            )
            factor_broker = stage_batch ? start_lockstep_pardiso(
                factor;
                batch_size=pardiso_batch_size,
                refinement_steps=pardiso_preconditioner_refinement,
            ) : start_batched_pardiso(
                factor;
                batch_size=pardiso_batch_size,
                batch_wait_seconds=pardiso_batch_wait_ms / 1000.0,
                refinement_steps=pardiso_preconditioner_refinement,
                thread_counts=pardiso_batch_thread_counts,
            )
            push!(setup_rows, (
                stage="start_pardiso_broker",
                seconds=0.0,
                note="batch_size=$pardiso_batch_size wait_ms=$pardiso_batch_wait_ms " *
                    "thread_counts=$(join(pardiso_batch_thread_counts, ','))",
            ))
        end
    elseif backend != "direct-lu"
        error("Unsupported backend $backend")
    elseif eq4_parser != "full"
        error("The selected EQ4 parser requires a prepared condensed artifact")
    end
    # (welfare section) the tables of the welfare file are written out by hand and add the contributions up as the
    # standard model does (gtap_model_text.jl, welfare_section_kept)
    welfare_section_is_standard = !has_own_text(native_provider) ||
        GTAPModelText.welfare_section_kept(native_tab_path)
    # (welfare decomposition) the recipes of its substituted variables, for this closure and these shocks
    welfare_pass = nothing
    welfare_shock_by_column = Dict{Int,Float64}()
    if welfare_decomposition
        (coefficient_provider == "native" && base_system !== nothing) || error(
            "The welfare decomposition needs the solver's own model code (coefficient provider native)",
        )
        welfare_section_is_standard || error(
            "The tables of the welfare file add up the contributions to EV as the standard GTAP model, version 7, does, " *
            "and $native_tab_path changes more of that section than its equations (a set, a variable, a formula or a " *
            "default for divisions by zero). Run without the decomposition: the variables of the section are in the " *
            "solution file all the same.",
        )
        seconds = @elapsed begin
            _, scenario_shocks = shock_rhs(base_system, original_shocks)
            for shock in scenario_shocks
                welfare_shock_by_column[Int(shock.global_column)] = Float64(shock.value)
            end
            welfare_pass = compile_welfare_pass(
                native_provider,
                base_system,
                [column for (column, value) in welfare_shock_by_column if !iszero(value)];
                every=GTAPGeneratedCode.generic(),
            )
        end
        push!(setup_rows, (
            stage="prepare_welfare_decomposition",
            seconds=seconds,
            note="variables=$(length(welfare_pass.names)) cells=$(welfare_pass.count) " *
                "left_out_as_zero=$(join(welfare_pass.still, ' '))",
        ))
    end
    # (results by group of shocks) the Subtotal statements of the scenario file, and the shocks each takes
    # (gtap_subtotals.jl).  The rates of the groups are taken after an interval is accepted, at the states of
    # its last sweep, which the evaluations leave here
    subtotal_statements = get(args, "subtotals", "true") == "true" ? parse_cmf_subtotals(scenario_path) :
        NamedTuple[]
    subtotal_members_list = Vector{Int}[]
    if !isempty(subtotal_statements)
        (coefficient_provider == "native" && base_system !== nothing && integrator == "gauss") || error(
            "Results by group of shocks (Subtotal statements) need the solver's own model code and the Gauss " *
            "integrator",
        )
        cge301_fiscal && error("Results by group of shocks are not made under a fiscal closure of the study")
        (collocation_accelerated_endpoint || collocation_frozen_secant_correction != 0.0) && error(
            "Results by group of shocks are not made with the acceleration step: run without --acceleration on, " *
            "or with --subtotals off",
        )
        resume && error("Results by group of shocks are not made by a run that is resumed")
        secondary_factor === nothing || error("Results by group of shocks are not made with a second factor")
        append!(subtotal_members_list, subtotal_members(subtotal_statements, original_shocks, base_system))
        push!(setup_rows, (
            stage="prepare_subtotals",
            seconds=0.0,
            note="groups=$(length(subtotal_members_list)) shocks=$(join(length.(subtotal_members_list), ' '))",
        ))
    end
    subtotal_inputs = Dict{Tuple{Int,Int},Any}()
    subtotal_lock = ReentrantLock()
    subtotal_stopped = Ref("")                          # why the parts could not be made, if they could not
    # Stage batching: matrix buffers and coefficient snapshots handed from stage to stage
    stage_batch_lock = ReentrantLock()
    stage_batch_matrices = Any[]
    stage_batch_snapshots = Any[]
    stage_batch_coefficient_numbers = Int[]
    if stage_batch
        snapshot_check = nothing
        seconds = @elapsed begin
            stage_batch_coefficient_numbers = backsolve_coefficient_numbers(native_provider)
            snapshot_check = check_backsolve_snapshot(
                native_provider,
                base_system,
                stage_batch_coefficient_numbers,
            )
        end
        push!(setup_rows, (
            stage="prepare_stage_batch",
            seconds=seconds,
            note="backsolve_coefficient_arrays=$(length(stage_batch_coefficient_numbers)) " *
                "of=$(snapshot_check.coefficient_count) " *
                "snapshot_megabytes=$(round(snapshot_check.snapshot_bytes / 2^20; digits=1)) " *
                "all_coefficient_megabytes=$(round(snapshot_check.total_bytes / 2^20; digits=1)) " *
                "variables_compared=$(snapshot_check.variables) " *
                "snapshot_backsolve_identical=$(snapshot_check.identical)",
        ))
        snapshot_check.identical || error(
            "The backsolve reads coefficient arrays outside its snapshot",
        )
        # (welfare decomposition) a stage keeps the arrays its recipes read as well
        welfare_pass === nothing || (stage_batch_coefficient_numbers = sort!(union(
            stage_batch_coefficient_numbers,
            welfare_pass.coefficient_numbers,
        )))
        large_system(base_system) && GC.gc()
    end
    CSV.write(joinpath(output_dir, "setup_timings.csv"), DataFrame(setup_rows))

    pass_number = Ref(0)
    evaluation_rows = NamedTuple[]
    # (tables) the clock of their writings starts with the scenario
    start_tables()
    reference_system = Ref{Any}(base_system)
    pass_lock = ReentrantLock()
    factor_lock = ReentrantLock()
    rows_lock = ReentrantLock()
    reference_lock = ReentrantLock()
    console_lock = ReentrantLock()
    solver_state_lock = ReentrantLock()
    prior_solution_by_key = Dict{Any,Vector{Float64}}()
    solver_solution_history = NamedTuple[]
    recycle_directions_by_key = Dict{Any,Vector{Vector{Float64}}}()
    deflation_directions_by_key = Dict{Any,Vector{Vector{Float64}}}()
    gmres_workspace_by_lane = Dict{String,GMRESWorkspace}()
    pardiso_workspace_by_lane = Dict{Any,Any}()
    closure_workspace_by_lane = Dict{String,ClosureLowRankWorkspace}()
    coefficient_history_by_key = Dict{Any,CondensedSecantHistory}()
    coefficient_history_lock = ReentrantLock()
    collocation_system_cache = Dict{Tuple{Int,Int},Any}()
    collocation_system_cache_lock = ReentrantLock()
    collocation_system_history = Dict{Tuple{Int,Int},CondensedSecantHistory}()
    collocation_system_history_lock = ReentrantLock()
    factor_cycle_count = Ref(0)
    factor_cycle_release_seconds = Ref(0.0)
    factor_cycle_restore_seconds = Ref(0.0)
    prepare_factor_refresh_batch = nothing

    function record_solver_solution!(key, new_solution)
        previous_solution = get(prior_solution_by_key, key, nothing)
        if gmres_recycle_depth > 0 && previous_solution !== nothing
            direction = new_solution .- previous_solution
            if norm(direction) > eps(Float64) * max(norm(new_solution), 1.0)
                recycle_key = gmres_recycle_scope == "global" ? :global : key
                directions = get!(recycle_directions_by_key, recycle_key) do
                    Vector{Vector{Float64}}()
                end
                pushfirst!(directions, direction)
                length(directions) > gmres_recycle_depth && resize!(
                    directions,
                    gmres_recycle_depth,
                )
            end
        end
        prior_solution_by_key[key] = new_solution
        return nothing
    end

    if factor_refresh_cycling
        prepare_factor_refresh_batch = function (expected, interval_index, zero_based_iteration)
            iteration = zero_based_iteration + 1
            if iteration in collocation_system_reuse_iterations ||
                iteration in collocation_system_predict_iterations
                return nothing
            end
            if !isempty(collocation_system_reuse_iterations)
                lock(collocation_system_cache_lock) do
                    empty!(collocation_system_cache)
                end
            end
            factor === nothing && error("PARDISO factor is unavailable before a refresh batch")
            release_seconds = @elapsed begin
                finalize(factor.solver)
                factor = nothing
                GC.gc(true)
            end
            factor_cycle_release_seconds[] += release_seconds

            restore_callback = function ()
                restored_factor = nothing
                restore_call = 0.0
                restore_seconds = @elapsed restored_factor, restore_call, _ =
                    restore_factor_checkpoint(
                        base_system,
                        factor_checkpoint_dir;
                        artifact_id=artifact_metadata.artifact_id,
                        threads=threads,
                    )
                factor = restored_factor
                factor_cycle_count[] += 1
                factor_cycle_restore_seconds[] += restore_seconds
                lock(console_lock) do
                    println(
                        "factor refresh cycle=$(factor_cycle_count[]) " *
                        "release=$(round(release_seconds; digits=3))s " *
                        "restore=$(round(restore_seconds; digits=3))s " *
                        "restore_call=$(round(restore_call; digits=3))s",
                    )
                    flush(stdout)
                end
                return nothing
            end
            return FactorRefreshBatch(expected, restore_callback)
        end
    elseif stage_batch && coefficient_provider == "native" && (stage_pipeline_request == "true" ||
        (stage_pipeline_request == "auto" && GTAPPardisoGMRES.factor_by_rows(factor)))
        # (pipeline) A factor by rows is applied to one right-hand side at a time, so nothing is gained by
        # collecting the three requests of a sweep.  The stages refresh in turn and each starts its solve as
        # soon as its own matrix is there: the factor works for the first stage while the engine refreshes
        # the second, and is not left idle while every solve does its own matrix product.  No group is
        # announced, so the broker serves each request at once, in the order they come.
        stage_pipeline = true
    elseif stage_batch
        # every sweep: the stages refresh in turn, wait for each other, then solve in lockstep
        prepare_factor_refresh_batch = function (expected, _, _)
            GTAPPardisoGMRES.lockstep_expect!(factor_broker, expected)
            return FactorRefreshBatch(
                expected,
                () -> nothing,
                stage -> GTAPPardisoGMRES.lockstep_leave!(factor_broker, stage),
            )
        end
    elseif synchronize_parallel_solves
        prepare_factor_refresh_batch = (expected, _, _) -> FactorRefreshBatch(expected, () -> nothing)
    end

    # (small systems) no full collections between the steps of a run of a small system
    COLLECT_BETWEEN_STEPS[] = large_system(base_system)
    # what Julia's garbage collector has done in this process so far: the scenario's share goes into its summary
    collector_before = Base.gc_num()
    # (every equation by its size) one weight for each equation, from the matrix of the scenario's closure at the
    # initial data, the same for every solve of the scenario
    equation_scale = nothing
    if backend == "pardiso-gmres" && gmres_residual_norm == "rows"
        (gmres_flexible && gmres_deflation_count == 0) || error(
            "gmres-residual-norm rows needs flexible GMRES without harmonic-Ritz deflation",
        )
        base_system === nothing && error(
            "gmres-residual-norm rows needs the stored matrix of the closure (coefficient-provider native)",
        )
        equation_scale = GTAPPardisoGMRES.equation_weights(base_system.matrix)
    end
    # (kept directions, gtap_pardiso_gmres.jl) The store of this scenario.  Its start matrix is the one the
    # preconditioner inverts: the matrix of the scenario's closure at the initial data.  Every stage has an array
    # of its own for the images of the store under its matrix.
    # A small model applies its factor in microseconds: there the store would cost more than it saves.
    kept_store = backend == "pardiso-gmres" && gmres_kept_directions > 0 && gmres_flexible &&
        gmres_deflation_count == 0 && base_system !== nothing &&
        size(base_system.matrix, 1) >= KEPT_DIRECTIONS_FROM_ROWS ?
        DirectionStore(base_system.matrix, gmres_kept_directions; scale=equation_scale,
            most=gmres_kept_directions_most) : nothing
    kept_images_by_lane = Dict{String,Matrix{Float64}}()
    # what the solves of the present sweep found, by the number of their evaluation; taken into the store when the
    # sweep is over, in that order (learn_from_sweep), so that the store a solve sees does not depend on which of
    # the overlapping stages happened to finish first
    kept_waiting = Dict{Int,Vector{Vector{Float64}}}()
    learn_from_sweep = kept_store === nothing ? nothing : () -> begin
        fresh = lock(solver_state_lock) do
            ordered = Vector{Vector{Float64}}()
            for key in sort!(collect(keys(kept_waiting)))
                append!(ordered, kept_waiting[key])
            end
            empty!(kept_waiting)
            ordered
        end
        isempty(fresh) || learn!(kept_store, fresh)
        return nothing
    end

    function evaluate(
        state,
        lambda,
        interval_index,
        trajectory_steps,
        trajectory_eval;
        system_override=nothing,
        lane_dir=work_dir,
        factor_refresh_batch=nothing,
        solve_tolerance=gmres_tolerance,
        on_refresh_start=nothing,
    )
        current_pass = lock(pass_lock) do
            pass_number[] += 1
            pass_number[]
        end
        lock(console_lock) do
            println("pass=$current_pass interval=$interval_index steps=$trajectory_steps eval=$trajectory_eval lambda=$(round(lambda; digits=10))")
            flush(stdout)
        end
        write_seconds = 0.0
        eq4_seconds = 0.0
        eq4_path = nothing
        parse_seconds = 0.0
        prediction_seconds = 0.0
        system_predicted = false
        system_reused = false
        native_timings = Dict{Symbol,Float64}()
        stage_coefficients = nothing
        collocation_iteration = trajectory_eval > 0 && trajectory_steps > 0 ?
            div(trajectory_eval - 1, trajectory_steps) + 1 : 0
        collocation_stage = collocation_iteration > 0 ?
            mod(trajectory_eval - 1, trajectory_steps) + 1 : 0
        # (results by group of shocks) the state this stage was last evaluated at
        if !isempty(subtotal_members_list) && collocation_iteration > 0 && system_override === nothing
            @lock subtotal_lock subtotal_inputs[(interval_index, collocation_stage)] = (state, lambda)
        end
        system = system_override
        if system === nothing
            lane_key = abspath(lane_dir)
            collocation_cache_key = (interval_index, collocation_stage)
            history_key = coefficient_history_key(lane_dir, collocation_stage)
            if collocation_iteration == 1 && !isempty(collocation_system_reuse_iterations)
                lock(collocation_system_cache_lock) do
                    filter!(
                        entry -> first(entry)[1] == interval_index,
                        collocation_system_cache,
                    )
                end
            end
            if collocation_iteration == 1 && !isempty(collocation_system_predict_iterations)
                lock(collocation_system_history_lock) do
                    filter!(
                        entry -> first(entry)[1] == interval_index,
                        collocation_system_history,
                    )
                end
            end
            reuse_collocation_system = collocation_iteration in
                collocation_system_reuse_iterations
            predict_collocation_system = collocation_iteration in
                collocation_system_predict_iterations
            history = isempty(coefficient_prediction_evals) ? nothing :
                lock(coefficient_history_lock) do
                    get(coefficient_history_by_key, history_key, nothing)
                end
            use_prediction = trajectory_eval in coefficient_prediction_evals &&
                history !== nothing && length(history.lambdas) == 2
            if reuse_collocation_system
                system = lock(collocation_system_cache_lock) do
                    get(collocation_system_cache, collocation_cache_key, nothing)
                end
                system === nothing && error(
                    "No exact collocation system is cached for interval $interval_index " *
                    "stage $collocation_stage before reuse iteration $collocation_iteration",
                )
                system_reused = true
            elseif predict_collocation_system
                collocation_history = lock(collocation_system_history_lock) do
                    get(collocation_system_history, collocation_cache_key, nothing)
                end
                collocation_history === nothing && error(
                    "No exact collocation systems are cached for interval $interval_index " *
                    "stage $collocation_stage before prediction iteration $collocation_iteration",
                )
                prediction_target = collocation_history.lambdas[end] +
                    collocation_system_prediction_fraction * (
                        Float64(collocation_iteration) - collocation_history.lambdas[end]
                    )
                prediction_seconds = @elapsed system = secant_system(
                    collocation_history,
                    prediction_target,
                )
                system_predicted = true
            elseif use_prediction
                prediction_seconds = @elapsed system = secant_system(history, lambda)
                system_predicted = true
            else
                (trajectory_workers == 1 || trajectory_steps == 0) && collect_between_steps()
                if coefficient_provider == "native"
                    active_native_provider = get(
                        native_provider_by_lane,
                        lane_key,
                        native_provider,
                    )
                    active_native_lock = native_provider_locks[active_native_provider]
                    eq4_seconds = @elapsed lock(active_native_lock) do
                        # (pipeline) this stage has the engine: the next one in the order may queue for it
                        on_refresh_start === nothing || on_refresh_start()
                        system = evaluate_native_condensed_system(
                            active_native_provider,
                            state;
                            exogenous_names=exogenous_names,
                            closure_swaps=closure_swaps,
                            required_exogenous_shocks=original_shocks,
                            expected_nnz=native_expected_nnz,
                        )
                        retains_native_system = !isempty(coefficient_prediction_evals) ||
                            !isempty(collocation_system_reuse_iterations) ||
                            !isempty(collocation_system_predict_iterations)
                        retains_native_system && (
                            system = detach_native_condensed_system(system)
                        )
                        native_timings = copy(active_native_provider.last_timings)
                        if stage_batch
                            # the provider is shared: take the matrix along and keep what the backsolve reads
                            native_timings[:stage_batch_copy] = @elapsed begin
                                spare_matrix, spare_snapshot = lock(stage_batch_lock) do
                                    (
                                        isempty(stage_batch_matrices) ? nothing : pop!(stage_batch_matrices),
                                        isempty(stage_batch_snapshots) ? nothing : pop!(stage_batch_snapshots),
                                    )
                                end
                                system = release_native_condensed_system!(
                                    active_native_provider,
                                    system,
                                    spare_matrix,
                                )
                                stage_coefficients = snapshot_backsolve_coefficients!(
                                    spare_snapshot,
                                    active_native_provider,
                                    stage_batch_coefficient_numbers,
                                )
                            end
                        end
                    end
                else
                    write_seconds = @elapsed write_har_state(
                        context.data_template,
                        state,
                        joinpath(lane_dir, "stage.har"),
                    )
                    eq4_path, eq4_seconds = run_nsm(
                        lane_dir,
                        current_pass;
                        affinity_cpu=refresh_cpu_by_lane[abspath(lane_dir)],
                        high_priority=refresh_high_priority,
                    )
                    parse_seconds = @elapsed system = if refresh_template === nothing
                        load_condensed_system(
                            eq4_path;
                            exogenous_names=exogenous_names,
                            required_exogenous_shocks=original_shocks,
                        )
                    else
                        load_condensed_system_selected(eq4_path, refresh_template)
                    end
                end
                if !isempty(coefficient_prediction_evals)
                    lock(coefficient_history_lock) do
                        template_system = reference_system[] === nothing ? system : reference_system[]
                        if history === nothing
                            coefficient_history_by_key[history_key] = CondensedSecantHistory(
                                template_system,
                                system,
                                lambda,
                            )
                        else
                            record_exact_system!(history, system, lambda)
                        end
                    end
                end
                if !isempty(collocation_system_reuse_iterations) && collocation_iteration > 0
                    lock(collocation_system_cache_lock) do
                        collocation_system_cache[collocation_cache_key] = system
                    end
                end
                if !isempty(collocation_system_predict_iterations) && collocation_iteration > 0
                    collocation_history = lock(collocation_system_history_lock) do
                        get(collocation_system_history, collocation_cache_key, nothing)
                    end
                    if collocation_history === nothing
                        if interval_index == 1 && collocation_iteration == 1 &&
                            2 in collocation_system_predict_iterations
                            collocation_history = seed_collocation_system_history(
                                base_system,
                                system,
                                Float64(collocation_iteration),
                            )
                        else
                            collocation_history = CondensedSecantHistory(
                                system,
                                system,
                                Float64(collocation_iteration),
                            )
                        end
                        lock(collocation_system_history_lock) do
                            collocation_system_history[collocation_cache_key] = collocation_history
                        end
                    else
                        record_exact_system!(
                            collocation_history,
                            system,
                            Float64(collocation_iteration),
                        )
                    end
                end
            end
        end
        if reference_system[] === nothing
            lock(reference_lock) do
                reference_system[] === nothing && (reference_system[] = system)
            end
        end

        # A change variable is shocked by an amount, applied in equal instalments
        # along the path; every other variable by a percentage of its level, which follows the shock path.
        tangent_shocks = [(
            variable=shock.variable,
            labels=shock.labels,
            value=is_change_variable(shock.variable, native_provider) ? Float64(shock.value) :
                shock_path_tangent_percent(
                    shock.value,
                    lambda,
                    shock_path,
                    shock_path_switch_lambda,
                    shock_path_transition_lambda,
                ),
        ) for shock in original_shocks]
        rhs = nothing
        applied = nothing
        rhs_seconds = @elapsed rhs, applied = shock_rhs(system, tangent_shocks)
        # (unknowns that appear in one equation only, gtap_welfare_decomposition.jl) They are taken from their
        # own equations after the solve, exactly, so those equations do not count in what the solve is held to:
        # its tolerance is relative to the right-hand side of the others
        own_rows = own_equation_rows(system)
        core_tolerance = solve_tolerance * core_share(own_rows, rhs, equation_scale)
        factor_refresh_batch === nothing || wait_for_factor_refresh_batch!(
            factor_refresh_batch,
        )
        solution = nothing
        solve_seconds = 0.0
        iterations = 0
        preconditioner_solves = 0
        preconditioner_factor = ""
        relative_residual = Inf
        gmres_cold_retries = 0
        warm_start_source = "none"
        warm_start_lambda = NaN
        warm_start_distance = NaN
        if backend == "pardiso-gmres"
            result = nothing
            lane_key = abspath(lane_dir)
            use_secondary_factor = secondary_factor !== nothing &&
                lambda >= secondary_switch_lambda
            active_factor = use_secondary_factor ? secondary_factor : factor
            active_factor_key = use_secondary_factor ? :secondary : :primary
            preconditioner_factor = String(active_factor_key)
            warm_start_key = integrator == "gauss" && collocation_stage > 0 ?
                (:gauss_stage, collocation_stage) : (:lane, lane_key)
            initial_guess = nothing
            recycle_directions = nothing
            deflation_directions = nothing
            deflation_key = gmres_deflation_scope == "global" ? :global : warm_start_key
            if gmres_deflation_count > 0
                lock(solver_state_lock) do
                    stored_deflation = get(deflation_directions_by_key, deflation_key, nothing)
                    deflation_directions = stored_deflation === nothing ||
                        isempty(stored_deflation) ? nothing : copy(stored_deflation)
                end
            end
            if gmres_warm_start
                lock(solver_state_lock) do
                    initial_guess = get(prior_solution_by_key, warm_start_key, nothing)
                    initial_guess === nothing || (warm_start_source = "stage")
                    if gmres_warm_start_mode == "polynomial" && integrator == "gauss" &&
                        collocation_iteration == 1
                        extrapolated = extrapolate_warm_start(
                            solver_solution_history,
                            lambda,
                            gmres_warm_start_points,
                            shock_path == "geometric",
                        )
                        if extrapolated !== nothing
                            left_over = similar(rhs)
                            GTAPPardisoGMRES.product!(left_over, system.matrix, extrapolated.solution)
                            @. left_over = rhs - left_over
                            polynomial_residual = GTAPPardisoGMRES.weighted_norm(left_over, equation_scale)
                            stage_residual = if initial_guess === nothing
                                GTAPPardisoGMRES.weighted_norm(rhs, equation_scale)
                            else
                                GTAPPardisoGMRES.product!(left_over, system.matrix, initial_guess)
                                @. left_over = rhs - left_over
                                GTAPPardisoGMRES.weighted_norm(left_over, equation_scale)
                            end
                            if isfinite(polynomial_residual) && polynomial_residual < stage_residual
                                initial_guess = extrapolated.solution
                                warm_start_source = "polynomial$(extrapolated.points)"
                                warm_start_lambda = extrapolated.nearest_lambda
                                warm_start_distance = abs(extrapolated.nearest_lambda - lambda)
                            end
                        end
                    end
                    if gmres_warm_start_mode == "nearest-lambda" && integrator == "gauss"
                        nearest = select_nearest_lambda_warm_start(
                            solver_solution_history,
                            interval_index,
                            collocation_iteration,
                            collocation_stage,
                            lambda,
                        )
                        if nearest !== nothing
                            initial_guess = nearest.solution
                            warm_start_source = "nearest-lambda"
                            warm_start_lambda = nearest.lambda
                            warm_start_distance = abs(nearest.lambda - lambda)
                        end
                    end
                    if gmres_recycle_depth > 0
                        recycle_key = gmres_recycle_scope == "global" ?
                            :global : warm_start_key
                        stored_directions = get(
                            recycle_directions_by_key,
                            recycle_key,
                            nothing,
                        )
                        recycle_directions = stored_directions === nothing ? nothing :
                            copy(stored_directions)
                    end
                end
            end
            workspace = gmres_reuse_workspace ? lock(solver_state_lock) do
                get!(gmres_workspace_by_lane, lane_key) do
                    GMRESWorkspace(length(rhs), min(gmres_restart, gmres_maxiter, length(rhs)))
                end
            end : nothing
            closure_workspace = closure_preconditioner === nothing ? nothing :
                lock(solver_state_lock) do
                    get!(closure_workspace_by_lane, lane_key) do
                        ClosureLowRankWorkspace(closure_preconditioner)
                    end
            end
            # (kept directions) the store made ready for the matrix of this solve; not for the first predictor,
            # whose matrix is the start matrix itself
            kept = nothing
            if kept_store !== nothing && system_override === nothing
                # (the array has a column for every direction the store has room for; the store gets more room
                # between sweeps only, so the three stages of a sweep see the same room)
                kept_images = lock(solver_state_lock) do
                    wanted = GTAPPardisoGMRES.room(kept_store)
                    present = get(kept_images_by_lane, lane_key, nothing)
                    if present === nothing || size(present, 2) < wanted
                        present = zeros(Float64, length(rhs), wanted)
                        kept_images_by_lane[lane_key] = present
                    end
                    present
                end
                kept = kept_space(kept_store, system.matrix, kept_images)
                # the kept directions span the last changes of the solution: the small fit with those changes
                # (gmres-recycle-depth) would cost three products and add nothing
                kept === nothing || (recycle_directions = nothing)
            end
            pardiso_workspace = factor_broker === nothing ? lock(solver_state_lock) do
                get!(pardiso_workspace_by_lane, (lane_key, active_factor_key)) do
                    PardisoSolveWorkspace(active_factor)
                end
            end : nothing
            callback = nothing
            wrap_closure_callback = function (base_callback)
                closure_preconditioner === nothing && return base_callback
                base_callback === nothing && error(
                    "Closure low-rank preconditioning requires an explicit standard solve callback",
                )
                return (output, factor_rhs) -> apply_closure_preconditioner!(
                    output,
                    closure_preconditioner,
                    factor_rhs,
                    base_callback,
                    closure_workspace,
                )
            end
            if factor_broker === nothing
                if gmres_lock_scope == "full"
                    lock(factor_lock) do
                        base_callback = closure_preconditioner === nothing &&
                            pardiso_preconditioner_refinement == 1 &&
                            eltype(active_factor.pardiso_matrix) === Float64 ? nothing :
                            (output, factor_rhs) -> GTAPPardisoGMRES.factor_solve!(
                                output,
                                active_factor,
                                factor_rhs;
                                refinement_steps=pardiso_preconditioner_refinement,
                                workspace=pardiso_workspace,
                            )
                        callback = wrap_closure_callback(base_callback)
                        solve_seconds = @elapsed result = gmres_right_pardiso(
                            system.matrix,
                            rhs,
                            active_factor;
                            restart=gmres_restart,
                            maxiter=gmres_maxiter,
                            tolerance=core_tolerance,
                            preconditioner_callback=callback,
                            initial_guess=initial_guess,
                            initial_guess_rejection_factor=gmres_warm_start_rejection_factor,
                            recycle_directions=recycle_directions,
                            recycle_coefficient_limit=gmres_recycle_coefficient_limit,
                            deflation_directions=deflation_directions,
                            deflation_extract_count=gmres_deflation_count,
                            flexible=gmres_flexible,
                            workspace=workspace,
                            kept_space=kept,
                            keep_directions=kept_store !== nothing,
                            row_scale=equation_scale,
                        )
                    end
                else
                    base_callback = function (output, factor_rhs)
                        lock(factor_lock) do
                            GTAPPardisoGMRES.factor_solve!(
                                output,
                                active_factor,
                                factor_rhs;
                                refinement_steps=pardiso_preconditioner_refinement,
                                workspace=pardiso_workspace,
                            )
                        end
                    end
                    callback = wrap_closure_callback(base_callback)
                    solve_seconds = @elapsed result = gmres_right_pardiso(
                        system.matrix,
                        rhs,
                        active_factor;
                        restart=gmres_restart,
                        maxiter=gmres_maxiter,
                        tolerance=core_tolerance,
                        preconditioner_callback=callback,
                        initial_guess=initial_guess,
                        initial_guess_rejection_factor=gmres_warm_start_rejection_factor,
                        recycle_directions=recycle_directions,
                        recycle_coefficient_limit=gmres_recycle_coefficient_limit,
                        deflation_directions=deflation_directions,
                        deflation_extract_count=gmres_deflation_count,
                        flexible=gmres_flexible,
                        workspace=workspace,
                        kept_space=kept,
                        keep_directions=kept_store !== nothing,
                        row_scale=equation_scale,
                    )
                end
            else
                base_callback = (output, factor_rhs) -> batched_factor_solve!(
                    output,
                    factor_broker,
                    factor_rhs,
                )
                callback = wrap_closure_callback(base_callback)
                solve_seconds = @elapsed result = gmres_right_pardiso(
                    system.matrix,
                    rhs,
                    active_factor;
                    restart=gmres_restart,
                    maxiter=gmres_maxiter,
                    tolerance=core_tolerance,
                    preconditioner_callback=callback,
                    initial_guess=initial_guess,
                    initial_guess_rejection_factor=gmres_warm_start_rejection_factor,
                    recycle_directions=recycle_directions,
                    recycle_coefficient_limit=gmres_recycle_coefficient_limit,
                    deflation_directions=deflation_directions,
                    deflation_extract_count=gmres_deflation_count,
                    flexible=gmres_flexible,
                    workspace=workspace,
                    kept_space=kept,
                    keep_directions=kept_store !== nothing,
                    row_scale=equation_scale,
                )
            end
            if !result.converged
                matrix_finite = all(isfinite, system.matrix.nzval)
                rhs_finite = all(isfinite, rhs)
                state_finite = all(values -> all(isfinite, values), values(state))
                initial_guess_finite = initial_guess === nothing || all(isfinite, initial_guess)
                recycle_finite = recycle_directions === nothing || all(
                    direction -> all(isfinite, direction),
                    recycle_directions,
                )
                lock(console_lock) do
                    println(
                        "GMRES cold retry pass=$current_pass residual=$(result.relative_residual) " *
                        "matrix_finite=$matrix_finite rhs_finite=$rhs_finite " *
                        "state_finite=$state_finite initial_guess_finite=$initial_guess_finite " *
                        "recycle_finite=$recycle_finite",
                    )
                    flush(stdout)
                end
                matrix_finite || error(
                    "Non-finite condensed matrix at nonlinear pass $current_pass",
                )
                rhs_finite || error("Non-finite RHS at nonlinear pass $current_pass")
                state_finite || error("Non-finite state at nonlinear pass $current_pass")
                cold_workspace = GMRESWorkspace(
                    length(rhs),
                    min(gmres_restart, gmres_maxiter, length(rhs)),
                )
                retry_seconds = @elapsed begin
                    if factor_broker === nothing && gmres_lock_scope == "full"
                        result = lock(factor_lock) do
                            gmres_right_pardiso(
                                system.matrix,
                                rhs,
                                active_factor;
                                restart=gmres_restart,
                                maxiter=gmres_maxiter,
                                tolerance=core_tolerance,
                                preconditioner_callback=callback,
                                initial_guess=nothing,
                                initial_guess_rejection_factor=gmres_warm_start_rejection_factor,
                                recycle_directions=nothing,
                                recycle_coefficient_limit=gmres_recycle_coefficient_limit,
                                flexible=gmres_flexible,
                                workspace=cold_workspace,
                                row_scale=equation_scale,
                            )
                        end
                    else
                        result = gmres_right_pardiso(
                            system.matrix,
                            rhs,
                            active_factor;
                            restart=gmres_restart,
                            maxiter=gmres_maxiter,
                            tolerance=core_tolerance,
                            preconditioner_callback=callback,
                            initial_guess=nothing,
                            initial_guess_rejection_factor=gmres_warm_start_rejection_factor,
                            recycle_directions=nothing,
                            recycle_coefficient_limit=gmres_recycle_coefficient_limit,
                            flexible=gmres_flexible,
                            workspace=cold_workspace,
                            row_scale=equation_scale,
                        )
                    end
                end
                solve_seconds += retry_seconds
                gmres_cold_retries += 1
            end
            # (rounding floor) a solve that stalls above its tolerance is taken when rounding in double precision
            # alone leaves that much: no method gets below it, and the unknowns are as exact as the arithmetic
            # gives them.  Otherwise the run stops here.
            result.converged || taken_at_rounding_floor(
                console_lock, system.matrix, rhs, result.solution, result.relative_residual, core_tolerance,
                equation_scale, current_pass,
            )
            # (kept directions) what the preconditioner gave in this solve waits for the end of the sweep
            if kept_store !== nothing && !isempty(result.directions)
                lock(solver_state_lock) do
                    kept_waiting[trajectory_eval] = result.directions
                end
            end
            factor_refresh_batch === nothing || factor_refresh_batch.release(collocation_stage)
            fast_dump_dir = get(ENV, "GTAP_FAST_DUMP_DIR", "")
            if !isempty(fast_dump_dir) && current_pass <= parse(Int, get(ENV, "GTAP_FAST_DUMP_PASSES", "0"))
                mkpath(fast_dump_dir)
                serialize(joinpath(fast_dump_dir, "pass_$(lpad(current_pass, 3, "0")).jls"), (
                    matrix=system.matrix,
                    rhs=rhs,
                    lambda=Float64(lambda),
                    interval=interval_index,
                    trajectory_eval=trajectory_eval,
                    initial_guess=initial_guess,
                    solution=result.solution,
                    iterations=result.iterations,
                ))
            end
            solution = result.solution
            iterations = result.iterations
            preconditioner_solves = result.preconditioner_solves
            relative_residual = result.relative_residual
            if gmres_deflation_count > 0 && !isempty(result.ritz_vectors)
                lock(solver_state_lock) do
                    stored_deflation = get!(deflation_directions_by_key, deflation_key) do
                        Vector{Vector{Float64}}()
                    end
                    prepend!(stored_deflation, result.ritz_vectors)
                    length(stored_deflation) > gmres_deflation_count && resize!(
                        stored_deflation,
                        gmres_deflation_count,
                    )
                end
            end
            if gmres_warm_start
                lock(solver_state_lock) do
                    record_solver_solution!(warm_start_key, solution)
                    push!(solver_solution_history, (
                        interval_index=interval_index,
                        collocation_iteration=collocation_iteration,
                        collocation_stage=collocation_stage,
                        lambda=Float64(lambda),
                        solution=solution,
                    ))
                    if trajectory_steps == 0 && integrator == "gauss"
                        for stage_index in 1:collocation_stages
                            key = (:gauss_stage, stage_index)
                            key == warm_start_key || record_solver_solution!(key, solution)
                        end
                    elseif trajectory_steps == 0
                        for trajectory_lane in trajectory_lanes
                            key = (:lane, abspath(trajectory_lane))
                            key == warm_start_key || record_solver_solution!(key, solution)
                        end
                    end
                end
            end
        else
            factorization = nothing
            solve_seconds = @elapsed begin
                factorization = lu(Float64.(system.matrix))
                solution = factorization \ rhs
            end
            relative_residual = norm(system.matrix * solution - rhs) / max(norm(rhs), eps(Float64))
            iterations = 1
        end

        # the unknowns that appear in one equation only, from their own equations: exact, where the linear
        # solver gave them to its tolerance
        take_from_own_equations!(solution, own_rows, system.matrix, rhs,
            GTAPPardisoGMRES.product!(Vector{Float64}(undef, length(rhs)), system.matrix, solution))

        derivative = nothing
        welfare_diagnostics = nothing
        cge301_report_rates = Float64[]
        welfare_rate_values = Float64[]
        cge301_us_dpsave = 0.0
        native_backsolve_seconds = 0.0
        native_backsolve_refreshed = false
        derivative_seconds = @elapsed begin
            if coefficient_provider == "native"
                active_native_provider = get(
                    native_provider_by_lane,
                    abspath(lane_dir),
                    native_provider,
                )
                variable_rates = nothing
                active_native_lock = native_provider_locks[active_native_provider]
                native_backsolve_seconds = @elapsed lock(active_native_lock) do
                    native_backsolve_refreshed = stage_coefficients === nothing && ensure_native_data!(
                        active_native_provider,
                        state,
                    )
                    if cge301_fiscal
                        solution, applied, cge301_us_dpsave = cge301_close_us_budget!(
                            cge301_closure,cge301_saving_change,context,state,active_native_provider,system,
                            solution,rhs,applied,factor,workspace,cge301_prior_unit,output_dir,current_pass,lambda;preconditioner_callback=callback)
                    end
                    variable_rates = evaluate_native_variable_rates(
                        active_native_provider,
                        system,
                        solution,
                        applied;
                        coefficients=stage_coefficients,
                    )
                end
                derivative, _ = state_derivative(context, state, variable_rates)
                has_own_text(native_provider) &&
                    (welfare_diagnostics = carry_auxiliary_welfare!(state, variable_rates, derivative))
                if track_cge301_reports
                    usa = only(findall(==("usa"),lowercase.(context.regions)))
                    cge301_report_rates = vcat(vec(variable_rates["qfe"]), vec(@view variable_rates["qxs"][:,:,usa]))
                    cge301_fiscal && push!(cge301_report_rates,cge301_us_dpsave)
                end
            else
                tms_rate = zeros(
                    Float64,
                    length(context.commodities),
                    length(context.regions),
                    length(context.regions),
                )
                commodity_positions = Dict(
                    label => index for (index, label) in enumerate(context.commodities)
                )
                region_positions = Dict(
                    label => index for (index, label) in enumerate(context.regions)
                )
                for shock in tangent_shocks
                    shock.variable == "tms" || continue
                    commodity, source, destination = lowercase.(shock.labels)
                    tms_rate[
                        commodity_positions[commodity],
                        region_positions[source],
                        region_positions[destination],
                    ] = shock.value
                end
                derivative, _ = state_derivative(
                    context,
                    state,
                    system,
                    solution,
                    tms_rate,
                )
            end
            # the standard model: its welfare block, which the matrix has from the initial formulas, put right
            has_own_text(native_provider) || (welfare_diagnostics = correct_auxiliary_welfare_derivative!(
                context,
                state,
                system,
                solution,
                applied,
                derivative,
            ))
            if welfare_pass !== nothing
                # after the correction: the contributions kept in the system are scaled, and the recipes of
                # their parents read them
                welfare_provider = get(native_provider_by_lane, abspath(lane_dir), native_provider)
                welfare_rate_values = lock(native_provider_locks[welfare_provider]) do
                    stage_coefficients === nothing && ensure_native_data!(welfare_provider, state)
                    welfare_rates(
                        welfare_pass,
                        welfare_provider,
                        system,
                        solution,
                        applied,
                        welfare_diagnostics.evscalfact;
                        coefficients=stage_coefficients,
                    )
                end
            end
        end
        evaluation_row = (
            pass=current_pass,
            interval=interval_index,
            trajectory_steps=trajectory_steps,
            trajectory_eval=trajectory_eval,
            lambda=lambda,
            write_seconds=write_seconds,
            eq4_seconds=eq4_seconds,
            parse_seconds=parse_seconds,
            native_data_copy_seconds=get(native_timings, :data_copy, 0.0),
            native_source_formula_seconds=get(native_timings, :source_formulas, 0.0),
            native_generated_formula_seconds=get(native_timings, :generated_formulas, 0.0),
            native_static_emission_seconds=get(native_timings, :static_emission, 0.0),
            native_submatrix_emission_seconds=get(native_timings, :submatrix_emission, 0.0),
            native_value_scatter_seconds=get(native_timings, :value_scatter, 0.0),
            native_matrix_refresh_seconds=get(native_timings, :matrix_refresh_total, 0.0),
            native_backsolve_seconds=native_backsolve_seconds,
            native_backsolve_refreshed=native_backsolve_refreshed,
            prediction_seconds=prediction_seconds,
            system_predicted=system_predicted,
            system_reused=system_reused,
            rhs_seconds=rhs_seconds,
            solve_seconds=solve_seconds,
            derivative_seconds=derivative_seconds,
            iterations=iterations,
            preconditioner_solves=preconditioner_solves,
            preconditioner_factor=preconditioner_factor,
            gmres_cold_retries=gmres_cold_retries,
            warm_start_source=warm_start_source,
            warm_start_lambda=warm_start_lambda,
            warm_start_distance=warm_start_distance,
            initial_relative_residual=backend == "pardiso-gmres" ?
                result.initial_relative_residual : 1.0,
            requested_initial_relative_residual=backend == "pardiso-gmres" ?
                result.requested_initial_relative_residual : 1.0,
            initial_guess_rejected=backend == "pardiso-gmres" ?
                result.initial_guess_rejected : false,
            pre_recycle_relative_residual=backend == "pardiso-gmres" ?
                result.pre_recycle_relative_residual : 1.0,
            recycle_relative_residual=backend == "pardiso-gmres" ?
                result.recycle_relative_residual : 1.0,
            recycle_vectors_requested=backend == "pardiso-gmres" ?
                result.recycle_vectors_requested : 0,
            recycle_vectors_used=backend == "pardiso-gmres" ?
                result.recycle_vectors_used : 0,
            recycle_accepted=backend == "pardiso-gmres" ? result.recycle_accepted : false,
            deflation_vectors_requested=backend == "pardiso-gmres" ?
                result.deflation_vectors_requested : 0,
            deflation_vectors_used=backend == "pardiso-gmres" ?
                result.deflation_vectors_used : 0,
            deflation_accepted=backend == "pardiso-gmres" ? result.deflation_accepted : false,
            flexible_gmres=backend == "pardiso-gmres" ? result.flexible : false,
            requested_linear_tolerance=solve_tolerance,
            core_linear_tolerance=core_tolerance,
            relative_residual=relative_residual,
            matrix_nonzeros=nnz(system.matrix),
            shocks=length(applied),
            maximum_ev_rate_correction=welfare_diagnostics.maximum_ev_rate_correction,
            maximum_ev_alt_rate_correction=welfare_diagnostics.maximum_ev_alt_rate_correction,
            minimum_evscalfact=welfare_diagnostics.minimum_evscalfact,
            maximum_evscalfact=welfare_diagnostics.maximum_evscalfact,
            # eq4_seconds includes waiting for the shared provider; this is the work alone
            refresh_work_seconds=get(native_timings, :coefficient_refresh, 0.0) +
                get(native_timings, :closure_selection, 0.0) +
                get(native_timings, :cache_check, 0.0) +
                get(native_timings, :matrix_refresh_total, 0.0) +
                get(native_timings, :stage_batch_copy, 0.0),
            stage_batch_copy_seconds=get(native_timings, :stage_batch_copy, 0.0),
        )
        lock(rows_lock) do
            push!(evaluation_rows, evaluation_row)
            # (tables) not after every pass: when the last writing is TABLE_SECONDS old
            if table_due(joinpath(output_dir, "nonlinear_passes.csv"), evaluation_rows)
                ordered_rows = sort(evaluation_rows; by=row -> row.pass)
                CSV.write(joinpath(output_dir, "nonlinear_passes.csv"), DataFrame(ordered_rows))
                table_written(joinpath(output_dir, "nonlinear_passes.csv"))
            end
        end
        lock(console_lock) do
            println(
                "pass=$current_pass residual=$(relative_residual) " *
                "solve=$(round(solve_seconds; digits=3))s " *
                "refresh=$(round(eq4_seconds; digits=3))s " *
                "preconditioner=$preconditioner_factor",
            )
            if !isempty(native_timings)
                println(
                    "native refresh detail: data=$(round(get(native_timings, :data_copy, 0.0); digits=3))s " *
                    "source=$(round(get(native_timings, :source_formulas, 0.0); digits=3))s " *
                    "generated=$(round(get(native_timings, :generated_formulas, 0.0); digits=3))s " *
                    "static=$(round(get(native_timings, :static_emission, 0.0); digits=3))s " *
                    "submatrix=$(round(get(native_timings, :submatrix_emission, 0.0); digits=3))s " *
                    "scatter=$(round(get(native_timings, :value_scatter, 0.0); digits=3))s",
                )
            end
            flush(stdout)
        end
        eq4_path === nothing || rm(eq4_path; force=true)
        if stage_coefficients !== nothing
            lock(stage_batch_lock) do
                push!(stage_batch_snapshots, stage_coefficients)
                push!(stage_batch_matrices, system.matrix)
            end
        end
        integrated_rates = track_cge301_reports ? vcat(solution,cge301_report_rates) : solution
        welfare_pass === nothing || (integrated_rates = vcat(integrated_rates, welfare_rate_values))
        return IntegratedDerivative(derivative, integrated_rates)
    end

    system_size = base_system === nothing ? 0 : size(base_system.matrix, 2)
    if system_size == 0
        initial_probe = evaluate(initial_data, 0.0, 0, 0, 0)
        system_size = length(initial_probe.endogenous_rate)
        pass_number[] = 0
        empty!(evaluation_rows)
    elseif track_cge301_reports
        system_size += length(context.endowments)*length(context.activities)*length(context.regions) + length(context.commodities)*length(context.regions)
        cge301_fiscal && (system_size += 1)
    end
    # (welfare decomposition) its rates follow; the measures of convergence stop before them
    welfare_from = system_size
    MEASURED_SOLUTION[] = welfare_pass === nothing ? 0 : system_size
    welfare_pass === nothing || (system_size += welfare_pass.count)
    current = IntegratedState(initial_data, zeros(Float64, system_size))
    # (results by group of shocks) the parts by added-up quantity and group, and what an interval adds to them
    subtotal_groups = length(subtotal_members_list)
    subtotal_size = subtotal_groups == 0 ? 0 : system_size
    subtotal_parts = zeros(Float64, subtotal_size, subtotal_groups)
    subtotal_buffer = zeros(Float64, subtotal_size, subtotal_groups)
    subtotal_weights = zeros(Float64, subtotal_size, subtotal_groups == 0 ? 0 : collocation_stages)
    subtotal_percent_rows = falses(subtotal_size)
    subtotal_guesses = Dict{Int,Vector{Float64}}()
    subtotal_tools = Ref{Any}(nothing)
    # seconds, linear solves, applications of the factor, quantities whose weights an interval did not settle
    subtotal_counts = zeros(Float64, 4)
    if subtotal_groups > 0
        for variable in base_system.endogenous_variables, component in 1:variable.component_count
            column = base_system.global_to_endogenous[variable.global_offset + component - 1]
            column > 0 && (subtotal_percent_rows[column] = !is_change_variable(variable.name, native_provider))
        end
        if welfare_pass !== nothing
            for (name, range) in zip(welfare_pass.names, welfare_pass.ranges)
                is_change_variable(name, native_provider) || (subtotal_percent_rows[welfare_from .+ range] .= true)
            end
        end
    end
    # one linear system of a group: the matrix of the stage, the shocks of the group alone on the right-hand
    # side; the preconditioner of the run's own solves, a start from the group's solution at the stage before
    function subtotal_solve(matrix, rhs, group, tolerance, kept)
        all(iszero, rhs) && return zeros(Float64, length(rhs))
        backend == "pardiso-gmres" || return lu(Float64.(matrix)) \ rhs
        if subtotal_tools[] === nothing
            subtotal_tools[] = (
                gmres=GMRESWorkspace(length(rhs), min(gmres_restart, gmres_maxiter, length(rhs))),
                pardiso=factor_broker === nothing ? PardisoSolveWorkspace(factor) : nothing,
                closure=closure_preconditioner === nothing ? nothing :
                    ClosureLowRankWorkspace(closure_preconditioner),
            )
        end
        tools = subtotal_tools[]
        apply_factor = factor_broker === nothing ?
            ((output, factor_rhs) -> lock(factor_lock) do
                GTAPPardisoGMRES.factor_solve!(
                    output,
                    factor,
                    factor_rhs;
                    refinement_steps=pardiso_preconditioner_refinement,
                    workspace=tools.pardiso,
                )
            end) :
            ((output, factor_rhs) -> batched_factor_solve!(output, factor_broker, factor_rhs))
        callback = closure_preconditioner === nothing ? apply_factor :
            ((output, factor_rhs) -> apply_closure_preconditioner!(
                output,
                closure_preconditioner,
                factor_rhs,
                apply_factor,
                tools.closure,
            ))
        # The solves of the run start close to their solution, extrapolated from earlier passes; a group starts from
        # its solution at the stage before, and under a very large shock can need more iterations than a solve is
        # given: it goes on from where it stopped, twice.  What is then still above its tolerance is taken up to
        # SUBTOTAL_RESIDUAL_MOST (the tolerance of a first sweep; the parts then show in how closely they add up)
        # or at the rounding floor.  Anything else ends the parts (add_subtotals!), not the run.
        local guess, result
        guess = get(subtotal_guesses, group, nothing)
        for attempt in 1:3
            result = gmres_right_pardiso(
                matrix,
                rhs,
                factor;
                restart=gmres_restart,
                maxiter=gmres_maxiter,
                tolerance=tolerance,
                preconditioner_callback=callback,
                initial_guess=guess,
                initial_guess_rejection_factor=gmres_warm_start_rejection_factor,
                flexible=gmres_flexible,
                workspace=tools.gmres,
                kept_space=kept,
                row_scale=equation_scale,
            )
            subtotal_counts[3] += result.preconditioner_solves
            (result.converged || !all(isfinite, result.solution)) && break
            guess = copy(result.solution)
        end
        subtotal_counts[2] += 1
        if !result.converged
            group_residual::Float64 = result.relative_residual
            (isfinite(group_residual) && all(isfinite, result.solution) && (group_residual <= SUBTOTAL_RESIDUAL_MOST ||
                group_residual <= ROUNDING_FLOOR_MULTIPLE *
                    linear_solve_rounding_floor(matrix, rhs, result.solution, equation_scale))) ||
                error("the linear system of group $group cannot be solved to better than $group_residual")
            println("group $group: linear solve taken at a residual of $group_residual, above its tolerance of $tolerance")
        end
        subtotal_guesses[group] = copy(result.solution)
        return result.solution
    end
    # the rates of every added-up quantity for each group, at one stage: what an evaluation works out from the
    # solution of the stage (the contributions from their own equations, the welfare block, the recipes of the
    # welfare decomposition), worked out from the solution of the group
    function subtotal_rates!(rates, data, stage_lambda)
        fill!(rates, 0.0)
        provider = native_provider
        lock(native_provider_locks[provider]) do
            system = evaluate_native_condensed_system(
                provider,
                data;
                exogenous_names=exogenous_names,
                closure_swaps=closure_swaps,
                required_exogenous_shocks=original_shocks,
                expected_nnz=native_expected_nnz,
            )
            tangent = [(
                variable=shock.variable,
                labels=shock.labels,
                value=is_change_variable(shock.variable, native_provider) ? Float64(shock.value) :
                    shock_path_tangent_percent(
                        shock.value,
                        stage_lambda,
                        shock_path,
                        shock_path_switch_lambda,
                        shock_path_transition_lambda,
                    ),
            ) for shock in original_shocks]
            own_rows = own_equation_rows(system)
            unknowns = size(system.matrix, 2)
            subtotal_image = Vector{Float64}(undef, size(system.matrix, 1))
            # (kept directions) the store of the run made ready for the matrix of this stage, once for all
            # groups: read, not added to, so the solves of the run itself see what they saw without the groups
            kept = nothing
            if kept_store !== nothing
                images = lock(solver_state_lock) do
                    wanted = GTAPPardisoGMRES.room(kept_store)
                    key = isempty(kept_images_by_lane) ? abspath(work_dir) : first(keys(kept_images_by_lane))
                    present = get(kept_images_by_lane, key, nothing)
                    if present === nothing || size(present, 2) < wanted
                        present = zeros(Float64, unknowns, wanted)
                        kept_images_by_lane[key] = present
                    end
                    present
                end
                kept = kept_space(kept_store, system.matrix, images)
            end
            for (group, members) in enumerate(subtotal_members_list)
                rhs, applied = shock_rhs(system, tangent[members])
                solution = subtotal_solve(
                    system.matrix,
                    rhs,
                    group,
                    gmres_tolerance * core_share(own_rows, rhs, equation_scale),
                    kept,
                )
                take_from_own_equations!(solution, own_rows, system.matrix, rhs,
                    GTAPPardisoGMRES.product!(subtotal_image, system.matrix, solution))
                evscalfact = has_own_text(provider) ? nothing : correct_auxiliary_welfare_derivative!(
                    context,
                    data,
                    system,
                    solution,
                    applied,
                    Dict{String,Vector{Float64}}(),
                ).evscalfact
                copyto!(view(rates, 1:unknowns, group), solution)
                welfare_pass === nothing || copyto!(
                    view(rates, (welfare_from + 1):(welfare_from + welfare_pass.count), group),
                    welfare_rates(welfare_pass, provider, system, solution, applied, evscalfact),
                )
            end
        end
        return rates
    end
    # an accepted interval: for each stage the rates of the groups at the state of its last sweep, weighted as
    # the interval weighs the rates of the solution; a quantity in per cent by its level along the interval too
    # (returns for how many of those the weights are not settled)
    function make_parts!(interval_index, start, interval, dense)
        unsettled = GTAPSubtotals.path_weights!(
            subtotal_weights,
            start.endogenous_log_percent,
            [derivative.endogenous_rate for derivative in dense.derivatives],
            interval,
            gauss_legendre_tableau(collocation_stages).b,
            GTAPSubtotals.stage_polynomials(dense.nodes),
            subtotal_percent_rows,
        )
        for stage in 1:collocation_stages
            data, stage_lambda = @lock subtotal_lock pop!(subtotal_inputs, (interval_index, stage))
            subtotal_rates!(subtotal_buffer, data, stage_lambda)
            GTAPSubtotals.add_parts!(subtotal_parts, subtotal_weights, stage, subtotal_buffer)
        end
        return unsettled
    end
    # the same, and what a group that cannot be solved for leads to: the parts are given up, the run goes on
    function add_subtotals!(interval_index, start, interval, dense)
        isempty(subtotal_stopped[]) || return nothing
        started = time()
        try
            subtotal_counts[4] += make_parts!(interval_index, start, interval, dense)
        catch problem
            problem isa ErrorException || rethrow()
            subtotal_stopped[] = "in interval $interval_index " * problem.msg
            # no groups from here on: the evaluations of the run keep nothing more for them
            empty!(subtotal_members_list)
            @lock subtotal_lock empty!(subtotal_inputs)
            println("results by group of shocks given up: ", subtotal_stopped[])
            flush(stdout)
            return nothing
        end
        subtotal_counts[1] += time() - started
        println(
            "subtotals interval=$interval_index groups=$subtotal_groups " *
            "seconds=$(round(time() - started; digits=3)) linear_solves=$(Int(subtotal_counts[2])) " *
            "factor_applications=$(Int(subtotal_counts[3]))",
        )
        flush(stdout)
        return nothing
    end
    lambda = 0.0
    completed_intervals = 0
    next_initial_derivative = nothing
    interval_rows = NamedTuple[]
    gragg_convergence_rows = NamedTuple[]
    collocation_rows = NamedTuple[]
    resumed_gauss_dense_history = nothing
    accuracy_filename = integrator == "gragg" ? "interval_accuracy.csv" :
        (integrator == "gauss" ? "collocation_accuracy.csv" : "rk_step_accuracy.csv")
    if resume
        for interval_index in eachindex(intervals)
            checkpoint_path = joinpath(output_dir, "checkpoint_interval_$(interval_index).jls")
            isfile(checkpoint_path) || break
            checkpoint = deserialize(checkpoint_path)
            checkpoint.interval == interval_index || error("Invalid interval checkpoint $checkpoint_path")
            checkpoint_integrator = hasproperty(checkpoint, :integrator) ?
                checkpoint.integrator : "dopri54"
            checkpoint_integrator == integrator || allow_integrator_change_on_resume || error(
                "Checkpoint integrator mismatch: $checkpoint_path",
            )
            checkpoint_welfare_state_version = hasproperty(
                checkpoint,
                :auxiliary_welfare_state_version,
            ) ? checkpoint.auxiliary_welfare_state_version : 0
            checkpoint_welfare_state_version == AUXILIARY_WELFARE_STATE_VERSION || error(
                "Checkpoint auxiliary welfare state mismatch: $checkpoint_path",
            )
            require_auxiliary_welfare_state(checkpoint.state.data)
            if hasproperty(checkpoint, :interval_fraction)
                isapprox(
                    checkpoint.interval_fraction,
                    intervals[interval_index];
                    atol=1e-14,
                    rtol=0.0,
                ) || error("Checkpoint interval fraction mismatch: $checkpoint_path")
            elseif integrator == "gragg"
                error("Gragg checkpoint lacks interval metadata: $checkpoint_path")
            end
            checkpoint_coordinate = hasproperty(checkpoint, :state_coordinate) ?
                checkpoint.state_coordinate : "level"
            checkpoint_coordinate == state_coordinate || error(
                "Checkpoint state coordinate mismatch: $checkpoint_path",
            )
            checkpoint_shock_path = hasproperty(checkpoint, :shock_path) ?
                checkpoint.shock_path : "level"
            checkpoint_shock_path_switch = hasproperty(
                checkpoint,
                :shock_path_switch_lambda,
            ) ? checkpoint.shock_path_switch_lambda : 0.25
            checkpoint_shock_path_transition = hasproperty(
                checkpoint,
                :shock_path_transition_lambda,
            ) ? checkpoint.shock_path_transition_lambda : 0.125
            piecewise_shock_path = shock_path in (
                "piecewise-geometric",
                "piecewise-smooth-geometric",
            )
            legacy_piecewise_boundary = piecewise_shock_path &&
                checkpoint_shock_path == "level" &&
                checkpoint.lambda <= shock_path_switch_lambda + 1e-12
            same_shock_path = checkpoint_shock_path == shock_path && (
                !piecewise_shock_path || isapprox(
                    checkpoint_shock_path_switch,
                    shock_path_switch_lambda;
                    atol=1e-14,
                    rtol=0.0,
                )
            ) && (
                shock_path != "piecewise-smooth-geometric" || isapprox(
                    checkpoint_shock_path_transition,
                    shock_path_transition_lambda;
                    atol=1e-14,
                    rtol=0.0,
                )
            )
            same_shock_path || legacy_piecewise_boundary || error(
                "Checkpoint shock-path mismatch: $checkpoint_path",
            )
            if checkpoint_integrator == integrator && integrator == "gragg"
                checkpoint.step_counts == step_schedules[interval_index] || error(
                    "Checkpoint step schedule mismatch: $checkpoint_path",
                )
                checkpoint_extrapolation = hasproperty(checkpoint, :gragg_extrapolation) ?
                    checkpoint.gragg_extrapolation : "legacy"
                checkpoint_extrapolation == gragg_extrapolation || error(
                    "Checkpoint Gragg extrapolation mismatch: $checkpoint_path",
                )
                checkpoint_endpoint_evaluations = hasproperty(
                    checkpoint,
                    :gragg_endpoint_evaluations,
                ) ? checkpoint.gragg_endpoint_evaluations : "all"
                checkpoint_endpoint_evaluations == gragg_endpoint_schedules[interval_index] || error(
                    "Checkpoint Gragg endpoint evaluation mismatch: $checkpoint_path",
                )
                checkpoint_penultimate_predictor = hasproperty(
                    checkpoint,
                    :gragg_penultimate_predictor,
                ) ? checkpoint.gragg_penultimate_predictor : "none"
                checkpoint_penultimate_predictor ==
                    gragg_penultimate_schedules[interval_index] || error(
                    "Checkpoint Gragg penultimate predictor mismatch: $checkpoint_path",
                )
                checkpoint_reuses_derivative = hasproperty(
                    checkpoint,
                    :reuse_gragg_endpoint_derivative,
                ) ? checkpoint.reuse_gragg_endpoint_derivative : false
                !reuse_gragg_endpoint_derivative && checkpoint_reuses_derivative && error(
                    "Cannot resume exact-boundary mode from a derivative-reuse checkpoint: $checkpoint_path",
                )
            elseif checkpoint_integrator == integrator && integrator == "gauss"
                checkpoint_stages = hasproperty(checkpoint, :collocation_stages) ?
                    checkpoint.collocation_stages : 0
                checkpoint_stages == collocation_stages || error(
                    "Checkpoint collocation stage mismatch: $checkpoint_path",
                )
                checkpoint_iterations = hasproperty(checkpoint, :collocation_iterations) ?
                    checkpoint.collocation_iterations : 0
                checkpoint_iterations == collocation_iteration_schedules[interval_index] || error(
                    "Checkpoint collocation iteration mismatch: $checkpoint_path",
                )
                checkpoint_schedule = hasproperty(
                    checkpoint,
                    :collocation_iteration_schedules,
                ) ? checkpoint.collocation_iteration_schedules : ""
                checkpoint_schedule_values = parse_int_list(checkpoint_schedule)
                length(checkpoint_schedule_values) >= interval_index &&
                    checkpoint_schedule_values[1:interval_index] ==
                        collocation_iteration_schedules[1:interval_index] || error(
                        "Checkpoint collocation schedule prefix mismatch: $checkpoint_path",
                    )
                checkpoint_gmres_schedule = if hasproperty(
                    checkpoint,
                    :collocation_gmres_tolerance_schedules,
                )
                    checkpoint.collocation_gmres_tolerance_schedules
                elseif hasproperty(checkpoint, :collocation_gmres_tolerance_schedule)
                    common_schedule = parse_float_list(
                        checkpoint.collocation_gmres_tolerance_schedule,
                    )
                    length(common_schedule) >= maximum(collocation_iteration_schedules) || error(
                        "Checkpoint collocation GMRES tolerance schedule is incomplete: $checkpoint_path",
                    )
                    join(
                        (join(common_schedule[1:iterations], ',') for
                            iterations in collocation_iteration_schedules),
                        ';',
                    )
                else
                    join(
                        (join(fill(gmres_tolerance, iterations), ',') for
                            iterations in collocation_iteration_schedules),
                        ';',
                    )
                end
                checkpoint_gmres_schedule_values = split(checkpoint_gmres_schedule, ';')
                requested_gmres_schedule_values = split(
                    collocation_gmres_tolerance_schedules_string,
                    ';',
                )
                length(checkpoint_gmres_schedule_values) >= interval_index &&
                    checkpoint_gmres_schedule_values[1:interval_index] ==
                        requested_gmres_schedule_values[1:interval_index] || error(
                        "Checkpoint collocation GMRES tolerance schedule prefix mismatch: $checkpoint_path",
                    )
                for (property, expected) in (
                    (:collocation_tolerance, collocation_tolerance),
                    (:collocation_scaled_tolerance, collocation_scaled_tolerance),
                    (:collocation_anderson_regularization, collocation_anderson_regularization),
                )
                    actual = hasproperty(checkpoint, property) ? getproperty(checkpoint, property) : NaN
                    isapprox(actual, expected; atol=0.0, rtol=0.0) || error(
                        "Checkpoint $property mismatch: $checkpoint_path",
                    )
                end
                # Relaxation and the Anderson coefficient bound affect only
                # future fixed-point iterates, so they may be retuned after an
                # accepted checkpoint boundary.
                for (property, expected) in (
                    (:collocation_minimum_iterations, collocation_minimum_iterations),
                    (:collocation_anderson_depth, collocation_anderson_depth),
                    (:collocation_anderson_start, collocation_anderson_start),
                )
                    actual = hasproperty(checkpoint, property) ? getproperty(checkpoint, property) : 0
                    actual == expected || error("Checkpoint $property mismatch: $checkpoint_path")
                end
                # Acceleration changes only how future fixed-point iterates are formed;
                # the accepted checkpoint state remains a valid interval boundary.
                checkpoint_reuse = hasproperty(checkpoint, :collocation_system_reuse_iterations) ?
                    checkpoint.collocation_system_reuse_iterations : ""
                checkpoint_reuse == join(
                    sort!(collect(collocation_system_reuse_iterations)),
                    ',',
                ) || error("Checkpoint collocation system-reuse mismatch: $checkpoint_path")
                checkpoint_prediction = hasproperty(
                    checkpoint,
                    :collocation_system_predict_iterations,
                ) ? checkpoint.collocation_system_predict_iterations : ""
                checkpoint_prediction == join(
                    sort!(collect(collocation_system_predict_iterations)),
                    ',',
                ) || error("Checkpoint collocation system-prediction mismatch: $checkpoint_path")
                checkpoint_prediction_fraction = hasproperty(
                    checkpoint,
                    :collocation_system_prediction_fraction,
                ) ? checkpoint.collocation_system_prediction_fraction : 1.0
                checkpoint_prediction_fraction == collocation_system_prediction_fraction || error(
                    "Checkpoint collocation system-prediction fraction mismatch: $checkpoint_path",
                )
                for (property, expected) in (
                    (:factor_refresh_cycling, factor_refresh_cycling),
                    (:collocation_dense_predictor, collocation_dense_predictor),
                    (:collocation_accelerated_endpoint, collocation_accelerated_endpoint),
                )
                    actual = hasproperty(checkpoint, property) ? getproperty(checkpoint, property) : false
                    actual == expected || error("Checkpoint $property mismatch: $checkpoint_path")
                end
                # The stage predictor only seeds future fixed-point iterations. It
                # does not alter an accepted checkpoint state and may be retuned
                # when a dense extrapolation is unsafe on a strongly nonlinear path.
                checkpoint_initial_predictor = hasproperty(
                    checkpoint,
                    :collocation_initial_predictor,
                ) ? checkpoint.collocation_initial_predictor : "euler"
                checkpoint_initial_predictor == collocation_initial_predictor || error(
                    "Checkpoint collocation initial-predictor mismatch: $checkpoint_path",
                )
                checkpoint_frozen_correction = hasproperty(
                    checkpoint,
                    :collocation_frozen_secant_correction,
                ) ? checkpoint.collocation_frozen_secant_correction : 0.0
                checkpoint_frozen_correction == collocation_frozen_secant_correction || error(
                    "Checkpoint collocation frozen-correction mismatch: $checkpoint_path",
                )
            end
            completed_intervals = interval_index
            lambda = checkpoint.lambda
            current = checkpoint.state
            if integrator == "gauss" && collocation_dense_predictor
                if legacy_piecewise_boundary && shock_path == "piecewise-geometric"
                    resumed_gauss_dense_history = nothing
                    println(
                        "discarding dense-output predictor history after shock-path change: " *
                        checkpoint_path,
                    )
                elseif hasproperty(checkpoint, :gauss_dense_history)
                    resumed_gauss_dense_history = checkpoint.gauss_dense_history
                elseif interval_index < length(intervals)
                    @warn "Gauss checkpoint lacks dense-output history; resumed stage prediction will differ from an uninterrupted run" checkpoint_path
                end
            end
            next_initial_derivative = reuse_gragg_endpoint_derivative &&
                hasproperty(checkpoint, :reuse_gragg_endpoint_derivative) &&
                checkpoint.reuse_gragg_endpoint_derivative &&
                hasproperty(checkpoint, :endpoint_derivative) ? checkpoint.endpoint_derivative : nothing
        end
        passes_path = joinpath(output_dir, "nonlinear_passes.csv")
        if completed_intervals > 0 && isfile(passes_path)
            existing = CSV.read(passes_path, DataFrame)
            existing = existing[existing.interval .<= completed_intervals, :]
            for row in NamedTuple.(eachrow(existing))
                push!(
                    evaluation_rows,
                    merge((
                        prediction_seconds=0.0,
                        system_predicted=false,
                        warm_start_source="unknown",
                        warm_start_lambda=NaN,
                        warm_start_distance=NaN,
                        initial_relative_residual=1.0,
                        requested_initial_relative_residual=1.0,
                        initial_guess_rejected=false,
                        requested_linear_tolerance=gmres_tolerance,
                    ), row),
                )
            end
            pass_number[] = isempty(existing) ? 0 : maximum(existing.pass)
        end
        accuracy_path = joinpath(output_dir, accuracy_filename)
        if completed_intervals > 0 && isfile(accuracy_path)
            existing = CSV.read(accuracy_path, DataFrame)
            existing = existing[existing.interval .<= completed_intervals, :]
            append!(interval_rows, NamedTuple.(eachrow(existing)))
        end
        completed_intervals > 0 && println("resuming after interval=$completed_intervals lambda=$lambda pass=$(pass_number[])")
    end
    stage_refinement_needed = false
    if integrator == "gauss" && completed_intervals > 0
        collocation_stage_limit > 0 && length(interval_rows) != completed_intervals &&
            error("Cannot verify the Gauss stage limit: incomplete accuracy history for the resumed intervals")
        for (i, row) in pairs(interval_rows)
            if collocation_stage_limit > 0
                row.interval == i || error("Missing Gauss accuracy record for interval $i")
                check_gauss_stage(i, row.maximum_scaled_stage_residual,
                    collocation_stage_limit, row.maximum_stage_residual_header)
            end
            if collocation_refinement_limit > 0 && row.maximum_scaled_stage_residual > collocation_refinement_limit
                stage_refinement_needed = true
            end
        end
    end
    wall_start = time()
    if integrator == "gragg"
        for interval_index in (completed_intervals + 1):length(intervals)
            interval = intervals[interval_index]
            interval_step_counts = step_schedules[interval_index]
            initial_system = interval_index == 1 ||
                interval_index == completed_intervals + 1 ? base_system : nothing
            endpoint, raw, table, endpoint_derivative = gragg_interval(
                current,
                lambda,
                interval,
                interval_step_counts,
                evaluate,
                interval_index;
                initial_system=initial_system,
                initial_derivative_override=reuse_gragg_endpoint_derivative ?
                    next_initial_derivative : nothing,
                trajectory_lanes=trajectory_lanes,
                trajectory_scheduling=trajectory_scheduling,
                state_coordinate=state_coordinate,
                extrapolation_mode=gragg_extrapolation,
                endpoint_evaluations=gragg_endpoint_schedules[interval_index],
                penultimate_predictor=gragg_penultimate_schedules[interval_index],
            )
            for row_index in eachindex(interval_step_counts)
                raw_gap_to_previous = row_index == 1 ? nothing :
                    embedded_state_gap(raw[row_index], raw[row_index - 1])
                diagonal_gap_to_previous = row_index == 1 ? nothing :
                    embedded_state_gap(table[row_index][row_index], table[row_index - 1][row_index - 1])
                push!(gragg_convergence_rows, (
                    interval=interval_index,
                    start_fraction=lambda,
                    end_fraction=lambda + interval,
                    row=row_index,
                    steps=interval_step_counts[row_index],
                    raw_maximum_scaled_data_gap=raw_gap_to_previous === nothing ?
                        NaN : raw_gap_to_previous.maximum_scaled,
                    raw_maximum_scaled_solution_gap=raw_gap_to_previous === nothing ?
                        NaN : raw_gap_to_previous.solution_maximum_scaled,
                    diagonal_maximum_scaled_data_gap=diagonal_gap_to_previous === nothing ?
                        NaN : diagonal_gap_to_previous.maximum_scaled,
                    diagonal_maximum_scaled_solution_gap=diagonal_gap_to_previous === nothing ?
                        NaN : diagonal_gap_to_previous.solution_maximum_scaled,
                ))
            end
            CSV.write(
                joinpath(output_dir, "gragg_convergence.csv"),
                DataFrame(gragg_convergence_rows),
            )
            minimum_vxsb = minimum(endpoint.data["vxsb"])
            minimum_vxsb >= -1e-6 || error(
                "Gragg interval $interval_index failed VXSB range test: $minimum_vxsb",
            )
            coarse_table_row = table[length(table) - 1]
            fine_gap = state_gap(table[end][end], coarse_table_row[end])
            scaled_fine_gap = embedded_state_gap(table[end][end], coarse_table_row[end])
            raw_gap = state_gap(raw[end], raw[end - 1])
            if require_gragg_scaled_tolerance && !(max(
                scaled_fine_gap.maximum_scaled,
                scaled_fine_gap.solution_maximum_scaled,
            ) <= gragg_scaled_tolerance)
                solution_component = endogenous_component_label(
                    base_system,
                    scaled_fine_gap.solution_maximum_component,
                )
                scaled_solution_component = endogenous_component_label(
                    base_system,
                    scaled_fine_gap.solution_maximum_scaled_component,
                )
                error(
                    "Gragg interval $interval_index failed extrapolation error test: " *
                    "maximum_scaled=$(scaled_fine_gap.maximum_scaled) " *
                    "header=$(scaled_fine_gap.maximum_scaled_header) " *
                    "rms_scaled=$(scaled_fine_gap.root_mean_squared_scaled) " *
                    "solution_maximum=$(scaled_fine_gap.solution_maximum) " *
                    "solution_component=$solution_component " *
                    "solution_maximum_scaled=$(scaled_fine_gap.solution_maximum_scaled) " *
                    "solution_maximum_scaled_component=$scaled_solution_component " *
                    "exceeds $gragg_scaled_tolerance",
                )
            end
            lambda += interval
            current = endpoint
            next_initial_derivative = reuse_gragg_endpoint_derivative ? endpoint_derivative : nothing
            push!(interval_rows, (
                interval=interval_index,
                start_fraction=lambda - interval,
                end_fraction=lambda,
                interval_fraction=interval,
                step_counts=join(interval_step_counts, ','),
                raw_mean_absolute_data_gap=raw_gap.mean_absolute,
                raw_maximum_data_gap=raw_gap.maximum,
                extrapolated_mean_absolute_data_gap=fine_gap.mean_absolute,
                extrapolated_maximum_data_gap=fine_gap.maximum,
                extrapolated_maximum_header=fine_gap.maximum_header,
                extrapolated_maximum_solution_log_percent_gap=fine_gap.maximum_solution_log_percent,
                extrapolated_root_mean_squared_scaled_gap=
                    scaled_fine_gap.root_mean_squared_scaled,
                extrapolated_maximum_scaled_gap=scaled_fine_gap.maximum_scaled,
                extrapolated_maximum_scaled_header=scaled_fine_gap.maximum_scaled_header,
                extrapolated_solution_root_mean_squared_log_percent_gap=
                    scaled_fine_gap.solution_root_mean_squared,
                extrapolated_solution_maximum_log_percent_gap=
                    scaled_fine_gap.solution_maximum,
                extrapolated_solution_maximum_component=endogenous_component_label(
                    base_system,
                    scaled_fine_gap.solution_maximum_component,
                ),
                extrapolated_solution_root_mean_squared_scaled_gap=
                    scaled_fine_gap.solution_root_mean_squared_scaled,
                extrapolated_solution_maximum_scaled_gap=
                    scaled_fine_gap.solution_maximum_scaled,
                extrapolated_solution_maximum_scaled_component=endogenous_component_label(
                    base_system,
                    scaled_fine_gap.solution_maximum_scaled_component,
                ),
                elapsed_seconds=time() - wall_start,
            ))
            CSV.write(joinpath(output_dir, accuracy_filename), DataFrame(interval_rows))
            if write_interval_checkpoints
                write_har_state(context.data_template, current.data, joinpath(output_dir, "checkpoint_interval_$(interval_index).har"))
                serialize(joinpath(output_dir, "checkpoint_interval_$(interval_index).jls"), (
                    interval=interval_index,
                    lambda=lambda,
                    state=current,
                    integrator=integrator,
                    state_coordinate=state_coordinate,
                    gragg_extrapolation=gragg_extrapolation,
                    gragg_endpoint_evaluations=gragg_endpoint_schedules[interval_index],
                    gragg_penultimate_predictor=gragg_penultimate_schedules[interval_index],
                    reuse_gragg_endpoint_derivative=reuse_gragg_endpoint_derivative,
                    endpoint_derivative=next_initial_derivative,
                    auxiliary_welfare_state_version=AUXILIARY_WELFARE_STATE_VERSION,
                    shock_path=shock_path,
                    shock_path_switch_lambda=shock_path_switch_lambda,
                    shock_path_transition_lambda=shock_path_transition_lambda,
                    interval_fraction=interval,
                    step_counts=interval_step_counts,
                ))
            end
            println(
                "accepted interval=$interval_index lambda=$lambda " *
                "max_scaled_gap=$(scaled_fine_gap.maximum_scaled) " *
                "max_data_gap=$(fine_gap.maximum)",
            )
            flush(stdout)
            raw = nothing
            table = nothing
            GC.gc()
            interval_index == stop_after_interval && break
        end
    elseif integrator == "dopri54"
        fsal_derivative = nothing
        for interval_index in (completed_intervals + 1):length(intervals)
            interval = intervals[interval_index]
            initial_system = interval_index == 1 ||
                interval_index == completed_intervals + 1 ? base_system : nothing
            endpoint, embedded, fsal_derivative, gap = dopri54_step(
                current,
                lambda,
                interval,
                evaluate,
                interval_index;
                initial_derivative=fsal_derivative,
                initial_system=initial_system,
            )
            minimum_vxsb = minimum(endpoint.data["vxsb"])
            minimum_vxsb >= -1e-6 || error(
                "Dormand-Prince interval $interval_index failed VXSB range test: $minimum_vxsb",
            )
            if require_rk_scaled_tolerance && !(max(
                gap.maximum_scaled,
                gap.solution_maximum_scaled,
            ) <= rk_scaled_tolerance)
                scaled_solution_component = endogenous_component_label(
                    base_system,
                    gap.solution_maximum_scaled_component,
                )
                error(
                    "Dormand-Prince interval $interval_index failed embedded error test: " *
                    "maximum_scaled=$(gap.maximum_scaled) header=$(gap.maximum_scaled_header) " *
                    "rms_scaled=$(gap.root_mean_squared_scaled) " *
                    "solution_maximum=$(gap.solution_maximum) " *
                    "solution_maximum_scaled=$(gap.solution_maximum_scaled) " *
                    "solution_maximum_scaled_component=$scaled_solution_component " *
                    "exceeds $rk_scaled_tolerance",
                )
            end
            lambda += interval
            current = endpoint
            push!(interval_rows, (
                interval=interval_index,
                start_fraction=lambda - interval,
                end_fraction=lambda,
                interval_fraction=interval,
                embedded_mean_absolute_data_gap=gap.mean_absolute,
                embedded_root_mean_squared_data_gap=gap.root_mean_squared,
                embedded_root_mean_squared_scaled_data_gap=gap.root_mean_squared_scaled,
                embedded_maximum_data_gap=gap.maximum,
                embedded_maximum_data_header=gap.maximum_header,
                embedded_maximum_scaled_data_gap=gap.maximum_scaled,
                embedded_maximum_scaled_data_header=gap.maximum_scaled_header,
                embedded_solution_root_mean_squared_log_percent_gap=gap.solution_root_mean_squared,
                embedded_solution_maximum_log_percent_gap=gap.solution_maximum,
                embedded_solution_root_mean_squared_scaled_gap=
                    gap.solution_root_mean_squared_scaled,
                embedded_solution_maximum_scaled_gap=gap.solution_maximum_scaled,
                embedded_solution_maximum_scaled_component=endogenous_component_label(
                    base_system,
                    gap.solution_maximum_scaled_component,
                ),
                minimum_vxsb=minimum_vxsb,
                elapsed_seconds=time() - wall_start,
            ))
            CSV.write(joinpath(output_dir, accuracy_filename), DataFrame(interval_rows))
            if write_interval_checkpoints
                write_har_state(context.data_template, current.data, joinpath(output_dir, "checkpoint_interval_$(interval_index).har"))
                serialize(joinpath(output_dir, "checkpoint_interval_$(interval_index).jls"), (
                    interval=interval_index,
                    lambda=lambda,
                    state=current,
                    integrator=integrator,
                    state_coordinate=state_coordinate,
                    auxiliary_welfare_state_version=AUXILIARY_WELFARE_STATE_VERSION,
                    shock_path=shock_path,
                    shock_path_switch_lambda=shock_path_switch_lambda,
                    shock_path_transition_lambda=shock_path_transition_lambda,
                    interval_fraction=interval,
                ))
            end
            println(
                "accepted dopri54 interval=$interval_index lambda=$lambda " *
                "rms_scaled_gap=$(gap.root_mean_squared_scaled) max_scaled_gap=$(gap.maximum_scaled)",
            )
            flush(stdout)
            embedded = nothing
            GC.gc()
            interval_index == stop_after_interval && break
        end
    elseif integrator == "gauss"
        gauss_dense_history = resumed_gauss_dense_history
        for interval_index in (completed_intervals + 1):length(intervals)
            interval = intervals[interval_index]
            needs_boundary_predictor = interval_index == completed_intervals + 1 &&
                gauss_dense_history === nothing
            initial_system = interval_index == 1 || needs_boundary_predictor ?
                base_system : nothing
            initial_stage_states = if collocation_dense_predictor &&
                gauss_dense_history !== nothing
                extrapolated_gauss_stage_states(
                    current,
                    gauss_dense_history,
                    interval,
                    gauss_legendre_tableau(collocation_stages).c;
                    state_coordinate=state_coordinate,
                    method=collocation_stage_predictor,
                )
            else
                nothing
            end
            dense_output_sink = Ref{Any}(nothing)
            endpoint, gap, convergence = gauss_collocation_interval(
                current,
                lambda,
                interval,
                evaluate,
                interval_index;
                stages=collocation_stages,
                iterations=collocation_iteration_schedules[interval_index],
                relaxation=collocation_relaxation,
                tolerance=collocation_tolerance,
                scaled_tolerance=collocation_scaled_tolerance,
                adaptive_gate=collocation_adaptive_gate,
                minimum_iterations=collocation_minimum_iterations,
                acceleration=collocation_acceleration,
                anderson_depth=collocation_anderson_depth,
                anderson_start=collocation_anderson_start,
                anderson_regularization=collocation_anderson_regularization,
                anderson_coefficient_limit=collocation_anderson_coefficient_limit,
                accelerated_endpoint=collocation_accelerated_endpoint,
                initial_predictor=collocation_initial_predictor,
                frozen_secant_correction=collocation_frozen_secant_correction,
                initial_system=initial_system,
                initial_stage_states=initial_stage_states,
                dense_output_sink=dense_output_sink,
                frozen_predictor_lanes=stage_batch ? String[] : trajectory_lanes,
                frozen_predictor_tolerance=collocation_frozen_predictor_tolerance,
                trajectory_lanes=trajectory_lanes,
                state_coordinate=state_coordinate,
                prepare_factor_refresh_batch=prepare_factor_refresh_batch,
                linear_tolerance_schedule=
                    collocation_gmres_tolerance_schedules[interval_index],
                refinement_limit=sweep_limit,
                refinement_iterations=collocation_refinement_iterations,
                # the stage with the highest lambda needs the most iterations: it takes the engine first
                stage_order=stage_pipeline ? collect(collocation_stages:-1:1) : nothing,
                after_evaluations=learn_from_sweep,
            )
            minimum_vxsb = minimum(endpoint.data["vxsb"])
            minimum_vxsb >= -1e-6 || error(
                "Gauss interval $interval_index failed VXSB range test: $minimum_vxsb",
            )
            # (results by group of shocks) `current` is still the state the interval started from
            subtotal_groups == 0 || add_subtotals!(interval_index, current, interval, dense_output_sink[])
            for row in convergence
                push!(collocation_rows, merge((
                    interval=interval_index,
                    start_fraction=lambda,
                    end_fraction=lambda + interval,
                ), row))
            end
            if table_due(joinpath(output_dir, "collocation_convergence.csv"), collocation_rows)
                CSV.write(
                    joinpath(output_dir, "collocation_convergence.csv"),
                    DataFrame(collocation_rows),
                )
                table_written(joinpath(output_dir, "collocation_convergence.csv"))
            end
            check_gauss_stage(interval_index, gap.maximum_scaled, collocation_stage_limit,
                gap.maximum_scaled_header)
            if require_collocation_scaled_tolerance && !(max(
                gap.maximum_scaled,
                gap.solution_maximum_scaled,
            ) <= collocation_scaled_tolerance)
                scaled_solution_component = endogenous_component_label(
                    base_system,
                    gap.solution_maximum_scaled_component,
                )
                error(
                    "Gauss interval $interval_index did not converge: " *
                    "maximum_scaled_data_stage_residual=$(gap.maximum_scaled) " *
                    "maximum_scaled_solution_stage_residual=$(gap.solution_maximum_scaled) " *
                    "solution_component=$scaled_solution_component exceeds " *
                    "$collocation_scaled_tolerance after $(length(convergence)) iterations",
                )
            end
            lambda += interval
            current = endpoint
            gauss_dense_history = dense_output_sink[]
            push!(interval_rows, (
                interval=interval_index,
                start_fraction=lambda - interval,
                end_fraction=lambda,
                interval_fraction=interval,
                stages=collocation_stages,
                completed_iterations=length(convergence),
                maximum_scaled_stage_residual=gap.maximum_scaled,
                maximum_stage_residual_header=gap.maximum_scaled_header,
                root_mean_squared_scaled_stage_residual=gap.root_mean_squared_scaled,
                maximum_solution_log_percent_stage_residual=gap.solution_maximum,
                root_mean_squared_scaled_solution_stage_residual=
                    gap.solution_root_mean_squared_scaled,
                maximum_scaled_solution_stage_residual=gap.solution_maximum_scaled,
                maximum_scaled_solution_stage_residual_component=endogenous_component_label(
                    base_system,
                    gap.solution_maximum_scaled_component,
                ),
                endpoint_accelerated=last(convergence).endpoint_accelerated,
                minimum_vxsb=minimum_vxsb,
                elapsed_seconds=time() - wall_start,
            ))
            if table_due(joinpath(output_dir, accuracy_filename), interval_rows)
                CSV.write(joinpath(output_dir, accuracy_filename), DataFrame(interval_rows))
                table_written(joinpath(output_dir, accuracy_filename))
            end
            if write_interval_checkpoints
                write_har_state(
                    context.data_template,
                    current.data,
                    joinpath(output_dir, "checkpoint_interval_$(interval_index).har"),
                )
                serialize(joinpath(output_dir, "checkpoint_interval_$(interval_index).jls"), (
                    interval=interval_index,
                    lambda=lambda,
                    state=current,
                    integrator=integrator,
                    state_coordinate=state_coordinate,
                    auxiliary_welfare_state_version=AUXILIARY_WELFARE_STATE_VERSION,
                    shock_path=shock_path,
                    shock_path_switch_lambda=shock_path_switch_lambda,
                    shock_path_transition_lambda=shock_path_transition_lambda,
                    interval_fraction=interval,
                    collocation_stages=collocation_stages,
                    collocation_iterations=collocation_iteration_schedules[interval_index],
                    collocation_iteration_schedules=join(collocation_iteration_schedules, ','),
                    collocation_gmres_tolerance_schedules=
                        collocation_gmres_tolerance_schedules_string,
                    collocation_relaxation=collocation_relaxation,
                    collocation_tolerance=collocation_tolerance,
                    collocation_scaled_tolerance=collocation_scaled_tolerance,
                    require_collocation_scaled_tolerance=
                        require_collocation_scaled_tolerance,
                    collocation_minimum_iterations=collocation_minimum_iterations,
                    collocation_acceleration=collocation_acceleration,
                    collocation_anderson_depth=collocation_anderson_depth,
                    collocation_anderson_start=collocation_anderson_start,
                    collocation_anderson_regularization=collocation_anderson_regularization,
                    collocation_anderson_coefficient_limit=collocation_anderson_coefficient_limit,
                    collocation_accelerated_endpoint=collocation_accelerated_endpoint,
                    collocation_system_reuse_iterations=join(
                        sort!(collect(collocation_system_reuse_iterations)),
                        ',',
                    ),
                    collocation_system_predict_iterations=join(
                        sort!(collect(collocation_system_predict_iterations)),
                        ',',
                    ),
                    collocation_system_prediction_fraction=collocation_system_prediction_fraction,
                    factor_refresh_cycling=factor_refresh_cycling,
                    collocation_dense_predictor=collocation_dense_predictor,
                    collocation_stage_predictor=collocation_stage_predictor,
                    collocation_initial_predictor=collocation_initial_predictor,
                    collocation_frozen_secant_correction=collocation_frozen_secant_correction,
                    gauss_dense_history=gauss_dense_history,
                ))
                # (tables) a run that is resumed from this checkpoint reads the passes up to it from their file
                write_waiting_tables()
            end
            needs_refinement = collocation_refinement_limit > 0 && gap.maximum_scaled > collocation_refinement_limit
            stage_refinement_needed |= needs_refinement
            decision = needs_refinement ? "needs refinement" : "accepted"
            println(
                "$decision gauss interval=$interval_index lambda=$lambda " *
                "max_scaled_stage_residual=$(gap.maximum_scaled) " *
                "solution_stage_residual=$(gap.solution_maximum)",
            )
            flush(stdout)
            collect_between_steps()
            interval_index == stop_after_interval && break
        end
    else
        for interval_index in (completed_intervals + 1):length(intervals)
            interval = intervals[interval_index]
            initial_system = interval_index == 1 ||
                interval_index == completed_intervals + 1 ? base_system : nothing
            endpoint, gap = if integrator == "dop853"
                dop853_step(
                    current,
                    lambda,
                    interval,
                    evaluate,
                    interval_index;
                    initial_system=initial_system,
                    state_coordinate=state_coordinate,
                )
            else
                vern9_step(
                    current,
                    lambda,
                    interval,
                    evaluate,
                    interval_index;
                    initial_system=initial_system,
                    state_coordinate=state_coordinate,
                )
            end
            minimum_vxsb = minimum(endpoint.data["vxsb"])
            minimum_vxsb >= -1e-6 || error(
                "$(uppercase(integrator)) interval $interval_index failed VXSB range test: $minimum_vxsb",
            )
            if require_rk_scaled_tolerance && !(gap.maximum_scaled <= rk_scaled_tolerance)
                error(
                    "$(uppercase(integrator)) interval $interval_index failed embedded error test: " *
                    "maximum_scaled=$(gap.maximum_scaled) header=$(gap.maximum_scaled_header) " *
                    "rms_scaled=$(gap.root_mean_squared_scaled) " *
                    "solution_maximum=$(gap.solution_maximum) exceeds $rk_scaled_tolerance",
                )
            end
            lambda += interval
            current = endpoint
            push!(interval_rows, (
                interval=interval_index,
                start_fraction=lambda - interval,
                end_fraction=lambda,
                interval_fraction=interval,
                estimated_mean_absolute_local_data_error=gap.mean_absolute,
                estimated_root_mean_squared_local_data_error=gap.root_mean_squared,
                estimated_root_mean_squared_scaled_local_data_error=gap.root_mean_squared_scaled,
                estimated_maximum_local_data_error=gap.maximum,
                estimated_maximum_local_data_error_header=gap.maximum_header,
                estimated_maximum_scaled_local_data_error=gap.maximum_scaled,
                estimated_maximum_scaled_local_data_error_header=gap.maximum_scaled_header,
                estimated_solution_root_mean_squared_local_log_percent_error=gap.solution_root_mean_squared,
                estimated_solution_maximum_local_log_percent_error=gap.solution_maximum,
                minimum_vxsb=minimum_vxsb,
                elapsed_seconds=time() - wall_start,
            ))
            CSV.write(joinpath(output_dir, accuracy_filename), DataFrame(interval_rows))
            if write_interval_checkpoints
                write_har_state(context.data_template, current.data, joinpath(output_dir, "checkpoint_interval_$(interval_index).har"))
                serialize(joinpath(output_dir, "checkpoint_interval_$(interval_index).jls"), (
                    interval=interval_index,
                    lambda=lambda,
                    state=current,
                    integrator=integrator,
                    state_coordinate=state_coordinate,
                    auxiliary_welfare_state_version=AUXILIARY_WELFARE_STATE_VERSION,
                    shock_path=shock_path,
                    shock_path_switch_lambda=shock_path_switch_lambda,
                    shock_path_transition_lambda=shock_path_transition_lambda,
                    interval_fraction=interval,
                ))
            end
            println(
                "accepted $integrator interval=$interval_index lambda=$lambda " *
                "estimated_rms_scaled_error=$(gap.root_mean_squared_scaled) " *
                "estimated_max_scaled_error=$(gap.maximum_scaled)",
            )
            flush(stdout)
            GC.gc()
            interval_index == stop_after_interval && break
        end
    end

    # (tables) the rows that the files do not hold yet; the path ends here, the results are written below
    write_waiting_tables()
    path_seconds = time() - wall_start
    broker_stats = factor_broker === nothing ? (
        batch_counts=Int[],
        pardiso_seconds=0.0,
        thread_counts=Int[],
    ) : stop_batched_pardiso!(factor_broker)
    final_har = joinpath(output_dir, "julia_$(integrator)_updated.har")
    write_har_state(context.data_template, current.data, final_har)
    write_integrated_solution(
        joinpath(output_dir, "julia_integrated_solution.csv"),
        reference_system[],
        current.endogenous_log_percent;
        provider=native_provider,
        recovered=welfare_pass === nothing ? nothing : io -> write_recovered_rows(
            io,
            welfare_pass,
            native_provider,
            current.endogenous_log_percent,
            welfare_from,
        ),
    )
    welfare_identity_gap = NaN
    welfare_identity_relative_gap = NaN
    if welfare_pass !== nothing
        welfare_seconds = @elapsed begin
            results = welfare_results(
                welfare_pass,
                native_provider,
                reference_system[],
                current.endogenous_log_percent,
                welfare_from,
                welfare_shock_by_column,
            )
            labels = file_labels(GTAPWelfareDecomposition.Labels(
                context.regions,
                context.commodities,
                context.activities,
                context.endowments,
                context.margins,
            ), native_sets_path)
            GTAPHarIO.write_har(
                joinpath(output_dir, "welfare.har"),
                welfare_tables(results, initial_data, current.data, labels),
            )
            GTAPHarIO.write_har(
                joinpath(output_dir, "volume.har"),
                volume_tables(results, initial_data, labels),
            )
            checks = welfare_checks(results)
            CSV.write(joinpath(output_dir, "welfare_checks.csv"), DataFrame(checks))
            write_by_region(joinpath(output_dir, "welfare_by_region.csv"), results, labels)
            identities = [row for row in checks if row.kind == "identity"]
            welfare_identity_gap = maximum(row.gap for row in identities)
            welfare_identity_relative_gap = maximum(row.gap / max(row.size, 1.0) for row in identities)
        end
        accuracy = only(row for row in checks if row.kind == "accuracy")
        together = only(row for row in checks if row.kind == "contributions")
        by_model = only(row for row in checks if row.kind == "model file")
        share(row) = row.gap / max(row.size, 1.0)
        million(gap) = gap >= 100.0 ? string(round(gap; digits=1)) : string(round(gap; sigdigits=3))
        # arrays that the solution file leaves to the welfare file (write_recovered_rows)
        welfare_file_only = count(range -> length(range) > 200_000, welfare_pass.ranges)
        welfare_line = "welfare decomposition: welfare.har and volume.har written, " *
            "$(length(welfare_pass.names) - welfare_file_only) variables added to the solution file" *
            (welfare_file_only == 0 ? "" :
                " ($welfare_file_only larger ones, of more than 200,000 cells, are in welfare.har alone)") *
            "; added up along the $shock_path path; largest gaps in US\$ million (and as a share): " *
            "EV and the sum of its seven contributions $(million(together.gap)) " *
            "($(round(share(together); sigdigits=2))), EV and EV_ALT $(million(accuracy.gap)) " *
            "($(round(share(accuracy); sigdigits=2))), a total and its parts " *
            "$(million(welfare_identity_gap)) ($(round(welfare_identity_relative_gap; sigdigits=2)))"
        println(welfare_line, "; written in $(round(welfare_seconds; digits=2)) s")
        welfare_note = contributions_note(checks, results, labels, has_own_text(native_provider) ?
            GTAPModelText.own_welfare_equations(native_tab_path) : String[])
        isempty(welfare_note) || println(welfare_note)
        # for the launcher: the line, then the figures
        write(joinpath(output_dir, "welfare_summary.txt"), join((
            welfare_line,
            welfare_identity_gap,
            welfare_identity_relative_gap,
            accuracy.gap,
            share(accuracy),
            by_model.gap,
            shock_path,
            length(welfare_pass.names),
            welfare_pass.count,
            together.gap,
            share(together),
            welfare_note,
        ), '\n'))
    end
    # (results by group of shocks) subtotals.csv, the groups, and with the welfare decomposition a welfare file
    # for each group; for groups that take every shock once, how far their parts are from adding up to the
    # results (the linear solves: a group's are solved to a tolerance of their own)
    subtotal_gap = (percent=NaN, percent_row=0, change=NaN, change_row=0)
    if subtotal_groups > 0 && !isempty(subtotal_stopped[])
        subtotal_line = "results by group of shocks: not made; " * subtotal_stopped[] *
            ".  The results of the run are those of a run without groups"
        println(subtotal_line)
        write(joinpath(output_dir, "subtotals_summary.txt"), subtotal_line * "\n" * string(subtotal_groups))
    elseif subtotal_groups > 0
        subtotal_write_seconds = @elapsed begin
            GTAPSubtotals.write_groups(
                joinpath(output_dir, "subtotal_groups.csv"),
                subtotal_statements,
                subtotal_members_list,
                original_shocks,
            )
            write_subtotals(
                joinpath(output_dir, "subtotals.csv"),
                reference_system[],
                current.endogenous_log_percent,
                subtotal_parts,
                native_provider.changes;
                recovered=welfare_pass === nothing ? nothing : io -> write_recovered_subtotals(
                    io,
                    welfare_pass,
                    native_provider,
                    current.endogenous_log_percent,
                    subtotal_parts,
                    welfare_from,
                ),
            )
            if welfare_pass !== nothing
                for (group, members) in enumerate(subtotal_members_list)
                    _, group_shocks = shock_rhs(base_system, original_shocks[members])
                    group_results = welfare_results(
                        welfare_pass,
                        native_provider,
                        reference_system[],
                        view(subtotal_parts, :, group),
                        welfare_from,
                        Dict(Int(shock.global_column) => Float64(shock.value) for shock in group_shocks);
                        reported=true,
                    )
                    GTAPHarIO.write_har(
                        joinpath(output_dir, "welfare_subtotal_$group.har"),
                        welfare_tables(group_results, initial_data, current.data, labels),
                    )
                end
            end
        end
        subtotal_whole = GTAPSubtotals.partition(subtotal_members_list, original_shocks)
        # the unknowns, and with the welfare decomposition the variables it recovers
        subtotal_unknowns = size(base_system.matrix, 2)
        recovered_rows = welfare_pass === nothing ? (1:0) : (welfare_from + 1):(welfare_from + welfare_pass.count)
        subtotal_gap = GTAPSubtotals.adding_up(
            (1:subtotal_unknowns, recovered_rows),
            current.endogenous_log_percent,
            subtotal_parts,
            subtotal_percent_rows,
        )
        subtotal_labels = map((subtotal_gap.percent_row, subtotal_gap.change_row)) do row
            row == 0 ? "" : row <= subtotal_unknowns ? endogenous_component_label(base_system, row) :
                GTAPSubtotals.recovered_label(welfare_pass, native_provider, row - welfare_from)
        end
        subtotal_line = "results by group of shocks: $subtotal_groups group" * (subtotal_groups == 1 ? "" : "s") *
            " (subtotals.csv; subtotal_groups.csv names them" *
            (welfare_pass === nothing ? "" : "; welfare_subtotal_1.har" *
                (subtotal_groups == 1 ? "" : " to welfare_subtotal_$subtotal_groups.har")) * "); " *
            (subtotal_whole ?
                "the groups take every shock once: their parts add up to the results within " *
                "$(round(subtotal_gap.percent; sigdigits=2)) of a percentage point " *
                "($(subtotal_labels[1])) and US\$ $(round(subtotal_gap.change; sigdigits=2)) million " *
                "($(subtotal_labels[2]))" :
                "the groups do not take every shock once: their parts do not add up to the results") *
            (subtotal_counts[4] == 0 ? "" : "; in $(Int(subtotal_counts[4])) cases the level of a quantity moves too " *
                "fast within an interval for its parts to be settled (confirm them with a finer setting)")
        println(
            subtotal_line,
            "; $(round(subtotal_counts[1]; digits=2)) s of the path for $(Int(subtotal_counts[2])) linear solves, ",
            "written in $(round(subtotal_write_seconds; digits=2)) s",
        )
        # for the launcher: the line, then the figures
        write(joinpath(output_dir, "subtotals_summary.txt"), join((
            subtotal_line,
            subtotal_groups,
            subtotal_whole,
            subtotal_gap.percent,
            subtotal_gap.change,
            subtotal_counts[1],
            Int(subtotal_counts[2]),
            Int(subtotal_counts[3]),
            Int(subtotal_counts[4]),
        ), '\n'))
    end
    if track_cge301_reports
        offset=size(reference_system[].matrix,2)
        raw=current.endogenous_log_percent
        rf,ra,rr,rc=length(context.endowments),length(context.activities),length(context.regions),length(context.commodities)
        qfe=reshape(@view(raw[offset+1:offset+rf*ra*rr]),rf,ra,rr)
        qxs=reshape(@view(raw[offset+rf*ra*rr+1:offset+rf*ra*rr+rc*rr]),rc,rr)
        if cge301_fiscal
            # the saving parameter follows the two reports; the rates of a welfare decomposition come after it
            us_dpsave=raw[offset+rf*ra*rr+rc*rr+1]
            open(joinpath(output_dir,"closure_control.csv"),"w") do f
                println(f,"closure,us_saving_distribution_change_pct,standard_nominal_saving_change_musd")
                println(f,join((cge301_closure,100*expm1(us_dpsave/100),cge301_saving_change),','))
            end
        end
        open(joinpath(output_dir,"qfe.csv"),"w") do f
            println(f,"factor,activity,region,value")
            for r in 1:rr,a in 1:ra,e in 1:rf
                println(f,context.endowments[e],",",context.activities[a],",",context.regions[r],",",100*expm1(qfe[e,a,r]/100))
            end
        end
        open(joinpath(output_dir,"qxs.csv"),"w") do f
            println(f,"commodity,source,pct")
            for r in 1:rr,c in 1:rc
                println(f,context.commodities[c],",",context.regions[r],",",100*expm1(qxs[c,r]/100))
            end
        end
    end
    write_integrated_solution_limitations(
        joinpath(output_dir, "integrated_solution_limitations.txt"),
    )
    println("auxiliary GTAP utility and welfare UPDATE state persisted across refreshes")
    CSV.write(joinpath(output_dir, "summary.csv"), DataFrame([(
        julia_version=string(VERSION),
        cpu_name=Sys.CPU_NAME,
        cpu_threads=Sys.CPU_THREADS,
        total_memory_bytes=Sys.total_memory(),
        integrator=integrator,
        state_coordinate=state_coordinate,
        auxiliary_welfare_update_state="persisted_in_integrator",
        auxiliary_welfare_state_version=AUXILIARY_WELFARE_STATE_VERSION,
        shock_path=shock_path,
        shock_path_switch_lambda=shock_path_switch_lambda,
        shock_path_transition_lambda=shock_path_transition_lambda,
        welfare_change_output_status="path_integrated",
        welfare_decomposition=welfare_pass !== nothing,
        standard_welfare_section=welfare_section_is_standard,
        welfare_identity_gap=welfare_identity_gap,
        welfare_identity_relative_gap=welfare_identity_relative_gap,
        subtotal_groups=subtotal_groups,
        subtotal_seconds=subtotal_counts[1],
        subtotal_gap_percent=subtotal_gap.percent,
        subtotal_gap_change=subtotal_gap.change,
        gragg_extrapolation=integrator == "gragg" ? gragg_extrapolation : "",
        gragg_endpoint_evaluations=integrator == "gragg" ? gragg_endpoint_evaluations : "",
        gragg_endpoint_schedules=integrator == "gragg" ?
            join(gragg_endpoint_schedules, ';') : "",
        gragg_penultimate_predictor=integrator == "gragg" ?
            gragg_penultimate_predictor : "",
        gragg_penultimate_schedules=integrator == "gragg" ?
            join(gragg_penultimate_schedules, ';') : "",
        reuse_gragg_endpoint_derivative=integrator == "gragg" ?
            reuse_gragg_endpoint_derivative : false,
        backend=backend,
        coefficient_provider=coefficient_provider,
        gempack_runtime_dependency=coefficient_provider == "gempack",
        eq4_parser=eq4_parser,
        rows=size(reference_system[].matrix,2),
        # the rows of the solution file, by which compare_runs.jl knows that it is whole
        solution_rows=countlines(joinpath(output_dir, "julia_integrated_solution.csv")) - 1,
        step_counts=integrator == "gragg" ?
            join((join(schedule, ',') for schedule in step_schedules), ';') : "",
        collocation_stages=integrator == "gauss" ? collocation_stages : 0,
        collocation_iterations=integrator == "gauss" ? collocation_iterations : 0,
        collocation_iteration_schedules=integrator == "gauss" ?
            join(collocation_iteration_schedules, ',') : "",
        collocation_gmres_tolerance_schedules=integrator == "gauss" ?
            collocation_gmres_tolerance_schedules_string : "",
        collocation_dense_predictor=integrator == "gauss" ? collocation_dense_predictor : false,
        collocation_stage_predictor=integrator == "gauss" && collocation_dense_predictor ?
            collocation_stage_predictor : "",
        collocation_initial_predictor=integrator == "gauss" ?
            collocation_initial_predictor : "",
        collocation_frozen_secant_correction=integrator == "gauss" ?
            collocation_frozen_secant_correction : 0.0,
        collocation_relaxation=integrator == "gauss" ? collocation_relaxation : 0.0,
        collocation_tolerance=integrator == "gauss" ? collocation_tolerance : 0.0,
        collocation_scaled_tolerance=integrator == "gauss" ?
            collocation_scaled_tolerance : 0.0,
        require_collocation_scaled_tolerance=integrator == "gauss" ?
            require_collocation_scaled_tolerance : false,
        rk_scaled_tolerance=integrator in ("dopri54", "dop853", "vern9") ?
            rk_scaled_tolerance : 0.0,
        require_rk_scaled_tolerance=integrator in ("dopri54", "dop853", "vern9") ?
            require_rk_scaled_tolerance : false,
        gragg_scaled_tolerance=integrator == "gragg" ? gragg_scaled_tolerance : 0.0,
        require_gragg_scaled_tolerance=integrator == "gragg" ?
            require_gragg_scaled_tolerance : false,
        collocation_minimum_iterations=integrator == "gauss" ?
            collocation_minimum_iterations : 0,
        collocation_acceleration=integrator == "gauss" ? collocation_acceleration : "",
        collocation_anderson_depth=integrator == "gauss" ? collocation_anderson_depth : 0,
        collocation_anderson_start=integrator == "gauss" ? collocation_anderson_start : 0,
        collocation_anderson_regularization=integrator == "gauss" ?
            collocation_anderson_regularization : 0.0,
        collocation_anderson_coefficient_limit=integrator == "gauss" ?
            collocation_anderson_coefficient_limit : 0.0,
        collocation_accelerated_endpoint=integrator == "gauss" ?
            collocation_accelerated_endpoint : false,
        collocation_system_reuse_iterations=integrator == "gauss" ?
            join(sort!(collect(collocation_system_reuse_iterations)), ',') : "",
        collocation_system_predict_iterations=integrator == "gauss" ?
            join(sort!(collect(collocation_system_predict_iterations)), ',') : "",
        collocation_system_prediction_fraction=integrator == "gauss" ?
            collocation_system_prediction_fraction : 0.0,
        closure_low_rank_cache=closure_low_rank_cache_path,
        closure_low_rank_cache_status=closure_low_rank_cache_status,
        closure_low_rank_cache_seconds=closure_low_rank_cache_seconds,
        preconditioner_artifact_mode=preconditioner_artifact_mode,
        write_interval_checkpoints=write_interval_checkpoints,
        allow_integrator_change_on_resume=allow_integrator_change_on_resume,
        stop_after_interval=stop_after_interval,
        completed_intervals=count(interval -> interval <= lambda + 1e-12, cumsum(intervals)),
        final_lambda=lambda,
        continuation_complete=isapprox(lambda, 1.0; atol=1e-12, rtol=0.0),
        collocation_refinement_limit=collocation_refinement_limit,
        collocation_stage_limit=collocation_stage_limit,
        stage_refinement_needed=stage_refinement_needed,
        intervals=join(intervals, ','),
        nonlinear_passes=pass_number[],
        trajectory_workers=trajectory_workers,
        trajectory_scheduling=integrator in ("gragg", "gauss") ? trajectory_scheduling : "",
        refresh_mmnz=refresh_mmnz === nothing ? "" : refresh_mmnz,
        refresh_eq4_retained=false,
        refresh_cpu_ids=join(refresh_cpu_ids, ','),
        refresh_high_priority=refresh_high_priority,
        factor_refresh_cycling=factor_refresh_cycling,
        synchronize_parallel_solves=synchronize_parallel_solves,
        collocation_stage_batch=stage_batch,
        collocation_stage_pipeline=stage_pipeline,
        collocation_frozen_predictor_tolerance=collocation_frozen_predictor_tolerance === nothing ?
            gmres_tolerance : collocation_frozen_predictor_tolerance,
        factor_refresh_cycles=factor_cycle_count[],
        factor_refresh_release_seconds=factor_cycle_release_seconds[],
        factor_refresh_restore_seconds=factor_cycle_restore_seconds[],
        julia_threads=Threads.nthreads(),
        blas_threads=BLAS.get_num_threads(),
        pardiso_batch_size=factor_broker === nothing ? 1 : pardiso_batch_size,
        pardiso_batch_wait_ms=factor_broker === nothing ? 0.0 : pardiso_batch_wait_ms,
        pardiso_batch_thread_counts=join(broker_stats.thread_counts, ','),
        pardiso_preconditioner_refinement=pardiso_preconditioner_refinement,
        pardiso_batch_counts=join(broker_stats.batch_counts, ','),
        pardiso_batched_call_seconds=broker_stats.pardiso_seconds,
        secondary_preconditioner=secondary_factor !== nothing,
        secondary_switch_lambda=secondary_factor === nothing ? "" : secondary_switch_lambda,
        gmres_warm_start=gmres_warm_start,
        gmres_warm_start_mode=gmres_warm_start_mode,
        gmres_warm_start_points=gmres_warm_start_points,
        gmres_warm_start_rejection_factor=gmres_warm_start_rejection_factor,
        gmres_reuse_workspace=gmres_reuse_workspace,
        gmres_flexible=gmres_flexible,
        gmres_recycle_depth=gmres_recycle_depth,
        gmres_kept_directions=gmres_kept_directions,
        gmres_residual_norm=equation_scale === nothing ? "plain" : "rows",
        kept_directions_held=kept_store === nothing ? 0 : kept_store.count,
        kept_directions_offered=kept_store === nothing ? 0 : kept_store.offered,
        kept_images_seconds=kept_store === nothing ? 0.0 : kept_store.images_seconds,
        kept_learning_seconds=kept_store === nothing ? 0.0 : kept_store.learning_seconds,
        gmres_recycle_scope=gmres_recycle_scope,
        gmres_recycle_coefficient_limit=gmres_recycle_coefficient_limit,
        gmres_recycle_acceptances=count(row -> row.recycle_accepted, evaluation_rows),
        gmres_recycle_vectors_used=sum(row -> row.recycle_vectors_used, evaluation_rows),
        collocation_adaptive_gate=collocation_adaptive_gate,
        gmres_deflation_count=gmres_deflation_count,
        gmres_deflation_scope=gmres_deflation_scope,
        gmres_deflation_acceptances=count(row -> row.deflation_accepted, evaluation_rows),
        gmres_deflation_vectors_used=sum(row -> row.deflation_vectors_used, evaluation_rows),
        gmres_lock_scope=gmres_lock_scope,
        pardiso_factor_precision=factor === nothing ? "" : string(eltype(factor.pardiso_matrix)),
        secondary_pardiso_factor_precision=secondary_factor === nothing ? "" :
            string(eltype(secondary_factor.pardiso_matrix)),
        gmres_tolerance=gmres_tolerance,
        coefficient_prediction_evals=join(sort!(collect(coefficient_prediction_evals)), ','),
        total_wall_seconds=time() - wall_start,
        # the path alone: from its first pass to the end of its last interval (the results are written after it)
        path_seconds=path_seconds,
        collector_pauses=Base.gc_num().pause - collector_before.pause,
        collector_seconds=(Base.gc_num().total_time - collector_before.total_time) / 1e9,
        collector_wait_seconds=(Base.gc_num().total_time_to_safepoint -
            collector_before.total_time_to_safepoint) / 1e9,
        maximum_linear_relative_residual=maximum(
            (row.relative_residual for row in evaluation_rows);
            init=0.0,
        ),
        maximum_exact_sweep_linear_relative_residual=maximum(
            (
                row.relative_residual for row in evaluation_rows
                if row.requested_linear_tolerance == gmres_tolerance
            );
            init=0.0,
        ),
        final_har=final_har,
    )]))
    return output_dir
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    try
        main()
    finally
        write_waiting_tables()
    end
end
