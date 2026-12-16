module GTAPClosureLowRank

using LinearAlgebra
using Serialization
using SparseArrays
using ..GTAPPardisoGMRES: equation_weights, weighted_norm

const CLOSURE_LOW_RANK_CACHE_VERSION = 1

struct ClosureLowRankPreconditioner{TFactor}
    standard_to_target::Vector{Int}
    update_positions::Vector{Int}
    update_solution::Matrix{Float64}
    schur_factor::TFactor
    schur_condition::Float64
    build_seconds::Float64
    validation_relative_residual::Float64
end

mutable struct ClosureLowRankWorkspace
    base_solution::Vector{Float64}
    aligned_solution::Vector{Float64}
    coefficients::Vector{Float64}
end

function ClosureLowRankWorkspace(preconditioner::ClosureLowRankPreconditioner)
    rows = size(preconditioner.update_solution, 1)
    rank = size(preconditioner.update_solution, 2)
    return ClosureLowRankWorkspace(
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rank),
    )
end

function closure_correspondence(target_system, standard_system, expanded_swaps)
    size(target_system.matrix) == size(standard_system.matrix) || error(
        "Target and standard closures have different matrix dimensions",
    )
    length(target_system.global_to_endogenous) == length(standard_system.global_to_endogenous) ||
        error("Target and standard closures have different global component counts")

    left_by_right = Dict(
        swap.right_global_column => swap.left_global_column for swap in expanded_swaps
    )
    standard_to_target = zeros(Int, size(standard_system.matrix, 2))
    for global_column in eachindex(standard_system.global_to_endogenous)
        standard_column = Int(standard_system.global_to_endogenous[global_column])
        standard_column == 0 && continue
        target_column = Int(target_system.global_to_endogenous[global_column])
        if target_column == 0
            replacement_global = get(left_by_right, global_column, 0)
            replacement_global > 0 || error(
                "Target closure removed global column $global_column without a parsed swap",
            )
            target_column = Int(target_system.global_to_endogenous[replacement_global])
            target_column > 0 || error("Closure replacement is not endogenous in the target system")
        end
        standard_to_target[standard_column] = target_column
    end
    all(>(0), standard_to_target) || error("Closure column correspondence is incomplete")
    sort(standard_to_target) == collect(1:length(standard_to_target)) || error(
        "Closure column correspondence is not a permutation",
    )

    update_positions = Int[]
    for swap in expanded_swaps
        standard_column = Int(standard_system.global_to_endogenous[swap.right_global_column])
        target_column = Int(target_system.global_to_endogenous[swap.left_global_column])
        standard_column > 0 || error("Closure swap right side is not endogenous in the standard system")
        target_column > 0 || error("Closure swap left side is not endogenous in the target system")
        standard_to_target[standard_column] == target_column || error(
            "Closure swap does not match the derived column permutation",
        )
        push!(update_positions, standard_column)
    end
    length(unique(update_positions)) == length(update_positions) || error(
        "Closure swap contains duplicate standard columns",
    )
    return standard_to_target, update_positions
end

function fill_update_column!(destination, target_matrix, target_column, standard_matrix, standard_column)
    fill!(destination, 0.0)
    target_rows = rowvals(target_matrix)
    target_values = nonzeros(target_matrix)
    @inbounds for pointer in nzrange(target_matrix, target_column)
        destination[target_rows[pointer]] += Float64(target_values[pointer])
    end
    standard_rows = rowvals(standard_matrix)
    standard_values = nonzeros(standard_matrix)
    @inbounds for pointer in nzrange(standard_matrix, standard_column)
        destination[standard_rows[pointer]] -= Float64(standard_values[pointer])
    end
    return destination
end

function apply_closure_preconditioner!(
    output,
    preconditioner::ClosureLowRankPreconditioner,
    rhs,
    solve_standard!,
    workspace::ClosureLowRankWorkspace,
)
    solve_standard!(workspace.base_solution, rhs)
    @inbounds for (index, position) in enumerate(preconditioner.update_positions)
        workspace.coefficients[index] = workspace.base_solution[position]
    end
    ldiv!(preconditioner.schur_factor, workspace.coefficients)
    copyto!(workspace.aligned_solution, workspace.base_solution)
    mul!(
        workspace.aligned_solution,
        preconditioner.update_solution,
        workspace.coefficients,
        -1.0,
        1.0,
    )
    @inbounds for standard_column in eachindex(preconditioner.standard_to_target)
        output[preconditioner.standard_to_target[standard_column]] =
            workspace.aligned_solution[standard_column]
    end
    return output
end

function finalize_low_rank_preconditioner(
    target_matrix::SparseMatrixCSC,
    standard_to_target,
    update_positions,
    update_solution::Matrix{Float64},
    solve_standard!;
    build_seconds,
    validation_tolerance,
    progress_callback=(stage, seconds, note) -> nothing,
)
    rows, columns = size(target_matrix)
    rows == columns || error("Closure low-rank correction requires a square target system")
    rank = length(update_positions)
    size(update_solution) == (rows, rank) || error(
        "Closure low-rank update dimensions do not match the target system",
    )

    schur = Matrix{Float64}(I, rank, rank)
    @inbounds for row in 1:rank, column in 1:rank
        schur[row, column] += update_solution[update_positions[row], column]
    end
    schur_condition = cond(schur)
    isfinite(schur_condition) || error("Closure low-rank Schur matrix is singular")
    schur_factor = lu(schur)
    progress_callback(
        "closure_low_rank_schur",
        0.0,
        "rank=$rank condition=$schur_condition",
    )

    provisional = ClosureLowRankPreconditioner(
        Int.(standard_to_target),
        Int.(update_positions),
        update_solution,
        schur_factor,
        schur_condition,
        Float64(build_seconds),
        NaN,
    )
    workspace = ClosureLowRankWorkspace(provisional)
    # A system solved by the corrected factor.  Each equation counts by its own size, as in the linear solves: the rows
    # of the matrix differ by nine orders of magnitude and more, and in a plain norm what rounding leaves in the largest
    # of them failed a good correction (3x3 example, a factor in double precision: 3.5e-3, by size 2.6e-4).  Where one
    # application leaves more than the limit, a second takes up what it left: a correction that is right brings that
    # down, one that is wrong does not (2.7 in the example).  Without a limit (a factor in single precision) the number is
    # only recorded, in the plain norm.
    weights = validation_tolerance < floatmax(Float64) ? equation_weights(target_matrix) : ones(Float64, rows)
    validation_rhs = [(sin(0.001 * index) + cos(0.0007 * index)) / weights[index] for index in 1:rows]
    validation_norm = weighted_norm(validation_rhs, weights)
    validation_solution, application = zeros(Float64, rows), zeros(Float64, rows)
    residual = copy(validation_rhs)
    relative_residual = Inf
    for _ in 1:2
        apply_closure_preconditioner!(application, provisional, residual, solve_standard!, workspace)
        validation_solution .+= application
        residual .= validation_rhs .- target_matrix * validation_solution
        relative_residual = weighted_norm(residual, weights) / validation_norm
        relative_residual <= validation_tolerance && break
    end
    relative_residual <= validation_tolerance || error(
        "Closure low-rank validation residual $relative_residual exceeds $validation_tolerance " *
        "(Schur condition $schur_condition)",
    )
    progress_callback(
        "closure_low_rank_validate",
        0.0,
        "rank=$rank condition=$schur_condition relative_residual=$relative_residual",
    )
    return ClosureLowRankPreconditioner(
        provisional.standard_to_target,
        provisional.update_positions,
        provisional.update_solution,
        provisional.schur_factor,
        provisional.schur_condition,
        provisional.build_seconds,
        relative_residual,
    )
end

function build_low_rank_preconditioner(
    standard_matrix::SparseMatrixCSC,
    target_matrix::SparseMatrixCSC,
    standard_to_target,
    update_positions,
    solve_standard!;
    batch_size=8,
    validation_tolerance=1e-8,
    progress_callback=(stage, seconds, note) -> nothing,
)
    size(standard_matrix) == size(target_matrix) || error(
        "Target and standard matrices have different dimensions",
    )
    rows, columns = size(standard_matrix)
    rows == columns || error("Closure low-rank correction requires a square system")
    length(standard_to_target) == columns || error("Closure permutation dimension mismatch")
    rank = length(update_positions)
    rank >= 1 || error("Closure low-rank correction requires at least one swapped component")
    batch_size >= 1 || error("Closure low-rank batch size must be positive")
    all(position -> 1 <= position <= columns, update_positions) || error(
        "Closure update position is outside the matrix",
    )

    started = time()
    update_solution = Matrix{Float64}(undef, rows, rank)
    solved_columns = 0
    while solved_columns < rank
        count = min(batch_size, rank - solved_columns)
        rhs_batch = zeros(Float64, rows, count)
        solution_batch = similar(rhs_batch)
        for local_column in 1:count
            update_index = solved_columns + local_column
            standard_column = update_positions[update_index]
            target_column = standard_to_target[standard_column]
            fill_update_column!(
                @view(rhs_batch[:, local_column]),
                target_matrix,
                target_column,
                standard_matrix,
                standard_column,
            )
        end
        seconds = @elapsed solve_standard!(solution_batch, rhs_batch)
        copyto!(
            @view(update_solution[:, (solved_columns + 1):(solved_columns + count)]),
            solution_batch,
        )
        solved_columns += count
        progress_callback(
            "closure_low_rank_batch",
            seconds,
            "solved=$solved_columns/$rank batch=$count",
        )
    end

    return finalize_low_rank_preconditioner(
        target_matrix,
        standard_to_target,
        update_positions,
        update_solution,
        solve_standard!;
        build_seconds=time() - started,
        validation_tolerance=validation_tolerance,
        progress_callback=progress_callback,
    )
end

function save_low_rank_preconditioner_cache(
    path,
    preconditioner::ClosureLowRankPreconditioner;
    target_artifact_id,
    standard_artifact_id,
)
    cache_path = abspath(path)
    mkpath(dirname(cache_path))
    payload = (
        format_version=CLOSURE_LOW_RANK_CACHE_VERSION,
        target_artifact_id=string(target_artifact_id),
        standard_artifact_id=string(standard_artifact_id),
        rows=size(preconditioner.update_solution, 1),
        rank=size(preconditioner.update_solution, 2),
        standard_to_target=preconditioner.standard_to_target,
        update_positions=preconditioner.update_positions,
        update_solution=preconditioner.update_solution,
        build_seconds=preconditioner.build_seconds,
    )
    temporary_path = cache_path * ".tmp.$(getpid()).$(Threads.threadid())"
    try
        serialize(temporary_path, payload)
        mv(temporary_path, cache_path; force=true)
    finally
        isfile(temporary_path) && rm(temporary_path; force=true)
    end
    return filesize(cache_path)
end

function load_low_rank_preconditioner_cache(
    path,
    target_matrix::SparseMatrixCSC,
    standard_to_target,
    update_positions,
    solve_standard!;
    target_artifact_id,
    standard_artifact_id,
    validation_tolerance,
    progress_callback=(stage, seconds, note) -> nothing,
)
    cache_path = abspath(path)
    isfile(cache_path) || error("Closure low-rank cache does not exist: $cache_path")
    payload = deserialize(cache_path)
    # a correction that was stored for another matrix (the closure was prepared again since, from another database or by
    # another version) is of no use here, and the caller works out a new one
    payload.format_version == CLOSURE_LOW_RANK_CACHE_VERSION &&
        payload.target_artifact_id == string(target_artifact_id) &&
        payload.standard_artifact_id == string(standard_artifact_id) || return nothing
    payload.rows == size(target_matrix, 1) || error(
        "Closure low-rank cache row count does not match the target matrix",
    )
    payload.rank == length(update_positions) || error(
        "Closure low-rank cache rank does not match the current closure",
    )
    payload.standard_to_target == Int.(standard_to_target) || error(
        "Closure low-rank cache column correspondence does not match the current closure",
    )
    payload.update_positions == Int.(update_positions) || error(
        "Closure low-rank cache update positions do not match the current closure",
    )
    return finalize_low_rank_preconditioner(
        target_matrix,
        payload.standard_to_target,
        payload.update_positions,
        payload.update_solution,
        solve_standard!;
        build_seconds=payload.build_seconds,
        validation_tolerance=validation_tolerance,
        progress_callback=progress_callback,
    )
end

export apply_closure_preconditioner!, build_low_rank_preconditioner
export closure_correspondence, ClosureLowRankPreconditioner, ClosureLowRankWorkspace
export load_low_rank_preconditioner_cache, save_low_rank_preconditioner_cache

end
