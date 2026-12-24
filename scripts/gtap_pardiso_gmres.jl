module GTAPPardisoGMRES

using LinearAlgebra
using Pardiso
using SparseArrays

# The same compiled package serves both paths. Read the choice in the worker.
compact_enabled() = get(ENV, "GTAP_COMPACT", "") == "1"

struct BatchedPardisoRequest
    output
    rhs
    completed::Channel{Any}
end

mutable struct BatchedPardisoSolver
    factor
    requests::Channel{Any}
    task::Task
    batch_size::Int
    batch_wait_seconds::Float64
    refinement_steps::Int
    thread_counts::Vector{Int}
    original_threads::Int
    batch_counts::Vector{Int}
    pardiso_seconds::Base.RefValue{Float64}
end

mutable struct PardisoSolveWorkspace{T<:AbstractFloat}
    rhs::Vector{T}
    solution::Vector{T}
end

mutable struct GMRESWorkspace
    rows::Int
    restart::Int
    y_accum::Vector{Float64}
    preconditioned::Vector{Float64}
    correction::Vector{Float64}
    work::Vector{Float64}
    residual::Vector{Float64}
    base_solution::Vector{Float64}
    basis::Matrix{Float64}
    preconditioned_basis::Matrix{Float64}
    hessenberg::Matrix{Float64}
    hessenberg_raw::Matrix{Float64}
    cosine::Vector{Float64}
    sine::Vector{Float64}
    transformed_rhs::Vector{Float64}
end

function GMRESWorkspace(rows, restart)
    rows >= 1 || error("GMRES workspace must have at least one row")
    restart >= 2 || error("GMRES restart must be at least two")
    capacity = compact_enabled() ? min(8, restart) : restart
    return GMRESWorkspace(
        rows,
        restart,
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows, capacity + 1),
        zeros(Float64, rows, capacity),
        zeros(Float64, restart + 1, restart),
        zeros(Float64, restart + 1, restart),
        zeros(Float64, restart),
        zeros(Float64, restart),
        zeros(Float64, restart + 1),
    )
end

"Keep all live columns and the original restart, growing the two tall arrays only when needed."
function reserve_basis!(held::GMRESWorkspace, requested::Integer)
    old = size(held.preconditioned_basis, 2)
    requested <= old && return nothing
    requested <= held.restart || error("GMRES basis request exceeds the restart")
    capacity = min(held.restart, max(requested, 2 * old))
    for name in (:basis, :preconditioned_basis)
        current = getfield(held, name)
        wider = zeros(Float64, held.rows, capacity + (name === :basis))
        copyto!(wider, 1, current, 1, length(current))
        setfield!(held, name, wider)
    end
    return nothing
end

function PardisoSolveWorkspace(factor)
    rows = size(factor.pardiso_matrix, 1)
    FactorType = eltype(factor.pardiso_matrix)
    return PardisoSolveWorkspace(zeros(FactorType, rows), zeros(FactorType, rows))
end

function bounded_recycle_coefficients(gram, projected_residual, coefficient_limit)
    count = length(projected_residual)
    size(gram) == (count, count) || error("Recycle Gram matrix dimension mismatch")
    coefficient_limit > 0.0 || error("Recycle coefficient limit must be positive")
    sequential = zeros(Float64, count)
    for index in 1:count
        denominator = gram[index, index]
        denominator > 0.0 || continue
        remaining_projection = projected_residual[index] -
            dot(@view(gram[index, :]), sequential)
        sequential[index] = clamp(
            remaining_projection / denominator,
            -coefficient_limit,
            coefficient_limit,
        )
    end
    sequential_objective = dot(sequential, gram * sequential) -
        2.0 * dot(projected_residual, sequential)
    best = sequential_objective < 0.0 ? sequential : zeros(Float64, count)
    best_objective = min(sequential_objective, 0.0)
    status_ranges = ntuple(_ -> (-1:1), count)
    for statuses in Iterators.product(status_ranges...)
        candidate = zeros(Float64, count)
        fixed = findall(!=(0), statuses)
        free = findall(==(0), statuses)
        for index in fixed
            candidate[index] = statuses[index] * coefficient_limit
        end
        if !isempty(free)
            free_rhs = copy(projected_residual[free])
            isempty(fixed) || (free_rhs .-= gram[free, fixed] * candidate[fixed])
            free_values = pinv(gram[free, free]; rtol=1e-12) * free_rhs
            all(isfinite, free_values) || continue
            all(abs.(free_values) .<= coefficient_limit * (1.0 + 1e-12)) || continue
            candidate[free] .= clamp.(free_values, -coefficient_limit, coefficient_limit)
        end
        objective = dot(candidate, gram * candidate) -
            2.0 * dot(projected_residual, candidate)
        if isfinite(objective) && objective < best_objective
            best .= candidate
            best_objective = objective
        end
    end
    return best
end

# Harmonic Ritz vectors of the right-preconditioned operator, mapped to solution
# space through the flexible basis Z (A*Z_m = V_{m+1}*Hbar_m). Returns up to
# `count` normalized real vectors spanning the slowest-converging directions.
# Requires the unrotated Hessenberg column copy and the stored flexible basis.
function harmonic_ritz_vectors(hessenberg_raw, preconditioned_basis, inner, count)
    inner >= 2 || return Vector{Vector{Float64}}()
    count = min(count, inner)
    count >= 1 || return Vector{Vector{Float64}}()
    square = Matrix(@view hessenberg_raw[1:inner, 1:inner])
    subdiagonal = hessenberg_raw[inner + 1, inner]
    all(isfinite, square) && isfinite(subdiagonal) || return Vector{Vector{Float64}}()
    harmonic = copy(square)
    if subdiagonal != 0.0
        last_unit = zeros(Float64, inner)
        last_unit[inner] = 1.0
        correction_vector = try
            transpose(square) \ last_unit
        catch
            return Vector{Vector{Float64}}()
        end
        all(isfinite, correction_vector) || return Vector{Vector{Float64}}()
        @views harmonic[:, inner] .+= (subdiagonal * subdiagonal) .* correction_vector
    end
    decomposition = try
        eigen(harmonic)
    catch
        return Vector{Vector{Float64}}()
    end
    # The preconditioned spectrum clusters at one, so the directions that cost
    # GMRES iterations are the outliers: eigenvalues far from the cluster,
    # weighted so that near-zero eigenvalues (the true killers under the
    # p(0)=1 constraint) rank first. Cluster members score near zero.
    scores = [
        abs(value - 1.0) / max(abs(value), 1e-8) for value in decomposition.values
    ]
    order = sortperm(scores; rev=true)
    vectors = Vector{Vector{Float64}}()
    for index in order
        length(vectors) >= count && break
        value = decomposition.values[index]
        imag(value) < 0.0 && continue
        small = @view decomposition.vectors[:, index]
        for component in (real.(small), imag.(small))
            length(vectors) >= count && break
            component_norm = norm(component)
            component_norm > sqrt(eps(Float64)) || continue
            direction = @view(preconditioned_basis[:, 1:inner]) * (component ./ component_norm)
            direction_norm = norm(direction)
            isfinite(direction_norm) && direction_norm > 0.0 || continue
            direction ./= direction_norm
            all(isfinite, direction) || continue
            push!(vectors, direction)
        end
    end
    return vectors
end

# GCRO-DR recycled subspace preparation (Parks et al., SIAM J. Sci. Comput.
# 2006). Given retained solution-space directions U, build C orthonormal and
# U_tilde with matrix*U_tilde == C exactly for the CURRENT matrix via pivoted
# QR of matrix*U. Rank truncation drops nearly collinear columns so the
# transformed coefficients stay bounded. Returns nothing when no usable space
# survives. The initial residual projection (base_solution += U_tilde*(C'r),
# r -= C*(C'r)) is applied here; the caller keeps the Arnoldi process
# orthogonal to C afterwards, which removes the recycled outlier directions
# from the operator seen by GMRES rather than only shrinking the residual.
function prepare_deflation_space!(
    base_solution,
    residual,
    matrix,
    directions;
    rank_relative_tolerance=1e-2,
)
    rows = length(residual)
    valid = Vector{Vector{Float64}}()
    for direction in directions
        length(direction) == rows || error("Deflation direction dimension mismatch")
        all(isfinite, direction) || continue
        push!(valid, direction)
    end
    requested = length(valid)
    requested == 0 && return nothing, 0, false
    images = Matrix{Float64}(undef, rows, requested)
    for (column, direction) in enumerate(valid)
        mul!(@view(images[:, column]), matrix, direction)
    end
    all(isfinite, images) || return nothing, requested, false
    factorization = try
        qr(images, ColumnNorm())
    catch
        return nothing, requested, false
    end
    diagonal = abs.(diag(factorization.R))
    (isempty(diagonal) || diagonal[1] <= 0.0 || !all(isfinite, diagonal)) &&
        return nothing, requested, false
    rank = something(
        findlast(>=(rank_relative_tolerance * diagonal[1]), diagonal),
        0,
    )
    rank >= 1 || return nothing, requested, false
    c_basis = Matrix(factorization.Q)[:, 1:rank]
    permuted = Matrix{Float64}(undef, rows, rank)
    for column in 1:rank
        copyto!(@view(permuted[:, column]), valid[factorization.p[column]])
    end
    u_tilde = permuted / UpperTriangular(factorization.R[1:rank, 1:rank])
    all(isfinite, u_tilde) || return nothing, requested, false
    projection = c_basis' * residual
    all(isfinite, projection) || return nothing, requested, false
    base_solution .+= u_tilde * projection
    residual .-= c_basis * projection
    return (c_basis=c_basis, u_tilde=u_tilde, rank=rank), requested, true
end

# (by rows) A factor made of the matrix handed over by rows (iparm(12) = 0) is applied by PARDISO's parallel
# solve.  For one right-hand side that solve works through the factor on all threads (iparm(25) = 2: 0.36 s for
# GTAP 12b against 0.71 to 0.85 s for the transposed solve of the other form).  For several right-hand sides in
# one call PARDISO gives each of them a thread of its own, and every thread reads the whole factor: three then
# take 1.3 s, more than three single solves one after another (1.1 s).  So a block of up to
# SEQUENTIAL_BLOCK_LIMIT is applied one right-hand side at a time; larger blocks (the columns of a closure's
# correction, 20 at a time) stay one call, which costs less per right-hand side from about six on.
const SEQUENTIAL_BLOCK_LIMIT = 3
factor_by_rows(factor) = Int(factor.solver.iparm[12]) == 0
reduced_factor(factor) = hasproperty(factor, :reduction) && factor.reduction !== nothing

# Sets PARDISO's switch for the solve step: 2 = the parallel solve for one right-hand side, 0 = PARDISO's default
# (for a block: one thread for each right-hand side).  Nothing is changed for a factor of the other form.
function set_solve_mode!(factor, single)
    factor_by_rows(factor) && Pardiso.set_iparm!(factor.solver, 25, single ? 2 : 0)
    return nothing
end

function factor_solve!(output, factor, rhs; refinement_steps=1, workspace=nothing, block=false)
    reduced = reduced_factor(factor)
    if reduced
        refinement_steps == 0 && !block && rhs isa AbstractVector && output isa AbstractVector ||
            error("A reduced factor requires a vector and zero internal refinement")
    end
    Pardiso.set_phase!(factor.solver, Pardiso.SOLVE_ITERATIVE_REFINE)
    Pardiso.set_iparm!(factor.solver, 8, refinement_steps)
    set_solve_mode!(factor, !(rhs isa AbstractMatrix && block))
    reduced && return parentmodule(@__MODULE__).GTAPCondensedEQ4.apply_reduced!(output, factor, rhs)
    FactorType = eltype(factor.pardiso_matrix)
    if FactorType === Float64 && eltype(output) === Float64 && eltype(rhs) === Float64
        Pardiso.pardiso(factor.solver, output, factor.pardiso_matrix, rhs)
        return output
    end

    workspace === nothing && (workspace = PardisoSolveWorkspace(factor))
    eltype(workspace.rhs) === FactorType || error("PARDISO solve workspace precision mismatch")
    if rhs isa AbstractMatrix
        # A block of right-hand sides: the workspace holds one vector, so solve column by column.
        size(output) == size(rhs) || error("PARDISO solve block dimension mismatch")
        size(rhs, 1) == length(workspace.rhs) || error("PARDISO solve workspace row mismatch")
        if block
            # (addition of the FTA benchmark task) all columns in one PARDISO call
            block_rhs = Matrix{FactorType}(rhs)
            block_solution = similar(block_rhs)
            Pardiso.pardiso(factor.solver, block_solution, factor.pardiso_matrix, block_rhs)
            copyto!(output, block_solution)
            return output
        end
        for column in axes(rhs, 2)
            copyto!(workspace.rhs, @view(rhs[:, column]))
            Pardiso.pardiso(
                factor.solver,
                workspace.solution,
                factor.pardiso_matrix,
                workspace.rhs,
            )
            copyto!(@view(output[:, column]), workspace.solution)
        end
        return output
    end
    length(workspace.rhs) == length(rhs) || error("PARDISO solve workspace row mismatch")
    copyto!(workspace.rhs, rhs)
    Pardiso.pardiso(
        factor.solver,
        workspace.solution,
        factor.pardiso_matrix,
        workspace.rhs,
    )
    copyto!(output, workspace.solution)
    return output
end

function run_batched_pardiso!(broker, rows)
    FactorType = eltype(broker.factor.pardiso_matrix)
    rhs_buffer = zeros(FactorType, rows, broker.batch_size)
    solution_buffer = similar(rhs_buffer)
    Pardiso.set_phase!(broker.factor.solver, Pardiso.SOLVE_ITERATIVE_REFINE)
    Pardiso.set_iparm!(broker.factor.solver, 8, broker.refinement_steps)
    while true
        first_request = take!(broker.requests)
        first_request === nothing && break
        batch = BatchedPardisoRequest[first_request]
        deadline = time() + broker.batch_wait_seconds
        while length(batch) < broker.batch_size
            if isready(broker.requests)
                request = take!(broker.requests)
                if request === nothing
                    put!(broker.requests, nothing)
                    break
                end
                push!(batch, request)
            elseif time() < deadline
                sleep(min(0.0005, max(0.0, deadline - time())))
            else
                break
            end
        end

        batch_count = length(batch)
        broker.batch_counts[batch_count] += 1
        try
            isempty(broker.thread_counts) || Pardiso.set_nprocs!(
                broker.factor.solver,
                broker.thread_counts[batch_count],
            )
            for (column, request) in enumerate(batch)
                copyto!(@view(rhs_buffer[:, column]), request.rhs)
            end
            if batch_count == 1
                seconds = @elapsed Pardiso.pardiso(
                    broker.factor.solver,
                    @view(solution_buffer[:, 1]),
                    broker.factor.pardiso_matrix,
                    @view(rhs_buffer[:, 1]),
                )
                broker.pardiso_seconds[] += seconds
            else
                seconds = @elapsed Pardiso.pardiso(
                    broker.factor.solver,
                    @view(solution_buffer[:, 1:batch_count]),
                    broker.factor.pardiso_matrix,
                    @view(rhs_buffer[:, 1:batch_count]),
                )
                broker.pardiso_seconds[] += seconds
            end
            for (column, request) in enumerate(batch)
                copyto!(request.output, @view(solution_buffer[:, column]))
            end
            for request in batch
                put!(request.completed, nothing)
            end
        catch exception
            captured = CapturedException(exception, catch_backtrace())
            for request in batch
                put!(request.completed, captured)
            end
        end
    end
end

function start_batched_pardiso(
    factor;
    batch_size=3,
    batch_wait_seconds=0.002,
    refinement_steps=1,
    thread_counts=Int[],
)
    reduced_factor(factor) && error("A reduced factor does not support timed batches")
    batch_size >= 2 || error("PARDISO batch size must be at least two")
    batch_wait_seconds >= 0.0 || error("PARDISO batch wait must be nonnegative")
    refinement_steps >= 0 || error("PARDISO refinement steps must be nonnegative")
    selected_thread_counts = Int.(collect(thread_counts))
    isempty(selected_thread_counts) || length(selected_thread_counts) == batch_size || error(
        "PARDISO batch thread counts must match the batch size",
    )
    all(>=(1), selected_thread_counts) || error("PARDISO batch thread counts must be positive")
    rows = size(factor.pardiso_matrix, 1)
    broker = BatchedPardisoSolver(
        factor,
        Channel{Any}(2 * batch_size),
        Task(() -> nothing),
        batch_size,
        Float64(batch_wait_seconds),
        Int(refinement_steps),
        selected_thread_counts,
        factor.threads,
        zeros(Int, batch_size),
        Ref(0.0),
    )
    broker.task = Threads.@spawn run_batched_pardiso!(broker, rows)
    return broker
end

function batched_factor_solve!(output, broker::BatchedPardisoSolver, rhs)
    completed = Channel{Any}(1)
    put!(broker.requests, BatchedPardisoRequest(output, rhs, completed))
    result = take!(completed)
    result isa CapturedException && throw(result.ex)
    return output
end

function stop_batched_pardiso!(broker::BatchedPardisoSolver)
    put!(broker.requests, nothing)
    wait(broker.task)
    Pardiso.set_nprocs!(broker.factor.solver, broker.original_threads)
    return (
        batch_counts=copy(broker.batch_counts),
        pardiso_seconds=broker.pardiso_seconds[],
        thread_counts=copy(broker.thread_counts),
    )
end

# Lockstep block solves (addition of the FTA benchmark task, 2 December 2026).  Several GMRES solves run as
# tasks on the same factor.  A factor application is held back until every solve of the group that is still
# running has asked for one; the requests are then solved as one block of right-hand sides, which costs much
# less than one call each.  The block is formed by count, not by a timer.  A solve outside a group is served
# at once.
mutable struct LockstepPardiso{T<:AbstractFloat}
    factor
    guard::Threads.Condition
    members::Set{Int}
    waiting::Vector{Any}
    rhs_buffer::Matrix{T}
    solution_buffer::Matrix{T}
    batch_size::Int
    refinement_steps::Int
    batch_counts::Vector{Int}
    pardiso_seconds::Float64
    failure::Any
end

function start_lockstep_pardiso(factor; batch_size=3, refinement_steps=1)
    reduced_factor(factor) && refinement_steps != 0 &&
        error("A reduced factor requires zero internal refinement")
    batch_size >= 2 || error("Lockstep block size must be at least two")
    refinement_steps >= 0 || error("PARDISO refinement steps must be nonnegative")
    rows = size(factor.pardiso_matrix, 1)
    FactorType = eltype(factor.pardiso_matrix)
    return LockstepPardiso{FactorType}(
        factor,
        Threads.Condition(),
        Set{Int}(),
        Any[],
        zeros(FactorType, rows, batch_size),
        zeros(FactorType, rows, batch_size),
        Int(batch_size),
        Int(refinement_steps),
        zeros(Int, batch_size),
        0.0,
        nothing,
    )
end

# Called with the guard held: solve every waiting request in one PARDISO call.
function run_lockstep_block!(solver::LockstepPardiso)
    requests = solver.waiting
    count = length(requests)
    count == 0 && return nothing
    try
        Pardiso.set_phase!(solver.factor.solver, Pardiso.SOLVE_ITERATIVE_REFINE)
        Pardiso.set_iparm!(solver.factor.solver, 8, solver.refinement_steps)
        if reduced_factor(solver.factor)
            # The broker lock also protects the reduced factor's reconstruction buffers.
            solver.refinement_steps == 0 || error("A reduced factor requires zero internal refinement")
            set_solve_mode!(solver.factor, true)
            eq = parentmodule(@__MODULE__).GTAPCondensedEQ4
            solver.pardiso_seconds += @elapsed for request in requests
                eq.apply_reduced!(request.output, solver.factor, request.rhs)
            end
            solver.batch_counts[count] += 1
        else
            for (column, request) in enumerate(requests)
                copyto!(@view(solver.rhs_buffer[:, column]), request.rhs)
            end
            one_at_a_time = count == 1 || (factor_by_rows(solver.factor) && count <= SEQUENTIAL_BLOCK_LIMIT)
            set_solve_mode!(solver.factor, one_at_a_time)
            seconds = if one_at_a_time
                @elapsed for column in 1:count
                    Pardiso.pardiso(
                        solver.factor.solver,
                        @view(solver.solution_buffer[:, column]),
                        solver.factor.pardiso_matrix,
                        @view(solver.rhs_buffer[:, column]),
                    )
                end
            else
                @elapsed Pardiso.pardiso(
                    solver.factor.solver,
                    @view(solver.solution_buffer[:, 1:count]),
                    solver.factor.pardiso_matrix,
                    @view(solver.rhs_buffer[:, 1:count]),
                )
            end
            solver.pardiso_seconds += seconds
            solver.batch_counts[count] += 1
            for (column, request) in enumerate(requests)
                copyto!(request.output, @view(solver.solution_buffer[:, column]))
            end
        end
    catch exception
        solver.failure = CapturedException(exception, catch_backtrace())
    end
    for request in requests
        request.done[] = true
    end
    empty!(solver.waiting)
    notify(solver.guard)
    return nothing
end

# Announce a group of solves that will run side by side: `count` members, numbered from one.
function lockstep_expect!(solver::LockstepPardiso, count)
    1 <= count <= solver.batch_size || error(
        "Lockstep group size must be between one and the block size",
    )
    lock(solver.guard)
    try
        isempty(solver.waiting) || error(
            "Factor applications are still waiting from an earlier lockstep group",
        )
        empty!(solver.members)
        union!(solver.members, 1:count)
        solver.failure = nothing
    finally
        unlock(solver.guard)
    end
    return nothing
end

# A member has finished its solve, or failed: the others no longer wait for it.  Safe to call more than once.
function lockstep_leave!(solver::LockstepPardiso, member)
    lock(solver.guard)
    try
        delete!(solver.members, member)
        if !isempty(solver.waiting) && length(solver.waiting) >= length(solver.members)
            run_lockstep_block!(solver)
        end
    finally
        unlock(solver.guard)
    end
    return nothing
end

function batched_factor_solve!(output, solver::LockstepPardiso, rhs)
    request = (output=output, rhs=rhs, done=Ref(false))
    lock(solver.guard)
    try
        push!(solver.waiting, request)
        if length(solver.waiting) >= max(length(solver.members), 1) ||
            length(solver.waiting) >= solver.batch_size
            run_lockstep_block!(solver)
        else
            while !request.done[]
                wait(solver.guard)
            end
        end
        solver.failure === nothing || throw(solver.failure.ex)
    finally
        unlock(solver.guard)
    end
    return output
end

function stop_batched_pardiso!(solver::LockstepPardiso)
    return (
        batch_counts=copy(solver.batch_counts),
        pardiso_seconds=solver.pardiso_seconds,
        thread_counts=Int[],
    )
end

# --- kept directions (version 1.7.0) ------------------------------------------------------------------------------
#
# The stored factor F is of the matrix at the start of the path, A0.  Along the path the matrix A moves away from A0
# (in few equations, but those include the largest of the model), and GMRES needs more iterations with every
# interval: 2 to 5 in the first, 4 to 9 in the last, for the EU-Thailand case on GTAP 12b.  Every iteration applies
# the factor once, z = F^-1 v, and the applications of the factor are what a run waits for.
#
# The directions z are worth keeping.  The part of the answer of any later solve that lies in their span can be
# found without the factor, by a least-squares fit of the residual with their images A z under the matrix of that
# solve.  So:
#
#   the store   U (the directions) and C0 = A0 U (their images under A0) with C0'C0 = I.  A new direction joins
#               after the part of its image that the store explains has been taken out; if hardly anything is left
#               it is not kept.  The store learns between the solves, once a sweep (learn!).  Nothing is ever
#               dropped: the first directions of a run are the most important ones.  (A store cut by age makes solves slower than no store at all: on the recorded systems of a
#               run, 231 to 275 applications of the factor against 184.  That is what the recycling tried for the
#               technical paper, with three to a few dozen vectors, ran into.)
#   a solve     the images W = A U are made with the matrix of the solve, BLOCK directions for every pass through
#               the matrix; the residual is fitted with them, and GMRES then searches outside their span only
#               (GCRO: de Sturler, 1996; Parks and others, 2006).  The residuals are those of the true matrix
#               throughout, so a solve ends at the same tolerance as without the store.
#
# On the recorded systems of the EU-Thailand run: 76 applications instead of 184, 16 instead of 59 in the last
# interval, with a store that grows to 76 directions.

"Directions go through the matrix this many at a time (one pass through the matrix for the group)."
const BLOCK = 8
"A direction is kept if more than this share of its image is new to the store."
const NOVELTY = 1.0e-6

mutable struct DirectionStore{M<:SparseMatrixCSC}
    base::M                              # A0: the matrix the preconditioner inverts
    scale::Union{Nothing,Vector{Float64}}  # the weight of every equation (row_scale of the solves), or none
    directions::Matrix{Float64}          # U
    base_images::Matrix{Float64}         # C0 = A0 U (every row times its weight), orthonormal columns
    step::Int                            # a full store gets room for this many more ...
    most::Int                            # ... up to this many in all
    count::Int
    novelty::Float64                     # a direction is kept if more than this share of its image is new
    guard::ReentrantLock
    compact::Bool
    buffers::Channel{Tuple{Matrix{Float64},Matrix{Float64}}}
    offered::Int
    learning_seconds::Float64
    images_seconds::Float64
    failed::Bool
end

function DirectionStore(base::SparseMatrixCSC, capacity::Integer; novelty::Real=NOVELTY, scale=nothing,
    most::Integer=capacity)
    capacity >= 1 || error("The store of kept directions needs room for at least one")
    rows = size(base, 1)
    scale === nothing || length(scale) == rows || error("The weights of the equations do not fit the matrix")
    compact = compact_enabled()
    buffers = Channel{Tuple{Matrix{Float64},Matrix{Float64}}}(Threads.nthreads())
    for _ in 1:Threads.nthreads()
        put!(buffers, compact ? (Matrix{Float64}(undef, 0, 0), Matrix{Float64}(undef, BLOCK, rows)) :
            (zeros(Float64, BLOCK, rows), zeros(Float64, BLOCK, rows)))
    end
    return DirectionStore(base, scale, zeros(Float64, rows, capacity), zeros(Float64, rows, capacity),
        Int(capacity), max(Int(most), Int(capacity)), 0,
        Float64(novelty), ReentrantLock(), compact, buffers, 0, 0.0, 0.0, false)
end

"The number of directions the store has room for now (the images array of a solve needs as many columns)."
room(store::DirectionStore) = size(store.directions, 2)

"Room for `store.step` more directions, `store.most` at most.  Called under the store's lock, between solves."
function more_room!(store::DirectionStore)
    wider = min(store.most, room(store) + store.step)
    wider > room(store) || return store
    rows, held = size(store.directions, 1), store.count
    for name in (:directions, :base_images)
        old = getfield(store, name)
        new = zeros(Float64, rows, wider)
        Threads.@threads for column in 1:held
            copyto!(view(new, :, column), view(old, :, column))
        end
        setfield!(store, name, new)
    end
    return store
end

# ---- every equation by its size ------------------------------------------------------------------------------------
#
# The equations of a GTAP model are written in very different units: the rows of the matrix of GTAP 12b differ in
# size by fifteen orders of magnitude (2-norms from 1e-6 to 1e10).  A plain residual norm is the residual of the
# largest equations; the small ones, which belong to the smallest flows of the database, can be wrong by their whole
# size without the norm showing it.  With `row_scale` (one weight for each equation, the inverse of the size of its
# row in the start matrix) every residual in a solve is that of the system D A x = D b: the norm GMRES makes small,
# the norm its tolerance is measured on, and the norm in which the kept directions are fitted.  This is row
# equilibration, and the tolerance then is a bound on the backward error of every equation by its own size
# (Rigal and Gaches, 1967; Arioli, Duff and Ruiz, 1992).  The preconditioner is unchanged: a vector of the scaled
# system is taken back to the units of the equations before the factor is applied to it.

"The size of every equation of `matrix`: the 2-norm of its row.  The weights of the solves are the inverses."
function row_sizes(matrix::SparseMatrixCSC)
    sizes = zeros(Float64, size(matrix, 1))
    rows, values = rowvals(matrix), nonzeros(matrix)
    @inbounds for k in eachindex(values)
        sizes[rows[k]] += abs2(values[k])
    end
    @inbounds for row in eachindex(sizes)
        sizes[row] = sqrt(sizes[row])
    end
    return sizes
end

"One weight for each equation: the inverse of the size of its row; 1 for an empty or a non-finite row."
function equation_weights(matrix::SparseMatrixCSC)
    weights = row_sizes(matrix)
    @inbounds for row in eachindex(weights)
        size_of_row = weights[row]
        weights[row] = (isfinite(size_of_row) && size_of_row > 0.0) ? 1.0 / size_of_row : 1.0
    end
    return weights
end

weigh!(vector::AbstractVector{Float64}, ::Nothing) = vector
function weigh!(vector::AbstractVector{Float64}, scale::Vector{Float64})
    @inbounds @simd for row in eachindex(vector, scale)
        vector[row] *= scale[row]
    end
    return vector
end

"The 2-norm of `vector` with every entry times its weight (the plain norm without weights)."
weighted_norm(vector::AbstractVector{Float64}, ::Nothing) = norm(vector)
function weighted_norm(vector::AbstractVector{Float64}, scale::Vector{Float64})
    total = 0.0
    @inbounds @simd for row in eachindex(vector, scale)
        total += abs2(vector[row] * scale[row])
    end
    return sqrt(total)
end

"The columns `1:count` of `images`, every row times its weight."
weigh_rows!(images::AbstractMatrix{Float64}, ::Nothing, count::Integer) = images
function weigh_rows!(images::AbstractMatrix{Float64}, scale::Vector{Float64}, count::Integer)
    Threads.@threads for column in 1:count
        weigh!(view(images, :, column), scale)
    end
    return images
end

"One group of directions times the matrix: `into[slot, row]` for the directions in `from[slot, column]`."
function product_block!(into::Matrix{Float64}, matrix::SparseMatrixCSC, from::Matrix{Float64})
    fill!(into, 0.0)
    rows, values = rowvals(matrix), nonzeros(matrix)
    @inbounds for column in 1:size(matrix, 2)
        entries = ntuple(slot -> from[slot, column], Val(BLOCK))
        for k in nzrange(matrix, column)
            row = rows[k]
            value = values[k]
            @simd for slot in 1:BLOCK
                into[slot, row] += value * entries[slot]
            end
        end
    end
    return into
end

"Load the directions of one group directly, and weigh the result as it leaves the row accumulator."
function compact_product!(images, into, matrix, directions, group, scale)
    fill!(into, 0.0)
    rows, values = rowvals(matrix), nonzeros(matrix)
    @inbounds for column in 1:size(matrix, 2)
        entries = ntuple(slot -> slot <= length(group) ?
            (@inbounds directions[column, first(group) + slot - 1]) : 0.0, Val(BLOCK))
        for k in nzrange(matrix, column)
            row = rows[k]
            value = values[k]
            @simd for slot in 1:BLOCK
                into[slot, row] += value * entries[slot]
            end
        end
    end
    @inbounds for (slot, column) in enumerate(group)
        @simd for row in axes(images, 1)
            images[row, column] = scale === nothing ? into[slot, row] : into[slot, row] * scale[row]
        end
    end
    return nothing
end

"""
Images under the current matrix, with the store's row weights, in groups of BLOCK and a group to a task.
A product of one direction reads the whole matrix (0.6 GB for GTAP 12b); a group reads it once for all of its
directions, which is what keeps the images of a full store cheaper than the applications of the factor they save.
"""
function products!(images::AbstractMatrix{Float64}, store::DirectionStore, matrix::SparseMatrixCSC,
    directions::AbstractMatrix{Float64}, count::Integer)
    groups = [first:min(first + BLOCK - 1, count) for first in 1:BLOCK:count]
    Threads.@threads for group in groups
        from, into = take!(store.buffers)
        try
            if store.compact
                compact_product!(images, into, matrix, directions, group, store.scale)
                continue
            end
            fill!(from, 0.0)
            @inbounds for (slot, column) in enumerate(group)
                @simd for row in axes(directions, 1)
                    from[slot, row] = directions[row, column]
                end
            end
            product_block!(into, matrix, from)
            @inbounds for (slot, column) in enumerate(group)
                @simd for row in axes(images, 1)
                    images[row, column] = into[slot, row]
                end
            end
        finally
            put!(store.buffers, (from, into))
        end
    end
    store.compact || weigh_rows!(images, store.scale, count)
    return images
end

"""
New directions (what the preconditioner gave in the iterations of some solves) join the store, as a group: their
images under the start matrix are made in one pass through it for every BLOCK of them, what the store explains of
those images is taken out of all of them at once, and they are then set against each other in the order they came.
A direction of which hardly anything is new is not kept.  Returns the number of directions the store holds.

Called between the solves, not during them: a solve works with the store as it stood when its sweep began, so the
three stages of a sweep, which overlap in time, see the same store in every run.
"""
function learn!(store::DirectionStore, fresh::Vector{Vector{Float64}})
    started = time()
    lock(store.guard) do
        rows = size(store.directions, 1)
        usable = [candidate for candidate in fresh if length(candidate) == rows && all(isfinite, candidate)]
        store.offered += length(usable)
        while length(usable) > room(store) - store.count && room(store) < store.most
            more_room!(store)
        end
        left = room(store) - store.count
        length(usable) > left && resize!(usable, left)
        isempty(usable) && return nothing
        fresh_directions = Matrix{Float64}(undef, rows, length(usable))
        Threads.@threads for column in eachindex(usable)
            copyto!(view(fresh_directions, :, column), usable[column])
        end
        fresh_images = Matrix{Float64}(undef, rows, length(usable))
        products!(fresh_images, store, store.base, fresh_directions, length(usable))
        whole = Vector{Float64}(undef, length(usable))
        Threads.@threads for column in eachindex(usable)
            whole[column] = norm(view(fresh_images, :, column))
        end
        held = store.count
        if held > 0
            images = view(store.base_images, :, 1:held)
            directions = view(store.directions, :, 1:held)
            for _ in 1:2                       # twice: the part left over is often a small share of the whole
                explained = cross(images, fresh_images)
                take_out!(fresh_images, images, explained)
                take_out!(fresh_directions, directions, explained)
            end
        end
        # Against each other, in the order they came: worked out on the small table of their products, then made
        # with one product.  Twice, the second round on the columns the first one kept: it sets right what the
        # first lost in rounding (the table squares the spread of the sizes).
        turn = in_order(cross(fresh_images, fresh_images), whole, store.novelty)
        kept = size(turn, 2)
        kept == 0 && return nothing
        first_images, first_directions = fresh_images * turn, fresh_directions * turn
        again = in_order(cross(first_images, first_images), fill(1.0, kept), 0.0)
        size(again, 2) == kept || return nothing          # a column lost in the second round: nothing is taken in
        positions = (held + 1):(held + kept)
        times!(view(store.base_images, :, positions), first_images, again)
        times!(view(store.directions, :, positions), first_directions, again)
        store.count = held + kept
        return nothing
    end
    lock(() -> (store.learning_seconds += time() - started), store.guard)
    return store.count
end

# ---- one product of the matrix with a vector, on several threads ---------------------------------------------------
#
# The library's product of a matrix by columns with a vector runs on one thread: 0.040 s for GTAP 12b.  Here the
# columns go in PRODUCT_PARTS ranges of about the same number of entries, a range to a task that adds into a vector
# of its own, and the vectors are added up: 0.015 s.  The sets of vectors are lent out and taken back, so that the
# stages of a sweep, which solve side by side, each have one.
const PRODUCT_PARTS = 4
const PRODUCT_FROM_ROWS = 50_000
const PRODUCT_SETS = Vector{Vector{Vector{Float64}}}()
const PRODUCT_SETS_LOCK = ReentrantLock()

function borrow_product_set(rows::Integer)
    found = lock(PRODUCT_SETS_LOCK) do
        for index in eachindex(PRODUCT_SETS)
            length(PRODUCT_SETS[index][1]) == rows && return splice!(PRODUCT_SETS, index)
        end
        return nothing
    end
    return found === nothing ? [Vector{Float64}(undef, rows) for _ in 1:PRODUCT_PARTS] : found
end

function return_product_set(set)
    lock(PRODUCT_SETS_LOCK) do
        length(PRODUCT_SETS) < 8 && push!(PRODUCT_SETS, set)
    end
    return nothing
end

"`into = matrix * vector`."
function product!(into::AbstractVector{Float64}, matrix::SparseMatrixCSC, vector::AbstractVector{Float64})
    rows, columns = size(matrix)
    (rows < PRODUCT_FROM_ROWS || Threads.nthreads() < 2) && return mul!(into, matrix, vector)
    pointers = SparseArrays.getcolptr(matrix)
    entries = Int(pointers[columns + 1]) - 1
    cuts = Vector{Int}(undef, PRODUCT_PARTS + 1)
    cuts[1], cuts[end] = 0, columns
    for part in 1:(PRODUCT_PARTS - 1)
        cuts[part + 1] = clamp(searchsortedfirst(pointers, 1 + div(entries * part, PRODUCT_PARTS)) - 1, cuts[part], columns)
    end
    index, values = rowvals(matrix), nonzeros(matrix)
    set = borrow_product_set(rows)
    try
        Threads.@threads for part in 1:PRODUCT_PARTS
            sums = set[part]
            fill!(sums, 0.0)
            @inbounds for column in (cuts[part] + 1):cuts[part + 1]
                entry = vector[column]
                for k in pointers[column]:(pointers[column + 1] - 1)
                    sums[index[k]] += values[k] * entry
                end
            end
        end
        first_sums, second_sums, third_sums, fourth_sums = set[1], set[2], set[3], set[4]
        Threads.@threads for block in row_blocks(rows)
            @inbounds @simd for row in block
                into[row] = (first_sums[row] + second_sums[row]) + (third_sums[row] + fourth_sums[row])
            end
        end
    finally
        return_product_set(set)
    end
    return into
end

# The small algebra of a solve with kept directions (a table W'W, and for every application of the factor a product
# W'v and an update v - W c) is made with the rows in blocks, a block to a task: BLAS itself runs on few threads here.
const ROW_BLOCK = 65_536
row_blocks(rows::Integer) = [first:min(first + ROW_BLOCK - 1, rows) for first in 1:ROW_BLOCK:rows]

"`transpose(images) * images`."
function gram(images::AbstractMatrix{Float64})
    blocks = row_blocks(size(images, 1))
    parts = Vector{Matrix{Float64}}(undef, length(blocks))
    Threads.@threads for index in eachindex(blocks)
        part = view(images, blocks[index], :)
        parts[index] = transpose(part) * part
    end
    total = parts[1]
    for index in 2:length(parts)
        total .+= parts[index]
    end
    return total
end

"`into = transpose(images) * vector`; `parts` holds a column for every block of rows."
function products_with!(into::AbstractVector{Float64}, parts::Matrix{Float64}, images::AbstractMatrix{Float64},
    vector::AbstractVector{Float64})
    blocks = row_blocks(size(images, 1))
    Threads.@threads for index in eachindex(blocks)
        mul!(view(parts, :, index), transpose(view(images, blocks[index], :)), view(vector, blocks[index]))
    end
    fill!(into, 0.0)
    @inbounds for index in eachindex(blocks), position in eachindex(into)
        into[position] += parts[position, index]
    end
    return into
end

"`vector = vector + sign * columns * coefficients`."
function combine!(vector::AbstractVector{Float64}, columns::AbstractMatrix{Float64},
    coefficients::AbstractVector{Float64}, sign::Float64)
    Threads.@threads for block in row_blocks(size(columns, 1))
        mul!(view(vector, block), view(columns, block, :), coefficients, sign, 1.0)
    end
    return vector
end

"`transpose(left) * right`, the rows in blocks."
function cross(left::AbstractMatrix{Float64}, right::AbstractMatrix{Float64})
    blocks = row_blocks(size(left, 1))
    parts = Vector{Matrix{Float64}}(undef, length(blocks))
    Threads.@threads for index in eachindex(blocks)
        parts[index] = transpose(view(left, blocks[index], :)) * view(right, blocks[index], :)
    end
    total = parts[1]
    for index in 2:length(parts)
        total .+= parts[index]
    end
    return total
end

"`target = target - columns * coefficients`, the rows in blocks."
function take_out!(target::AbstractMatrix{Float64}, columns::AbstractMatrix{Float64}, coefficients::Matrix{Float64})
    Threads.@threads for block in row_blocks(size(target, 1))
        mul!(view(target, block, :), view(columns, block, :), coefficients, -1.0, 1.0)
    end
    return target
end

"`target = columns * coefficients`, the rows in blocks."
function times!(target::AbstractMatrix{Float64}, columns::AbstractMatrix{Float64}, coefficients::Matrix{Float64})
    Threads.@threads for block in row_blocks(size(target, 1))
        mul!(view(target, block, :), view(columns, block, :), coefficients)
    end
    return target
end

"""
The columns of a group F set against each other in the order they came, worked out on `table = F'F`: returns `turn`
such that the columns of `F * turn` are orthonormal.  A column of which no more than `novelty` of its size (`whole`)
is new to the columns before it gets no column in `turn`.
"""
function in_order(table::Matrix{Float64}, whole::Vector{Float64}, novelty::Float64)
    count = size(table, 1)
    turn = zeros(Float64, count, count)
    kept = 0
    coefficients = zeros(Float64, count)
    for column in 1:count
        fill!(coefficients, 0.0)
        coefficients[column] = 1.0
        for _ in 1:2, earlier in 1:kept
            share = dot(view(turn, :, earlier), table, coefficients)
            @views coefficients .-= share .* turn[:, earlier]
        end
        squared = dot(coefficients, table, coefficients)
        new = (isfinite(squared) && squared > 0.0) ? sqrt(squared) : 0.0
        (isfinite(whole[column]) && whole[column] > 0.0 && new > novelty * whole[column]) || continue
        kept += 1
        @views turn[:, kept] .= coefficients ./ new
    end
    return turn[:, 1:kept]
end

"The kept directions as one solve uses them: their images under its matrix and the factor of the small fit."
struct KeptSpace{TI<:AbstractMatrix{Float64},TD<:AbstractMatrix{Float64}}
    images::TI                           # W = A U (every row times its weight when the store has weights)
    directions::TD                       # U
    solver::Cholesky{Float64,Matrix{Float64}}
    products::Vector{Float64}            # W'v, work of the fit
    block_products::Matrix{Float64}      # the same, a column for every block of rows
end

"""
The store made ready for a solve with `matrix`; `images` is the caller's own array (rows x capacity of the store),
filled here.  `nothing` if the store is empty or cannot be used.
"""
function kept_space(store::DirectionStore, matrix::SparseMatrixCSC, images::Matrix{Float64})
    store.failed && return nothing
    held = lock(() -> store.count, store.guard)
    (held == 0 || size(images, 2) < held || size(matrix) != size(store.base)) && return nothing   # see room(store)
    filled = view(images, :, 1:held)
    directions = view(store.directions, :, 1:held)
    seconds = @elapsed begin
        products!(filled, store, matrix, directions, held)
    end
    lock(() -> (store.images_seconds += seconds), store.guard)
    # the columns of U are orthonormal in their images under A0, and A is close to A0: W'W is close to the identity
    table = gram(filled)
    all(isfinite, table) || return nothing
    solver = cholesky!(Symmetric(table); check=false)
    issuccess(solver) || return nothing
    return KeptSpace(filled, directions, solver, Vector{Float64}(undef, held),
        Matrix{Float64}(undef, held, length(row_blocks(size(filled, 1)))))
end

"Coefficients of the least-squares fit of `vector` with the images."
function fit!(coefficients::AbstractVector{Float64}, space::KeptSpace, vector::AbstractVector{Float64})
    products_with!(space.products, space.block_products, space.images, vector)
    ldiv!(coefficients, space.solver, space.products)
    return coefficients
end

"The fit of the residual of a starting guess: the guess is corrected and the residual reduced, with no application."
function start_fit!(space::KeptSpace, solution::AbstractVector{Float64}, residual::AbstractVector{Float64})
    coefficients = Vector{Float64}(undef, size(space.images, 2))
    fit!(coefficients, space, residual)
    combine!(solution, space.directions, coefficients, 1.0)
    # The caller immediately forms the true residual from the updated solution.
    # Avoid reading the whole image table a second time to update a discarded vector.
    return nothing
end

# What GMRES asks of a space it is to stay out of: the one built from harmonic Ritz vectors (a named tuple, see
# prepare_deflation_space!) and the kept directions answer the same three questions.
space_rank(space::NamedTuple) = space.rank
space_rank(space::KeptSpace) = size(space.images, 2)

"The part of `work` that lies in the space is taken out; its coefficients go to `coefficients`."
function leave_space!(coefficients, space::NamedTuple, work)
    mul!(coefficients, transpose(space.c_basis), work)
    mul!(work, space.c_basis, coefficients, -1.0, 1.0)
    return nothing
end
function leave_space!(coefficients, space::KeptSpace, work)
    fit!(coefficients, space, work)
    combine!(work, space.images, coefficients, -1.0)
    return nothing
end

"The correction of the solution that goes with the parts taken out (`weights`: their coefficients, combined)."
space_correction(space::NamedTuple, weights) = space.u_tilde * weights
space_correction(space::KeptSpace, weights) = space.directions * weights

apply_preconditioner!(output, factor, rhs, ::Nothing) = factor_solve!(output, factor, rhs)
apply_preconditioner!(output, factor, rhs, callback) = callback(output, rhs)

function update_iterate!(
    y_accum,
    residual,
    solution,
    correction,
    work,
    matrix,
    rhs,
    factor,
    basis,
    preconditioned_basis,
    hessenberg,
    transformed_rhs,
    inner,
    preconditioner_callback,
    initial_guess,
    flexible,
    deflation_space=nothing,
    deflation_b=nothing,
    row_scale=nothing,
)
    coefficients = UpperTriangular(@view hessenberg[1:inner, 1:inner]) \
        @view transformed_rhs[1:inner]
    if flexible
        mul!(work, @view(preconditioned_basis[:, 1:inner]), coefficients)
        y_accum .+= work
        if deflation_space !== nothing
            # GCRO-DR: the C-components removed during Arnoldi are restored
            # through the recycled space so matrix*correction has no residual
            # leakage along C (matrix*u_tilde == c_basis exactly).
            y_accum .-= space_correction(deflation_space, @view(deflation_b[:, 1:inner]) * coefficients)
        end
        copyto!(correction, y_accum)
    else
        mul!(work, @view(basis[:, 1:inner]), coefficients)
        y_accum .+= work
        apply_preconditioner!(correction, factor, y_accum, preconditioner_callback)
    end
    if initial_guess === nothing
        copyto!(solution, correction)
    else
        @. solution = initial_guess + correction
    end
    product!(residual, matrix, solution)
    @. residual = rhs - residual
    weigh!(residual, row_scale)
    return norm(residual)
end

function gmres_right_pardiso(
    matrix::SparseMatrixCSC,
    rhs::Vector{Float64},
    factor;
    restart=20,
    maxiter=40,
    tolerance=1e-8,
    progress_callback=(row) -> nothing,
    preconditioner_callback=nothing,
    initial_guess=nothing,
    initial_guess_rejection_factor=Inf,
    recycle_directions=nothing,
    recycle_coefficient_limit=2.0,
    deflation_directions=nothing,
    deflation_extract_count=0,
    flexible=false,
    workspace=nothing,
    kept_space=nothing,
    keep_directions=false,
    row_scale=nothing,
)
    deflation_extract_count >= 0 || error("GMRES deflation extract count must be nonnegative")
    row_scale === nothing || flexible || error("Weights of the equations need flexible GMRES")
    row_scale === nothing || length(row_scale) == length(rhs) || error(
        "The weights of the equations do not fit the system",
    )
    row_scale === nothing || deflation_directions === nothing || isempty(deflation_directions) || error(
        "Weights of the equations cannot be combined with harmonic-Ritz deflation",
    )
    (kept_space === nothing && !keep_directions) || flexible || error(
        "Kept directions need flexible GMRES",
    )
    deflation_extract_count == 0 || flexible || error(
        "GMRES harmonic-Ritz extraction requires flexible mode",
    )
    n = length(rhs)
    restart = max(2, min(restart, maxiter, n))
    # (every equation by its size) all the residuals below, and the norm of the right-hand side they are compared
    # with, are those of the weighted system when `row_scale` is given
    rhs_norm = max(weighted_norm(rhs, row_scale), eps(Float64))
    target = max(tolerance * rhs_norm, 100 * eps(Float64) * max(rhs_norm, 1.0))
    initial_guess === nothing || length(initial_guess) == n || error(
        "GMRES initial guess dimension mismatch",
    )
    initial_guess_rejection_factor > 0.0 || error(
        "GMRES initial-guess rejection factor must be positive",
    )
    recycle_coefficient_limit > 0.0 || error(
        "GMRES recycle coefficient limit must be positive",
    )
    # The workspace in use has a name of its own.  Were the argument assigned again here, Julia would keep it in a
    # box, because the function further down reads it: every array taken from it would lose its type, and the
    # loops below that go through such an array element by element would run some hundred times slower.
    held = workspace === nothing ? GMRESWorkspace(n, restart) : workspace
    held.rows == n || error("GMRES workspace row mismatch")
    held.restart >= restart || error("GMRES workspace restart is too small")

    y_accum = held.y_accum
    solution = zeros(Float64, n)
    preconditioned = held.preconditioned
    correction = held.correction
    work = held.work
    residual = held.residual
    base_solution = held.base_solution
    recycle_directions === nothing || reserve_basis!(held, min(restart, length(recycle_directions)))
    basis = held.basis
    preconditioned_basis = held.preconditioned_basis
    hessenberg = held.hessenberg
    cosine = held.cosine
    sine = held.sine
    transformed_rhs = held.transformed_rhs
    fill!(y_accum, 0.0)
    fill!(base_solution, 0.0)
    requested_initial_relative_residual = 1.0
    initial_guess_rejected = false
    if initial_guess === nothing
        copyto!(residual, rhs)
        weigh!(residual, row_scale)
    elseif !all(isfinite, initial_guess)
        requested_initial_relative_residual = Inf
        initial_guess = nothing
        initial_guess_rejected = true
        fill!(solution, 0.0)
        fill!(base_solution, 0.0)
        copyto!(residual, rhs)
        weigh!(residual, row_scale)
    else
        copyto!(solution, initial_guess)
        copyto!(base_solution, initial_guess)
        product!(residual, matrix, solution)
        @. residual = rhs - residual
        weigh!(residual, row_scale)
        requested_initial_relative_residual = norm(residual) / rhs_norm
        if !isfinite(requested_initial_relative_residual) ||
            requested_initial_relative_residual > initial_guess_rejection_factor
            initial_guess = nothing
            initial_guess_rejected = true
            fill!(solution, 0.0)
            fill!(base_solution, 0.0)
            copyto!(residual, rhs)
            weigh!(residual, row_scale)
        end
    end
    pre_recycle_relative_residual = norm(residual) / rhs_norm
    recycle_vectors_requested = recycle_directions === nothing ? 0 : length(recycle_directions)
    recycle_vectors_used = 0
    recycle_accepted = false
    if initial_guess !== nothing && recycle_vectors_requested > 0
        copyto!(correction, residual)
        valid_directions = Vector{AbstractVector{Float64}}()
        for direction in recycle_directions
            length(direction) == n || error("GMRES recycle direction dimension mismatch")
            all(isfinite, direction) || continue
            column = @view(basis[:, length(valid_directions) + 1])
            product!(column, matrix, direction)
            weigh!(column, row_scale)
            denominator = dot(column, column)
            direction_norm_squared = dot(direction, direction)
            isfinite(denominator) && isfinite(direction_norm_squared) || continue
            denominator > eps(Float64) * max(direction_norm_squared, 1.0) || continue
            push!(valid_directions, direction)
        end
        valid_count = length(valid_directions)
        if valid_count > 0
            gram = Matrix{Float64}(undef, valid_count, valid_count)
            projected_residual = Vector{Float64}(undef, valid_count)
            for column_index in 1:valid_count
                column = @view(basis[:, column_index])
                projected_residual[column_index] = dot(column, residual)
                for row_index in 1:column_index
                    value = dot(@view(basis[:, row_index]), column)
                    gram[row_index, column_index] = value
                    gram[column_index, row_index] = value
                end
            end
            coefficients = bounded_recycle_coefficients(
                gram,
                projected_residual,
                recycle_coefficient_limit,
            )
            if all(isfinite, coefficients)
                for index in eachindex(coefficients)
                    coefficient = coefficients[index]
                    direction = valid_directions[index]
                    column = @view(basis[:, index])
                    @. base_solution = base_solution + coefficient * direction
                    @. residual = residual - coefficient * column
                end
                recycle_vectors_used = valid_count
            end
        end
        recycled_norm = norm(residual)
        original_norm = pre_recycle_relative_residual * rhs_norm
        if recycle_vectors_used > 0 && recycled_norm <= original_norm * (1.0 + 100 * eps(Float64))
            copyto!(solution, base_solution)
            recycle_accepted = recycled_norm < original_norm
        else
            copyto!(base_solution, initial_guess)
            copyto!(solution, initial_guess)
            copyto!(residual, correction)
            recycle_vectors_used = 0
        end
    end
    deflation_vectors_requested = deflation_directions === nothing ? 0 :
        length(deflation_directions)
    deflation_vectors_used = 0
    deflation_accepted = false
    deflation_space = nothing
    deflation_b = nothing
    if deflation_vectors_requested > 0
        deflation_space, deflation_vectors_requested, deflation_accepted =
            prepare_deflation_space!(
                base_solution,
                residual,
                matrix,
                deflation_directions,
            )
        if deflation_space !== nothing
            deflation_vectors_used = deflation_space.rank
            deflation_b = Matrix{Float64}(undef, deflation_space.rank, restart)
            copyto!(solution, base_solution)
        end
    end
    if kept_space !== nothing && deflation_space === nothing
        # (kept directions) The residual of the starting guess is fitted with the images of the kept directions:
        # no application of the factor.  The residual is then made again with the matrix itself, and the search
        # below stays outside the span of the images.
        start_fit!(kept_space, base_solution, residual)
        product!(residual, matrix, base_solution)
        @. residual = rhs - residual
        weigh!(residual, row_scale)
        if all(isfinite, residual)
            deflation_space = kept_space
            deflation_vectors_requested = deflation_vectors_used = space_rank(kept_space)
            deflation_accepted = true
            deflation_b = Matrix{Float64}(undef, space_rank(kept_space), restart)
            copyto!(solution, base_solution)
        else
            # a fit that went wrong: back to the guess as it was
            copyto!(base_solution, solution)
            product!(residual, matrix, solution)
            @. residual = rhs - residual
            weigh!(residual, row_scale)
        end
    end
    effective_initial_guess = initial_guess === nothing && deflation_space === nothing ?
        nothing : base_solution
    total_iterations = 0
    preconditioner_solves = 0
    residual_norm = norm(residual)
    initial_relative_residual = residual_norm / rhs_norm
    extraction_best_inner = 0
    extraction_vectors = Vector{Vector{Float64}}()
    fresh_directions = Vector{Vector{Float64}}()
    # Harmonic Ritz information is richest in the largest completed Arnoldi
    # cycle; later cycles win ties because their residuals concentrate on the
    # slow modes. Extraction must run at cycle end, before Z is overwritten.
    maybe_extract! = function (inner_used)
        (deflation_extract_count > 0 && inner_used >= 2) || return nothing
        inner_used >= extraction_best_inner || return nothing
        candidates = harmonic_ritz_vectors(
            held.hessenberg_raw,
            held.preconditioned_basis,
            inner_used,
            deflation_extract_count,
        )
        if !isempty(candidates)
            extraction_best_inner = inner_used
            extraction_vectors = candidates
        end
        return nothing
    end

    while total_iterations < maxiter && residual_norm > target
        beta = residual_norm
        @views basis[:, 1] .= residual ./ beta
        fill!(hessenberg, 0.0)
        deflation_extract_count > 0 && fill!(held.hessenberg_raw, 0.0)
        fill!(cosine, 0.0)
        fill!(sine, 0.0)
        fill!(transformed_rhs, 0.0)
        transformed_rhs[1] = beta
        inner_completed = 0

        for inner in 1:min(restart, maxiter - total_iterations)
            inner_completed = inner
            if inner > size(held.preconditioned_basis, 2)
                reserve_basis!(held, inner)
                basis = held.basis
                preconditioned_basis = held.preconditioned_basis
            end
            if row_scale === nothing
                apply_preconditioner!(
                    preconditioned,
                    factor,
                    @view(basis[:, inner]),
                    preconditioner_callback,
                )
            else
                # the factor works in the units of the equations: the vector of the weighted system is taken back
                # to them first (`correction` is free between two updates of the iterate)
                @inbounds @simd for row in eachindex(correction, row_scale)
                    correction[row] = basis[row, inner] / row_scale[row]
                end
                apply_preconditioner!(preconditioned, factor, correction, preconditioner_callback)
            end
            preconditioner_solves += 1
            flexible && copyto!(@view(preconditioned_basis[:, inner]), preconditioned)
            keep_directions && push!(fresh_directions, copy(preconditioned))
            product!(work, matrix, preconditioned)
            weigh!(work, row_scale)
            deflation_space === nothing ||
                leave_space!(@view(deflation_b[:, inner]), deflation_space, work)

            for _ in 1:2
                for previous in 1:inner
                    coefficient = dot(@view(basis[:, previous]), work)
                    hessenberg[previous, inner] += coefficient
                    @views @. work = work - coefficient * basis[:, previous]
                end
            end
            hessenberg[inner + 1, inner] = norm(work)
            if hessenberg[inner + 1, inner] > 0.0
                @views basis[:, inner + 1] .= work ./ hessenberg[inner + 1, inner]
            end
            if deflation_extract_count > 0
                @views held.hessenberg_raw[1:(inner + 1), inner] .=
                    hessenberg[1:(inner + 1), inner]
            end

            for previous in 1:(inner - 1)
                first = cosine[previous] * hessenberg[previous, inner] +
                    sine[previous] * hessenberg[previous + 1, inner]
                second = -sine[previous] * hessenberg[previous, inner] +
                    cosine[previous] * hessenberg[previous + 1, inner]
                hessenberg[previous, inner] = first
                hessenberg[previous + 1, inner] = second
            end
            magnitude = hypot(hessenberg[inner, inner], hessenberg[inner + 1, inner])
            cosine[inner] = magnitude == 0.0 ? 1.0 : hessenberg[inner, inner] / magnitude
            sine[inner] = magnitude == 0.0 ? 0.0 : hessenberg[inner + 1, inner] / magnitude
            hessenberg[inner, inner] = magnitude
            hessenberg[inner + 1, inner] = 0.0
            first = cosine[inner] * transformed_rhs[inner]
            transformed_rhs[inner + 1] = -sine[inner] * transformed_rhs[inner]
            transformed_rhs[inner] = first
            total_iterations += 1

            estimated = abs(transformed_rhs[inner + 1]) / rhs_norm
            progress_callback((
                iteration=total_iterations,
                estimated_relative_residual=estimated,
                true_relative_residual=missing,
                preconditioner_solves=preconditioner_solves,
            ))
            if estimated <= tolerance || total_iterations == maxiter
                residual_norm = update_iterate!(
                    y_accum,
                    residual,
                    solution,
                    correction,
                    work,
                    matrix,
                    rhs,
                    factor,
                    basis,
                    preconditioned_basis,
                    hessenberg,
                    transformed_rhs,
                    inner,
                    preconditioner_callback,
                    effective_initial_guess,
                    flexible,
                    deflation_space,
                    deflation_b,
                    row_scale,
                )
                flexible || (preconditioner_solves += 1)
                progress_callback((
                    iteration=total_iterations,
                    estimated_relative_residual=estimated,
                    true_relative_residual=residual_norm / rhs_norm,
                    preconditioner_solves=preconditioner_solves,
                ))
                maybe_extract!(inner)
                inner_completed = 0
                break
            end
        end

        if inner_completed > 0
            residual_norm = update_iterate!(
                y_accum,
                residual,
                solution,
                correction,
                work,
                matrix,
                rhs,
                factor,
                basis,
                preconditioned_basis,
                hessenberg,
                transformed_rhs,
                inner_completed,
                preconditioner_callback,
                effective_initial_guess,
                flexible,
                deflation_space,
                deflation_b,
                row_scale,
            )
            flexible || (preconditioner_solves += 1)
            progress_callback((
                iteration=total_iterations,
                estimated_relative_residual=abs(transformed_rhs[inner_completed + 1]) / rhs_norm,
                true_relative_residual=residual_norm / rhs_norm,
                preconditioner_solves=preconditioner_solves,
            ))
            maybe_extract!(inner_completed)
        end
    end

    ritz_vectors = extraction_vectors

    return (
        solution=solution,
        iterations=total_iterations,
        preconditioner_solves=preconditioner_solves,
        relative_residual=residual_norm / rhs_norm,
        initial_relative_residual=initial_relative_residual,
        requested_initial_relative_residual=requested_initial_relative_residual,
        initial_guess_rejected=initial_guess_rejected,
        pre_recycle_relative_residual=pre_recycle_relative_residual,
        recycle_relative_residual=initial_relative_residual,
        recycle_vectors_requested=recycle_vectors_requested,
        recycle_vectors_used=recycle_vectors_used,
        recycle_accepted=recycle_accepted,
        deflation_vectors_requested=deflation_vectors_requested,
        deflation_vectors_used=deflation_vectors_used,
        deflation_accepted=deflation_accepted,
        ritz_vectors=ritz_vectors,
        directions=fresh_directions,
        flexible=flexible,
        converged=residual_norm <= target,
    )
end

export batched_factor_solve!, GMRESWorkspace, gmres_right_pardiso, PardisoSolveWorkspace,
    start_batched_pardiso, stop_batched_pardiso!
export LockstepPardiso, start_lockstep_pardiso, lockstep_expect!, lockstep_leave!
export DirectionStore, kept_space, learn!, equation_weights, weighted_norm, room, product!

end
