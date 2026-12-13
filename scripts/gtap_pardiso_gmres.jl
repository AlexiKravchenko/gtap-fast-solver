module GTAPPardisoGMRES

using LinearAlgebra
using Pardiso
using SparseArrays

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
    return GMRESWorkspace(
        rows,
        restart,
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows),
        zeros(Float64, rows, restart + 1),
        zeros(Float64, rows, restart),
        zeros(Float64, restart + 1, restart),
        zeros(Float64, restart + 1, restart),
        zeros(Float64, restart),
        zeros(Float64, restart),
        zeros(Float64, restart + 1),
    )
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

# Sets PARDISO's switch for the solve step: 2 = the parallel solve for one right-hand side, 0 = PARDISO's default
# (for a block: one thread for each right-hand side).  Nothing is changed for a factor of the other form.
function set_solve_mode!(factor, single)
    factor_by_rows(factor) && Pardiso.set_iparm!(factor.solver, 25, single ? 2 : 0)
    return nothing
end

function factor_solve!(output, factor, rhs; refinement_steps=1, workspace=nothing, block=false)
    Pardiso.set_phase!(factor.solver, Pardiso.SOLVE_ITERATIVE_REFINE)
    Pardiso.set_iparm!(factor.solver, 8, refinement_steps)
    set_solve_mode!(factor, !(rhs isa AbstractMatrix && block))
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
    directions::Matrix{Float64}          # U
    base_images::Matrix{Float64}         # C0 = A0 U, orthonormal columns
    count::Int
    novelty::Float64                     # a direction is kept if more than this share of its image is new
    guard::ReentrantLock
    buffers::Channel{Tuple{Matrix{Float64},Matrix{Float64}}}
    offered::Int
    learning_seconds::Float64
    images_seconds::Float64
    failed::Bool
end

function DirectionStore(base::SparseMatrixCSC, capacity::Integer; novelty::Real=NOVELTY)
    capacity >= 1 || error("The store of kept directions needs room for at least one")
    rows = size(base, 1)
    buffers = Channel{Tuple{Matrix{Float64},Matrix{Float64}}}(Threads.nthreads())
    for _ in 1:Threads.nthreads()
        put!(buffers, (zeros(Float64, BLOCK, rows), zeros(Float64, BLOCK, rows)))
    end
    return DirectionStore(base, zeros(Float64, rows, capacity), zeros(Float64, rows, capacity), 0,
        Float64(novelty), ReentrantLock(), buffers, 0, 0.0, 0.0, false)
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

"""
`images[:, 1:count] = matrix * directions[:, 1:count]`, the directions in groups of BLOCK and a group to a task.
A product of one direction reads the whole matrix (0.6 GB for GTAP 12b); a group reads it once for all of its
directions, which is what keeps the images of a full store cheaper than the applications of the factor they save.
"""
function products!(images::AbstractMatrix{Float64}, store::DirectionStore, matrix::SparseMatrixCSC,
    directions::AbstractMatrix{Float64}, count::Integer)
    groups = [first:min(first + BLOCK - 1, count) for first in 1:BLOCK:count]
    Threads.@threads for group in groups
        from, into = take!(store.buffers)
        try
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
        capacity = size(store.directions, 2)
        rows = size(store.directions, 1)
        usable = [candidate for candidate in fresh if length(candidate) == rows && all(isfinite, candidate)]
        store.offered += length(usable)
        room = capacity - store.count
        length(usable) > room && resize!(usable, room)
        isempty(usable) && return nothing
        fresh_directions = Matrix{Float64}(undef, rows, length(usable))
        for (column, candidate) in enumerate(usable)
            copyto!(view(fresh_directions, :, column), candidate)
        end
        fresh_images = Matrix{Float64}(undef, rows, length(usable))
        products!(fresh_images, store, store.base, fresh_directions, length(usable))
        whole = [norm(view(fresh_images, :, column)) for column in axes(fresh_images, 2)]
        held = store.count
        if held > 0
            images = view(store.base_images, :, 1:held)
            directions = view(store.directions, :, 1:held)
            for _ in 1:2                       # twice: the part left over is often a small share of the whole
                explained = transpose(images) * fresh_images
                mul!(fresh_images, images, explained, -1.0, 1.0)
                mul!(fresh_directions, directions, explained, -1.0, 1.0)
            end
        end
        for column in axes(fresh_images, 2)
            image = view(fresh_images, :, column)
            direction = view(fresh_directions, :, column)
            # against the directions of this group that were kept before it
            for earlier in (held + 1):store.count, _ in 1:2
                share = dot(view(store.base_images, :, earlier), image)
                axpy!(-share, view(store.base_images, :, earlier), image)
                axpy!(-share, view(store.directions, :, earlier), direction)
            end
            new = norm(image)
            (isfinite(whole[column]) && whole[column] > 0.0 && isfinite(new) &&
                new > store.novelty * whole[column]) || continue
            position = store.count + 1
            @views store.base_images[:, position] .= image ./ new
            @views store.directions[:, position] .= direction ./ new
            store.count = position
        end
        return nothing
    end
    lock(() -> (store.learning_seconds += time() - started), store.guard)
    return store.count
end

"The kept directions as one solve uses them: their images under its matrix and the factor of the small fit."
struct KeptSpace{TI<:AbstractMatrix{Float64},TD<:AbstractMatrix{Float64}}
    images::TI                           # W = A U
    directions::TD                       # U
    solver::Cholesky{Float64,Matrix{Float64}}
    products::Vector{Float64}            # W'v, work of the fit
end

"""
The store made ready for a solve with `matrix`; `images` is the caller's own array (rows x capacity of the store),
filled here.  `nothing` if the store is empty or cannot be used.
"""
function kept_space(store::DirectionStore, matrix::SparseMatrixCSC, images::Matrix{Float64})
    store.failed && return nothing
    held = lock(() -> store.count, store.guard)
    (held == 0 || size(images, 2) < held || size(matrix) != size(store.base)) && return nothing
    filled = view(images, :, 1:held)
    directions = view(store.directions, :, 1:held)
    seconds = @elapsed products!(filled, store, matrix, directions, held)
    lock(() -> (store.images_seconds += seconds), store.guard)
    # the columns of U are orthonormal in their images under A0, and A is close to A0: W'W is close to the identity
    gram = transpose(filled) * filled
    all(isfinite, gram) || return nothing
    solver = cholesky!(Symmetric(gram); check=false)
    issuccess(solver) || return nothing
    return KeptSpace(filled, directions, solver, Vector{Float64}(undef, held))
end

"Coefficients of the least-squares fit of `vector` with the images."
function fit!(coefficients::AbstractVector{Float64}, space::KeptSpace, vector::AbstractVector{Float64})
    mul!(space.products, transpose(space.images), vector)
    ldiv!(coefficients, space.solver, space.products)
    return coefficients
end

"The fit of the residual of a starting guess: the guess is corrected and the residual reduced, with no application."
function start_fit!(space::KeptSpace, solution::AbstractVector{Float64}, residual::AbstractVector{Float64})
    coefficients = Vector{Float64}(undef, size(space.images, 2))
    fit!(coefficients, space, residual)
    mul!(solution, space.directions, coefficients, 1.0, 1.0)
    mul!(residual, space.images, coefficients, -1.0, 1.0)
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
    mul!(work, space.images, coefficients, -1.0, 1.0)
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
    mul!(residual, matrix, solution)
    @. residual = rhs - residual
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
)
    deflation_extract_count >= 0 || error("GMRES deflation extract count must be nonnegative")
    (kept_space === nothing && !keep_directions) || flexible || error(
        "Kept directions need flexible GMRES",
    )
    deflation_extract_count == 0 || flexible || error(
        "GMRES harmonic-Ritz extraction requires flexible mode",
    )
    n = length(rhs)
    restart = max(2, min(restart, maxiter, n))
    rhs_norm = max(norm(rhs), eps(Float64))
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
    workspace === nothing && (workspace = GMRESWorkspace(n, restart))
    workspace.rows == n || error("GMRES workspace row mismatch")
    workspace.restart >= restart || error("GMRES workspace restart is too small")

    y_accum = workspace.y_accum
    solution = zeros(Float64, n)
    preconditioned = workspace.preconditioned
    correction = workspace.correction
    work = workspace.work
    residual = workspace.residual
    base_solution = workspace.base_solution
    basis = workspace.basis
    preconditioned_basis = workspace.preconditioned_basis
    hessenberg = workspace.hessenberg
    cosine = workspace.cosine
    sine = workspace.sine
    transformed_rhs = workspace.transformed_rhs
    fill!(y_accum, 0.0)
    fill!(base_solution, 0.0)
    requested_initial_relative_residual = 1.0
    initial_guess_rejected = false
    if initial_guess === nothing
        copyto!(residual, rhs)
    elseif !all(isfinite, initial_guess)
        requested_initial_relative_residual = Inf
        initial_guess = nothing
        initial_guess_rejected = true
        fill!(solution, 0.0)
        fill!(base_solution, 0.0)
        copyto!(residual, rhs)
    else
        copyto!(solution, initial_guess)
        copyto!(base_solution, initial_guess)
        mul!(residual, matrix, solution)
        @. residual = rhs - residual
        requested_initial_relative_residual = norm(residual) / rhs_norm
        if !isfinite(requested_initial_relative_residual) ||
            requested_initial_relative_residual > initial_guess_rejection_factor
            initial_guess = nothing
            initial_guess_rejected = true
            fill!(solution, 0.0)
            fill!(base_solution, 0.0)
            copyto!(residual, rhs)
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
            mul!(column, matrix, direction)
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
        mul!(residual, matrix, base_solution)
        @. residual = rhs - residual
        if all(isfinite, residual)
            deflation_space = kept_space
            deflation_vectors_requested = deflation_vectors_used = space_rank(kept_space)
            deflation_accepted = true
            deflation_b = Matrix{Float64}(undef, space_rank(kept_space), restart)
            copyto!(solution, base_solution)
        else
            # a fit that went wrong: back to the guess as it was
            copyto!(base_solution, solution)
            mul!(residual, matrix, solution)
            @. residual = rhs - residual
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
            workspace.hessenberg_raw,
            preconditioned_basis,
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
        deflation_extract_count > 0 && fill!(workspace.hessenberg_raw, 0.0)
        fill!(cosine, 0.0)
        fill!(sine, 0.0)
        fill!(transformed_rhs, 0.0)
        transformed_rhs[1] = beta
        inner_completed = 0

        for inner in 1:min(restart, maxiter - total_iterations)
            inner_completed = inner
            apply_preconditioner!(
                preconditioned,
                factor,
                @view(basis[:, inner]),
                preconditioner_callback,
            )
            preconditioner_solves += 1
            flexible && copyto!(@view(preconditioned_basis[:, inner]), preconditioned)
            keep_directions && push!(fresh_directions, copy(preconditioned))
            mul!(work, matrix, preconditioned)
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
                @views workspace.hessenberg_raw[1:(inner + 1), inner] .=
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
export DirectionStore, kept_space, learn!

end
