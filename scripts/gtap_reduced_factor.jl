# Included by GTAPCondensedEQ4. Only the fixed preconditioner is smaller.
# The current Jacobian, GMRES residual, recycling and reported solution are full size.
using SHA

function singleton_core(A::SparseMatrixCSC)
    n = size(A,1)
    n == size(A,2) && 0 < n < typemax(Int32) && nnz(A) < typemax(Int32) ||
        error("The base system cannot be indexed for a reduced factor")
    all(v -> isfinite(v) && !iszero(v), nonzeros(A)) || error("Invalid base coefficients")
    # Find all singleton columns at once. Recursing on the smaller matrix can
    # change pivot quality severely, even when the substitutions are exact.
    removed = zeros(Int32,n)
    kept = Int32[]
    dependent = Int32[]
    equations = Int32[]
    diagonal = Float64[]
    for j in 1:n
        entries = nzrange(A,j)
        isempty(entries) && error("Empty column of the base system")
        if length(entries) == 1
            k = first(entries)
            i = rowvals(A)[k]
            removed[i] == 0 || error("Two singleton columns need the same pivot")
            push!(dependent,j)
            push!(equations,i)
            push!(diagonal,A.nzval[k])
            removed[i] = length(equations)
        else
            push!(kept,j)
        end
    end
    isempty(dependent) && error("No independent output equations to eliminate")
    isempty(kept) && error("Empty reduced system")
    rows = Int32[i for i in 1:n if removed[i] == 0]
    length(rows) == length(kept) || error("Non-square reduced system")
    # Store the output equations by row, in original column order. This lets
    # each thread reconstruct disjoint components without a scatter or locks.
    ptr = zeros(Int32,length(dependent)+1)
    ptr[1] = 1
    for c in kept, k in nzrange(A,c)
        i = removed[A.rowval[k]]
        i > 0 && (ptr[i+1] += 1)
    end
    cumsum!(ptr,ptr)
    next = copy(ptr)
    source = Vector{Int32}(undef,ptr[end]-1)
    coeff = Vector{Float64}(undef,length(source))
    for c in kept, k in nzrange(A,c)
        i = removed[A.rowval[k]]
        i == 0 && continue
        source[next[i]] = c
        coeff[next[i]] = A.nzval[k]
        next[i] += 1
    end
    next[1:end-1] == ptr[2:end] || error("Incomplete output equations")
    core = A[rows,kept]
    nnz(core) + length(source) + length(dependent) == nnz(A) || error("Incomplete base factor")
    rhs = Vector{Float32}(undef,length(kept))
    return core, SingletonReduction(rows,kept,dependent,equations,diagonal,ptr,source,coeff,rhs,similar(rhs))
end

function recover_outputs!(out, r::SingletonReduction, rhs)
    @inbounds for j in eachindex(r.cols)
        out[r.cols[j]] = r.solution[j]
    end
    Threads.@threads for i in eachindex(r.dependent)
        x = rhs[r.equations[i]]
        @inbounds for j in r.ptr[i]:(r.ptr[i+1]-1)
            x -= r.coeff[j]*out[r.source[j]]
        end
        out[r.dependent[i]] = x/r.diagonal[i]
    end
    all(isfinite,out) || error("Non-finite reconstructed correction")
    return out
end

function apply_reduced!(out::AbstractVector, factor, rhs::AbstractVector)
    r = factor.reduction::SingletonReduction
    length(out) == length(rhs) == size(factor.system.matrix,1) || error("Wrong full RHS size")
    b = Base.mightalias(out,rhs) ? copy(rhs) : rhs
    @inbounds for j in eachindex(r.rows)
        r.rhs[j] = b[r.rows[j]]
    end
    pardiso = ensure_pardiso_loaded()
    pardiso.pardiso(factor.solver,r.solution,factor.pardiso_matrix,r.rhs)
    return recover_outputs!(out,r,b)
end

# Recreate the map from the current immutable matrix on each load. Include its
# numerical entries, sparsity and ordering in the identity, even if two closures
# have the same database ID, dimensions and number of nonzeros.
function reduced_identity(A, metadata, threads)
    ctx = SHA.SHA2_256_CTX()
    for v in (A.colptr,A.rowval,A.nzval)
        SHA.update!(ctx,reinterpret(UInt8,v))
    end
    key = ("singletons-v1",metadata.artifact_id,size(A),eltype(A.colptr),eltype(A),
        threads,metadata.iparm[10],VERSION,Sys.ARCH,ensure_pardiso_loaded().libmkl_rt)
    SHA.update!(ctx,codeunits(string(key)))
    return bytes2hex(SHA.digest!(ctx))
end

# CRC32C detects truncated or damaged local MKL handles before entering native
# code. The small metadata is verified before deserialisation. Only use trusted
# work folders, as with the normal Julia and MKL checkpoints.
# Use a bounded buffer even when the saved handle is larger than RAM. Feed the
# same CRC through every chunk, including exactly the last partial chunk.
const REDUCED_CRC_BYTES = 3 * 2^20
function reduced_crc32c(path, bytes)
    before = lstat(path)
    isfile(before) && before.size == bytes > 0 || error("Reduced checkpoint integrity check failed")
    open(path, "r") do io
        isfile(stat(io)) && filesize(io) == bytes || error("Reduced checkpoint integrity check failed")
        buffer = Vector{UInt8}(undef, min(bytes, REDUCED_CRC_BYTES))
        left = bytes
        crc = UInt32(0)
        while left > 0
            left < length(buffer) && resize!(buffer, left)
            read!(io, buffer)
            crc = Base._crc32c(buffer, crc)
            left -= length(buffer)
        end
        eof(io) && filesize(io) == bytes && lstat(path) == before || error("Reduced checkpoint integrity check failed")
        return crc
    end
end

# lstat also rejects links. Compare the file identities, sizes and times again
# after reading, including the marker used to authorise the native restore.
function reduced_files(dir, verified)
    isdir(lstat(dir)) || error("Reduced checkpoint integrity check failed")
    function checked(name)
        st = lstat(joinpath(dir,name))
        isfile(st) && st.size > 0 || error("Reduced checkpoint integrity check failed")
        return st
    end
    return (complete=checked("checkpoint.complete"), metadata=checked("checkpoint_metadata.jls"),
        handle=checked("handle.pds"), mark=verified ? checked("reduced.verified") : nothing)
end

function reduced_signature(dir, id, files=reduced_files(dir,false), scan=nothing)
    strip(read(joinpath(dir,"checkpoint.complete"),String)) == id || error("Reduced matrix mismatch")
    digest = bytes2hex(open(sha256,joinpath(dir,"checkpoint_metadata.jls")))
    bytes = files.handle.size
    crc = scan === nothing ? reduced_crc32c(joinpath(dir,"handle.pds"),bytes) : fetch(scan)
    reduced_files(dir,files.mark !== nothing) == files || error("Reduced checkpoint integrity check failed")
    return join((id,digest,bytes,crc), "\n") * "\n"
end

function reduced_inputs(A, metadata, nt, dir, fresh)
    scan = nothing
    if !fresh
        files = reduced_files(dir,true)
        # The marker holds two SHA-256 digests, a byte count and a UInt32 CRC.
        files.mark.size <= 256 && files.complete.size <= 128 || error("Reduced checkpoint integrity check failed")
        marker = read(joinpath(dir,"reduced.verified"),String)
        fields = split(chomp(marker),'\n')
        length(fields) == 4 && tryparse(Int64,fields[3]) == files.handle.size ||
            error("Reduced checkpoint integrity check failed")
    end
    try
        if !fresh && nt > 1 && Threads.nthreads() > 1 && files.handle.size >= REDUCED_CRC_BYTES
            scan = Threads.@spawn reduced_crc32c(joinpath(dir,"handle.pds"),files.handle.size)
        end
        id = reduced_identity(A,metadata,nt)
        B, plan = singleton_core(A)
        fresh || marker == reduced_signature(dir,id,files,scan) || error("Reduced checkpoint integrity check failed")
        return id, B, plan
    finally
        # A bad matrix can fail while the file is still being read. Join the
        # reader even then, preserving the original exception.
        # (in words that Julia 1.11 has too: `wait(scan; throw=false)` came with 1.12)
        if scan !== nothing
            try
                wait(scan)
            catch problem
                problem isa TaskFailedException || rethrow()
            end
        end
    end
end

function reduced_checkpoint(system, metadata, artifact_id, threads, dir)
    !isempty(artifact_id) && artifact_id == metadata.artifact_id ||
        error("Reduced factors require an identified base matrix")
    metadata.ooc_mode == 0 && metadata.factor_eltype == "Float32" && metadata.iparm[12] == 0 ||
        error("Reduced factors require an in-memory single-precision row factor")
    nt = max(something(threads,metadata.threads),metadata.threads)
    A = system.matrix
    started = time()
    fresh = !ispath(dir)
    id, B, plan = reduced_inputs(A,metadata,nt,dir,fresh)
    n = size(B,1)
    minimal = CondensedEquationSystem(B,spzeros(Float32,Int32,n,0),CondensedVariable[],CondensedVariable[],
        Int32[],Int32[],String[],Vector{String}[],Set{String}(),"reduced base preconditioner")
    mark = joinpath(dir,"reduced.verified")
    println("reduced factor ", fresh ? "build" : "reload", " full=",size(A,1)," core=",n," nnz=",nnz(B))
    flush(stdout)
    if fresh
        get(ENV,"GTAP_BUILD_REDUCED","") == "1" || error("Missing reduced checkpoint")
        mkdir(dir)
        core = factorize_condensed(minimal; threads=nt, ordering=3, by_rows=true,
            pivot_perturbation_exp=Int(metadata.iparm[10]), factor_precision=Float32,
            progress_callback=(stage,seconds,detail) -> (println(stage," ",seconds," ",detail);flush(stdout)))
        println("reduced factor perturbed pivots=",ensure_pardiso_loaded().get_iparm(core.solver,14))
        info = store_factor_checkpoint(core,dir; artifact_id=id)
    else
        info = factor_checkpoint_metadata(dir)
        info.threads == nt && info.factor_eltype == "Float32" && info.ooc_mode == 0 &&
            info.iparm[12] == 0 && info.handle_bytes == filesize(joinpath(dir,"handle.pds")) ||
            error("Incompatible reduced factor settings")
        core, _, _ = restore_factor_checkpoint(minimal,dir; artifact_id=id,threads=nt,reduced_dir="")
    end
    factor = CondensedPardisoFactor(system,core.solver,core.pardiso_matrix,core.analysis_seconds,
        core.factor_seconds,core.factor_nnz,core.threads,core.ooc_mode,core.analysis_peak_memory_kb,
        core.factor_memory_kb,core.ooc_minimum_memory_kb,plan)
    # Exercise the core AND every recovered equation on a known full vector.
    # Accept only on the true residual, using the preparation check's tolerance.
    x = [Float64(mod(i,37)-18)/19 for i in 1:size(A,1)]
    b = A*x
    norm(b) > 0 || error("Degenerate base factor check")
    _, _, residual, corrections = solve_condensed(factor,b; residual_tolerance=5e-11)
    isfinite(residual) && residual < 3e-8 || error("Reduced factor check failed with residual $residual")
    fresh && write(mark,reduced_signature(dir,id))
    elapsed = time()-started
    println("reduced factor verified residual=",residual," corrections=",corrections," seconds=",elapsed)
    flush(stdout)
    return factor,elapsed,merge(info,(artifact_id=metadata.artifact_id,rows=size(A,1),
        columns=size(A,2),matrix_nonzeros=nnz(A)))
end
