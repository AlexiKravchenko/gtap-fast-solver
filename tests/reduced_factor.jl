# julia --startup-file=no --compiled-modules=existing --project=package --threads=4 tests/reduced_factor.jl
# A real MKL factor and a real save/reload, entirely inside a fresh temporary directory.
module ReducedFactorTests
using Test, LinearAlgebra, SparseArrays, SHA, MKL, Pardiso
include(joinpath(@__DIR__,"..","scripts","gtap_condensed_eq4.jl"))
include(joinpath(@__DIR__,"..","scripts","gtap_pardiso_gmres.jl"))
const E = GTAPCondensedEQ4
const G = GTAPPardisoGMRES
E.set_pardiso_module!(Pardiso)

matrix(entries) = convert(SparseMatrixCSC{Float64,Int32},sparse(entries))
function system(A)
    E.CondensedEquationSystem(A,spzeros(Float32,Int32,size(A,1),0),
        E.CondensedVariable[],E.CondensedVariable[],Int32[],Int32[],String[],Vector{String}[],
        Set{String}(),"synthetic")
end

# Two dependent outputs. Their pivot rows and columns differ, and the remaining
# three equations are nonsymmetric. A transpose error would change the answer.
example() = matrix([4 0 -1 0 0; 2 -2 0 0 3; 1 0 6 0 1; 0 0 3 0 5; -3 0 2 4 0])

@testset "Streaming and overlapped checkpoint inspection" begin
    # These bytes exercise the inspector only. No synthetic handle reaches MKL.
    mktempdir() do dir
        handle = joinpath(dir,"handle.pds")
        chunk = E.REDUCED_CRC_BYTES
        data = repeat(UInt8.(0:250),cld(2chunk+37,251))
        for n in (1, 24576, chunk-1, chunk, chunk+1, 2chunk+37)
            write(handle, data[1:n])
            @test E.reduced_crc32c(handle,n) == open(Base._crc32c,handle)
        end
        for delta in (-1,1)
            @test_throws "integrity check failed" E.reduced_crc32c(handle,filesize(handle)+delta)
        end
        A = example()
        metadata = (artifact_id="synthetic-base",iparm=zeros(Int,64))
        marker = joinpath(dir,"reduced.verified")
        write(joinpath(dir,"checkpoint_metadata.jls"), data[1:4211])
        for nt in (1,4)
            key = E.reduced_identity(A,metadata,nt)
            write(joinpath(dir,"checkpoint.complete"),key,"\n")
            # The previous on-disk format must remain byte-for-byte compatible.
            proof = join((key,bytes2hex(sha256(data[1:4211])),filesize(handle),
                open(Base._crc32c,handle)),"\n") * "\n"
            write(marker,proof)
            found, B, _ = E.reduced_inputs(A,metadata,nt,dir,false)
            @test found == key && B == first(E.singleton_core(A))
            invalid = copy(A)
            nonzeros(invalid)[1] = NaN
            @test_throws "Invalid base" E.reduced_inputs(invalid,metadata,nt,dir,false)
            # A changed byte beyond both full chunks must be caught too.
            open(handle,"r+") do stream
                seek(stream,2chunk+8)
                write(stream,data[2chunk+9] ⊻ 0x01)
            end
            @test_throws "integrity check failed" E.reduced_inputs(A,metadata,nt,dir,false)
            write(handle,data[1:2chunk+37])
            snapshot = E.reduced_files(dir,true)
            write(marker,proof * "!")
            @test_throws "integrity check failed" E.reduced_signature(dir,key,snapshot)
        end
        other = mkdir(joinpath(dir,"invalid"))
        write(joinpath(other,"checkpoint.complete"),"fixture")
        write(joinpath(other,"checkpoint_metadata.jls"),"fixture")
        mkdir(joinpath(other,"handle.pds"))
        @test_throws "integrity check failed" E.reduced_files(other,false)
    end
end

@testset "One layer and reconstruction in the original coordinates" begin
    A = example()
    B,r = E.singleton_core(A)
    @test r.rows == [1,3,4] && r.cols == [1,3,5]
    @test r.dependent == [2,4] && r.equations == [2,5]
    @test r.diagonal == [-2.0,4.0]
    @test r.ptr == [1,3,5] && r.source == [1,5,1,3]
    @test r.coeff == [2.0,3.0,-3.0,2.0]
    @test B == matrix([4 -1 0; 1 6 1; 0 3 5])
    @test nnz(B) + length(r.coeff) + length(r.dependent) == nnz(A)
    for x in ([1.,-2.,3.,-4.,5.],zeros(5),[-0.5,0.125,-0.25,2.,0.])
        b = A*x
        r.solution .= x[r.cols]
        @test B*r.solution == b[r.rows]
        @test E.recover_outputs!(fill(NaN,5),r,b) == x
    end
    r.solution[1] = Inf32
    @test_throws "Non-finite" E.recover_outputs!(zeros(5),r,ones(5))
    # Keep the new singleton in the core. The rule eliminates only the initial layer.
    chain,plan = E.singleton_core(matrix([2 3 0; 0 2 1; 0 0 1]))
    @test plan.dependent == [1] && chain == matrix([2 1; 0 1])
    # A dependent row can consist of the pivot alone.
    _,alone = E.singleton_core(matrix([1 0 0; 0 3 1; 0 2 4]))
    @test isempty(alone.source) && alone.ptr == [1,1]
    alone.solution .= 0.0
    @test E.recover_outputs!(zeros(3),alone,[5.,0.,0.]) == [5.,0.,0.]
end

@testset "Invalid systems stop before factorisation" begin
    @test_throws "same pivot" E.singleton_core(matrix([1 2 0; 0 0 3; 0 0 4]))
    @test_throws "Empty column" E.singleton_core(matrix([1 0 1; 2 0 0; 0 0 3]))
    @test_throws "Empty reduced" E.singleton_core(matrix([1 0; 0 2]))
    @test_throws "No independent" E.singleton_core(matrix([1 2; 3 4]))
    @test_throws ErrorException E.singleton_core(spzeros(0,0))
    @test_throws ErrorException E.singleton_core(spzeros(2,3))
    for value in (0.0,Inf,-Inf,NaN)
        bad = example()
        nonzeros(bad)[1] = value
        @test_throws "Invalid base" E.singleton_core(bad)
    end
end

function exercise(factor,A)
    @test size(factor.pardiso_matrix) == (3,3)
    @test factor.reduction isa E.SingletonReduction
    @test factor.system.matrix == A && eltype(factor.pardiso_matrix) == Float32
    x = [0.25,-0.5,1.0,2.0,0.125]
    b = A*x
    saved = copy(b)
    solution,_,err,_ = E.solve_condensed(factor,b;residual_tolerance=5e-11)
    @test err <= 5e-11
    @test norm(A*solution-b)/norm(b) <= 5e-11
    @test solution ≈ x rtol=1e-10
    @test b == saved
    # Mixed precision needs a full-sized output. Only the inner RHS is reduced.
    out = zeros(5)
    @test G.factor_solve!(out,factor,b;refinement_steps=0) === out
    @test out ≈ x rtol=2e-6
    alias = copy(b)
    @test E.apply_reduced!(alias,factor,alias) == out
    @test_throws "Wrong full RHS" E.apply_reduced!(zeros(3),factor,b)
    @test_throws "Wrong full RHS" E.apply_reduced!(zeros(5),factor,ones(3))
    # The broker may accept a group, but must reconstruct every full vector.
    broker = G.start_lockstep_pardiso(factor;batch_size=2,refinement_steps=0)
    G.lockstep_expect!(broker,2)
    batch = [zeros(5),zeros(5)]
    @sync for j in 1:2
        Threads.@spawn G.batched_factor_solve!(batch[j],broker,j .* b)
    end
    @test batch[1] == out && isapprox(batch[2], 2x; rtol=2e-6)
    @test G.stop_batched_pardiso!(broker).batch_counts == [0,1]
    @test A == example()
end

function checkpoints(folder)
    A = example()
    model = system(A)
    standard,cache = joinpath.(folder,("original","reduced"))
    artifact = "synthetic-base"
    base = E.factorize_condensed(model;threads=4,by_rows=true,factor_precision=Float32)
    metadata = try
        E.store_factor_checkpoint(base,standard;artifact_id=artifact)
    finally
        finalize(base.solver)
    end
    contents(dir) = Dict(file=>read(joinpath(dir,file)) for file in readdir(dir))
    ordinary = contents(standard)
    load(; source=model, id=artifact, threads=4, directory=cache) =
        E.restore_factor_checkpoint(source,standard;artifact_id=id,threads,reduced_dir=directory)
    key = E.reduced_identity(A,metadata,4)
    changed = copy(A)
    changed.nzval[1] = nextfloat(changed.nzval[1])
    reordered = A[[1,2,4,3,5],:]
    @testset "The identity binds values, positions, settings and the base" begin
        @test length(key) == 64 && E.reduced_identity(copy(A),metadata,4) == key
        @test E.reduced_identity(changed,metadata,4) != key
        @test nnz(reordered) == nnz(A) && E.reduced_identity(reordered,metadata,4) != key
        @test E.reduced_identity(A,metadata,5) != key
        @test E.reduced_identity(A,merge(metadata,(artifact_id="other",)),4) != key
        other = copy(metadata.iparm)
        other[10] += 1
        @test E.reduced_identity(A,merge(metadata,(iparm=other,)),4) != key
        @test_throws "artifact ID" load(;id="other")
        @test_throws "identified base" load(;id="")
        @test_throws "dimensions" load(;source=system(A[1:4,1:4]))
        sparse_change = copy(A)
        sparse_change[1,5] = 2.0
        @test_throws "nonzero count" load(;source=system(sparse_change))
        other[12] = 2
        for bad in ((iparm=other,),(factor_eltype="Float64",),(ooc_mode=1,))
            @test_throws "single-precision row factor" E.reduced_checkpoint(model,merge(metadata,bad),artifact,4,cache)
        end
        @test_throws "Missing reduced checkpoint" load()
        @test !ispath(cache)
    end
    @testset "Cold build and warm handle restore" begin
        factor,_,info = withenv("GTAP_BUILD_REDUCED"=>"1") do
            load()
        end
        try
            @test info.artifact_id == artifact && info.rows == info.columns == 5
            @test info.matrix_nonzeros == nnz(A)
            @test E.factor_checkpoint_metadata(cache).rows == 3
            @test_throws "separately" E.store_factor_checkpoint(factor,joinpath(folder,"other"))
            exercise(factor,A)
        finally
            finalize(factor.solver)
        end
        original = contents(cache)
        @test String(copy(original["reduced.verified"])) == E.reduced_signature(cache,key)
        signature = split(strip(E.reduced_signature(cache,key)),'\n')
        @test signature[1] == key
        @test signature[2] == bytes2hex(sha256(original["checkpoint_metadata.jls"]))
        @test parse(Int,signature[3]) == length(original["handle.pds"])
        @test parse(UInt32,signature[4]) == Base._crc32c(original["handle.pds"])
        # Also exercise the default environment path, including the explicit
        # bypass used for restoring the smaller handle without recursion.
        withenv("GTAP_REDUCED_FACTOR"=>cache) do
            warm,_,info = E.restore_factor_checkpoint(model,standard;artifact_id=artifact,threads=4)
            try
                @test info.artifact_id == artifact && info.rows == 5
                exercise(warm,A)
            finally
                finalize(warm.solver)
            end
            full,_,_ = load(;directory="")
            try
                @test full.reduction === nothing && size(full.pardiso_matrix) == size(A)
                @test E.solve_condensed(full,A*ones(5))[1] ≈ ones(5)
            finally
                finalize(full.solver)
            end
        end
        @test contents(cache) == original
    end
    @testset "Stale and damaged handles are refused before native restore" begin
        saved = contents(cache)
        @test_throws "Reduced matrix mismatch" load(;source=system(changed))
        @test_throws "Reduced matrix mismatch" load(;source=system(reordered))
        @test_throws "Reduced matrix mismatch" load(;threads=5)
        @test contents(cache) == saved
        for file in ("handle.pds","checkpoint_metadata.jls","reduced.verified")
            path = joinpath(cache,file)
            modified = copy(saved[file])
            modified[end] ⊻= 0x01
            write(path,modified)
            try
                @test_throws "integrity check failed" load()
            finally
                write(path,saved[file])
            end
        end
        handle = joinpath(cache,"handle.pds")
        write(handle,saved["handle.pds"][1:end-1])
        try
            @test_throws "integrity check failed" load()
        finally
            write(handle,saved["handle.pds"])
        end
        incomplete = mkdir(joinpath(folder,"incomplete"))
        write(joinpath(incomplete,"notes.txt"),"preserve")
        @test_throws "integrity check failed" load(;directory=incomplete)
        @test read(joinpath(incomplete,"notes.txt"),String) == "preserve"
        @test contents(cache) == saved && contents(standard) == ordinary
    end
end

withenv("GTAP_BUILD_REDUCED"=>nothing,"GTAP_REDUCED_FACTOR"=>nothing) do
    mktempdir(checkpoints)
end
end
