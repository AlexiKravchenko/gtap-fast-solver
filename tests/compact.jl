# julia --startup-file=no --project=package --threads=4 tests/compact.jl
# Synthetic systems only. No factorisation, checkpoint or licensed inputs.
module CompactTests
using Test, SparseArrays, Random, LinearAlgebra
module Model
include(joinpath(@__DIR__, "..", "scripts", "run_gtap_gragg_condensed.jl"))
end
const G = Model.GTAPPardisoGMRES

@testset "Share only the requested preparation, including error propagation" begin
    mktempdir() do dir
        prepared = (sparse([1.0 0.0; 0.0 1.0]), (;artifact_id="A"))
        read_task = Threads.@spawn prepared
        earlier = (;artifact=read_task, artifact_dir=dir)
        @test Model.setup_artifact(dir,earlier) === prepared
        @test Model.setup_artifact(dir,earlier) === prepared
        # There is no disk artifact at either path. These calls must try to
        # read one instead of accepting the unrelated or abandoned result.
        @test_throws Exception Model.setup_artifact(joinpath(dir,"other"),earlier)
        @test_throws Exception Model.setup_artifact(dir,merge(earlier,(;artifact=nothing)))
        @test_throws Exception Model.setup_artifact(dir,nothing)
        failed = Threads.@spawn error("Synthetic read error")
        @test_throws "Synthetic read error" Model.setup_artifact(dir,merge(earlier,(;artifact=failed)))
    end
end

function images(A, directions, scale, count, flag)
    withenv("GTAP_COMPACT" => flag) do
        store = G.DirectionStore(A, size(directions,2); scale)
        @test store.compact == (flag == "1")
        @test isempty(first(fetch(store.buffers))) == store.compact
        out = fill(NaN,size(A,1),count+1)
        G.products!(view(out,:,1:count), store, A, view(directions,:,1:count), count)
        @test all(isnan,view(out,:,count+1))
        return out[:,1:count]
    end
end

function solve(A, scale, flag; directions=nothing)
    withenv("GTAP_COMPACT" => flag) do
        n = size(A,1)
        ws = G.GMRESWorkspace(n,32)
        @test size(ws.preconditioned_basis,2) == (flag == "1" ? 8 : 32)
        kept = if directions === nothing
            nothing
        else
            store = G.DirectionStore(A,8; scale, most=32)
            count = G.learn!(store, collect(eachcol(directions)) .|> copy)
            @test count == size(directions,2)
            G.kept_space(store,A,zeros(n,G.room(store)))
        end
        r = G.gmres_right_pardiso(A,ones(n),nothing; restart=32,maxiter=128,flexible=true,
            preconditioner_callback=(dst,src)->copyto!(dst,src), row_scale=scale, tolerance=1e-11,
            workspace=ws,kept_space=kept)
        @test r.converged && r.iterations > 16
        @test ws.restart == 32 && size(ws.basis,2) == 33 && size(ws.preconditioned_basis,2) == 32
        @test r.relative_residual <= 1e-11
        return r
    end
end

@testset "Compact direction products and growing Krylov basis" begin
    n = 127
    rng = Xoshiro(803)
    A = sprand(rng,n,n,0.13) + sparse(I,n,n)
    U = randn(rng,n,23)
    for scale in (nothing,rand(rng,n)), count in (1,4,7,8,9,15,16,23)
        stock = images(A,U,scale,count,nothing)
        @test images(A,U,scale,count,"1") == stock
        expected = A * U[:,1:count]
        scale === nothing || (expected .*= scale)
        @test stock ≈ expected
    end
    B = spdiagm(0=>collect(range(1.0,8.0;length=n)))
    for directions in (nothing, U[:,1:11])
        stock = solve(B,ones(n),"0";directions)
        compact = solve(B,ones(n),"1";directions)
        @test stock.solution == compact.solution
        @test stock.iterations == compact.iterations
        @test stock.relative_residual == compact.relative_residual
    end
    mock = (reduction=:reduced,)
    @test_throws ErrorException G.factor_solve!(zeros(n),mock,ones(n); refinement_steps=1)
    @test_throws ErrorException G.factor_solve!(zeros(n,2),mock,ones(n,2); refinement_steps=0, block=true)
    @test_throws ErrorException G.start_batched_pardiso(mock)
    @test_throws ErrorException G.start_lockstep_pardiso(mock; refinement_steps=1)
end

function interval(flag, coordinate; options...)
    initial = Model.IntegratedState(Dict("x"=>[1.0,0.0,-2.0]),zeros(3))
    function evaluate(data, lambda, args...; kwargs...)
        change = 0.02 .* data["x"] .+ [lambda,-lambda,0.4]
        Model.IntegratedDerivative(Dict("x"=>change),copy(change))
    end
    withenv("GTAP_COMPACT"=>flag) do
        endpoint, gap, records = Model.gauss_collocation_interval(initial,0.0,0.25,evaluate,1;
            state_coordinate=coordinate, initial_system=:test, initial_predictor="frozen-gauss", options...)
        @test initial.data["x"] == [1.0,0.0,-2.0] && iszero(initial.endogenous_log_percent)
        return endpoint.data,endpoint.endogenous_log_percent,gap,records
    end
end

@testset "State storage, endpoint checks and both corrections" begin
    for coordinate in ("log","level"), options in ((;iterations=3),
            (;iterations=1,frozen_secant_correction=0.1),
            (;iterations=4,acceleration="anderson",accelerated_endpoint=true))
        stock = interval("0",coordinate;options...)
        compact = interval("1",coordinate;options...)
        @test isequal(stock,compact)
    end
end
end
