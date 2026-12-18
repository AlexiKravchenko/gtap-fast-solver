# julia --project=package tests/stage_accuracy.jl
# The rule that ends the sweeps of an interval, and the limit at which a run is stopped, as the functions that the
# solver calls.  tests\regression.jl runs this file, beside its own tests of the two at the launcher.
using GTAPFastSolver, Test
const G = GTAPFastSolver

@testset "A looser stopping rule must not defeat a stricter stage target" begin
    # A sufficiently small endpoint change on sweep two used to end an interval
    # whose data still missed the requested target.
    stop(stage, target; it=2, tol=0.0, scaled=1e-4, adaptive=0.0) =
        G.gauss_early_stop(it, 2, stage, 6e-5, 6e-5, tol, scaled, adaptive, target)
    @test !stop(1.37e-5, 1e-5)
    @test !stop(1.37e-5, 1e-5; scaled=0.0, tol=1e-4)
    @test !stop(1.37e-5, 1e-5; scaled=0.0, adaptive=1e-4)
    @test stop(1e-5, 1e-5)
    @test stop(1.37e-5, 0.0)
    @test stop(1.37e-5, 5e-3)
    @test !stop(1e-8, 1e-5; it=1)
    @test !stop(1e-2, 0.0)
    @test G.check_gauss_stage(1, 1e-4, 1e-4, "evfp") === nothing
    @test G.check_gauss_stage(1, 0.2, 0.0, "evfp") === nothing
    @test_throws "Gauss interval 3 rejected" G.check_gauss_stage(3, 0.035, 1e-4, "evos")
    for x in (Inf, -Inf, NaN, -0.01)
        @test_throws ErrorException G.check_gauss_stage(1, x, 0.0, "evfp")
    end
end
