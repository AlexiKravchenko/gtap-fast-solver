# Run with julia --startup-file=no tests/preparation_estimate.jl.
# Only the public example and synthetic set names are used.
module PreparationEstimateTests
using Test
include(joinpath(@__DIR__, "..", "preparation_estimate.jl"))
const HAR = GTAPShockRules.GTAPHarIO

function synthetic_sets(db, regions, sectors, margins)
    fields = [HAR.har_string(name, name, string.(1:count)) for (name, count) in
        (("REG", regions), ("COMM", sectors), ("ACTS", sectors), ("MARG", margins),
         ("ENDW", 8), ("ENDM", 5), ("ENDS", 2), ("ENDC", 1))]
    HAR.write_har(joinpath(db, "sets.har"), fields)
end

@testset "Preparation budget" begin
    example = joinpath(@__DIR__, "..", "example_3x3")
    small = preparation_estimate(example; generic=true)
    @test (small.regions, small.sectors, small.rows) == (3, 3, 716)
    @test small.seconds_low < 5 < small.seconds_high
    @test !isempty(small.note)
    @test 0 < small.ram_gib < small.commit_gib
    @test 0 < small.disk_gib < small.scratch_gib
    for speed in (0.0, -1.0, NaN, Inf, floatmax(Float64))
        @test_throws ArgumentError preparation_estimate(example; speed)
    end
    @test_throws ArgumentError preparation_estimate(example; precision="half")
    @test_throws ArgumentError preparation_estimate(example; mode="other")
    @test_throws ArgumentError preparation_estimate(example; generic="auto")

    mktempdir() do db
        # Compare the fitted values to the original preparation observations.
        # The RSS samples cover the process tree. The full row lacks that
        # measurement, so only the reported factor size gives a memory floor.
        for (r, s, m, rows, wall, rss, output) in (
                (15, 40, 3, 32_691, 5.48, 1204, nothing),
                (40, 15, 1, 34_957, 5.88, 1218, nothing),
                (25, 25, 1, 34_792, 5.87, 1175, 212.49),
                (40, 40, 3, 86_341, 12.89, 2255, 812.74),
                (50, 50, 3, 133_421, 34.54, 2680, 1586.07),
                (70, 55, 3, 204_451, 54.09, 4588, 3154.41),
                (163, 65, 3, 558_424, 594.9, nothing, 18335.72))
            synthetic_sets(db, r, s, m)
            p = preparation_estimate(db; generic=r < 163)
            @test (p.regions, p.sectors, p.rows) == (r, s, rows)
            @test p.seconds_low < wall < p.seconds_high
            @test isapprox(p.seconds, wall; rtol=0.2)
            @test p.seconds == p.assemble_seconds + p.factor_seconds
            @test 0 < p.ram_gib < p.commit_gib
            @test 0 < p.disk_gib < p.scratch_gib
            if rss !== nothing
                @test p.ram_gib >= rss/1024
            else
                @test p.ram_gib >= 15_412_937/2^20
            end
            if output !== nothing
                @test isapprox(p.disk_gib, output/1024; rtol=0.15)
            end
        end
        # Only sets.har is needed. A request for a planning estimate cannot
        # create a preparation or change the set file.
        original = read(joinpath(db, "sets.har"))
        full = preparation_estimate(db)
        @test !full.generic
        slow = preparation_estimate(db; speed=2)
        @test slow.seconds == 2*full.seconds
        @test slow.seconds_high == 2*full.seconds_high
        @test slow.ram_gib == full.ram_gib && slow.disk_gib == full.disk_gib
        closure = preparation_estimate(db; mode="closure")
        factor = preparation_estimate(db; mode="factor")
        @test closure.factor_seconds == factor.assemble_seconds == 0
        @test closure.seconds + factor.seconds ≈ full.seconds
        @test closure.disk_gib + factor.disk_gib ≈ full.disk_gib
        double = preparation_estimate(db; mode="factor", precision="double")
        @test double.seconds > factor.seconds
        @test double.seconds_low < 961.5 < double.seconds_high
        @test double.ram_gib > factor.ram_gib
        @test double.commit_gib > 30.2
        @test double.disk_gib > factor.disk_gib
        @test readdir(db) == ["sets.har"]
        @test read(joinpath(db, "sets.har")) == original
        HAR.write_har(joinpath(db, "sets.har"), [HAR.har_string("REG", "Regions", ["A"])])
        @test_throws ArgumentError preparation_estimate(db)
    end
end
end
