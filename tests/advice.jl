# julia tests/advice.jl. Only the teaching database is used.
using Test
const root = normpath(joinpath(@__DIR__, ".."))
const db = joinpath(root, "example_3x3")
include(joinpath(root, "launcher_common.jl"))
include(joinpath(root, "scripts", "gtap_shock_rules.jl"))
include(joinpath(root, "aggregation_advice.jl"))
include(joinpath(root, "scripts", "gtap_aggregate.jl"))
lift_power_throttling(getpid())

@testset "Aggregation advice" begin
    mktempdir() do folder
        function scenario(name, contents)
            file = joinpath(folder, name * ".cmf")
            write(file, contents)
            return file
        end
        function proposal(paths; options...)
            aggregation_advice(db, paths; target_regions=2, target_sectors=2, options...)
        end
        function read_mapping(name, advice)
            @test advice.safe && isascii(advice.map)
            file = joinpath(folder, name * ".agg")
            write(file, advice.map)
            return GTAPAggregate.read_agg_file(file)
        end
        pop = scenario("pop", "Shock pop(\"ssa\") = 2;")
        before = readdir(folder)
        a = proposal([pop])
        @test readdir(folder) == before
        @test (a.regions, a.sectors) == (2, 2)
        @test a == proposal(pop)
        @test occursin("value added", a.message)
        m = read_mapping("population", a)
        @test m.region_map["ssa"] == "SSA"
        @test m.region_map["eu"] == m.region_map["row"] != m.region_map["ssa"]
        @test m.sector_map["svces"] == "Svces"
        @test m.sector_map["mnfcs"] == m.sector_map["food"] != m.sector_map["svces"]
        @test all(lowercase(code) == old for (old, code) in m.endowment_map)
        @test length(m.endowments) == 5
        out = joinpath(folder, "aggregated")
        result = GTAPAggregate.aggregate_database(db, m, out; log=devnull)
        @test (result.regions, result.sectors, result.endowments) == (2, 2, 5)
        @test result.margins == ["Svces"]
        @test read(pop, String) == "Shock pop(\"ssa\") = 2;"

        scope = scenario("scope", "Shock pop(\"EU\") = 0; Shock pop(\"EU\") = 0;")
        saved = read(scope)
        b = read_mapping("scope", proposal([scope]; preserve_zero=true))
        @test b.region_map["eu"] == "EU"
        @test read(scope) == saved
        @test !proposal(scope).safe                 # duplicate in an actual scenario
        zero = scenario("zero", "Shock pop(\"EU\") = 0;")
        @test proposal([pop, zero]).regions == 2
        @test occursin("zero padding", proposal([pop, zero]).message)
        @test proposal([pop, zero]; preserve_zero=true).regions == 3
        swapped = scenario("swap", "Swap qe(\"UnskLab\",\"EU\") = pefactreal(\"UnskLab\",\"EU\");")
        @test proposal([pop, swapped]).regions == 3
        @test proposal([pop, scenario("endw", "Shock qe(\"SkLab\",\"ROW\") = 1;")]).regions == 3
        selected = scenario("subtotal", "Subtotal tms(\"Food\",REG,REG) = food;")
        @test !proposal([pop, selected]).safe
        activity = scenario("activity", "Shock aoall(\"Food\",\"SSA\") = 0.5;")
        @test proposal(activity).sectors == 3
        impossible = proposal(joinpath(db, "tmsfse.cmf"))
        @test !impossible.safe && isempty(impossible.map)
        @test !proposal(scenario("missing", "Shock pop(\"XXX\") = 1;")).safe
        @test !proposal(scenario("unknown", "Shock unknown(\"EU\") = 1;")).safe
        @test !proposal(scenario("wrong", "Shock tms(\"EU\",\"SSA\",\"ROW\") = 10;")).safe
        @test !proposal(scenario("malformed", "Shock pop(\"EU\") = uniform 2;")).safe
        @test_throws ArgumentError aggregation_advice(db, [pop]; target_sectors=0)
    end
end

@testset "Economic selection and label collisions" begin
    codes = ["OtherReg", "A", "B", "C", "D"]
    protected = Set(["a"])
    va = [0.0, 0.0, 9.0, 1.0, 1.0]
    trade = [0.0, 0.0, 0.0, 10.0, 0.0]
    first = advice_partition(codes, protected, 3, "OtherReg", (va, trade))
    @test first.ranked == ["C"]
    @test first.mapping == ["OtherReg1", "A", "OtherReg1", "C", "OtherReg1"]
    second = advice_partition(codes, protected, 3, "OtherReg", (va, zeros(5)))
    @test second.ranked == ["B"]
    third = advice_partition(codes, protected, 3, "OtherReg", (zeros(5), zeros(5)))
    @test third.ranked == ["OtherReg"]
    @test length(unique(lowercase.(third.targets))) == 3
end
