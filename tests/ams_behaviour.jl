# julia --startup-file=no tests/ams_behaviour.jl
# The public 3 x 3 example only. The merged CMF includes mixed case, another shock and zero scope padding.
using Test
const REPO = normpath(joinpath(@__DIR__, ".."))
include(joinpath(REPO, "launcher_common.jl"))
const CHECK = GTAPBehaviourCheck
const EXAMPLE = joinpath(REPO, "example_3x3")
const SOLVER = joinpath(Sys.BINDIR, Base.julia_exename())

function read_summary(results)
    header, values = readlines(joinpath(results, "summary.csv"))
    return Dict(zip(csv_fields(header), csv_fields(values)))
end

function imports(results, cmf; names=Set{String}(), info=read_summary(results))
    applied = (file=cmf, command=GTAPCommandFile, summary=() -> info)
    model = joinpath(REPO, "model")
    groups = CHECK.check(results, EXAMPLE, joinpath(model, "gtapv7.tab"), joinpath(model, "gtapv7.sti"),
        names; run=applied)
    return filter(g -> startswith(g.name, "imports by source"), groups)
end

@testset "Effective quantities and prices under bilateral import technology shocks" begin
    mktempdir(mkpath(joinpath(REPO, ".work")); prefix="ams_") do scratch
        paths = joinpath(scratch, "paths.toml")
        scope = joinpath(scratch, "scope.cmf")
        shocks = joinpath(scratch, "ams.cmf")
        write(paths, "database = '$EXAMPLE'\nwork = 'study'\n")
        write(scope, read(joinpath(EXAMPLE, "scope_3x3.cmf"), String), """
            \nShock ams("Food","SSA","EU") = 1;
            Shock ams("Mnfcs","ROW","EU") = 1;
            Shock ams("Svces","ROW","SSA") = 1;
            """)
        write(shocks, """
            Shock ams("Food","SSA","EU") = -1.3246823465801572;
            Shock AMS("mNfcs","row","EU") = 5.0;
            Shock tms("Food","SSA","EU") = -1;
            """)
        prepare = joinpath(REPO, "prepare.jl")
        runner = joinpath(REPO, "run_fast.jl")
        run(`$SOLVER --startup-file=no $prepare standard --paths $paths --scope $scope`)
        for path in ("geometric", "level")
            run(`$SOLVER --startup-file=no $runner --name $path --paths $paths --scope $scope --scenario $shocks --shock-path $path`)
            root = joinpath(scratch, "study", "runs", path)
            results = joinpath(root, "results")
            cmf = joinpath(root, path * ".cmf")
            # Test the solver process and the independent launcher code path. The latter has no manifest hint.
            summary = readlines(joinpath(results, "behaviour_check_summary.txt"))
            @test summary[3:5] == ["0", "10", "10"]
            rows = imports(results, cmf)
            @test length(rows) == 2
            @test all(g -> g.cells > 0 && g.above == 0 && isempty(g.note), rows)
            @test all(g -> occursin(g.name, read(joinpath(results, "behaviour_check.csv"), String)), rows)
            # If the assumed shock is wrong, both sides of the CES check must notice.
            wrong = joinpath(scratch, "wrong.cmf")
            write(wrong, replace(read(cmf, String), "-1.3246823465801572" => "-10"))
            @test all(g -> g.above > 0, imports(results, wrong))
            info = read_summary(results)
            for change in (("continuation_complete" => "false"), ("final_lambda" => "0.875"), ("shock_path" => "unknown"))
                skipped = imports(results, cmf; info=merge(info, Dict(change)))
                @test all(g -> g.cells == 0 && occursin("full ams", g.note), skipped)
            end
            swapped = joinpath(scratch, "swapped.cmf")
            write(swapped, read(cmf, String), "\nSwap ams(\"Food\",\"EU\",\"SSA\") = qxs(\"Food\",\"EU\",\"SSA\");\n")
            @test all(g -> g.cells == 0 && occursin("closure", g.note), imports(results, swapped))
            base = joinpath(REPO, "model", "standard.cmf")
            @test all(g -> g.cells == 0 && occursin("lacks", g.note), imports(results, base; names=Set(["ams"])))
        end
        _, reason = CHECK.import_efficiency(String[], String[], Set(["ams"]), nothing)
        @test occursin("unavailable", reason)
    end
end
