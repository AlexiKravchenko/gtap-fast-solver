# julia --startup-file=no tests/cleanup_runs.jl
# Integration checks with the public 3 x 3 example. Each invocation owns its temporary run tree.
module CleanupRuns
using Test, TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
const EXAMPLE = joinpath(ROOT, "example_3x3")
const SCOPE = joinpath(EXAMPLE, "scope_3x3.cmf")
const FOOD = joinpath(EXAMPLE, "tmsfse.cmf")
const UNION = joinpath(EXAMPLE, "unieussa.cmf")

module Launcher
include(joinpath(@__DIR__, "..", "launcher_common.jl"))
end

function launch_script(folder, script, args...)
    log = joinpath(folder, "test_output.txt")
    command = String[Launcher.julia_program(), "--startup-file=no", joinpath(ROOT, script), args...]
    code = open(io -> Launcher.run_child(command,io), log, "w")
    output = read(log, String)
    code == 0 || error("$script exited with $code\n" * last(output, 2400))
    return output
end

function removed(output)
    lines = filter(startswith("{"), split(output, '\n'))
    isempty(lines) && error("Missing closing record\n" * last(output, 1200))
    field = match(r"\"cleanup\"\s*:\s*\{.*?\"bytes_removed\"\s*:\s*(\d+)", last(lines))
    field === nothing && error("Missing cleanup count\n" * last(output, 1200))
    return parse(Int, field[1])
end

function check_outputs(folder; first=true)
    @test isfile(joinpath(folder, "configuration.json"))
    @test isfile(joinpath(folder, basename(folder) * ".cmf"))
    if first
        @test isfile(joinpath(folder, "solve.log"))
        @test isfile(joinpath(folder, "cases.csv"))
    end
    for file in ("summary.csv", "julia_integrated_solution.csv", "julia_gauss_updated.har",
                 "collocation_accuracy.csv", "nonlinear_passes.csv")
        @test filesize(joinpath(folder,"results",file)) > 0
    end
end

function test_runs(folder)
    work = joinpath(folder, "work")
    settings = joinpath(folder, "paths.toml")
    open(io -> TOML.print(io,Dict("database"=>EXAMPLE, "work"=>work)),settings,"w")
    root(name) = joinpath(work,"runs",name)
    stage(name) = joinpath(root(name),"work","stage.har")
    result(name,file) = joinpath(root(name),"results",file)
    launch(args...) = launch_script(folder,"run_fast.jl","--paths",settings,"--scope",SCOPE,
        "--progress","off","--accept-long-run",args...)
    single(name,args...) = launch("--name",name,"--scenario",FOOD,args...)
    launch_script(folder,"prepare.jl","standard","--paths",settings,"--scope",SCOPE,
        "--progress","off","--accept-long-run")
    marker = joinpath(work,"prepared","standard","matrix","artifact.complete")
    identity = read(marker)
    @test !isempty(identity)

    @testset "Keep work or discard only the new scratch file" begin
        kept = single("keep","--keep-work")
        @test removed(kept) == 0
        @test filesize(stage("keep")) > 0
        check_outputs(root("keep"))
        clean = single("clean")
        @test !ispath(stage("clean"))
        @test removed(clean) >= filesize(stage("keep"))
        check_outputs(root("clean"))
        compared = launch_script(folder,"compare_runs.jl",root("clean"),root("keep"),"--tolerance","exact")
        @test occursin("no result outside the exact tolerance",compared)
        @test occursin("(716 compared)",compared)
        @test read(result("clean","julia_gauss_updated.har")) ==
              read(result("keep","julia_gauss_updated.har"))
    end

    @testset "Every scenario in an accepted batch" begin
        batch = launch("--name","one","two","--scenario",FOOD,UNION)
        @test removed(batch) >= 2*filesize(stage("keep"))
        @test !ispath(stage("one")) && !ispath(stage("two"))
        check_outputs(root("one"))
        check_outputs(root("two");first=false)
        @test filesize(result("two","subtotals.csv")) > 0
        @test length(readlines(joinpath(root("one"),"cases.csv"))) == 3
    end

    @testset "Welfare reports remain available" begin
        output = single("decomposition","--welfare","on")
        @test removed(output) > 0
        for file in ("welfare.har","volume.har","welfare_by_region.csv","welfare_checks.csv")
            @test filesize(result("decomposition",file)) > 0
        end
    end

    @testset "A rerun leaves earlier and unrelated files untouched" begin
        # Simulate scratch left by an interrupted run. Its content must survive the
        # entire new invocation, including the initial write by the worker.
        directory = joinpath(root("keep"),"work")
        archive = mkpath(joinpath(directory,"archive"))
        files = [stage("keep"),joinpath(directory,"my_draft.txt"),joinpath(archive,"stage.har"),
                 joinpath(root("keep"),"my_chart.txt"), result("keep","my_notes.txt")]
        for (i,path) in enumerate(files)
            write(path,"preserve these bytes $i\n")
        end
        before = Dict(path=>read(path) for path in files)
        rerun = single("keep")
        @test removed(rerun) > 0
        @test all(isfile(path) && read(path)==bytes for (path,bytes) in before)
        manifest = readlines(joinpath(root("keep"),"cases.csv"))
        fields = Launcher.csv_fields(manifest[1])
        actual = Launcher.csv_fields(manifest[2])[findfirst(==("work_dir"),fields)]
        @test normpath(abspath(actual)) != normpath(abspath(directory))
        @test !ispath(joinpath(actual,"stage.har"))
        check_outputs(root("keep"))
    end

    @testset "An unsettled run keeps its scratch even with exit code zero" begin
        output = single("unsettled","--refine-limit","1e-16","--extra-sweeps","0")
        @test occursin("needs refinement: run unsettled",output)
        @test removed(output) == 0
        @test filesize(stage("unsettled")) > 0
        check_outputs(root("unsettled"))
    end
    @testset "A previous result survives repeated unsettled replacements" begin
        backup = joinpath(root("clean"), "replaced_run")
        file = "julia_integrated_solution.csv"
        accepted = read(result("clean",file))
        for _ in 1:2
            attempt = launch("--name","clean","--scenario",UNION,"--refine-limit","1e-16",
                "--extra-sweeps","0","--subtotals","off")
            @test occursin("needs refinement: run clean",attempt)
            @test removed(attempt) == 0
            @test read(joinpath(backup, "results", file)) == accepted
            @test read(result("clean", file)) != accepted
            @test filesize(stage("clean")) > 0
            # the attempt before this one waited beside the backup while this one ran, and has gone
            @test !ispath(joinpath(root("clean"), "replaced_attempt"))
        end
        kept = single("clean", "--keep-work")
        @test removed(kept) == 0
        @test !ispath(backup)
        @test !ispath(joinpath(root("clean"), "replaced_attempt"))
        @test read(result("clean",file)) == accepted
        @test filesize(stage("clean")) > 0
    end
    @test read(marker) == identity
end

Launcher.lift_power_throttling(getpid())
@testset "Launcher scratch cleanup" begin
    mktempdir(test_runs)
end
end
