# julia --startup-file=no tests/reduced_runs.jl
# End-to-end checks of both workers on the public 3 x 3 example.
module ReducedRuns
using Test, TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
const EXAMPLE = joinpath(ROOT, "example_3x3")
const SCOPE = joinpath(EXAMPLE, "scope_3x3.cmf")
const FOOD = joinpath(EXAMPLE, "tmsfse.cmf")

module Launcher
include(joinpath(@__DIR__, "..", "launcher_common.jl"))
end

function launch_script(folder, script, args...)
    log = joinpath(folder, "test_output.txt")
    command = String[Launcher.julia_program(), "--startup-file=no", joinpath(ROOT, script), args...]
    code = open(io -> Launcher.run_child(command, io), log, "w")
    output = read(log, String)
    code == 0 || error("$script exited with $code\n" * last(output, 2400))
    return output
end

function record(output)
    lines = filter(startswith("{"), split(output, '\n'))
    isempty(lines) && error("Missing closing record\n" * last(output, 1200))
    return last(lines)
end

field(text, key, value) = occursin(Launcher.json(key) * ": " * Launcher.json(value), text)

function test_runs(folder)
    work = joinpath(folder, "work")
    settings = joinpath(folder, "paths.toml")
    open(io -> TOML.print(io, Dict("database"=>EXAMPLE, "work"=>work)), settings, "w")
    root(name) = joinpath(work, "runs", name)
    common = ("--paths", settings, "--scope", SCOPE, "--progress", "off", "--accept-long-run")
    launch(name, args...) = launch_script(folder, "run_fast.jl", common...,
        "--name", name, "--scenario", FOOD, args...)
    reduced(name, args...) = launch(name, "--memory-mode", "reduced", args...)
    function compare(name)
        output = launch_script(folder, "compare_runs.jl", root(name), root("ordinary"), "--tolerance", "exact")
        @test occursin("no result outside the exact tolerance", output)
        @test occursin("(716 compared)", output)
    end

    @testset "Unprepared estimates never quote the ordinary plan as reduced" begin
        msg = try
            reduced("missing", "--estimate-only")
            ""
        catch err
            sprint(showerror,err)
        end
        @test occursin("needs a prepared standard row factor",msg)
        @test !ispath(joinpath(work,"reduced_factors"))
    end
    launch_script(folder, "prepare.jl", "standard", common..., "--factor-form", "rows",
        "--factor-precision", "single")
    standard = joinpath(work, "prepared", "standard")
    stock = Launcher.factor_folder(standard, "single"; form="rows")
    cache = joinpath(work, "reduced_factors")
    files = [joinpath(stock, f) for f in ("handle.pds", "checkpoint.complete", "checkpoint_metadata.jls")]
    push!(files, joinpath(standard, "matrix", "artifact.complete"))
    originals = Dict(f=>read(f) for f in files)
    unchanged() = all(isfile(f) && read(f) == bytes for (f,bytes) in originals)

    @testset "Planning a reduced solve does not create a factor" begin
        estimate = record(reduced("estimate", "--estimate-only"))
        @test field(estimate, "estimate_only", true)
        @test field(estimate, "memory_mode", "reduced")
        @test field(estimate, "reduced_factor_cache_ready", false)
        @test !ispath(root("estimate"))
        @test !ispath(cache)
        dry = record(reduced("dry", "--dry-run"))
        @test field(dry, "dry_run", true)
        @test field(dry, "memory_mode", "reduced")
        @test isfile(joinpath(root("dry"), "configuration.json"))
        @test !ispath(joinpath(root("dry"), "solve.log"))
        @test !ispath(cache)
        @test unchanged()
    end

    @testset "Automatic mode uses the ordinary factor on the public example" begin
        ordinary = record(launch("ordinary"))
        @test field(ordinary, "memory_mode", "standard")
        @test field(ordinary, "memory_reason", "small system")
        @test field(ordinary, "needs_refinement", false)
        @test !occursin("standard_fallback", ordinary)
        @test !ispath(cache)
    end

    fresh = record(reduced("fresh"))
    target = only(readdir(cache; join=true))
    handle = joinpath(target, "handle.pds")
    @testset "Build once and reuse the verified factor" begin
        @test field(fresh, "reduced_factor", target)
        @test field(fresh, "reduced_cache", "built")
        @test field(fresh, "reduced_factor_cache_ready", false)
        @test isfile(joinpath(target, "reduced.verified"))
        @test occursin("reduced factor build", read(joinpath(root("fresh"), "solve.log"), String))
        compare("fresh")
        before = read(handle)
        reused = record(reduced("reload"))
        @test field(reused, "reduced_factor", target)
        @test field(reused, "reduced_cache", "reused")
        @test field(reused, "reduced_factor_cache_ready", true)
        @test occursin("reduced factor reload", read(joinpath(root("reload"), "solve.log"), String))
        @test read(handle) == before
        @test unchanged()
        compare("reload")
    end

    @testset "Reject same-size corruption and report the standard retry" begin
        # Never edit a linked file or follow an unexpected directory outside this test tree.
        isfile(handle) && !islink(handle) && stat(handle).nlink == 1 &&
            realpath(handle) == joinpath(realpath(folder), "work", "reduced_factors", basename(target), "handle.pds") ||
            error("Expected a private test checkpoint")
        note = joinpath(target, "user_notes.txt")
        write(note, "keep these bytes\n")
        damaged = read(handle)
        damaged[1] ⊻= 0x01
        open(io -> write(io, damaged[1]), handle, "r+")
        @test read(handle) == damaged
        output = reduced("fallback")
        retry = record(output)
        @test occursin("Checking the standard fallback", output)
        @test field(retry, "memory_mode", "standard")
        @test field(retry, "needs_refinement", false)
        saved = only(filter(path -> startswith(basename(path), "reduced_attempt_"),
            readdir(joinpath(root("fallback"), "work"); join=true)))
        @test field(retry, "standard_fallback", saved)
        @test field(read(joinpath(root("fallback"), "configuration.json"), String), "standard_fallback", saved)
        @test field(read(joinpath(saved, "attempt.json"), String), "reduced_cache", "rejected")
        @test occursin("Reduced checkpoint integrity check failed", read(joinpath(saved, "solve.log"), String))
        @test read(handle) == damaged
        @test read(note, String) == "keep these bytes\n"
        @test unchanged()
        compare("fallback")
    end
end

# A run that ended and needs refinement would need it with the standard factor too. It kept the reduced
# factor from being stored and was solved a second time; where the standard factor did not fit, the call
# ended without a closing record.
function test_unsettled(folder)
    work = joinpath(folder, "work")
    settings = joinpath(folder, "paths.toml")
    open(io -> TOML.print(io, Dict("database"=>EXAMPLE, "work"=>work)), settings, "w")
    common = ("--paths", settings, "--scope", SCOPE, "--progress", "off", "--accept-long-run")
    launch_script(folder, "prepare.jl", "standard", common..., "--factor-form", "rows",
        "--factor-precision", "single")
    unsettled(name) = launch_script(folder, "run_fast.jl", common..., "--name", name, "--scenario", FOOD,
        "--memory-mode", "reduced", "--refine-limit", "1e-16", "--extra-sweeps", "0")
    @testset "A run that needs refinement keeps its factor and is solved once" begin
        for (name, outcome) in (("first", "built"), ("second", "reused"))
            output = unsettled(name)
            closing = record(output)
            @test occursin("needs refinement: run $name", output)
            @test !occursin("Checking the standard fallback", output)
            @test field(closing, "memory_mode", "reduced")
            @test field(closing, "needs_refinement", true)
            @test field(closing, "passed_checks", false)
            @test field(closing, "reduced_cache", outcome)
            @test !occursin("standard_fallback", closing)
            @test length(readdir(joinpath(work, "reduced_factors"))) == 1
            @test isempty(filter(startswith("reduced_attempt_"), readdir(joinpath(work, "runs", name, "work"))))
        end
    end
end

Launcher.lift_power_throttling(getpid())
include(joinpath(ROOT,"reduced_cache.jl"))
@testset "Reduced factor launcher" begin
    @testset "Postprocessing error releases only unpublished files" begin
        mktempdir() do folder
            stage = mkpath(joinpath(folder,"building_test","factor"))
            write(joinpath(stage,"handle.pds"),"test")
            note = joinpath(stage,"user.txt")
            write(note,"keep")
            @test_throws ErrorException with_pending_factor() do pending
                pending[] = stage
                error("incomplete report")
            end
            @test !ispath(joinpath(stage,"handle.pds"))
            @test read(note,String) == "keep"
        end
    end
    mktempdir(test_runs)
    mktempdir(test_unsettled)
end
end
