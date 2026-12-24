# julia --startup-file=no tests/cleanup_safety.jl
module CleanupSafety
using Test
pushfirst!(LOAD_PATH, joinpath(@__DIR__, "..", "launcher"))
using GTAPLauncher
popfirst!(LOAD_PATH)
const R = GTAPLauncher.RunFast

function fixture(root)
    work = R.scenario_work(root, false)
    write(joinpath(root, "configuration.json"), """{"launcher":"run_fast.jl"}""")
    job = R.reserve_scratch(root, work, true)
    write(joinpath(work, "stage.har"), "temp")
    results = mkpath(joinpath(root, "results"))
    write(joinpath(results, "summary.csv"),
        "total_wall_seconds,solution_rows,continuation_complete,stage_refinement_needed,completed_intervals\n" *
        "0.1,1,true,false,4\n")
    write(joinpath(results, "julia_integrated_solution.csv"), "variable,value\nx,1\n")
    write(joinpath(results, "julia_gauss_updated.har"), "done")
    write(joinpath(results, "checkpoint_interval_1.jls"), "resume")
    return job
end

GTAPLauncher.lift_power_throttling(getpid())
@testset "Protect files outside this solve" begin
    mktempdir() do root
        job = fixture(root)
        stage = joinpath(job.dir, "stage.har")
        @test R.scratch_unchanged(root, job, 4)
        @test !R.scratch_unchanged(root, job, 3)
        @test_throws Base.IOError R.reserve_scratch(root, job.dir, false)
        @test read(stage, String) == "temp"
        mark = joinpath(root, "configuration.json")
        contents = read(mark)
        write(mark, """{"launcher":"run_fast.jl","name":"other"}""")
        @test !R.scratch_unchanged(root, job, 4)
        write(mark, contents)
        hardlink(stage, joinpath(root, "copy.har"))
        @test !R.scratch_unchanged(root, job, 4)
        rm(joinpath(root, "copy.har"))
        mv(stage, stage * ".old")
        write(stage, "user")
        @test !R.scratch_unchanged(root, job, 4)
        @test read(stage, String) == "user"
    end
    mktempdir() do root
        write(joinpath(root, "work"), "notes")
        @test_throws ErrorException R.check_work_path(root)
        @test read(joinpath(root, "work"), String) == "notes"
    end
end

@testset "Only a complete, accepted batch releases its stage files" begin
    mktempdir() do db
        write(joinpath(db, "basedata.har"), "data")
        roots = [joinpath(db, name) for name in ("first", "second")]
        jobs = fixture.(roots)
        stages = [joinpath(job.dir, "stage.har") for job in jobs]
        args = (; db, keep_work=false, welfare="off", behaviour_check="on", subtotals="off")
        good = ["above_tolerance"=>0, "groups_checked"=>1, "largest_gap"=>0.001]
        bad = ["above_tolerance"=>1, "groups_checked"=>1, "largest_gap"=>1.0]
        function report(; success=true, accuracy=[true,true], second=good)
            accepted = success && R.accepted_batch(args, roots, [0.1,0.1], accuracy, 4,
                [good,second], [nothing,nothing], [nothing,nothing])
            return Dict(R.cleanup_runs(args, roots, jobs, accepted))
        end
        @test report(success=false)["status"] == "retained"
        @test report(accuracy=[true,false])["status"] == "retained"
        @test report(second=bad)["status"] == "retained"
        updated = joinpath(roots[2], "results", "julia_gauss_updated.har")
        write(updated, "x")
        @test report()["status"] == "retained"
        @test all(isfile, stages)
        write(updated, "done")
        note = joinpath(jobs[1].dir, "trajectory_lane_01", "notes.txt")
        write(note, "notes")
        result = report()
        @test result["status"] == "cleaned"
        @test result["bytes_removed"] == 8
        @test result["directories_removed"] == 5
        @test !any(ispath, stages)
        @test read(note, String) == "notes"
        @test all(read(joinpath(r,"results","checkpoint_interval_1.jls"),String) == "resume" for r in roots)
    end
end
end
