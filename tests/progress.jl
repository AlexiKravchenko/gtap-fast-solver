# julia tests/progress.jl [path/to/solve.log ...]   Uses no solver process.
module ProgressTest
using Test
include(joinpath(@__DIR__,"..","progress.jl"))

trial(;costs=[12.0,24.0], sweeps=[3,6], setup=4.0, kind=:solve, io=IOBuffer(), tty=false) =
    progress_state("",costs,sweeps,setup,kind,io,tty)
feed(p,s,t) = progress_event!(p,s,Float64(t))

@testset "Meter and worker milestones" begin
    @test progress_time(65.9) == "01:05"
    @test progress_time(3601.9) == "1:00:01"
    @test progress_time(NaN) == progress_time(nothing) == "--:--"
    @test start_progress("", [1.0], [1], 0; io=IOContext(IOBuffer())) === nothing
    @test start_progress("", [1.0], [1], 0; mode="off") === nothing
    @test_throws ErrorException start_progress("", [1.0], [1], 0; mode="bad")
    @test finish_progress(nothing,false) === nothing
    p = trial()
    @test progress_estimate(p,0.0) == (0,40.0)
    @test progress_estimate(p,1.0) == (2,39.0)
    feed(p,"batch scenario=1 label=any name started",2)
    @test p.stage == "Loading model"
    feed(p,"pass=1 interval=1 steps=3 eval=-2 lambda=0.01",4)
    @test p.stage == "Predictor"
    for i in (3,2,1)
        feed(p,"pass=$i interval=1 steps=3 eval=$i lambda=0.2",5)
        feed(p,"pass=$i residual=0.1 solve=1s",6)
    end
    @test p.done == 0 && p.stage == "Sweep"
    feed(p,"gauss interval=1 iteration=1 max_scaled_stage_residual=0.01",12)
    feed(p,"gauss interval=1 iteration=1 max_scaled_stage_residual=0.01",12)
    @test p.done == 1
    fraction, eta = progress_estimate(p,12.0)
    @test fraction == 20
    @test 32 < eta < 64     # first sweep twice as slow as expected
    @test progress_estimate(p,13.0)[2] == eta-1
    line = progress_frame(p,13.0,79)
    @test occursin("Scenario 1/2",line) && occursin("Sweep 2/3",line)
    @test occursin("elapsed",line) && occursin("left",line)
    @test all(w -> length(progress_frame(p,13.0,w)) <= w,1:128)
    feed(p,"gauss interval=1: stage residual 1 after sweep 2 is above 0.1; one more sweep (at most 3)",14)
    feed(p,"gauss interval=1 iteration=2 max_scaled_stage_residual=0.1",14)
    @test p.extra == 1 && occursin("Refining 3/4",progress_frame(p,14.0,79))
    feed(p,"accepted gauss interval=1 lambda=0.75 max_scaled_stage_residual=0.01",15)
    @test p.fraction == 0.75
    feed(p,"batch scenario=1 label=any name completed seconds=8.21 output=dir",16)
    @test p.fraction == 1.0
    feed(p,"batch scenario=2 label=other started",17)
    @test p.scenario == 2 && p.done == p.extra == 0 && p.fraction == 0.0
    @test progress_estimate(p,17.0)[1] == 40
    feed(p,"batch scenario=999 label=invalid started",17)
    feed(p,"batch scenario=0 label=invalid completed seconds=2",17)
    @test p.scenario == 2
    feed(p,"needs refinement gauss interval=1 lambda=1.0 residual=1",22)
    @test p.stage == "Writing results"
    feed(p,"batch scenario=2 label=other completed seconds=1.2 output=dir",23)
    @test occursin("99%",progress_frame(p,23.0,100))
    @test !occursin("100%",progress_frame(p,24.0,100;success=false))
    @test occursin("100%",progress_frame(p,24.0,100;success=true))
end

@testset "Unknown times, preparation and sparse reports" begin
    p = trial(costs=[NaN],sweeps=[4],setup=0)
    @test isnan(progress_estimate(p,0.0)[2])
    feed(p,"pass=1 interval=1 steps=3 eval=1",1)
    feed(p,"gauss interval=1 iteration=1",3)
    @test progress_estimate(p,3.0) == (25,6.0)
    p = trial(costs=[NaN],sweeps=[0],kind=:assemble)
    @test occursin("--%",progress_frame(p,0.0,79))
    for (line,expected) in (("assembled: 716 equations","Matrix ready"),
        ("factorising in single precision","Analysing matrix"),
        ("pardiso_analysis 4.2 threads=8","Factorising"),
        ("pardiso_numeric_factor 18.0","Saving factor"),
        ("factor stored; check solve: relative residual 1e-11","Factor checked"))
        feed(p,line,10.0)
        @test p.stage == expected
    end
    p = trial(costs=[10.0],sweeps=[0],kind=:setup,tty=true)
    @test progress_estimate(p,3.0) == (30,7.0)
    @test occursin("95%",progress_frame(p,30.0,79))
    progress_tick!(p)
    finish_progress(p,true)
    finish_progress(p,true)
    text = String(take!(p.io))
    @test count(==('\r'),text)==2 && count(==('\n'),text)==1
    p = trial(costs=[10.0],sweeps=[0],kind=:setup)
    for _ in 1:10
        progress_tick!(p)
    end
    finish_progress(p,false)
    text = String(take!(p.io))
    @test count(==('\n'),text)==2 && !occursin('\r',text)
    @test occursin("Stopped",text) && !occursin("100%",text)
end

@testset "Incremental log reads" begin
    mktempdir() do dir
        path = joinpath(dir,"worker.log")
        write(path,"gauss interval=1 iteration=1\n")  # earlier child
        p = trial()
        p.path = path
        p.offset = filesize(path)
        append_log(bytes) = open(log -> write(log,bytes),path,"a")
        append_log(UInt8[0xe2,0x82])
        progress_read!(p,0.0)
        append_log(UInt8[0xac,0x0a])
        append_log("batch scenario=1 label=label started\r\ngauss interval=1 iter")
        progress_read!(p,1.0)
        @test p.stage == "Loading model" && p.done == 0
        append_log("ation=1 max_scaled_stage_residual=1.1\r")
        progress_read!(p,2.0)
        @test p.done == 0
        append_log("\n" * repeat("x",70000) * "\ngauss interval=1 iteration=2\n")
        progress_read!(p,3.0)
        progress_read!(p,3.1)
        @test p.done == 2 && p.offset == filesize(path) && isempty(p.partial)
        write(path,"gauss interval=1 iteration=3")
        progress_read!(p,4.0;final=true)
        @test p.done == 3
        io = IOBuffer()
        meter = start_progress(path,[12.0],[3],0.0;mode="on",io)
        try
            append_log("\ngauss interval=1 iteration=1\n")
            @test timedwait(() -> meter.done==1,5) == :ok
        finally
            finish_progress(meter,true)
        end
        @test !isopen(meter.timer)
        @test occursin("100%",String(take!(io)))
    end
end

for path in ARGS
    @testset "Archived worker log $(basename(path))" begin
        lines = readlines(path)
        count_scenarios = count(line -> occursin(r"^batch scenario=\d+ label=.* started$",line),lines)
        @test count_scenarios > 0
        p = trial(costs=ones(count_scenarios),sweeps=fill(12,count_scenarios))
        done = 0
        total = 0
        monotone = true
        for (i,line) in enumerate(lines)
            before = p.percent
            feed(p,line,Float64(i))
            progress_frame(p,Float64(i),79)
            monotone &= before <= p.percent < 100
            if occursin(r"^gauss interval=\d+ iteration=\d+",line)
                done += 1
                total += 1
            elseif occursin(r"^batch scenario=\d+ label=.* completed seconds=",line)
                @test p.done == done && p.fraction == 1.0
                done = 0
            end
        end
        @test total > 0 && monotone && p.percent == 99
        @test p.scenario == count_scenarios && done == 0
        println("Replayed $count_scenarios scenario(s) and $total sweeps.")
    end
end
end
