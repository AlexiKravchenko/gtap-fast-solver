# julia --startup-file=no tests/low_memory.jl
# Exercise the launcher in isolation. No solver worker or factorisation.
module LowMemoryTests
using Test
const HERE=normpath(joinpath(@__DIR__,".."))
for name in ("launcher_common","scripts/gtap_shock_rules","setup","planning",
        "calibration","run_estimate","low_memory")
    include(joinpath(HERE,name*".jl"))
end

@testset "Memory choice and fallback" begin
    mktempdir() do folder
        factor=mkpath(joinpath(folder,"factor"))
        write(joinpath(factor,"handle.pds"),zeros(UInt8,1024))
        args=(memory_mode="auto",stage_mode="auto",calibrate="auto",guard_gb=3.0,heap_hint="18G",
            out=joinpath(folder,"runs"),kept_code=joinpath(folder,"kept_code"))
        ample=(ram=45.0,commit=50.0,disk=60.0)
        tight=(ram=28.0,commit=50.0,disk=60.0)
        plan=(ram_gib=32.0,commit_gib=43.0,details=["unknowns"=>558424])
        check(a=args,p=plan; available=tight,eligible=true,ready=false,options=Dict()) =
            memory_choice(a,options,p;eligible,ready,factor,available)
        forced=merge(args,(memory_mode="reduced",))
        @test standard_fits(plan,3.;available=ample)
        @test !standard_fits(plan,3.;available=tight)
        @test !check(;available=ample).reduced
        @test check(;available=merge(ample,(commit=45.,))).reduced
        @test !check(;available=merge(ample,(commit=46.,))).reduced
        @test !check(;eligible=false).reduced
        @test_throws ErrorException check(forced;eligible=false)
        @test !check(merge(args,(memory_mode="standard",))).reduced
        @test !check(args,merge(plan,(details=["unknowns"=>716],))).reduced
        @test check(forced,merge(plan,(details=["unknowns"=>716],));available=ample).reduced
        for manual in ((stage_mode="batched",),(calibrate="now",))
            @test !check(merge(args,manual)).reduced
            @test_throws ErrorException check(merge(forced,manual))
        end
        choice=check()
        @test choice.reduced && choice.cold
        @test choice.args.stage_mode=="sequential" && choice.args.calibrate=="off"
        @test choice.args.heap_hint=="8G"
        @test check(;options=Dict("heap-hint"=>["18G"])).args.heap_hint=="18G"
        @test !check(;ready=true).cold
        warm = check(;ready=true)
        @test may_overlap_reduced(args,warm,false,plan)
        @test !may_overlap_reduced(args,warm,true,plan)
        @test !may_overlap_reduced(args,choice,false,plan)
        @test !may_overlap_reduced(forced,warm,false,plan)
        @test !may_overlap_reduced(merge(args,(stage_mode="sequential",)),warm,false,plan)
        @test !may_overlap_reduced(args,warm,false,merge(plan,(details=["unknowns"=>49999],)))
        batched = merge(forced,(stage_mode="batched",))
        pipe = check(batched;ready=true)
        @test pipe.reduced && !pipe.cold && pipe.args.stage_mode=="batched"
        @test pipe.args.heap_hint=="12G" && pipe.args.calibrate=="off"
        @test check(batched;ready=true,options=Dict("heap-hint"=>["18G"])).args.heap_hint=="18G"
        @test !check(merge(args,(stage_mode="batched",));ready=true).reduced
        @test choice.args.reduced_plan.reserve >= 1.1*1024/2^30
        @test check(;ready=true).args.reduced_plan.reserve==0
        @test readdir(folder)==["factor"]
    end
end

@testset "Cold build, warm restore and cumulative space" begin
    mktempdir() do tmp
        db=joinpath(HERE,"example_3x3")
        factor=mkpath(joinpath(tmp,"factor"))
        write(joinpath(factor,"handle.pds"),"fixture")
        write(joinpath(tmp,"factor_check.toml"),
            "unknowns=558424\nmatrix_nonzeros=51838535\nfactor_memory_kb=15412937\n")
        args=(db=db,standard=tmp,closure=nothing,memory_mode="reduced",guard_gb=3.,heap_hint="8G",
            stage_mode="sequential",calibrate="auto",scenarios=fill(joinpath(db,"tmsfse.cmf"),2),
            shock_paths=fill("geometric",2),base_cmf=joinpath(db,"scope_3x3.cmf"),scope=nothing,
            setting="accurate",welfare="off",subtotals="on",integrated_reports="off",acceleration="off",
            kept_directions="on",factor_precision="single",extra_sweeps=3,refine_limit=0.005,
            from_files=true,behaviour_check="on",out=tmp,kept_code=joinpath(tmp,"kept_code"))
        estimate(a;speed=1.0)=run_estimate(a,factor,"test",["x","x"],["route"=>"specialized_sequential"];speed)
        normal=estimate(args)
        selected(ready)=memory_choice(args,Dict("heap-hint"=>["8G"]),normal;eligible=true,ready,factor).args
        first_run=estimate(selected(false))
        saved=estimate(selected(true))
        batched(a)=run_estimate(merge(a,(stage_mode="batched",)),factor,"test",["x","x"],
            ["route"=>"specialized_batched"];speed=1.0)
        @test_throws ErrorException batched(selected(false))
        parallel=batched(selected(true))
        @test parallel.ram_gib>saved.ram_gib && parallel.commit_gib>saved.commit_gib
        @test parallel.ids != saved.ids && parallel.factor_setup==0
        @test Dict(parallel.details)["route"]=="specialized_batched"
        @test !standard_fits(parallel,3.;available=(ram=saved.ram_gib,commit=100.))
        @test !standard_fits(parallel,3.;available=(ram=100.,commit=saved.commit_gib+3.))
        @test 300 < first_run.factor_setup < 360
        @test first_run.seconds ≈ saved.seconds + first_run.factor_setup
        @test estimate(selected(false);speed=2.).factor_setup ≈ 2first_run.factor_setup
        @test first_run.disk_gib ≈ saved.disk_gib + selected(false).reduced_plan.reserve
        @test saved.disk_gib == normal.disk_gib
        @test first_run.ids == saved.ids != normal.ids
        @test 24.16 < first_run.ram_gib < normal.ram_gib
        @test 27.23 < first_run.commit_gib < saved.commit_gib
        @test saved.commit_gib >= 38
        @test !isempty(plan_warnings(saved,(ram=16.,commit=60.,disk=60.),Inf,3.))
        @test Dict(first_run.details)["memory_mode"]=="reduced"
        @test Dict(saved.details)["reduced_factor_cache_ready"]
        @test saved.factor_setup==0
        record_times(first_run,[90.,90.],500.)
        @test !ispath(args.kept_code)
    end
end
end
