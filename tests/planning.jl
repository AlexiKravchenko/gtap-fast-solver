# julia --startup-file=no tests/planning.jl
# The compiled launcher and its plain counterpart share these functions.
using Test, TOML
pushfirst!(LOAD_PATH,joinpath(@__DIR__,"..","launcher"))
using GTAPLauncher
const P=GTAPLauncher.RunFast
const root=normpath(joinpath(@__DIR__,".."))
const db=joinpath(root,"example_3x3")
P.lift_power_throttling(getpid())

@testset "Planning inputs and warning decisions" begin
    @test isempty(GTAPLauncher.WORKLOAD_FAILED)
    opts=P.plan_options(Dict{String,Vector{String}}())
    @test opts.limit==600 && !opts.preview && !opts.accept && opts.mode=="auto"
    for bad in ("-1","0","Inf","NaN","ninety")
        @test_throws ErrorException P.plan_options(Dict("long-minutes"=>[bad]))
    end
    @test_throws ErrorException P.plan_options(Dict("progress"=>["wrong"]))
    @test_throws ErrorException P.plan_options(Dict("suggest-map"=>["existing.txt"]))
    @test 0.8<=P.initial_speed(threads=1)<=5.0
    ample=(ram=32.,commit=48.,disk=80.)
    small=P.preparation_estimate(db;generic=true)
    job=merge(small,(seconds=680.,seconds_low=400.,seconds_high=1050.))
    @test isempty(P.plan_warnings(small,ample,600.,3.))
    @test length(P.plan_warnings(job,(ram=1.,commit=2.,disk=0.),600.,3.))==4
    @test length(P.plan_warnings(small,(ram=32.,commit=Inf,disk=Inf),600.,3.))==1
    mktempdir() do tmp
        file=joinpath(tmp,"pop.cmf")
        write(file,"Shock pop(\"SSA\") = 2;")
        change=joinpath(tmp,"proposal.agg")
        cd(tmp) do
            function decide(input=""; o=opts,console=true,dry=false,p=job)
                out=IOBuffer()
                action,report=P.select_plan(p,o,db,[file],tmp,3.;available=ample,
                    input=IOBuffer(input),io=out,interactive=console,dry)
                return action,Dict(report),String(take!(out))
            end
            @test first(decide("";p=small))==:run
            @test first(decide("";dry=true))==:run
            @test first(decide("p\n";console=false))==:stop
            @test first(decide("";console=false,o=merge(opts,(;accept=true))))==:run
            @test first(decide("P\n"))==:run
            for key in ("","\n","yes\n","x\n")
                @test first(decide(key))==:stop
            end
            @test !ispath(change)
            action,report,msg=decide("a\n")
            @test action==:preview && report["mapping_file"]==change
            @test occursin("aggregate.jl",msg)
            @test Dict(report["aggregation"])["fits_budget"]
            @test isfile(change)
            old=read(change)
            @test_throws Exception P.write_proposed_map(change,"overwriting")
            @test_throws ErrorException P.plan_options(Dict("suggest-map"=>[change]))
            @test old==read(change)
            @test first(decide("";o=merge(opts,(;preview=true))))==:preview
            @test readdir(tmp)==["pop.cmf","proposal.agg"]
        end
    end
end

@testset "Workload and capacity priors" begin
    mktempdir() do tmp
        path=joinpath(tmp,"a.cmf")
        base=joinpath(tmp,"base.cmf")
        write(base,"Shock pop(\"EU\") = 0;")
        write(path,"Shock tms(\"x\",\"a\",\"b\") = 5;\n")
        x=P.plan_shocks(path,"geometric")
        @test x==P.plan_shocks(path,"geometric";base)
        @test x.active==1 && !x.mixed && x.instruments==1
        write(base,"Shock pop(\"EU\") = -10;")
        @test P.plan_shocks(path,"geometric";base).active==2
        wide=merge(x,(active=1500,magnitude=0.7,instruments=2,mixed=true))
        cost(f;route="specialized_batched",mode="accurate",extra...)=
            P.plan_case(558424,51838535.,14.7,f,route,mode;extra...)
        @test 0<cost(x)<cost(wide)
        @test cost(wide;mode="fast")<cost(wide)<cost(wide;mode="reference")
        @test cost(wide;route="specialized_sequential")>cost(wide)
        @test cost(wide;route="generic_batched")>cost(wide)
        @test cost(wide;welfare=true,reports=true)>cost(wide)
        ram(b;extra...)=first(P.plan_capacity(558424,51838535.,14.7,b;extra...))
        @test ram(false)<ram(true)<ram(true;welfare=true)
        @test ram(true;groups=25)>ram(true;groups=1)>ram(true)
        @test P.correction_rank(tmp,nothing)==0
        @test isnothing(P.correction_rank(tmp,tmp))
        for (dir,vector) in (("a",Int32[1,2,0,3]),("b",Int32[0,2,1,3]))
            mkpath(joinpath(tmp,dir,"matrix"))
            write(joinpath(tmp,dir,"matrix","global_to_endogenous.i32"),repeat(vector,17500))
        end
        @test P.correction_rank(joinpath(tmp,"a"),joinpath(tmp,"b"))==17500
    end
end

@testset "Only successful, finite observations train the duration estimate" begin
    mktempdir() do tmp
        id=repeat("a",64)
        plan=(ids=[id,id],folder=tmp)
        path=joinpath(tmp,id*".toml")
        for invalid in (0.,NaN,nothing,-1.,Inf)
            P.record_times(plan,[1.,invalid],20.)
        end
        @test !isfile(path)
        for i in 1:10
            P.record_times(plan,[Float64(i),Float64(i)],2i+5.)
        end
        t=P.timing_row(path,id)
        @test t["solve"]==collect(4.:10.)
        @test t["overhead"]==fill(5.,7)
        @test isnothing(P.timing_row(path,id;now=time()+31*86400))
        @test isnothing(P.timing_row(path,id;now=time()-60))
        @test isnothing(P.timing_row(path,"x"))
        write(path,"unrelated user file")
        P.record_times(plan,[12.,13.],55.)
        @test read(path,String)=="unrelated user file"
    end
end

@testset "Changing kept code folders" begin
    mktempdir() do tmp
        name="GTAPKept_0123456789abcdef"
        file=joinpath(tmp,"log")
        write(file,"generated code: kept package $name loaded in 15.2 s\npass=1\n")
        @test P.reload_seconds(file)≈15.
        id=repeat("a",64)
        P.record_times((ids=[id],folder=tmp),[8.],28.;log=file)
        @test P.timing_row(joinpath(tmp,id*".toml"),id)["overhead"]≈[5.]
        write(file,"generated code: kept package $name loaded in 0.2 s\n")
        @test P.reload_seconds(file)==0.
        mkpath(joinpath(tmp,name,"src"))
        source=joinpath(tmp,name,"src",name*".jl")
        write(source,"")
        write(joinpath(tmp,"index.txt"),"a\t$name\nb\t$name\n")
        @test P.generic_reload(tmp;depots=[tmp])
        folder=joinpath(tmp,"compiled","v$(VERSION.major).$(VERSION.minor)",name)
        mkpath(folder)
        write(joinpath(folder,"header.ji"),"test stub")
        @test !P.generic_reload(tmp;depots=[tmp],dependencies=p->(nothing,[source]))
        @test P.generic_reload(tmp;depots=[tmp],dependencies=p->(nothing,[file]))
        @test !P.generic_reload(tmp;depots=[tmp],dependencies=p->error("unsupported"))
    end
end
