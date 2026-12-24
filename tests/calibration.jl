# No licensed data required. Run from the repository root with julia tests/calibration.jl
using Test, TOML
pushfirst!(LOAD_PATH,joinpath(@__DIR__,"..","launcher"))
using GTAPLauncher
const R = GTAPLauncher.RunFast
const ROOT212 = normpath(joinpath(@__DIR__,".."))

@testset "Calibration safeguards" begin
    @test isempty(GTAPLauncher.WORKLOAD_FAILED)
    @test R.setup_default(joinpath(ROOT212,"example_3x3"),joinpath(ROOT212,"model"),ROOT212,"generic")
    @test !R.setup_default(joinpath(ROOT212,"example_3x3"),joinpath(ROOT212,"model"),ROOT212,"specialized")
    @test R.setup_shape(joinpath(ROOT212,"example_3x3")).rows == 716
    @test R.calibration_machine()==R.calibration_machine()
    identity=R.calibration_machine()
    withenv("GTAP_RESOURCE_CLASS"=>"independent-test") do
        @test R.calibration_machine()!=identity
    end
    mktempdir() do folder
        a,b,c=[joinpath(folder,"$x.cmf") for x in 1:3]
        write(a,"Shock tms(\"x\",\"a\",\"b\") = 5;\n")
        write(b,read(a,String)*"Shock tms(\"x\",\"a\",\"c\") = 0;\n")
        write(c,replace(read(a,String)," = 5;"=>" = 25;"))
        @test R.shock_class(a,"geometric")==R.shock_class(b,"geometric")
        @test R.shock_class(a,"geometric")!=R.shock_class(c,"geometric")
        @test R.shock_class(a,"geometric")!=R.shock_class(a,"level")
        @test last(R.shock_class(b,"geometric"))==1
        id=repeat("a",64)
        a1,a2="generic_batched","specialized_batched"
        routes=[a1,a2]
        file=joinpath(folder,id*".toml")
        row=Dict{String,Any}("id"=>id,"time"=>time(),"valid"=>true,
            a1=>[1.1,1.0,1.2],a2=>[0.85,0.8,0.75])
        @test isnothing(R.read_profile(file,id,routes))
        R.save_profile(file,row)
        @test R.read_profile(file,id,routes)==row
        @test isnothing(R.read_profile(file,"bad",routes))
        @test isnothing(R.read_profile(file,id,routes;now=time()+31*86400))
        @test isnothing(R.read_profile(file,id,routes;now=time()-50))
        @test first(R.choose_setup([row],[1],routes,a1))==a2
        @test first(R.choose_setup([row],[1],routes,a1;fixed=Dict(a2=>100.0)))==a1
        @test first(R.choose_setup([row],[1000],routes,a1;fixed=Dict(a2=>40.0)))==a2
        blocked=merge(row,Dict("valid"=>false))
        @test first(R.choose_setup([blocked],[999],routes,a1))==a1
        second=merge(row,Dict(a2=>[1.1,1.4,1.8]))
        @test first(R.choose_setup([row,second],[100,1],routes,a1))==a2
        @test first(R.choose_setup([row,second],[1,100],routes,a1))==a1
        for times in ([1.0], [0.0,1.0,1.0], [NaN,1.0,1.0], [-1.0,1.0,1.0], [Inf,1.0,1.0])
            R.save_profile(file,merge(row,Dict(a2=>times)))
            @test isnothing(R.read_profile(file,id,routes))
        end
        write(file,"this file belongs to somebody else")
        @test isnothing(R.read_profile(file,id,routes))
        @test_throws ErrorException R.save_profile(file,row)
        @test read(file,String)=="this file belongs to somebody else"
    end
    shape=(rows=204451,)
    fact=Dict("factor_memory_kb"=>3_500_000,"matrix_nonzeros"=>10_000_000)
    budget(n;free=64*2^30,force=false)=R.pilot_budget(shape,fact,n,1,2,3.0;free,commit=60,force)
    @test budget(1)=="short batch"
    @test budget(435)==""
    @test budget(1;force=true)==""
    @test budget(435;free=2^30,force=true)=="memory headroom"
end
