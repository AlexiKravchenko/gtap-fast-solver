# julia tests/advice_budget.jl. No matrix, solver or licensed data.
module AdviceBudgetTests
using Test
const root=normpath(joinpath(@__DIR__,".."))
include(joinpath(root,"preparation_estimate.jl"))
include(joinpath(root,"aggregation_advice.jl"))
include(joinpath(root,"planning.jl"))
lift_power_throttling(getpid())

@testset "Resource check after preserving the named labels" begin
    shape=(r=163,s=65,f=8,m=3,rows=558424,bilateral=163^2*65,inputs=163*65^2,
        margins=3*163^2*65,valid=true)
    files=(data=50*2^20,other=512*2^10)
    options=(speed=1.0,precision="single",run=true,welfare=false,reports=false,
        large_shock=false,groups=0,count=1)
    ample=(ram=64.,commit=80.,disk=1000.)
    guard=3.
    function check(room; mode=options)
        advice_budget(shape,files,mode,room,guard,29,41,50,50)
    end
    @test advice_shape(shape,50,50).rows == 133421
    @test advice_shape(shape,163,65) == shape
    a=check(ample)
    @test a.fits_budget && (a.regions,a.sectors)==(50,50)
    meta=Dict(a.details)
    @test meta["minimum_regions"]==29 && meta["minimum_sectors"]==41
    @test meta["commit_with_guard_gib"] ≈ meta["commit_gib"]+guard
    @test meta["disk_gib"] >= meta["preparation_scratch_gib"] > meta["preparation_disk_gib"]
    middle=advice_capacity(shape,files,options,40,46)
    for limited in ((;ram=middle.ram),(;commit=middle.commit+guard),(;disk=middle.disk))
        b=check(merge(ample,limited))
        @test b.fits_budget && isempty(b.reasons)
        @test 29<=b.regions<50 && 41<=b.sectors<50
        use=advice_capacity(shape,files,options,b.regions,b.sectors)
        @test use.ram<=middle.ram && use.commit<=middle.commit && use.disk<=middle.disk
    end
    c=check((ram=0.1,commit=guard,disk=0.0))
    @test !c.fits_budget && length(c.reasons)==3
    @test (c.regions,c.sectors)==(29,41)
    d=check(merge(ample,(disk=Inf,)))
    @test !d.fits_budget && length(d.reasons)==1 && d.regions==50
    large=merge(options,(precision="double",welfare=true,reports=true,count=200,groups=30))
    batch=Dict(check(ample;mode=large).details)
    @test batch["run_output_gib"]>200*meta["run_output_gib"]
    @test batch["disk_gib"] > batch["run_output_gib"]+batch["preparation_disk_gib"]
    @test batch["ram_gib"]>meta["ram_gib"]
end

@testset "A structurally valid map may exceed the capacity" begin
    db=joinpath(root,"example_3x3")
    mktempdir() do tmp
        path=joinpath(tmp,"test.cmf")
        write(path,"Shock pop(\"SSA\") = 2;")
        opts=(mode="off",preview=true,accept=false,limit=600.,mapping=joinpath(tmp,"check.agg"))
        plan=preparation_estimate(db;generic=true)
        io=IOBuffer()
        status,record=select_plan(plan,opts,db,[path],tmp,3.;io,interactive=false,
            available=(ram=3.,commit=3.,disk=25.))
        @test status==:preview
        out=Dict(Dict(record)["aggregation"])
        @test out["safe"] && !out["fits_budget"]
        @test (out["regions"],out["sectors"])==(2,2)
        @test out["commit_with_guard_gib"]>3.
        @test occursin("Capacity check failed",read(opts.mapping,String))
        @test occursin("Commit including the guard",String(take!(io)))
    end
end
end
