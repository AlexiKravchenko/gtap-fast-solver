# Both launchers already have the HAR reader and setup.jl. Also allow a Julia
# session to ask for an estimate by including this file alone.
if !isdefined(@__MODULE__, :setup_shape)
    isdefined(@__MODULE__, :small_database) || include(joinpath(@__DIR__, "launcher_common.jl"))
    isdefined(@__MODULE__, :GTAPShockRules) || include(joinpath(@__DIR__, "scripts", "gtap_shock_rules.jl"))
    include(joinpath(@__DIR__, "setup.jl"))
end

"""
    preparation_estimate(db; speed=1.0, generic=nothing, mode="standard", precision="single", shape=nothing)

Estimate the work of preparing the built-in model using its set sizes. No
matrix or factor is needed. Pass the actual generic/specialized choice when
known. The default follows the launcher's automatic choice. A speed of 1.5
means each step takes 1.5 times as long as on the reference machine.
Pass both shape and generic to estimate a proposed aggregation without reading a database.

RAM and Windows commit are separate, overlapping peak budgets for preparation.
Disk is the additional output kept. Scratch is a total free-space allowance
including that output and a possible comparison of two forms of the factor.
The time range is a planning allowance, with no statistical coverage implied.
"""
function preparation_estimate(db; speed=1.0, generic=nothing, mode="standard", precision="single", shape=nothing)
    scale = Float64(speed)
    isfinite(scale) && scale > 0 || throw(ArgumentError("The preparation time multiplier must be finite and positive"))
    mode in ("standard", "closure", "factor") || throw(ArgumentError("Unknown preparation mode $mode"))
    precision in ("single", "double") || throw(ArgumentError("Unknown factor precision $precision"))
    shape === nothing && (shape = setup_shape(db))
    r, s, n = shape.r, shape.s, shape.rows
    r > 0 && s > 0 && n > 0 || throw(ArgumentError("Expected nonempty REG and COMM in sets.har"))
    packaged = isnothing(generic) ?
        setup_default(db, joinpath(@__DIR__, "model"), @__DIR__, "auto") : generic
    packaged isa Bool || throw(ArgumentError("The generic preparation option must be true or false"))
    assemble, factor = mode != "factor", mode != "closure"
    double = precision == "double"

    # Size model from preparations on 12b. The two large work arrays grow as
    # R²S and RS² respectively. Swapping the axes of a 15 by 40 aggregation
    # changed the observed nonzero count from 768,527 to 975,092. Count both.
    # Matrix files plus structure.jls took about 70 to 75 bytes per nonzero
    # in the 25×25 through 163×65 preparations.
    entries = 7.0*n + 21.0*shape.bilateral + 17.0*shape.inputs
    matrix = 72.0 * entries / 2.0^30
    # Rounded fit to PARDISO's factor_memory_kb, including fill. Measured
    # 1,249,943 / 2,529,858 / 15,412,937 KiB at 133,421 / 204,451 / 558,424
    # rows. Use that size as a proxy for the saved handle as well.
    u = n / 100_000
    single = 0.31*u + 0.42*u^2
    handle = single * (double ? 1.7 : 1.0)
    disk_gib = (assemble ? matrix : 0.0) + (factor ? handle : 0.0)
    scratch_gib = 0.1 + 1.2 * (disk_gib + (factor ? handle : 0.0))

    # The generic worker holds assembly and factor data in the same process.
    # Specialized workers run successively. Budget for the larger of the two.
    # The margins include Julia and temporary arrays. These are estimates of
    # preparation peaks, independent of the larger scenario workspaces.
    assembly_ram = assemble ? 2.0 + 3.5*matrix : 0.0
    factor_ram = factor ? 2.0 + 1.18*handle + 0.55*matrix : 0.0
    ram_gib = packaged ? 1.25 + (assemble ? 1.65 : 0.55)*matrix + (factor ? 1.1*handle : 0.0) :
        max(assembly_ram, factor_ram)
    commit_gib = ram_gib + 3.0 + (factor ? 0.25*handle : 0.0)

    # Generic 50×50 and 70×55 took 34.54 and 54.09 s including 15.6 and
    # 17.1 s to keep extra code. Interpolate this one-time cost above the
    # smaller cases. Full specialized assembly took 117.3 s in the earlier
    # replication/tables/exp_preparation_times.csv.
    relative_entries = entries / 51_838_535
    keep = 17.0 * clamp((n - 75_000) / 50_000, 0.0, 1.0)
    build = packaged ? 4.5 + 6.5*entries/1e7 + keep : 90.0 + 28.0*relative_entries
    # Analysis follows matrix size. A cubic proxy for the numeric work gives
    # 5.3 and 19.1 s against 5.51 and 18.07 s at 50×50 and 70×55. Full 12b
    # took 19.11 s for analysis, 390.09 s for numeric work and 9.3 s to save.
    # Double precision is a rough extrapolation from exp_double_factor_factor.csv.
    startup = packaged ? (assemble ? 0.0 : 4.5) : 15.0
    solve = startup + 19.1*relative_entries +
        (double ? 2.2 : 1.0)*390.0*(n/558_424)^3 + 10.0*handle/14.7
    assemble_seconds = assemble ? scale*build : 0.0
    factor_seconds = factor ? scale*solve : 0.0
    seconds = assemble_seconds + factor_seconds
    # Conservative room for an extra attempt after a bad pivot. The broad
    # bounds also allow for the variation in generated code on a first use.
    outside = !shape.valid || r > 163 || s > 65 || r > 3s || s > 3r
    seconds_low = 0.55 * seconds
    seconds_high = (outside ? 2.0 : 1.6)*seconds + factor_seconds
    isfinite(seconds_high) && seconds_low > 0 || throw(ArgumentError("Preparation time is out of range"))
    note = "Approximate preparation budget for the standard model. " *
        "Package installation and rebuilds are extra. Paging can extend the time range." *
        (outside ? " Set sizes differ from the calibrated 12b cases." : "")
    return (; regions=r, sectors=s, rows=n, generic=packaged, seconds, seconds_low, seconds_high,
        assemble_seconds, factor_seconds, ram_gib, commit_gib, disk_gib, scratch_gib, note)
end
