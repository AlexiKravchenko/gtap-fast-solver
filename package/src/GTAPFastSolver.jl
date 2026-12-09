# The fast solver's scripts (..\..\scripts) as one Julia package.
#
# Julia compiles a script afresh in every process: 23 to 26 s for the solver's main routine alone, before a run has
# read anything.  A package is compiled once and its machine code is kept on disk (in the user's Julia folder,
# .julia\compiled), so a later process loads it in a second or two.  This file adds nothing to the solver: it loads
# the same script files, in the same order, and lists the methods that Julia is to compile ahead of time.
# The kept code is rebuilt by Julia itself whenever one of the script files changes.
module GTAPFastSolver

const SCRIPTS = normpath(joinpath(@__DIR__, "..", "..", "scripts"))

include(joinpath(SCRIPTS, "run_gtap_gragg_condensed_batch.jl"))

# What the scripts set when they are loaded as files has to be set again when the package is loaded from its
# kept code: the switches read from the environment, and the PARDISO library the solver calls.
function __init__()
    GTAPCondensedEQ4.set_pardiso_module!(Pardiso)
    GTAPAXTNative.FUSED_SUMS[] = get(ENV, "GTAP_NATIVE_FUSED_SUMS", "1") != "0"
    GTAPAXTNative.ZERO_FORMULAS[] = get(ENV, "GTAP_NATIVE_ZERO_FORMULAS", "1") != "0"
    GTAPNativeCondensed.THREADED_ADD[] = get(ENV, "GTAP_NATIVE_THREADED_ADD", "1") != "0"
    return nothing
end

# Files that the scripts wrote when they ran as files (a stored matrix structure, an interval checkpoint) name the
# solver's types as Main.GTAPNativeCondensed.<type> and so on.  To read them, the same names are made available
# in Main.  Files written through the package name the types under GTAPFastSolver; the scripts run as files
# cannot read those.
function legacy_names!()
    for name in names(@__MODULE__; all=true)
        startswith(String(name), "#") && continue
        name in (:eval, :include, nameof(@__MODULE__)) && continue
        isdefined(@__MODULE__, name) || continue
        value = getfield(@__MODULE__, name)
        owned = (value isa Module && parentmodule(value) === @__MODULE__) ||
            (value isa DataType && parentmodule(value) === @__MODULE__)
        owned || continue
        isdefined(Main, name) || Core.eval(Main, :(const $name = $value))
    end
    return nothing
end

# The entry point of a run: the scripts' own batch runner.
function run_batch(args=ARGS)
    legacy_names!()
    # legacy_names! defines Main bindings at run time; the call must enter the world where they
    # exist, or Julia 1.12+ warns on every access and a future release will refuse it.
    return Base.invokelatest(batch_main, args)
end

include("precompile.jl")

end
