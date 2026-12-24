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
# the steps of the preparation, for a small database (prepare, below)
include(joinpath(SCRIPTS, "gtap_model_folder.jl"))
include(joinpath(SCRIPTS, "gtap_prepare_steps.jl"))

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

"""
The solver process of a session (..\\..\\session.jl): one call of run_batch after another, with what they read kept in
memory.  A request is a line with the arguments of the call.  The process says that it has taken the request, and
marks the end of the output of the run, both on the stream of that output: by the first the launcher knows a run
that was begun from a request that reached a process which had gone, by the second that the run is over.  A run that
stops ends the process, as it does that of a call.
"""
function run_session(requests=stdin)
    legacy_names!()
    cache = ResidentSolverCache()
    for request in eachline(requests)
        print(stdout, '\x1d', '\n')
        flush(stdout)
        Base.invokelatest(batch_main, String.(split(request, '\x1f')), cache)
        flush(stderr)
        print(stdout, '\x1e', '\n')
        flush(stdout)
    end
    close_resident_cache!(cache)
    return 0
end

"""
The preparation of a small database, in a process that runs the solver as this package (..\\prepare_run.jl): the
steps and arguments of ..\\prepare_worker.jl.  The code of the standard model is compiled with the package
(built_in.jl) and that of another model is kept, so nothing of the model is compiled or interpreted here, which
was nearly all of the time of such a preparation.
"""
function prepare(args=ARGS)
    isempty(args) && error("use: small|assemble|factor and the arguments of prepare_worker.jl")
    step = args[1]
    step == "small" && return prepare_small(abspath.(args[2:5])..., args[6:end]...)
    step == "assemble" && return prepare_assemble(abspath.(args[2:5])...)
    if step == "factor"
        prepare_factor(abspath.(args[2:3])..., args[4:end]...)
        return 0
    end
    error("use: small|assemble|factor and the arguments of prepare_worker.jl, not $step")
end

include("built_in.jl")
include("precompile.jl")

end
