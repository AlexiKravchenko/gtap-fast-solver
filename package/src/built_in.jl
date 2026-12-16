# The code of the standard model, compiled with the package.
#
# The solver writes Julia code for the model it is given and compiles it (scripts\gtap_generated_code.jl).  In its
# generic form that code is the same for every database of a model.  For the model that comes with the solver
# (..\..\model) it is therefore written and compiled here, once, while Julia builds the package, with the sets of
# the example database (..\..\example_3x3), which give the code its shape and nothing more.  A preparation or a run
# in the generic form (a small database) finds every piece of the model's code compiled: no first run that
# compiles for half a minute, no preparation that waits for the compiler.  The code of another model is not here;
# it is compiled when first met and kept, as before, once for all the small databases of that model.
#
# What runs here is what a preparation and a run do with that code: the matrix is assembled, refreshed twice (the
# second refresh is the one a run repeats), the substituted variables are recovered, and so are those of the
# welfare decomposition, with its tables.  Nothing is factorised and nothing is kept of what is written.  If any of it fails the package is built without the code, and says so in
# BUILT_IN_STANDARD_MODEL.
const STANDARD_MODEL = normpath(joinpath(@__DIR__, "..", "..", "model"))
const EXAMPLE = normpath(joinpath(@__DIR__, "..", "..", "example_3x3"))

function build_in_standard_model()
    compiled = isdir(STANDARD_MODEL) ? GTAPModelFolder.compiled_model_files(STANDARD_MODEL) : nothing
    compiled === nothing && return "not built in: no compiled model in $STANDARD_MODEL"
    tab, sti = joinpath(STANDARD_MODEL, "gtapv7.tab"), joinpath(STANDARD_MODEL, "gtapv7.sti")
    sets, basedata = joinpath(EXAMPLE, "sets.har"), joinpath(EXAMPLE, "basedata.har")
    parameters, scope = joinpath(EXAMPLE, "default.prm"), joinpath(EXAMPLE, "scope_3x3.cmf")
    files = (compiled.table, compiled.statements, tab, sti, sets, basedata, parameters, scope)
    all(isfile, files) || return "not built in: missing " * join(filter(!isfile, collect(files)), ", ")
    # the package is built again when one of these changes
    foreach(include_dependency, files)
    started = time()
    GTAPGeneratedCode.BUILDING_INTO[] = @__MODULE__
    try
        withenv("GTAP_GENERATED_CODE_GENERIC" => "1", "GTAP_GENERATED_CODE" => nothing,
            "GTAP_GENERATED_CODE_LIST" => nothing) do
            provider = prepare_native_condensed_provider(compiled.table, compiled.statements, tab, sti, sets,
                basedata, parameters)
            context = StateContext(basedata, parameters)
            state = state_values(context.data_template)
            initialize_auxiliary_welfare_state!(context, state)
            system = evaluate_native_condensed_system(provider, state;
                exogenous_names=parse_cmf_exogenous(scope), closure_swaps=parse_cmf_swaps(scope),
                required_exogenous_shocks=parse_cmf_shocks(scope))
            exercise_model_code(provider, state, scope, system; context=context)
        end
        return "built in: $(length(GTAPGeneratedCode.BUILT_IN)) pieces of the standard model's code, " *
            "$(round(time() - started; digits=1)) s"
    catch problem
        empty!(GTAPGeneratedCode.BUILT_IN)
        return "not built in: " * first(replace(sprint(showerror, problem), r"\s+" => " "), 400)
    finally
        GTAPGeneratedCode.BUILDING_INTO[] = nothing
        GTAPGeneratedCode.forget_asked!()
    end
end

const BUILT_IN_STANDARD_MODEL = build_in_standard_model()
