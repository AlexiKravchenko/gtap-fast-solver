# The steps of the preparation: the matrix of a closure assembled from the model and the database, and the factor
# of the matrix of the standard closure.  Loaded by ..\package\prepare_worker.jl after the solver's scripts
# (the preparation of a large database, and of any database from the script files) and by the solver package
# (..\package\src\GTAPFastSolver.jl: the preparation of a small database, GTAPFastSolver.prepare).
const STRUCTURE_THROUGH_PACKAGE = "structure_written_through_package.txt"
# where the notes of a step go: the log of the step; nothing: what the process writes to (not named here, since
# a stream named in a package is that of the process that built the package)
const PREPARE_LOG = Ref{Union{Nothing,IO}}(nothing)
prepare_note(text...) = (io = something(PREPARE_LOG[], stdout); println(io, text...); flush(io))

"""
A table of names and values without sub-tables written as TOML, the names in order (the check file of a factor).
Written here and not with the TOML library, which the solver package does not load.
"""
function write_flat_table(path, entries)
    text(value::AbstractString) = "\"" * escape_string(value) * "\""
    text(value::Bool) = string(value)
    text(value::Integer) = string(value)
    text(value::Real) = isfinite(value) ? repr(Float64(value)) : isnan(value) ? "nan" : value > 0 ? "inf" : "-inf"
    open(path, "w") do io
        for name in sort!(collect(keys(entries)))
            println(io, name, " = ", text(entries[name]))
        end
    end
    return nothing
end

"""
Stops before anything is written when the matrix of the database is not finite, and names the coefficients of
the model behind it with their cells, in the order of the model file: the first is where it starts.  The
formulas of the model run as generated code, where a division by zero in a formula that has no Zerodivide
default gives NaN or Inf and goes on (GEMPACK stops there).  The one such case of the standard model, a
commodity that a region does not export, never comes here: the solver guards it (guard_missing_flows! below).
"""
function refuse_coefficients_not_finite(provider, system)
    all(isfinite, nonzeros(system.matrix)) && all(isfinite, nonzeros(system.exogenous_matrix)) && return nothing
    state = provider.state
    function cell(layout, index)
        labels, rest = String[], index - 1
        for (set_number, size) in zip(layout.set_numbers, layout.dimensions)
            push!(labels, state.sets[set_number][rest % size + 1])
            rest ÷= size
        end
        return isempty(labels) ? layout.name : layout.name * "(" * join(labels, ",") * ")"
    end
    found = String[]
    for (number, values) in pairs(state.coefficients)
        bad = findall(!isfinite, values)
        isempty(bad) && continue
        layout = state.coefficient_layouts[number]
        shown = [cell(layout, index) for index in bad[1:min(end, 12)]]
        push!(found, "  " * layout.name * ": " * string(length(bad)) * " of " * string(length(values)) * " values: " *
            join(shown, " ") * (length(bad) > length(shown) ? " ..." : ""))
        length(found) >= 6 && break
    end
    error("the coefficients of the model are not all finite for this database: a formula of the model file " *
        "divides by zero where it has no Zerodivide default (GEMPACK stops on such data).  Coefficients, in the " *
        "order of the model file (the first is where it starts):\n" *
        (isempty(found) ? "  (none of the stored coefficients; the matrix itself has values that are not finite)" :
         join(found, "\n")))
end

const GUARDED_FILE = "guarded.txt"

"""
(guard) What the solver does by itself for a database that lacks flows the model counts on, said in the log and
written to <out>\\guarded.txt (its first line is what the launchers print; nothing is written for a database that
needs no guard):

- a coefficient whose formula divides zero by zero was given its value (GTAPAXTNative.ZERO_BY_ZERO_VALUES:
  PW_PM is 1 for a commodity that a region does not export);
- an equation without a coefficient has its variable held unchanged (equations_without_coefficients: the export
  summaries vxwfob, pxw and qxw of such a pair).

Returns the system with the guard applied; the provider carries the guard into structure.jls.
"""
function guard_missing_flows!(provider, state, scope, system, out)
    most(items) = join(items[1:min(end, 12)], " ") * (length(items) > 12 ? " ..." : "")
    short, lines = String[], String[]
    for item in GTAPAXTNative.zero_by_zero_cells(provider.state)
        push!(short, string(item.name, " = ", item.value, " in ", length(item.cells), " cells"))
        push!(lines, string(item.name, ": its formula divides zero by zero in ", length(item.cells),
            " cells; given the value ", item.value, ": ", most(item.cells)))
    end
    guard = equations_without_coefficients(provider, system)
    if guard !== nothing
        provider.guard = guard
        system = evaluate_native_condensed_system(provider, state; exogenous_names=parse_cmf_exogenous(scope),
            closure_swaps=parse_cmf_swaps(scope), required_exogenous_shocks=parse_cmf_shocks(scope; repeats=true))
        equations_without_coefficients(provider, system) === nothing ||
            error("equations without a coefficient are left after the guard")
        names = sort!(unique(String(first(split(label, '('))) for label in guard.labels))
        push!(short, string(length(guard.rows), " equations without a coefficient, their variables (",
            join(names, ", "), ") held unchanged"))
        push!(lines, string(length(guard.rows), " equations have no coefficient in this database; the variable ",
            "each is named after is held unchanged: ", most(guard.labels)))
    end
    if !isempty(lines)
        summary = join(short, "; ")
        write(joinpath(out, GUARDED_FILE), join(vcat(summary, lines), "\n") * "\n")
        prepare_note("guarded, for flows the model counts on and this database lacks: ", summary)
        foreach(line -> prepare_note("  ", line), lines)
    end
    return system
end

"""
Stops when the database does not meet an Assertion statement of the model file (an elasticity of the wrong sign, say),
where GEMPACK stops too.  Those that the solver cannot look at are named in the log.
"""
function refuse_failed_assertions(provider, tab, db)
    state = provider.state
    failed, passed_over = GTAPModelText.failed_assertions(tab, state.tab_context,
        GTAPAXTNative.coefficients_with_values(state))
    isempty(passed_over) || prepare_note("not looked at: the Assertion statements on lines ", join(passed_over, ", "),
        " of ", tab)
    isempty(failed) || error("the database $db does not meet what the model file asserts: " * join(failed, "; ") *
        ".  GEMPACK stops there too: correct the values, or take the assertion out in a copy of the model")
    return nothing
end

"""
What a run does with the code of the model after the matrix has been assembled once: the matrix refreshed, twice
(the second refresh is the one a run repeats), and the substituted variables recovered.  Run where the code is
being compiled for later processes (the code of the standard model, when the solver package is built; the generic
code of another model, when a preparation meets it for the first time), so that what is kept is complete and no
run compiles the rest.
"""
function exercise_model_code(provider, state, scope, system; context=nothing)
    shocks = parse_cmf_shocks(scope; repeats=true)
    for _ in 1:2
        system = evaluate_native_condensed_system(provider, state; exogenous_names=parse_cmf_exogenous(scope),
            closure_swaps=parse_cmf_swaps(scope), required_exogenous_shocks=shocks)
    end
    _, applied = shock_rhs(system, shocks)
    evaluate_native_variable_rates(provider, system, zeros(Float64, size(system.matrix, 2)), applied)
    # the recipes of the welfare decomposition (a run with --welfare on) and what a run does with their sums.  A
    # model whose welfare section is not the standard one has none to keep: such a run stops and says so
    if context !== nothing
        try
            exercise_welfare_code(provider, state, system, applied, context)
        catch problem
            prepare_note("welfare decomposition: its code is not kept (",
                first(replace(sprint(showerror, problem), r"\s+" => " "), 200), ")")
        end
    end
    return nothing
end

function exercise_welfare_code(provider, state, system, applied, context)
    unknowns = size(system.matrix, 2)
    welfare = compile_welfare_pass(provider, system, Int[]; every=GTAPGeneratedCode.generic())
    rates = welfare_rates(welfare, provider, system, zeros(Float64, unknowns), applied,
        provider.own_text ? nothing : ones(Float64, length(context.regions)))
    sums = vcat(zeros(Float64, unknowns), rates)
    results = welfare_results(welfare, provider, system, sums, unknowns, Dict{Int,Float64}())
    labels = GTAPWelfareDecomposition.Labels(context.regions, context.commodities, context.activities,
        context.endowments, context.margins)
    mktempdir() do folder
        GTAPHarIO.write_har(joinpath(folder, "welfare.har"), welfare_tables(results, state, state, labels))
        GTAPHarIO.write_har(joinpath(folder, "volume.har"), volume_tables(results, state, labels))
        open(io -> write_recovered_rows(io, welfare, provider, sums, unknowns), joinpath(folder, "rows.csv"), "w")
    end
    welfare_checks(results)
    return nothing
end

"""
Assemble the condensed matrix at the initial data for the closure and the shocked variables of the scope file.
Writes <out>\\matrix (the matrix and its description) and <out>\\structure.jls (the pattern of its non-zeros,
which a run reads instead of working it out again).
"""
function prepare_assemble(model, db, scope, out)
    started = time()
    mkpath(out)
    # the compiled pair: gtapv7.axt and gtapv7.axs, or gtapv7.gst and gtapv7.gss (TABLO's output for GEMSIM)
    compiled = GTAPModelFolder.compiled_model_files(model)
    compiled === nothing && error("no condensed model in $model (gtapv7.jct and gtapv7.jcs, made by prepare.jl; or TABLO's gtapv7.axt and gtapv7.axs, or gtapv7.gst and gtapv7.gss)")
    tab, files = joinpath(model, "gtapv7.tab"), joinpath.(db, GTAPDatabaseIdentity.FILES)
    basedata, parameters, sets = files
    provider = prepare_native_condensed_provider(compiled.table, compiled.statements, tab, joinpath(model, "gtapv7.sti"),
        sets, basedata, parameters)
    refuse_failed_assertions(provider, tab, db)
    context = StateContext(basedata, parameters)
    state = state_values(context.data_template)
    initialize_auxiliary_welfare_state!(context, state)
    first_welfare_values!(state, provider)
    system = evaluate_native_condensed_system(provider, state; exogenous_names=parse_cmf_exogenous(scope),
        closure_swaps=parse_cmf_swaps(scope), required_exogenous_shocks=parse_cmf_shocks(scope; repeats=true),
        expected_nnz=parse(Int, get(ENV, "GTAP_EXPECTED_NNZ", "77000000")))
    refuse_coefficients_not_finite(provider, system)
    system = guard_missing_flows!(provider, state, scope, system, out)
    save_native_condensed_matrix_cache(provider, joinpath(out, "structure.jls"))
    # structure.jls names the solver's types by where they live: written through the package, it is read by runs
    # through the package (every run but one started with --from-files, which reads the mark and says so)
    Base.moduleroot(@__MODULE__) === Main || write(joinpath(out, STRUCTURE_THROUGH_PACKAGE),
        "structure.jls of this folder was written by the solver running as its package (the preparation of a " *
        "small database).\nA run from the script files (run_fast.jl --from-files) cannot read it: prepare the " *
        "folder with GTAP_SMALL_DATABASE=no in the environment for such a run.\n")
    # last, since the mark that the matrix is complete stands for the folder.  Its identifier is made of the three files of
    # the database: by it a run knows its own (gtap_database_identity.jl)
    save_condensed_artifact(system, joinpath(out, "matrix"); closure_path=scope, artifact_id=database_identifier(files...))
    prepare_note("assembled: ", size(system.matrix, 1), " equations, ", nnz(system.matrix), " non-zero values, ",
        round(time() - started; digits=1), " s")
    # generic code of the model that this process had to compile: its other uses are gone through here, so that
    # the step that keeps the code keeps all of it (the launcher starts that step when the preparation is done)
    if GTAPGeneratedCode.generic() && GTAPGeneratedCode.COUNTS[:compiled] > 0
        exercise_model_code(provider, state, scope, system; context=context)
        prepare_note("model code met for the first time: compiled here, kept by the next step")
    end
    return 0
end

# The limit for pivots.  PARDISO replaces a pivot smaller than 10^-exponent of the matrix (which it has scaled) by that
# size, and the iterations of every solve make up for the difference.  The limit belongs to the precision, about the square
# root of its rounding: 1e-8 in double precision, 1e-4 in single.  Factors in single precision had 1e-8 too, and a pivot
# just above it lets the entries of the factor grow beyond what single precision holds.  Of the factors by rows of eight
# databases of 3x3 to 16x24 two then failed their check solve (10x10, 16x24) and three needed 8 to 12 iterations a solve,
# where 2 or 3 do with 1e-4; and one equation added to the model could leave both forms without use.
# A larger system keeps 1e-8.  The factor of GTAP 12b by rows has no perturbed pivot with it and needs 3 iterations; the
# other value has not been tried at that size, where a trial takes a factorisation of 7 to 30 minutes and a run.
const SINGLE_PRECISION_LIMIT_BELOW = 50_000

"The exponent of the limit for pivots.  GTAP_FACTOR_PIVOT_EXPONENT: another one for a trial, or `4,8`, for single and double."
function pivot_exponent(double::Bool, unknowns::Integer)
    given = split(get(ENV, "GTAP_FACTOR_PIVOT_EXPONENT", ""), ','; keepempty=false)
    isempty(given) || return parse(Int, double ? last(given) : first(given))
    return !double && unknowns < SINGLE_PRECISION_LIMIT_BELOW ? 4 : 8
end

"""
Factorise the assembled matrix in <out>\\matrix once and store the factor: in single precision in <out>\\factor
(the default), or in double precision in <out>\\factor_double (about two thirds more memory and disk space:
24.5 GB against 14.5 GB for GTAP 12b).  The matrix is handed to PARDISO by rows (the default: the factor is then
applied on all threads) or by columns (every factor made before version 1.6.0).  As a check the factor then
solves one linear system, with every shock of the scope file, to double precision; the check, with the form of
the factor, is written to <out>\\<folder of the factor>_check.toml.

The factor is made in a new folder, <out>\\<folder of the factor>_being_made_<tag>_<form>, and takes its name when it has
passed the check: a folder of that name is a factor that a run can use, whatever stopped the preparation.  Nothing
that this call did not make is written to or removed.  `tag`: of one call of ..\\prepare.jl, which removes what is left of a
folder with it if this process is stopped.
"""
function prepare_factor(scope, out, precision="single", form="rows", name=precision == "double" ? "factor_double" : "factor",
        tag=String(last(split(basename(tempname()), '_'))))
    precision in ("single", "double") || error("the precision of the factor is single or double, not $precision")
    form in ("rows", "columns") || error("the form of the factor is rows or columns, not $form")
    double = precision == "double"
    system, meta = load_condensed_artifact(joinpath(out, "matrix"))
    store = joinpath(out, name)
    isfile(joinpath(store, "checkpoint.complete")) && error("a factor already exists in $store")
    ispath(store) && !(isdir(store) && isempty(readdir(store))) && error("$store is there already and is not a ",
        "factor of this solver: nothing is written there")
    prepare_note(double ? "factorising in double precision" :
         "factorising in single precision; solves are corrected with double-precision residuals")
    exponent = pivot_exponent(double, size(system.matrix, 1))
    started = time()
    fac = factorize_condensed(system; threads=8, ooc_mode=0, ooc_path=joinpath(out, "ooc"), ooc_max_core_mb=10000,
        pivot_perturbation_exp=exponent, factor_precision=double ? Float64 : Float32, by_rows=form == "rows",
        progress_callback=(tag, seconds, detail) -> prepare_note(tag, " ", seconds, " ", detail))
    perturbed = Int(Pardiso.get_iparm(fac.solver, 14))
    prepare_note("pivots perturbed: ", perturbed, " (threshold 1e-", exponent, ")")
    factor_seconds = time() - started
    made = mkdir(joinpath(out, name * "_being_made_" * tag * "_" * form))        # stops when it is there
    passed = false
    try
        store_factor_checkpoint(fac, made; artifact_id=meta.artifact_id)
        stored_seconds = time() - started
        # the mark of a finished factor comes back when the factor has passed its check
        mark = joinpath(made, "checkpoint.complete")
        finished = read(mark)
        rm(mark)
        checked = check_solve(system, fac, scope)
        write_flat_table(joinpath(out, name * "_check.toml"), Dict{String,Any}("factor_precision" => precision,
            "factor_form" => form, "factor_nonzeros" => Int(fac.factor_nnz),
            "factor_memory_kb" => Int(fac.factor_memory_kb), "pivot_perturbation_exponent" => exponent,
            "perturbed_pivots" => perturbed,
            "relative_residual_2norm" => checked.residual, "unknowns" => size(system.matrix, 2),
            "iterations" => checked.iterations, "matrix_nonzeros" => nnz(system.matrix),
            "shocks_in_the_check" => checked.shocks,
            "factor_seconds" => round(factor_seconds; digits=1), "factor_and_store_seconds" => round(stored_seconds; digits=1),
            "database_sha256" => String(meta.artifact_id), "julia_version" => string(VERSION)))
        write(mark, finished)
        passed = true
        isdir(store) && rm(store)                       # an empty folder
        GTAPModelFolder.rename_folder(made, store)
        prepare_note("factor stored; check solve: relative residual ", checked.residual, " after ", checked.iterations,
            " iterations; ", round(time() - started; digits=1), " s")
        return (perturbed=perturbed, iterations=checked.iterations)
    finally
        finalize(fac.solver)
        # what is left of a factor that failed: this call made the folder.  If it cannot be removed now, prepare.jl tries
        # again; the error to show is that of the check
        passed || try
            GTAPModelFolder.remove_folder(made; patience=20.0)
        catch
        end
    end
end

"""
The check of a new factor: one linear system, with every shock of the scope file, solved to double precision.  Stops
when the solution does not get there; returns its residual, the iterations it took and the number of shocks.
"""
function check_solve(system, fac, scope)
    rhs, applied = shock_rhs(system, parse_cmf_shocks(scope; repeats=true))
    x, _, err, iterations = solve_condensed(fac, rhs; residual_tolerance=5e-11)
    if err > 3e-9
        improved = gmres_right_pardiso(system.matrix, rhs, fac; initial_guess=x, restart=24, maxiter=72,
            tolerance=1e-10, flexible=true)
        improved.converged || error("the check solve with the new factor did not converge")
        x = improved.solution
        iterations += improved.iterations
    end
    residual = norm(system.matrix * x - rhs) / max(norm(rhs), eps())
    all(isfinite, x) && residual < 3e-8 || error("the check solve leaves a relative residual of $residual")
    return (residual=residual, iterations=Int(iterations), shocks=length(applied))
end

"""
The whole preparation of the standard closure of a small database in this one process: the matrix and the factor
(make_factor).  `spare`: the folder of a factor in double precision, which is made when in single precision none passes its
check; on a matrix of this size it costs nothing.  Empty: the preparation stops there.
"""
function prepare_small(model, db, scope, out, precision="single", form="best",
        name=precision == "double" ? "factor_double" : "factor", trial=name * "_trial",
        tag=String(last(split(basename(tempname()), '_'))), spare="")
    prepare_assemble(model, db, scope, out)
    try
        make_factor(scope, out, precision, form, name, trial, tag)
    catch problem
        !isempty(spare) && problem isa ErrorException && occursin("check solve", problem.msg) || rethrow()
        prepare_note("no factor in single precision was kept (", problem.msg, "): one is made in double precision")
        make_factor(scope, out, "double", form, spare, spare * "_trial", tag)
    end
    return 0
end

"""
The factor of the matrix in `out`, in the folder `name`: by rows, or by columns if that one fails its check.  If the one by
rows has a perturbed pivot, the one by columns that ..\\prepare.jl compares it with is made too, in the folder `trial`.
With `form` rows or columns: that one alone.  Each factor writes the log it has when it is made in a process of its own.
`tag`: see prepare_factor.
"""
function make_factor(scope, out, precision, form, name, trial, tag)
    function logged(as_form, folder)
        open(joinpath(out, folder * ".log"), "w") do io
            PREPARE_LOG[] = io
            try
                return prepare_factor(scope, out, precision, as_form, folder, tag)
            catch problem
                prepare_note("not kept: ", sprint(showerror, problem))
                rethrow()
            finally
                PREPARE_LOG[] = nothing
            end
        end
    end
    made = try
        logged(form == "columns" ? "columns" : "rows", name)
    catch
        form == "best" || rethrow()
        # by rows the factor failed its check solve (it is not kept): the other form, as ..\prepare.jl does
        mv(joinpath(out, name * ".log"), joinpath(out, name * "_by_rows.log"))
        logged("columns", name)
        return nothing
    end
    if form == "best" && made.perturbed > 0
        try
            logged("columns", trial)
        catch problem
            # ..\prepare.jl sees no trial and makes it again in a process of its own, with the error in its log
            prepare_note("the trial of a factor by columns stopped: ", sprint(showerror, problem))
        end
    end
    return nothing
end
