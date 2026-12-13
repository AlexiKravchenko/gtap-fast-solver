# The work behind ..\prepare.jl: the matrix of a closure assembled from the model and the database, and the factor
# of the matrix of the standard closure.  Two steps in two processes, so that the model compiler and the factor
# are never in memory together.  ..\prepare.jl starts both; by hand:
#
#   julia --threads=4 --project=<this folder> prepare_worker.jl assemble <model folder> <database folder> <scope file> <out folder>
#   julia --threads=4 --project=<this folder> prepare_worker.jl factor <scope file> <out folder> [single|double] [rows|columns] [folder of the factor]
#
# The solver's scripts are loaded as files here, not as the package: the stored pattern of the matrix
# (structure.jls) then names the solver's types in the way that both ways of starting a run can read.
using LinearAlgebra, SparseArrays, Serialization, SHA, TOML
using MKL, Pardiso

for name in ("gtap_condensed_eq4", "gtap_axt_reader", "gtap_axt_compiler", "gtap_har_state", "gtap_tab_compiler",
    "gtap_tab_formula_codegen", "gtap_axt_native", "gtap_axs_reader", "gtap_axs_native", "gtap_native_condensed",
    "gtap_nonlinear_state", "gtap_pardiso_gmres", "gtap_model_folder")
    include(joinpath(@__DIR__, "..", "scripts", name * ".jl"))
end
using .GTAPNativeCondensed, .GTAPCondensedEQ4, .GTAPNonlinearState, .GTAPPardisoGMRES
GTAPCondensedEQ4.set_pardiso_module!(Pardiso)

digest(path) = open(io -> bytes2hex(sha256(io)), path, "r")
note(text...) = (println(text...); flush(stdout))

"""
Assemble the condensed matrix at the initial data for the closure and the shocked variables of the scope file.
Writes <out>\\matrix (the matrix and its description) and <out>\\structure.jls (the pattern of its non-zeros,
which a run reads instead of working it out again).
"""
function assemble(model, db, scope, out)
    started = time()
    mkpath(out)
    # the compiled pair: gtapv7.axt and gtapv7.axs, or gtapv7.gst and gtapv7.gss (TABLO's output for GEMSIM)
    compiled = GTAPModelFolder.compiled_model_files(model)
    compiled === nothing && error("no condensed model in $model (gtapv7.jct and gtapv7.jcs, made by prepare.jl; or TABLO's gtapv7.axt and gtapv7.axs, or gtapv7.gst and gtapv7.gss)")
    provider = prepare_native_condensed_provider(compiled.table, compiled.statements,
        joinpath(model, "gtapv7.tab"), joinpath(model, "gtapv7.sti"), joinpath(db, "sets.har"),
        joinpath(db, "basedata.har"), joinpath(db, "default.prm"))
    context = StateContext(joinpath(db, "basedata.har"), joinpath(db, "default.prm"))
    state = state_values(context.data_template)
    initialize_auxiliary_welfare_state!(context, state)
    system = evaluate_native_condensed_system(provider, state; exogenous_names=parse_cmf_exogenous(scope),
        closure_swaps=parse_cmf_swaps(scope), required_exogenous_shocks=parse_cmf_shocks(scope),
        expected_nnz=parse(Int, get(ENV, "GTAP_EXPECTED_NNZ", "77000000")))
    save_condensed_artifact(system, joinpath(out, "matrix"); closure_path=scope,
        artifact_id=digest(joinpath(db, "basedata.har")))
    save_native_condensed_matrix_cache(provider, joinpath(out, "structure.jls"))
    note("assembled: ", size(system.matrix, 1), " equations, ", nnz(system.matrix), " non-zero values, ",
        round(time() - started; digits=1), " s")
    return 0
end

"""
Factorise the assembled matrix in <out>\\matrix once and store the factor: in single precision in <out>\\factor
(the default), or in double precision in <out>\\factor_double (about two thirds more memory and disk space:
24.5 GB against 14.5 GB for GTAP 12b).  The matrix is handed to PARDISO by rows (the default: the factor is then
applied on all threads) or by columns (every factor made before version 1.6.0).  As a check the factor then
solves one linear system, with every shock of the scope file, to double precision; the check, with the form of
the factor, is written to <out>\\<folder of the factor>_check.toml.
"""
function factor(scope, out, precision="single", form="rows", name=precision == "double" ? "factor_double" : "factor")
    precision in ("single", "double") || error("the precision of the factor is single or double, not $precision")
    form in ("rows", "columns") || error("the form of the factor is rows or columns, not $form")
    double = precision == "double"
    system, meta = load_condensed_artifact(joinpath(out, "matrix"))
    store = joinpath(out, name)
    isfile(joinpath(store, "checkpoint.complete")) && error("a factor already exists in $store")
    note(double ? "factorising in double precision" :
         "factorising in single precision; solves are corrected with double-precision residuals")
    # A pivot smaller than 10^-exponent of the size of the matrix is replaced by that size (PARDISO's pivot
    # perturbation).  The exponent is 8 for both precisions: the value of every factor made so far, in single
    # precision and (July; the small examples of 2 December) in double.  PARDISO's own value for double precision
    # is 13; on the small matrix of the check of 4 December it gave the worse factor (one pivot perturbed, four
    # corrections in the check solve against none).  GTAP_FACTOR_PIVOT_EXPONENT sets another value for a trial.
    exponent = parse(Int, get(ENV, "GTAP_FACTOR_PIVOT_EXPONENT", "8"))
    started = time()
    fac = factorize_condensed(system; threads=8, ooc_mode=0, ooc_path=joinpath(out, "ooc"), ooc_max_core_mb=10000,
        pivot_perturbation_exp=exponent, factor_precision=double ? Float64 : Float32, by_rows=form == "rows",
        progress_callback=(tag, seconds, detail) -> note(tag, " ", seconds, " ", detail))
    perturbed = Int(Pardiso.get_iparm(fac.solver, 14))
    note("pivots perturbed: ", perturbed, " (threshold 1e-", exponent, ")")
    factor_seconds = time() - started
    store_factor_checkpoint(fac, store; artifact_id=meta.artifact_id)
    stored_seconds = time() - started

    rhs, applied = shock_rhs(system, parse_cmf_shocks(scope))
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
    open(joinpath(out, name * "_check.toml"), "w") do io
        TOML.print(io, Dict("factor_precision" => precision, "factor_form" => form, "factor_nonzeros" => fac.factor_nnz,
            "factor_memory_kb" => fac.factor_memory_kb, "pivot_perturbation_exponent" => exponent,
            "perturbed_pivots" => perturbed,
            "relative_residual_2norm" => residual, "unknowns" => length(x),
            "iterations" => iterations, "matrix_nonzeros" => nnz(system.matrix), "shocks_in_the_check" => length(applied),
            "factor_seconds" => round(factor_seconds; digits=1), "factor_and_store_seconds" => round(stored_seconds; digits=1),
            "database_sha256" => meta.artifact_id, "julia_version" => string(VERSION)))
    end
    note("factor stored; check solve: relative residual ", residual, " after ", iterations, " iterations; ",
        round(time() - started; digits=1), " s")
    finalize(fac.solver)
    return 0
end

if ARGS[1] == "assemble"
    exit(assemble(abspath.(ARGS[2:5])...))
elseif ARGS[1] == "factor"
    exit(factor(abspath.(ARGS[2:3])..., ARGS[4:end]...))
else
    error("use: assemble <model folder> <database folder> <scope file> <out folder>, or " *
          "factor <scope file> <out folder> [single|double] [rows|columns] [folder of the factor]")
end
