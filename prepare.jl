# The one-time preparation for the fast Julia GTAP solver.  Julia only.
#
#   julia prepare.jl standard --scope ..\scenarios\scope_standard.cmf
#       assembles the matrix of the standard closure and factorises it once
#       (GTAP 12b, 163 regions x 65 sectors: about 2 minutes and 9 minutes; 18 GB on disk)
#   julia prepare.jl closure --scope ..\scenarios\scope_eu_tha_rigid.cmf --out D:\gtap_work\prepared\closure_eu_tha_rigid
#       assembles the matrix of a closure with swaps (about 2 minutes; 3.5 GB).  It needs no factor of its own:
#       a run corrects the factor of the standard closure for the swapped columns.
#   julia prepare.jl factor --scope ..\scenarios\scope_standard.cmf --factor-precision double
#       a second factor, in double precision, for a standard closure that is prepared already (the matrix is not
#       assembled again).  It is written beside the first one, in factor_double\, and a run takes it with
#       run_fast.jl --factor-precision double.  About 24.5 GB against 14.5 GB in single precision: for a machine
#       with more than 64 GB of memory.  `standard --factor-precision double` assembles and makes only that factor.
#   julia prepare.jl --help
#
# The scope file says for which closure and which shocked variables the matrix is laid out.  It holds the closure
# (the "Exogenous ... ; Rest endogenous ;" statement), a line "Shock <variable>(<elements>) = 1;" for every
# variable element that any scenario will shock, and the "Swap ... = ...;" lines of a closure with swaps.  A
# scenario may shock fewer elements than the scope lists (run_fast.jl --scope pads it with zeros), not more.
#
# The preparation belongs to a database and a closure, not to the shocks: it is repeated for a new database or
# aggregation, and a new set of swaps needs the matrix of that closure.  Nothing prepared is ever overwritten:
# the scripts stop if the target folder already holds a matrix or a factor.

include(joinpath(@__DIR__, "launcher_common.jl"))

# The launcher is glue: it reads options and files, starts the solver as a second process and reads what that
# wrote.  Compiled with full optimisation, Julia spent 9 to 13 seconds on it at every call before the first
# line ran (measured for --version); without, about one.  The modules of scripts\ take these settings over from
# here, which is right for their small jobs at the start of a call; before one of them computes in earnest (the
# condensation of a model, the check of a run against the demand equations) restore_module_options! gives them
# the usual settings back.  The solver runs in its own process and is not concerned.
Base.Experimental.@compiler_options compile=min optimize=0 infer=no

# The launcher takes itself out of Windows power throttling, as it does the processes it starts: started from an
# application that is not in the foreground, its own part of a call (the start, the checks before and after the
# run) otherwise takes about twice as long.
lift_power_throttling(getpid())

const HERE = @__DIR__
const PACKAGE = joinpath(HERE, "package")
# Where the database and the prepared files are: paths.toml beside this file (copy paths.example.toml), see
# installation() in launcher_common.jl.  The model is the standard GTAP model that comes with the solver (folder
# model\), unless a model folder of the user is named there or with --model-dir.
const OPTIONS = ["scope", "out", "db", "model-dir", "project", "guard-gb", "factor-precision", "factor-form", "paths",
    "version", "help"]

const HELP = """
julia prepare.jl standard --scope FILE [--out FOLDER] [options]     matrix, pattern and factor of the standard closure
julia prepare.jl closure  --scope FILE  --out FOLDER  [options]     matrix and pattern of a closure with swaps
julia prepare.jl factor   --scope FILE [--out FOLDER] [options]     one more factor for a standard closure that is
                                                                    prepared already: by rows for a folder
                                                                    prepared before version 1.6.0, or in the
                                                                    other precision

  --scope FILE        scope file: the closure, a Shock line for every variable element that scenarios may shock,
                      and the Swap lines of a closure with swaps
  --out FOLDER        folder to write (standard and factor: by default the folder that run_fast.jl reads)
  --factor-precision single|double
                      precision of the factor (default single).  A factor in double precision is written to
                      factor_double\\ beside factor\\ and used with run_fast.jl --factor-precision double; it takes
                      about two thirds more memory and disk space (24.5 GB against 14.5 GB for GTAP 12b)
  --factor-form best|rows|columns
                      how the matrix is handed to PARDISO.  A factor by rows is applied on all threads; by
                      columns is the form of every factor made before version 1.6.0.  Which of the two is the
                      better preconditioner depends on the database (on whether PARDISO had to perturb a pivot).
                      best (the default): by rows, and if that factor has a perturbed pivot the other form is
                      made as well and the one whose check solve needs fewer iterations is kept.  For GTAP 12b
                      that is the factor by rows (runs about a quarter shorter), for the 3x3 example the one by
                      columns.  `prepare.jl factor` adds a factor by rows to a folder that has one by columns,
                      in factor_rows\\ (7 to 30 minutes and 15.6 GB for GTAP 12b), unless the one it has is the better
  --guard-gb NUMBER   stop when less commit charge than this is free (default 3.0)

The folders of the installation come from paths.toml beside this file (copy paths.example.toml).  Each can be
given for one call instead:
  --paths FILE        another settings file than paths.toml
  --model-dir FOLDER  a model folder of your own: gtapv7.tab and gtapv7.sti, which the solver condenses.
                      Default: the standard GTAP model that comes with the solver (folder model\\)
  --version           print the version of the solver (file VERSION; CHANGELOG.md says what it added)
  --db FOLDER         basedata.har, default.prm, sets.har
  --project FOLDER    Julia project to take the package versions from, if the package has no Manifest.toml
"""

function main(arguments)
    positional, options = read_options(arguments; flags=["help", "version"], known=OPTIONS)
    if haskey(options, "version")
        println("gtap-fast-solver ", solver_version(HERE))
        return 0
    end
    if haskey(options, "help") || isempty(arguments)
        print(HELP)
        return 0
    end
    length(positional) == 1 && positional[1] in ("standard", "closure", "factor") ||
        error("say what to prepare: standard, closure or factor (julia prepare.jl --help)")
    kind = positional[1]
    kind == "closure" && haskey(options, "factor-precision") &&
        error("--factor-precision goes with standard or factor: a closure with swaps has no factor of its own")
    precision = choice(options, "factor-precision", FACTOR_PRECISIONS, "single")
    kind == "closure" && haskey(options, "factor-form") &&
        error("--factor-form goes with standard or factor: a closure with swaps has no factor of its own")
    form = choice(options, "factor-form", ("best", FACTOR_FORMS...), "best")
    scope = one_path(options, "scope", nothing)
    scope === nothing && error("--scope is required")
    isfile(scope) || error("no scope file at $scope")
    places = installation(HERE, one_path(options, "paths", nothing))
    out = one_path(options, "out", kind == "closure" ? nothing : places.standard)
    out === nothing && kind == "closure" && error("--out is required for a closure with swaps")
    out = folder_or_stop(out, "out")
    db = folder_or_stop(one_path(options, "db", places.db), "db")
    model = one_path(options, "model-dir", places.model_dir)
    project = one_path(options, "project", places.project)
    # the folder of the factor: factor\, or factor_double\ in double precision; a factor by rows for a folder that
    # holds one by columns already goes beside it, in factor_rows\ (factor_double_rows\)
    name = factor_base(precision)
    adding = kind == "factor" && form != "columns" && isfile(joinpath(out, name, "checkpoint.complete")) &&
        factor_form(out, name) == "columns"
    adding && (name *= "_rows")
    store = joinpath(out, name)
    if kind == "factor"
        # one more factor for a closure that is prepared: the matrix is there and is not assembled again
        isfile(joinpath(out, "matrix", "artifact.complete")) && isfile(joinpath(out, "structure.jls")) ||
            error("$out holds no prepared matrix: prepare the standard closure first (julia prepare.jl standard)")
    else
        for needed in (joinpath(db, "basedata.har"), joinpath(db, "default.prm"), joinpath(db, "sets.har"))
            isfile(needed) || error("missing $needed")
        end
        # stops with what a model folder holds if a file is missing, or if its compiled files are not those of its
        # model file
        model_files(model, HERE)
        isfile(joinpath(out, "matrix", "artifact.complete")) &&
            error("$out already holds a prepared matrix; choose another folder (nothing is overwritten)")
        isfile(joinpath(out, "factor", "checkpoint.complete")) &&
            error("$out already holds a factor; choose another folder (nothing is overwritten)")
    end
    kind != "closure" && isfile(joinpath(store, "checkpoint.complete")) &&
        error("$store already holds a factor in $precision precision by ", factor_form(out, name),
            " (nothing is overwritten)")
    mkpath(out)

    guard = start_guard(parse(Float64, one(options, "guard-gb", "3.0")))
    worker = [JULIA, "--threads=4", "--startup-file=no", "--project=$PACKAGE", joinpath(PACKAGE, "prepare_worker.jl")]
    record = JsonObject(["prepared" => kind, "out" => out, "scope" => scope, "model" => model_label(model, HERE),
        "solver_version" => solver_version(HERE)])
    status = 0
    # the environment of the solver package is written once, before the first step that needs it
    function ensure_environment(log)
        isfile(joinpath(PACKAGE, "Manifest.toml")) && return nothing
        made = run_child([JULIA, "--startup-file=no", joinpath(PACKAGE, "make_environment.jl"), project], log;
            guard=guard)
        made == 0 || error("the environment of the solver package could not be written (see the log in $out)")
        return nothing
    end
    if kind != "factor"
        open(joinpath(out, "assemble.log"), "w") do log
            ensure_environment(log)
            started = time()
            status = run_child(vcat(worker, ["assemble", model, db, scope, out]), log; guard=guard)
            push!(record, "assemble_exit" => status, "assemble_seconds" => seconds_since(started))
        end
    end
    assembled = isfile(joinpath(out, "matrix", "artifact.complete")) && isfile(joinpath(out, "structure.jls"))
    push!(record, "matrix_complete" => assembled)
    if status == 0 && assembled && kind != "closure"
        # each factor has a log of its own name (factor.log, factor_double.log, factor_rows.log), so that the log
        # of the first factor stays
        function factorize(as_form, folder)
            exit_code = 1
            open(joinpath(out, folder * ".log"), "w") do log
                ensure_environment(log)
                exit_code = run_child(vcat(worker, ["factor", scope, out, precision, as_form, folder]), log; guard=guard)
            end
            return exit_code
        end
        # what the check solve of a stored factor says of its quality: perturbed pivots, iterations
        function quality(folder)
            file = joinpath(out, folder * "_check.toml")
            isfile(file) || return nothing
            check = TOML.parsefile(file)
            return (perturbed=Int(get(check, "perturbed_pivots", 0)), iterations=Int(get(check, "iterations", 0)))
        end
        # a factor this call made and does not keep; its check file stays when it records a trial
        discard(folder; keep_check=false) = (rm(joinpath(out, folder); recursive=true, force=true);
            keep_check || rm(joinpath(out, folder * "_check.toml"); force=true))
        started = time()
        made = form == "columns" ? "columns" : "rows"
        status = factorize(made, name)
        kept, why = made, nothing
        if status == 0 && form == "best"
            own = quality(name)
            if adding
                # a folder of before: its factor by columns stays if it is the better preconditioner
                there = quality(factor_base(precision))
                if own !== nothing && there !== nothing && own.iterations > there.iterations
                    discard(name; keep_check=true)      # the record that the other form was tried
                    kept = "columns"
                    why = "the factor by columns of this folder is the better preconditioner for this database (" *
                        "$(there.iterations) iterations in the check solve against $(own.iterations) by rows): " *
                        "nothing was added"
                end
            elseif own !== nothing && own.perturbed > 0
                # a perturbed pivot costs iterations in every solve: see whether the other form has none
                trial = name * "_trial"
                if factorize("columns", trial) == 0
                    other = quality(trial)
                    if other !== nothing && other.iterations < own.iterations
                        discard(name)
                        mv(joinpath(out, trial), joinpath(out, name))
                        mv(joinpath(out, trial * "_check.toml"), joinpath(out, name * "_check.toml"))
                        # the logs follow: that of the factor that is kept under its name, the other beside it
                        mv(joinpath(out, name * ".log"), joinpath(out, name * "_by_rows.log"); force=true)
                        mv(joinpath(out, trial * ".log"), joinpath(out, name * ".log"); force=true)
                        kept = "columns"
                        why = "the factor by rows has $(own.perturbed) perturbed pivot" * (own.perturbed == 1 ? "" : "s") *
                            " and its check solve needs $(own.iterations) iterations, the factor by columns " *
                            "$(other.iterations): the factor by columns is kept"
                    else
                        discard(trial)
                        why = "the factor by rows has $(own.perturbed) perturbed pivot" * (own.perturbed == 1 ? "" : "s") *
                            "; the factor by columns is no better (" * (other === nothing ? "no check" :
                            "$(other.iterations) iterations in the check solve against $(own.iterations)") *
                            "): the factor by rows is kept"
                    end
                else
                    discard(trial)
                end
            end
        end
        why === nothing || println("factor: ", why)
        push!(record, "factor_precision" => precision, "factor_form" => kept,
            "factor_folder" => (adding && kept == "columns" ? factor_base(precision) : name),
            "factor_exit" => status, "factor_seconds" => seconds_since(started))
        factor_done = isfile(joinpath(store, "checkpoint.complete")) || (adding && kept == "columns")
        push!(record, "factor_complete" => factor_done)
    end
    guard.active = false
    guard.stopped && println("the preparation was stopped by the memory guard")
    done = assembled && (kind == "closure" || isfile(joinpath(store, "checkpoint.complete")) ||
        (adding && get(Dict(record), "factor_form", "") == "columns" && get(Dict(record), "factor_exit", 1) == 0))
    if !(status == 0 && done)
        # what the logs of a failed preparation point to (scripts\gtap_failure_diagnosis.jl), where it is known
        logs = join([read(path, String) for path in (joinpath(out, "assemble.log"), joinpath(out, name * ".log"))
            if isfile(path)], "\n")
        known = GTAPFailureDiagnosis.known_errors(logs; scenarios=[scope], scope=scope, guard_stopped=guard.stopped)
        isempty(known) || (println(); println("DIAGNOSIS OF THE PREPARATION"); foreach(println, known))
    end
    println(json(record))
    return status == 0 && done ? 0 : 1
end

if started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "prepare.jl"))
end
