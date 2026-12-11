# The one-time preparation for the fast Julia GTAP solver.  Julia only.
#
#   julia prepare.jl standard --scope ..\scenarios\scope_standard.cmf
#       assembles the matrix of the standard closure and factorises it once
#       (GTAP 12b, 163 regions x 65 sectors: about 2 minutes and 9 minutes; 18 GB on disk)
#   julia prepare.jl closure --scope ..\scenarios\scope_eu_tha_rigid.cmf --out C:\temp\gtap12b_try\julia_12b\closure_eu_tha_rigid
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

const HERE = @__DIR__
const PACKAGE = joinpath(HERE, "package")
# Where the database and the prepared files are: paths.toml beside this file (copy paths.example.toml), see
# installation() in launcher_common.jl.  The model is the standard GTAP model that comes with the solver (folder
# model\), unless a model folder of the user is named there or with --model-dir.
const OPTIONS = ["scope", "out", "db", "model-dir", "project", "guard-gb", "factor-precision", "paths", "version",
    "help"]

const HELP = """
julia prepare.jl standard --scope FILE [--out FOLDER] [options]     matrix, pattern and factor of the standard closure
julia prepare.jl closure  --scope FILE  --out FOLDER  [options]     matrix and pattern of a closure with swaps
julia prepare.jl factor   --scope FILE [--out FOLDER] [options]     one more factor for a standard closure that is
                                                                    prepared already, in the other precision

  --scope FILE        scope file: the closure, a Shock line for every variable element that scenarios may shock,
                      and the Swap lines of a closure with swaps
  --out FOLDER        folder to write (standard and factor: by default the folder that run_fast.jl reads)
  --factor-precision single|double
                      precision of the factor (default single).  A factor in double precision is written to
                      factor_double\\ beside factor\\ and used with run_fast.jl --factor-precision double; it takes
                      about two thirds more memory and disk space (24.5 GB against 14.5 GB for GTAP 12b)
  --guard-gb NUMBER   stop when less commit charge than this is free (default 3.0)

The folders of the installation come from paths.toml beside this file (copy paths.example.toml).  Each can be
given for one call instead:
  --paths FILE        another settings file than paths.toml
  --model-dir FOLDER  a model folder of your own: gtapv7.tab and gtapv7.sti.  The solver condenses the model
                      itself (no GEMPACK needed); files compiled by TABLO in the folder are used if they are
                      there.  Default: the standard GTAP model that comes with the solver (folder model\\)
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
    scope = one_path(options, "scope", nothing)
    scope === nothing && error("--scope is required")
    isfile(scope) || error("no scope file at $scope")
    places = installation(HERE, one_path(options, "paths", nothing))
    out = one_path(options, "out", kind == "closure" ? nothing : places.standard)
    out === nothing && error("--out is required for a closure with swaps")
    db = one_path(options, "db", places.db)
    model = one_path(options, "model-dir", places.model_dir)
    project = one_path(options, "project", places.project)
    store = factor_folder(out, precision)          # factor\, or factor_double\ for a factor in double precision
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
        error("$store already holds a factor in $precision precision (nothing is overwritten)")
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
        # the log of a factor in double precision has its own name, so that the log of the first factor stays
        open(joinpath(out, precision == "double" ? "factor_double.log" : "factor.log"), "w") do log
            ensure_environment(log)
            started = time()
            status = run_child(vcat(worker, ["factor", scope, out, precision]), log; guard=guard)
            push!(record, "factor_precision" => precision, "factor_exit" => status,
                "factor_seconds" => seconds_since(started))
        end
        push!(record, "factor_complete" => isfile(joinpath(store, "checkpoint.complete")))
    end
    guard.active = false
    guard.stopped && println("the preparation was stopped by the memory guard")
    println(json(record))
    done = assembled && (kind == "closure" || isfile(joinpath(store, "checkpoint.complete")))
    return status == 0 && done ? 0 : 1
end

if started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "prepare.jl"))
end
