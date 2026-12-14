# The launcher of the fast Julia GTAP solver.  Julia only: nothing else has to be installed.
#
#   julia run_fast.jl --name eu_tha --scenario scenarios\eu_tha_standard.cmf --scope scenarios\scope_standard.cmf
#   julia run_fast.jl --name eu_tha_rigid --scenario scenarios\eu_tha_rigid.cmf --scope scenarios\scope_eu_tha_rigid.cmf `
#                     --closure D:\gtap_work\prepared\closure_eu_tha_rigid --setting fast
#   julia run_fast.jl --name eu_tha gbr_ind --scenario scenarios\eu_tha_standard.cmf scenarios\gbr_ind_standard.cmf `
#                     --scope scenarios\scope_standard.cmf       (two scenarios, one solver process)
#   julia run_fast.jl --help
#
# The launcher writes the command file of each scenario, starts the solver as a second Julia process with the
# settings below, keeps the compiled code for the next run, and guards the machine's memory while the solver runs.
# The solver itself is in scripts\ (the same files as a Julia package in package\).
#
# Settings
#   accurate   4 intervals x 3 sweeps; linear solves of the first sweep to 1e-7, later sweeps to 1e-9
#   fast       4 intervals x 2 sweeps; the first solve of the run also to 1e-7 (gaps up to 0.002 percentage point)
#   reference  8 intervals x 6 sweeps (an interval stops sooner once its residuals are below 0.0001): the finer
#              run that the other two are judged by; about four times the work of "accurate"
# Options that change the method
#   --shock-path geometric|level    how a shock grows from nothing to its full size: at a constant rate of growth
#                                   (the default) or on a straight line in levels, as GEMPACK moves it.  The
#                                   solution is the same; results added up along the path (welfare decomposition,
#                                   price and quantity indices) differ a little
#   --acceleration off|on           the acceleration step at the last sweep of an interval; off by default
#   --kept-directions on|off        the linear solves of a run leave the directions they found to later solves:
#                                   half the applications of the factor on GTAP 12b at the same tolerance of the
#                                   residual, for about 3 GB more memory.  On by default
# An option that changes the work of the linear solves, not the method
#   --factor-precision single|double   which factor of the standard closure serves as preconditioner: the one in
#                                   single precision (the default; 14.5 GB for GTAP 12b, a run fits in 64 GB of
#                                   memory) or the one in double precision (about 24.5 GB; made with
#                                   `prepare.jl factor --factor-precision double`; for a machine with more memory).
#                                   Every linear solve is tested against the matrix in double precision either
#                                   way, so the results agree to the tolerance of the solves; what differs is the
#                                   number of iterations and the time of each.
# What is needed, prepared once with prepare.jl: the assembled matrix, its pattern and the factor of the standard
# closure (--standard) and, for a closure with swaps, its assembled folder (--closure).
# Results: <out>\<name>\results; log: <out>\<name>\solve.log (with several scenarios: in the folder of the first).

using SHA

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
const STATEMENTS = joinpath(PACKAGE, "src", "precompile_statements.jl")
# Where the database, the prepared files and the runs are: paths.toml beside this file (copy
# paths.example.toml), see installation() in launcher_common.jl.  The model is the standard GTAP model that comes
# with the solver (folder model\), unless a model folder of the user is named there or with --model-dir.

# intervals, sweeps in an interval, tolerance of the linear solves by sweep, tolerance of the sweeps an interval
# can end with, tolerance of the first solve.  The tolerance of a linear solve is on its residual with every
# equation divided by the size of its row, relative to the right-hand side measured the same way.  The first
# sweep of an interval can be looser: what it leaves is taken out by the sweeps after it.  On GTAP 12b the
# tolerances of "accurate" leave less than 0.0002 of the yardstick in any result (a tariff scenario with shocks of
# 145 per cent), and the distance to the reference setting is that of the path, as with tolerances a hundred
# times tighter.
const SETTINGS = Dict(
    "accurate" => (intervals=fill(0.25, 4), sweeps=3, schedule="1e-6,1e-8,1e-8", tolerance="1e-08",
        first_solve=nothing),
    "fast" => (intervals=fill(0.25, 4), sweeps=2, schedule="1e-6,1e-7", tolerance="1e-07", first_solve="1e-6"),
    # the setting of a reference run, to judge the other two by: about four times the work of "accurate"
    "reference" => (intervals=fill(0.125, 8), sweeps=6, schedule="1e-7,1e-9,1e-9,1e-9,1e-9,1e-9",
        tolerance="1e-09", first_solve=nothing),
)
const SHOCK_PATHS = ("geometric", "level")
const ACCELERATION = ("off", "on")
# Julia threads of the solver process for a large database: half the machine's logical processors, 4 at least and
# 8 at most.  They do the refresh of the matrix, the matrix products and the images of the kept directions;
# PARDISO has threads of its own (the option threads of the solver, 8).  With the kept directions the solve of
# the EU-Thailand case on GTAP 12b takes 90, 85 and 82 seconds with 4, 6 and 8 threads.  A small database (a
# stored factor under 1 GB) keeps 4: it gains nothing from more, and Julia starts more slowly with them.  The
# solver's generated code is laid out for the number of threads, so the first run of a database with another
# number compiles six of its functions again (kept afterwards).
const SOLVER_THREADS = string(clamp(Sys.CPU_THREADS ÷ 2, 4, 8))
solver_threads(factor) = filesize(joinpath(factor, "handle.pds")) >= 2^30 ? SOLVER_THREADS : "4"
# room in the store of kept directions, and the most it can grow to when a scenario fills it (an FTA scenario on
# GTAP 12b keeps about 90, a tariff scenario with shocks of 145 per cent 230); a direction is 13 MB of memory
const KEPT_DIRECTIONS = "128"
const KEPT_DIRECTIONS_MOST = "256"
const OPTIONS = ["name", "scenario", "setting", "shock-path", "acceleration", "kept-directions", "factor-precision", "factor-form", "standard",
    "closure", "scope", "db", "base-cmf", "model-dir", "project", "out", "correction-store", "heap-hint", "guard-gb",
    "from-files", "kept-code", "collect-statements", "dry-run", "paths", "integrated-reports", "extra-sweeps",
    "refine-limit", "behaviour-check", "diagnose", "version", "help"]

const HELP = """
julia run_fast.jl --name NAME [NAME ...] --scenario FILE [FILE ...] [options]

  --name NAME ...           name of the run (its folder under --out); several names, with as many scenario
                            files, run one after another in one solver process
  --scenario FILE ...       scenario file: the swaps and shocks, in GEMPACK's command-file language
  --scope FILE              scope file of the prepared matrix; the scenario is padded to it with zero shocks
  --closure FOLDER          prepared closure with swaps (matrix\\, structure.jls); omit for the standard closure
  --setting accurate|fast|reference   4 intervals x 3 sweeps (default), 4 x 2, or 8 x 6 (a reference run)
  --shock-path geometric|level   path of the shocks; level is GEMPACK's straight line in levels
  --acceleration off|on     acceleration step at the last sweep of an interval (default off)
  --kept-directions on|off  later linear solves of a run use the directions that earlier ones found: half
                            the applications of the factor on GTAP 12b, for about 3 GB more memory (default
                            on; a model of fewer than 50,000 unknowns never uses them)
  --extra-sweeps N          an interval whose stage residual after the sweeps of the setting is still above
                            the limit is swept again, up to N more times, until it is at or below the limit
                            (default 3; 0: never).  An interval at or below the limit is not touched
  --refine-limit NUMBER     that limit; a run that ends an interval above it "needs refinement" (default 0.005)
  --behaviour-check on|off  after the run, work out by how much the demand equations of the standard GTAP
                            model in levels fail to hold at the end of the run; written to
                            results\\behaviour_check.csv, one line printed (default on; a few seconds)
  --diagnose on|off         when a run stops or "needs refinement": name the cells and regions of the database
                            that strain, say what is known to cause it, and write out the swap to try and
                            the commands that follow; printed and written to results\\diagnosis.txt.  It
                            suggests only: no file is changed, no run started (default on; nothing is done
                            for a run that ends well, about 3 seconds for one that does not)
  --factor-precision single|double   the factor of the standard closure to use: in single precision (default)
                            or in double precision (factor_double\\, made with prepare.jl factor
                            --factor-precision double; about 24.5 GB for GTAP 12b, for more than 64 GB of memory)

The folders of the installation come from paths.toml beside this file (copy paths.example.toml).  Each can be
given for one call instead:
  --paths FILE              another settings file than paths.toml
  --model-dir FOLDER        a model folder of your own: gtapv7.tab and gtapv7.sti, which the solver condenses
                            (default: the standard GTAP model that comes with the solver, model\\)
  --base-cmf FILE           base command file with the standard closure (default: standard.cmf of the model)
  --db FOLDER               basedata.har, default.prm, sets.har
  --standard FOLDER         prepared standard closure: matrix\\, structure.jls, factor\\ (factor_double\\)
  --factor-form columns     take the factor by columns of a folder that also has one by rows (factor_rows\\);
                            for comparisons.  Without the option a run takes the factor by rows if there is one
  --out FOLDER              where the run folders are written
  --kept-code FOLDER        folder of the compiled model code kept between runs
  --project FOLDER          Julia project used by --from-files

  --correction-store FILE   file that keeps the correction for a closure with swaps
  --heap-hint SIZE          heap-size hint for the solver process (default 18G)
  --guard-gb NUMBER         stop the run when less commit charge than this is free (default 3.0)
  --integrated-reports off|on   integrate the reports of the Section 301 study along the path (qfe, qxs to the
                            region usa) and write them with the run (default off; needs a region named usa).
                            The runs of the study and of the benchmark were made with them on; the results
                            do not depend on it
  --from-files              start the solver from its script files and compile everything in the run
  --collect-statements      after a change of the solver's scripts: renew the list of methods compiled ahead
  --dry-run                 write the command files and the settings, print the launch command, start nothing
  --version                 print the version of the solver (file VERSION; CHANGELOG.md says what it added)
"""

# --- the scenario's command file ---------------------------------------------------------------------------------

const SHOCK = r"^\s*Shock\s+(\w+)\s*\(([^)]*)\)\s*=\s*([^;]+);"i

"The variables a scenario file shocks by something other than zero (lower case)."
function shocked_variables(scenario)
    shocked = Set{String}()
    for line in split(read_lines_text(scenario), '\n')
        found = match(SHOCK, line)
        found === nothing && continue
        something(tryparse(Float64, strip(found[3])), 1.0) == 0.0 || push!(shocked, lowercase(found[1]))
    end
    return shocked
end

"Shock statements of a command file: key (variable, labels) in the order of the file => its left-hand side."
function shock_columns(path)
    keys, columns = Tuple{String,Vector{String}}[], Dict{Tuple{String,Vector{String}},String}()
    for line in split(read_lines_text(path), '\n')
        found = match(SHOCK, line)
        found === nothing && continue
        labels = [lowercase(strip(strip(part), '"')) for part in split(found[2], ',')]
        key = (lowercase(found[1]), labels)
        haskey(columns, key) || push!(keys, key)
        columns[key] = string(found[1], "(", found[2], ")")
    end
    return keys, columns
end

"Zero shocks for the shock columns of the scope that the scenario leaves out; returns how many were added."
function pad(scenario_cmf, scope_cmf)
    scope_keys, scope = shock_columns(scope_cmf)
    own_keys, _ = shock_columns(scenario_cmf)
    own = Set(own_keys)
    in_scope = Set(scope_keys)
    outside = [key for key in own_keys if !(key in in_scope)]
    isempty(outside) || error("the scenario shocks a variable outside the scope file ", scope_cmf, ": ",
        join([string(key[1], "(", join(key[2], ","), ")") for key in outside[1:min(5, end)]], ", "),
        length(outside) > 5 ? " and $(length(outside) - 5) more" : "",
        ".  Add a Shock line for each to the scope file (any value) and prepare again with prepare.jl, " *
        "into a new folder; a prepared matrix carries the shock columns of its scope only")
    missing_columns = [scope[key] for key in scope_keys if !(key in own)]
    if !isempty(missing_columns)
        text = "\n! zero shocks for the remaining shock columns of the assembly scope\n" *
            join(("Shock $lhs = 0;\n" for lhs in missing_columns))
        write_ascii(scenario_cmf, text; append=true)
    end
    return length(missing_columns)
end

# --- the solver as a package, and the code kept between runs ------------------------------------------------------

const GENERATED = r"\bG_[0-9a-f]{32}\.|GTAPKept_"
const KEPT_LOADED = r"^generated code: kept package (\S+) loaded"m

"Hash of everything the compiled form of the solver is built from."
function source_stamp()
    context = SHA.SHA256_CTX()
    scripts = joinpath(HERE, "scripts")
    sources = joinpath(PACKAGE, "src")
    wrapper = joinpath(HERE, "packages", "PardisoILP64", "src")
    files = vcat([joinpath(scripts, name) for name in sort(filter(endswith(".jl"), readdir(scripts)))],
        [joinpath(sources, name) for name in sort(filter(endswith(".jl"), readdir(sources)))],
        [joinpath(wrapper, name) for name in sort(filter(endswith(".jl"), readdir(wrapper)))],
        [joinpath(PACKAGE, "Project.toml"), joinpath(PACKAGE, "Manifest.toml")])
    for path in files
        SHA.update!(context, Vector{UInt8}(basename(path)))
        SHA.update!(context, read(path))
    end
    return bytes2hex(SHA.digest!(context))
end

"""
The solver as a package: its environment (made once) and its compiled form (built after a change of the scripts).
Julia would build the compiled form by itself at the next start; it is built here, ahead of the run, so that the
time of the run is the time of the run.  Returns the seconds of the build, nothing if there was nothing to build.
"""
function prepare_package(project, kept_code, log, guard)
    if !isfile(joinpath(PACKAGE, "Manifest.toml"))
        status = run_child([JULIA, "--startup-file=no", joinpath(PACKAGE, "make_environment.jl"), project], log;
            guard=guard)
        status == 0 || error("the environment of the solver package could not be written (see the log)")
    end
    isfile(STATEMENTS) || write(STATEMENTS, "")
    mkpath(kept_code)
    stamp, record = source_stamp(), joinpath(kept_code, "solver_built.txt")
    isfile(record) && strip(read(record, String)) == stamp && return nothing
    started = time()
    status = run_child([JULIA, "--threads=4", "--startup-file=no", "--project=$PACKAGE", "-e",
            "using GTAPFastSolver; println(\"solver package ready; compile lines replayed, skipped: \", " *
            "GTAPFastSolver.PRECOMPILE_REPLAY)"], log; guard=guard)
    status == 0 || error("the solver package could not be built (see the log)")
    write(record, stamp)
    return seconds_since(started)
end

function compile_lines(trace)
    isfile(trace) || return String[]
    return [String(line) for line in split(read_lines_text(trace), '\n')
            if startswith(line, "precompile(Tuple{") && endswith(line, "})")]
end

"Add the methods this run compiled (other than for generated model code) to the list replayed at the build."
function collect_statements(trace)
    known = isfile(STATEMENTS) ? Set(split(read_lines_text(STATEMENTS), '\n')) : Set{String}()
    fresh = [line for line in unique(compile_lines(trace))
             if !occursin(GENERATED, line) && !occursin("Main.", line) && !(line in known)]
    isempty(fresh) || open(io -> write(io, join(fresh .* "\n")), STATEMENTS, "a")
    return length(fresh)
end

"Compile and keep the model code this run generated, if it left any (package\\keep.jl)."
function keep_code(kept_code, trace, log, guard, refresh=String[])
    pending = joinpath(kept_code, "pending")
    waiting = isdir(pending) && any(endswith(".jls"), readdir(pending))
    further = any(occursin("GTAPKept_", line) for line in compile_lines(trace))
    (waiting || further || !isempty(refresh)) || return nothing, String[]
    started = time()
    command = [JULIA, "--threads=4", "--startup-file=no", "--project=$PACKAGE", joinpath(PACKAGE, "keep.jl"),
        kept_code]
    isempty(refresh) || push!(command, "--refresh=" * join(refresh, ","))
    push!(command, trace)
    status, output = run_captured(command; guard=guard)
    write(log, output)
    flush(log)
    lines = [String(line) for line in split(replace(output, "\r\n" => "\n"), '\n') if startswith(line, "kept code:")]
    status == 0 ||
        push!(lines, "kept code: the keep step failed (exit $status); the run itself is not affected")
    return seconds_since(started), lines
end

# --- the run -------------------------------------------------------------------------------------------------------

function settings_of(options)
    names = get(options, "name", String[])
    scenarios = [normpath(path) for path in get(options, "scenario", String[])]
    isempty(names) && error("--name is required (julia run_fast.jl --help)")
    isempty(scenarios) && error("--scenario is required (julia run_fast.jl --help)")
    length(names) == length(scenarios) || error("one --scenario file for every --name")
    allunique(names) || error("the names must differ")
    closure = one_path(options, "closure", nothing)
    places = installation(HERE, one_path(options, "paths", nothing))
    out = folder_or_stop(one_path(options, "out", places.out), "out")
    # the model: the one that comes with the solver unless a folder is named; a folder named for this call brings
    # its own base command file if it has one
    model_dir = one_path(options, "model-dir", places.model_dir)
    base_default = haskey(options, "model-dir") ? base_cmf_of(model_dir, HERE) : places.base_cmf
    return (
        names=names, scenarios=scenarios,
        setting=choice(options, "setting", sort(collect(keys(SETTINGS))), "accurate"),
        shock_path=choice(options, "shock-path", SHOCK_PATHS, "geometric"),
        acceleration=choice(options, "acceleration", ACCELERATION, "off"),
        kept_directions=choice(options, "kept-directions", ACCELERATION, "on"),
        integrated_reports=choice(options, "integrated-reports", ACCELERATION, "off"),
        extra_sweeps=parse(Int, one(options, "extra-sweeps", "3")),
        refine_limit=parse(Float64, one(options, "refine-limit", "0.005")),
        behaviour_check=choice(options, "behaviour-check", ACCELERATION, "on"),
        diagnose=choice(options, "diagnose", ACCELERATION, "on"),
        factor_precision=choice(options, "factor-precision", FACTOR_PRECISIONS, "single"),
        factor_form=choice(options, "factor-form", ("best", "rows", "columns"), "best"),
        standard=folder_or_stop(one_path(options, "standard", places.standard), "standard"),
        closure=closure, scope=one_path(options, "scope", nothing),
        db=folder_or_stop(one_path(options, "db", places.db), "db"),
        base_cmf=one_path(options, "base-cmf", base_default),
        model_dir=model_dir,
        project=one_path(options, "project", places.project),
        out=out, correction_store=one_path(options, "correction-store", nothing),
        heap_hint=one(options, "heap-hint", "18G"), guard_gb=parse(Float64, one(options, "guard-gb", "3.0")),
        from_files=haskey(options, "from-files"),
        kept_code=folder_or_stop(one_path(options, "kept-code", places.kept_code), "kept-code"),
        collect=haskey(options, "collect-statements"), dry_run=haskey(options, "dry-run"),
    )
end

function main(arguments)
    positional, options = read_options(arguments; many=["name", "scenario"],
        flags=["from-files", "collect-statements", "dry-run", "version", "help"], known=OPTIONS)
    if haskey(options, "version")
        println("gtap-fast-solver ", solver_version(HERE))
        return 0
    end
    if haskey(options, "help") || isempty(arguments)
        print(HELP)
        return 0
    end
    isempty(positional) || error("unexpected argument ", positional[1], " (julia run_fast.jl --help)")
    args = settings_of(options)
    args.extra_sweeps >= 0 || error("--extra-sweeps takes a number from 0 up")
    args.refine_limit > 0.0 || error("--refine-limit takes a positive number")
    spec = SETTINGS[args.setting]
    accelerate = args.acceleration == "on"
    # stops with what a model folder holds if a file is missing, or if its compiled files are not those of its model
    # file; a folder without files of TABLO is condensed here (gtapv7.jct/gtapv7.jcs)
    model = model_files(args.model_dir, HERE)
    isfile(args.base_cmf) || error("no base command file at $(args.base_cmf)")
    own = args.closure === nothing ? args.standard : args.closure
    # the factor of the standard closure: factor\, or factor_double\ for the one in double precision; the factor by
    # rows that was added to an older preparation (factor_rows\) if there is one
    factor = factor_folder(args.standard, args.factor_precision; form=args.factor_form)
    form = factor_form(args.standard, basename(factor))
    args.factor_form in ("best", form) || error("the factor in $factor is by $form; this folder has none by ",
        args.factor_form, form == "columns" ? " (julia prepare.jl factor --scope FILE adds one by rows)" : "")
    for needed in (joinpath(args.standard, "matrix", "artifact.complete"), joinpath(args.standard, "structure.jls"),
        joinpath(own, "matrix", "artifact.complete"), joinpath(own, "structure.jls"))
        isfile(needed) || error("missing $needed: prepare the closure with prepare.jl first")
    end
    isfile(joinpath(factor, "checkpoint.complete")) || error("missing ", joinpath(factor, "checkpoint.complete"),
        args.factor_precision == "double" ?
        ": make the factor in double precision first (julia prepare.jl factor --scope FILE --factor-precision double)" :
        ": prepare the closure with prepare.jl first")
    roots = [joinpath(args.out, name) for name in args.names]
    first_root = roots[1]

    # the solver's options: the same for every scenario of the process
    settings = Pair{String,String}[
        "batch-manifest" => joinpath(first_root, "cases.csv"), "model-dir" => args.model_dir,
        "basedata" => joinpath(args.db, "basedata.har"), "parameter" => joinpath(args.db, "default.prm"),
        "native-tab" => model.tab, "native-sti" => model.sti, "native-axt" => model.table,
        "native-axs" => model.statements, "native-sets" => joinpath(args.db, "sets.har"),
        "native-matrix-cache" => joinpath(args.standard, "structure.jls"),
        "coefficient-provider" => "native", "backend" => "pardiso-gmres",
        "artifact" => joinpath(args.standard, "matrix"), "checkpoint" => factor,
        "integrator" => "gauss", "state-coordinate" => "log", "shock-path" => args.shock_path,
        "collocation-stages" => "3", "collocation-iterations" => string(spec.sweeps),
        "collocation-minimum-iterations" => "2", "collocation-scaled-tolerance" => "0.0001",
        "collocation-accelerated-endpoint" => accelerate ? "true" : "false",
        "collocation-initial-predictor" => "frozen-gauss", "collocation-dense-predictor" => "true",
        "collocation-acceleration" => accelerate ? "anderson" : "none",
        "trajectory-workers" => "1", "threads" => "8", "blas-threads" => "2",
        "pardiso-preconditioner-refinement" => "0", "gmres-tolerance" => spec.tolerance, "gmres-restart" => "32",
        "gmres-maxiter" => "120", "gmres-flexible" => "true", "gmres-warm-start" => "true",
        "gmres-recycle-depth" => "3", "gmres-recycle-scope" => "global", "gmres-reuse-workspace" => "true",
        "gmres-kept-directions" => (args.kept_directions == "on" ? KEPT_DIRECTIONS : "0"),
        "gmres-kept-directions-most" => (args.kept_directions == "on" ? KEPT_DIRECTIONS_MOST : "0"),
        "gmres-residual-norm" => "rows",
        "cge301-integrate-reports" => (args.integrated_reports == "on" ? "true" : "false"),
        "write-interval-checkpoints" => "false",
        # more sweeps for an interval that ends above the limit
        "collocation-refinement-limit" => (args.extra_sweeps > 0 ? string(args.refine_limit) : "0.0"),
        "collocation-refinement-iterations" => string(args.extra_sweeps),
    ]
    # the scenario's own options (column runner_args of the list of cases): the intervals, the closure's matrix
    case = Pair{String,String}[
        "intervals" => join(string.(spec.intervals), ","),
        "collocation-iteration-schedules" => join(fill(string(spec.sweeps), length(spec.intervals)), ","),
        "artifact" => joinpath(own, "matrix"), "native-matrix-cache" => joinpath(own, "structure.jls"),
        "gmres-warm-start-mode" => "polynomial", "gmres-warm-start-points" => "3",
        "collocation-gmres-tolerance-schedule" => spec.schedule,
        "collocation-stage-batch" => "true", "trajectory-workers" => "3", "pardiso-batch-size" => "3",
    ]
    spec.first_solve === nothing || push!(case, "collocation-frozen-predictor-tolerance" => spec.first_solve)
    if args.closure !== nothing
        # the correction is built with the factor, so each factor has its own stored correction
        suffix = (args.factor_precision == "double" ? "_double" : "") * (form == "rows" ? "_rows" : "")
        store = args.correction_store === nothing ?
            joinpath(args.out, "corrections", basename(rstrip(args.closure, ['\\', '/'])) * suffix * ".jls") :
            args.correction_store
        mkpath(dirname(store))
        push!(settings, "preconditioner-artifact" => joinpath(args.standard, "matrix"),
            "closure-low-rank-cache" => store)
        push!(case, "closure-low-rank-block-solve" => "true", "closure-low-rank-batch-size" => "20")
    end

    rows, padded = Vector{String}[], Int[]
    base = read_lines_text(args.base_cmf)
    for (name, root, scenario) in zip(args.names, roots, args.scenarios)
        mkpath(joinpath(root, "work"))
        cmf = joinpath(root, name * ".cmf")
        write_ascii(cmf, base * "\n" * read_lines_text(scenario))
        push!(padded, args.scope === nothing ? 0 : pad(cmf, args.scope))
        # the behaviour check is made by the solver process at the end of the scenario: the variables the
        # scenario shocks go with the case (joined with +; - for none); an empty field means no check there
        shocked = args.behaviour_check == "on" ? sort(collect(shocked_variables(scenario))) : nothing
        rm(joinpath(root, "results", "behaviour_check_summary.txt"); force=true)
        push!(rows, [name, cmf, joinpath(root, "work"), joinpath(root, "results"),
            join(("$key=$value" for (key, value) in case), ";"),
            shocked === nothing ? "" : (isempty(shocked) ? "-" : join(shocked, "+"))])
    end
    open(joinpath(first_root, "cases.csv"), "w") do stream
        write(stream, csv_line(["label", "scenario_cmf", "work_dir", "out_dir", "runner_args",
            "behaviour_check_shocked"]), "\r\n")
        foreach(row -> write(stream, csv_line(row), "\r\n"), rows)
    end

    trace = joinpath(first_root, "compile_trace.txt")
    if args.from_files
        launch = [JULIA, "--heap-size-hint=$(args.heap_hint)", "--threads=$(solver_threads(factor))", "--startup-file=no",
            "--project=$(args.project)", joinpath(HERE, "scripts", "run_gtap_gragg_condensed_batch.jl")]
        environment = nothing
    else
        launch = [JULIA, "--heap-size-hint=$(args.heap_hint)", "--threads=$(solver_threads(factor))", "--startup-file=no",
            "--trace-compile=$trace", "--project=$PACKAGE", joinpath(PACKAGE, "run.jl")]
        environment = ["GTAP_COMPILED_CODE" => args.kept_code]
    end
    for (key, value) in settings
        push!(launch, "--" * key, value)
    end
    log_path = joinpath(first_root, "solve.log")
    for (name, root, scenario, zeros_added) in zip(args.names, roots, args.scenarios, padded)
        write(joinpath(root, "configuration.json"), json(JsonObject([
                "name" => name, "setting" => args.setting, "shock_path" => args.shock_path,
                "acceleration" => args.acceleration, "kept_directions" => args.kept_directions,
                "factor_precision" => args.factor_precision,
                "factor_form" => form, "factor" => factor,
                "scenario" => scenario, "zero_shocks_added" => zeros_added,
                "start" => args.from_files ? "files" : "package",
                "kept_code" => args.from_files ? nothing : args.kept_code, "log" => log_path,
                "in_one_process_with" => [other for other in args.names if other != name],
                "settings" => JsonObject([key => value for (key, value) in settings]),
                "run_options" => JsonObject([key => value for (key, value) in case]), "launch" => launch,
                "launcher" => "run_fast.jl", "model" => model_label(args.model_dir, HERE),
                "solver_version" => solver_version(HERE), "extra_sweeps_allowed" => args.extra_sweeps,
                "refine_limit" => args.refine_limit,
            ]); indent=2))
    end
    if args.dry_run
        println(json(JsonObject(["dry_run" => true, "names" => args.names, "cases" => joinpath(first_root, "cases.csv"),
            "launch" => launch])))
        return 0
    end
    args.from_files || rm(trace; force=true)

    guard = start_guard(args.guard_gb)
    build_seconds = keep_seconds = collected = nothing
    kept_lines = String[]
    status, seconds = 1, 0.0
    open(log_path, "w") do log
        args.from_files || (build_seconds = prepare_package(args.project, args.kept_code, log, guard))
        started = time()
        status = run_child(launch, log; guard=guard, environment=environment)
        seconds = seconds_since(started)
        if !args.from_files && status == 0
            refresh = String[]
            if args.collect
                collected = collect_statements(trace)
                if collected > 0
                    # the list changed: build the package now, then the kept code this run used, against it
                    flush(log)
                    text = read(log_path, String)
                    refresh = sort(unique(String(found[1]) for found in eachmatch(KEPT_LOADED, text)))
                    again = prepare_package(args.project, args.kept_code, log, guard)
                    build_seconds = something(build_seconds, 0.0) + something(again, 0.0)
                end
            end
            keep_seconds, kept_lines = keep_code(args.kept_code, trace, log, guard, refresh)
        end
    end
    guard.active = false

    solves = Union{Nothing,Float64}[]
    for root in roots
        summary = joinpath(root, "results", "summary.csv")
        solve = nothing
        if isfile(summary)
            lines = split(read_lines_text(summary), '\n')
            column = findfirst(==("total_wall_seconds"), csv_fields(lines[1]))
            solve = round(parse(Float64, csv_fields(lines[2])[column]); digits=1)
        end
        push!(solves, solve)
    end

    # The acceptance check: a run whose stage residual after the last sweep of an interval is above this limit
    # finished, but its result is not accepted until a finer setting confirms it (README, "Check a run").
    threshold = args.refine_limit
    refine = String[]
    # sweeps beyond those of the setting that the intervals of each run took (collocation_convergence.csv)
    extra_taken = Int[]
    for root in roots
        convergence = joinpath(root, "results", "collocation_convergence.csv")
        taken = 0
        if isfile(convergence)
            lines = split(read_lines_text(convergence), '\n')
            column = findfirst(==("iteration"), csv_fields(lines[1]))
            column === nothing || (taken = count(line -> !isempty(strip(line)) &&
                parse(Int, csv_fields(line)[column]) > spec.sweeps, lines[2:end]))
        end
        push!(extra_taken, taken)
    end
    for (name, taken) in zip(args.names, extra_taken)
        taken > 0 && println("extra sweeps: run $name took $taken sweep", taken == 1 ? "" : "s",
            " beyond the $(spec.sweeps) of the setting, in intervals whose stage residual was above $threshold")
    end
    # the demand equations of the model in levels at the end of each run (scripts\gtap_behaviour_check.jl).  For a
    # large database the check goes through millions of values, and the modules get the usual compiler settings
    # for it (26 seconds become 11 for GTAP 12b); for a small one optimising would cost more than it saves
    # The solver process makes the check at the end of each scenario and leaves a summary; the launcher makes it
    # only for a run that has none (a run started from the script files of an older copy, a check that failed there).
    made_in_process = root -> isfile(joinpath(root, "results", "behaviour_check_summary.txt"))
    args.behaviour_check == "on" && status == 0 && any(root -> !made_in_process(root) && filesize(joinpath(root,
        "results", "julia_integrated_solution.csv")) > 5_000_000, roots) && restore_module_options!()
    behaviour = Any[]
    for (name, root, scenario) in zip(args.names, roots, args.scenarios)
        outcome = nothing
        results = joinpath(root, "results")
        if args.behaviour_check == "on" && status == 0 && made_in_process(root)
            try
                fields = split(read_lines_text(joinpath(results, "behaviour_check_summary.txt")), '\n')
                println(length(args.names) > 1 ? "run $name: " : "", fields[1])
                outcome = Pair{String,Any}["largest_gap" => tryparse(Float64, fields[2]),
                    "above_tolerance" => parse(Int, fields[3]), "tolerance" => parse(Float64, fields[6]),
                    "groups_checked" => parse(Int, fields[4]), "groups" => parse(Int, fields[5])]
            catch problem
                println("behaviour check: its summary could not be read for run $name (", sprint(showerror, problem), ")")
            end
        elseif args.behaviour_check == "on" && status == 0 &&
                isfile(joinpath(results, "julia_integrated_solution.csv")) &&
                isfile(joinpath(results, "julia_gauss_updated.har"))
            try
                shocked = shocked_variables(scenario)
                groups = GTAPBehaviourCheck.check(results, args.db, model.tab, model.sti, shocked)
                write(joinpath(results, "behaviour_check.csv"), GTAPBehaviourCheck.table(groups))
                line, largest, above = GTAPBehaviourCheck.summary(groups)
                println(length(args.names) > 1 ? "run $name: " : "", line)
                outcome = Pair{String,Any}["largest_gap" => isnan(largest) ? nothing : largest, "above_tolerance" => above,
                    "tolerance" => GTAPBehaviourCheck.TOLERANCE,
                    "groups_checked" => count(item -> item.cells > 0, groups), "groups" => length(groups)]
            catch problem
                println("behaviour check: not made for run $name (", sprint(showerror, problem), ")")
            end
        end
        push!(behaviour, outcome)
    end
    for (name, root) in zip(args.names, roots)
        accuracy = joinpath(root, "results", "collocation_accuracy.csv")
        isfile(accuracy) || continue
        lines = split(read_lines_text(accuracy), '\n')
        header = csv_fields(lines[1])
        residual_column = findfirst(==("maximum_scaled_stage_residual"), header)
        interval_column = findfirst(==("interval"), header)
        (residual_column === nothing || interval_column === nothing) && continue
        for line in lines[2:end]
            isempty(strip(line)) && continue
            fields = csv_fields(line)
            value = parse(Float64, fields[residual_column])
            value > threshold && push!(refine,
                "needs refinement: run $name, interval $(fields[interval_column]), stage residual " *
                "$(round(value; sigdigits=2)) above $threshold; confirm with a finer setting before using " *
                "the results")
        end
    end
    foreach(println, refine)
    # a run that stopped or did not settle: what the log and the database point to, and the swap to try
    diagnosis = nothing
    if args.diagnose == "on" && (status != 0 || !isempty(refine) || guard.stopped)
        restore_module_options!()
        try
            report, suggestions, _ = GTAPFailureDiagnosis.diagnose(log_path, args.db, args.scenarios;
                limit=threshold, tab=model.tab, scope=args.scope, closure=args.closure,
                guard_stopped=guard.stopped)
            println()
            print(report)
            for root in roots
                mkpath(joinpath(root, "results"))
                write(joinpath(root, "results", "diagnosis.txt"), report)
            end
            diagnosis = [JsonObject(["region" => item.region, "pattern" => item.pattern, "swap" => item.swap])
                for item in suggestions]
        catch problem
            println("diagnosis: not made (", sprint(showerror, problem), ")")
        end
    end
    foreach(println, kept_lines)
    compiled = length(compile_lines(trace))
    record = JsonObject([
        "name" => args.names[1], "setting" => args.setting, "shock_path" => args.shock_path,
        "acceleration" => args.acceleration, "kept_directions" => args.kept_directions,
        "factor_precision" => args.factor_precision, "factor_form" => form,
        "exit" => status, "process_seconds" => seconds,
        "solve_seconds" => solves[1], "results" => joinpath(first_root, "results"),
        "start" => args.from_files ? "files" : "package", "build_seconds" => build_seconds,
        "keep_seconds" => keep_seconds, "methods_compiled_in_run" => compiled == 0 ? nothing : compiled,
        "statements_collected" => collected, "model" => model_label(args.model_dir, HERE),
        "needs_refinement" => !isempty(refine), "extra_sweeps" => extra_taken[1],
        "behaviour_check" => behaviour[1], "solver_version" => solver_version(HERE),
    ])
    diagnosis === nothing || push!(record, "suggested_swaps" => diagnosis)
    if length(args.names) > 1
        push!(record, "runs" => [JsonObject(["name" => name, "solve_seconds" => solve,
            "results" => joinpath(root, "results"), "extra_sweeps" => taken, "behaviour_check" => checked])
            for (name, root, solve, taken, checked) in zip(args.names, roots, solves, extra_taken, behaviour)])
    end
    guard.stopped && println("the run was stopped by the memory guard")
    form == "columns" && status == 0 && args.factor_form == "best" &&
        !factor_form_chosen(args.standard, args.factor_precision) &&
        println("note: this folder was prepared before version 1.6.0 and has its factor by columns.  ",
            "`julia prepare.jl factor --scope FILE` tries a factor by rows, which is applied on all threads, and ",
            "keeps it beside the other if it is the better one (once; for GTAP 12b it takes as long as the ",
            "factor of the preparation did, 7 minutes on a fast machine and 30 on a 32 GB laptop, and 15.6 GB of ",
            "disk; runs then take an eighth to a quarter less time)")
    println(json(record))
    flush(stdout)
    return status
end

if started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "run_fast.jl"))
end
