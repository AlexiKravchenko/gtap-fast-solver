# The one-time preparation for the fast Julia GTAP solver.  Julia only.
#
#   julia prepare.jl standard --scope ..\scenarios\scope_standard.cmf
#       assembles the matrix of the standard closure and factorises it once
#       (GTAP 12b, 163 regions x 65 sectors: about 2 minutes and 7 minutes; 19 GB on disk)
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
# the scripts stop if the target folder already holds a matrix or a factor.  Nor is anything else that is there: a
# folder that has a file or folder of a name that the preparation writes stops the call before anything is touched
# (take_folder), unless it has the mark of a preparation of this solver that was stopped.  The folders that a call makes on
# its way (a factor in the making) have names that nothing else has, and only they are removed again.

# The compiled launcher (launcher\).  Julia compiles a script afresh at every call, and for this one that was
# most of a call on a small database: three to four seconds before and after a solver process that takes three.
# When this file is the script Julia was started with, its compiled form is loaded and run instead: the package
# in launcher\, which is this same file and launcher_common.jl, built by Julia once and again after a change of
# either (GTAP_LAUNCHER=plain in the environment: never).  If the package cannot be loaded, the file runs as
# it is.
if !@isdefined(COMPILED_LAUNCHER) && !isempty(PROGRAM_FILE) &&
        lowercase(abspath(PROGRAM_FILE)) == lowercase(@__FILE__) && get(ENV, "GTAP_LAUNCHER", "") != "plain"
    compiled_launcher = try
        pushfirst!(LOAD_PATH, joinpath(@__DIR__, "launcher"))
        Base.require(Base.PkgId(Base.UUID("2b01fda0-ab18-4007-afb7-9ab51bc9cf95"), "GTAPLauncher"))
    catch
        nothing
    end
    compiled_launcher === nothing || exit(Base.invokelatest(compiled_launcher.prepare, ARGS))
end

@isdefined(COMPILED_LAUNCHER) || include(joinpath(@__DIR__, "launcher_common.jl"))
include(joinpath(@__DIR__, "scripts", "gtap_shock_rules.jl"))
include(joinpath(@__DIR__, "setup.jl"))
include(joinpath(@__DIR__,"preparation_estimate.jl"))
include(joinpath(@__DIR__,"aggregation_advice.jl"))
include(joinpath(@__DIR__,"planning.jl"))

# Run as it is (not as the compiled launcher), the file is glue that Julia should not optimise: compiled with
# full optimisation, Julia spent 9 to 13 seconds on it at every call before the first line ran (measured for
# --version); without, about one.  The modules of scripts\ take these settings over from here, which is right
# for their small jobs at the start of a call; before one of them computes in earnest (the condensation of a
# model, the check of a run against the demand equations) restore_module_options! gives them the usual settings
# back.  The solver runs in its own process and is not concerned.
@isdefined(COMPILED_LAUNCHER) || Core.eval(@__MODULE__,
    macroexpand(Base, :(Base.Experimental.@compiler_options compile=min optimize=0 infer=no)))

# The launcher takes itself out of Windows power throttling, as it does the processes it starts: started from an
# application that is not in the foreground, its own part of a call (the start, the checks before and after the
# run) otherwise takes about twice as long.  (The compiled launcher does so in its entry.)
@isdefined(COMPILED_LAUNCHER) || lift_power_throttling(getpid())

const HERE = @__DIR__
const PACKAGE = joinpath(HERE, "package")
# Where the database and the prepared files are: paths.toml beside this file (copy paths.example.toml), see
# installation() in launcher_common.jl.  The model is the standard GTAP model that comes with the solver (folder
# model\), unless a model folder of the user is named there or with --model-dir.
const OPTIONS = ["setup", "scope", "out", "db", "model-dir", "project", "guard-gb", "factor-precision", "factor-form", "paths",
    "kept-code", "collect-statements", "version", "help", PLAN_OPTIONS...]

const HELP = """
julia prepare.jl standard --scope FILE [--out FOLDER] [options]     matrix, pattern and factor of the standard closure
julia prepare.jl closure  --scope FILE  --out FOLDER  [options]     matrix and pattern of a closure with swaps
julia prepare.jl factor   --scope FILE [--out FOLDER] [options]     one more factor for a standard closure that is
                                                                    prepared already: by rows for a folder
                                                                    prepared before version 1.6.0, or in the
                                                                    other precision

$PLAN_HELP
  --scope FILE        scope file: the closure, a Shock line for every variable element that scenarios may shock,
                      and the Swap lines of a closure with swaps.  An experiment of RunGTAP (.exp) is one for itself
  --out FOLDER        folder to write (standard and factor: by default the folder that run_fast.jl reads)
  --factor-precision single|double
                      precision of the factor (default single).  A factor in double precision is written to
                      factor_double\\ beside factor\\ and used with run_fast.jl --factor-precision double; it takes
                      about two thirds more memory and disk space (24.5 GB against 14.5 GB for GTAP 12b).  Without
                      this option, `prepare.jl standard` makes it by itself when no factor in single precision
                      passes its check solve, if it takes less than 4 GB; the runs of that folder then use it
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
  --setup auto|generic|specialized|stock   choose preparation code (default auto)
  --kept-code FOLDER  folder of the compiled model code kept between runs (a small database is prepared with it)
  --project FOLDER    Julia project to take the package versions from, if the package has no Manifest.toml
  --collect-statements   after a change of the solver's scripts: add the methods that the preparation of a small
                      database compiled to the list of methods compiled ahead (as run_fast.jl does for a run)
"""

# The files of a prepared matrix and of a stored factor, by the names the solver gives them.
const MATRIX_FILES = r"""^(metadata\.jls | artifact\.complete | (matrix|exogenous)_(colptr|rowval|nzval)\.[if](32|64) |
    global_to_(endogenous|exogenous)\.i(32|64))$"""x
const FACTOR_FILES = r"^(handle\.pds|checkpoint_metadata\.jls|checkpoint\.complete)$"
"Whether a file is the check file of a factor, as the preparation writes it (write_flat_table, gtap_prepare_steps.jl)."
function is_check_file(path)
    entries = TOML.tryparsefile(path)
    return entries isa AbstractDict && haskey(entries, "factor_precision") && haskey(entries, "perturbed_pivots")
end

# What a preparation writes into its folder: the matrix and its pattern, the factors with their logs and check files, and
# what it says of itself (tests\regression.jl looks for a name that is missing here).  In any case of the letters: to
# Windows ASSEMBLE.LOG is the file assemble.log.
const PREPARED_NAMES = r"""^(preparation\.json(\.new(_\d+)?)? | assemble\.log | structure\.jls(\.tmp\.\d+)? | guarded\.txt |
    structure_written_through_package\.txt | matrix |
    factor(_double)?(_rows)?(_trial)?(_by_rows)?(_\d+)?(\.log | _check\.toml)?)$"""xi
# the mark of a folder that a preparation writes: what is prepared, and whether it is finished
const PREPARATION_MARK = "preparation.json"

listed(names) = join(names[1:min(5, end)], ", ") * (length(names) > 5 ? " and $(length(names) - 5) more" : "")

"Stops when `folder` has anything in it but files of the names that the solver gives them."
function refuse_files_of_others(folder, files_of_the_solver)
    ispath(folder) || return nothing
    isdir(folder) || error("$folder is a file, and a preparation would make a folder of that name: name another folder with --out")
    others = filter(name -> !occursin(files_of_the_solver, name), contents(folder))
    isempty(others) || error("$folder is there already and has ", listed(others), " in it, which the solver did not write: ",
        "name another folder with --out, or move that folder away (nothing in it was touched)")
    return nothing
end

"Removes a matrix or a factor that was not finished, file by file; refuse_files_of_others has looked at it."
function clear_unfinished(folder)
    isdir(folder) || return nothing
    foreach(name -> rm(joinpath(folder, name)), readdir(folder))      # with the file that keeps the look of a folder
    rm(folder)
    return nothing
end

"Whether a process of this number runs on the machine."
still_running(process::Integer) = ccall(:uv_kill, Cint, (Cint, Cint), process, 0) == 0

"What the mark of a folder says under `key`, as text; empty without it."
function marked(out, key)
    file = joinpath(out, PREPARATION_MARK)
    isfile(file) || return ""
    found = match(Regex("\"$key\"\\s*:\\s*(?:\"([^\"]*)\"|([^\",}\\s]+))"), read(file, String))
    return found === nothing ? "" : String(something(found.captures...))
end

"Writes the mark of the folder, whole or not at all."
function mark_folder(out, entries)
    file = joinpath(out, PREPARATION_MARK)
    fresh = joinpath(out, free_name(out, PREPARATION_MARK * ".new", ("",)))
    write(fresh, json(JsonObject(entries); indent=2) * "\n")
    mv(fresh, file; force=true)
    return nothing
end

"""
Sees to it that a preparation can have the folder `out`: a new one, one that has nothing of a name that the preparation
writes, or what a preparation of this solver left there when it was stopped, which makes way.  That is known by its mark
alone, not by the names.  Anything else stops the call, before anything is touched.
"""
function take_folder(out)
    ispath(out) && !isdir(out) && error("$out is a file: name another folder with --out")
    there = filter(name -> occursin(PREPARED_NAMES, name), contents(out))
    isempty(there) && return nothing
    marked(out, "prepared_by") == "gtap-fast-solver" && marked(out, "finished") == "false" ||
        error("$out has ", listed(there), " in it, which a preparation would write to: name another folder with --out, or ",
            "move that away (nothing was touched).  What a version of the solver before 2.0.0 left when it was stopped has ",
            "to be deleted by hand")
    process = tryparse(Int, marked(out, "process"))
    process !== nothing && process != getpid() && still_running(process) && error("a preparation is being made in $out, by ",
        "process $process: wait for it to end, or name another folder with --out")
    folders = filter(name -> isdir(joinpath(out, name)), there)
    foreach(name -> refuse_files_of_others(joinpath(out, name), lowercase(name) == "matrix" ? MATRIX_FILES : FACTOR_FILES), folders)
    foreach(name -> clear_unfinished(joinpath(out, name)), folders)
    tag = marked(out, "tag")
    isempty(tag) || foreach(GTAPModelFolder.remove_folder, being_made(out, tag))
    foreach(name -> lowercase(name) == PREPARATION_MARK || rm(joinpath(out, name)), setdiff(there, folders))
    return nothing
end

"A name in `out` that nothing has, with each of the endings: `base`, or `base_2` and so on."
function free_name(out, base, endings)
    taken(name) = any(ending -> ispath(joinpath(out, name * ending)), endings)
    name, number = base, 1
    while taken(name)
        number += 1
        name = "$(base)_$number"
    end
    return name
end

"""
The folders in which the call of this `tag` makes a factor (prepare_factor, scripts\\gtap_prepare_steps.jl), if they are
there.  The tag is of one call only, so nothing else has these names.
"""
being_made(out, tag) = [joinpath(out, name) for name in contents(out) if occursin("_being_made_" * tag, name)]

# A factor in double precision is made without being asked for, in the place of one in single precision that fails its
# check, if it takes less memory and disk space than this.
const SMALL_FACTOR_GB = 4.0

"What a factor in double precision would take, by the log of one in single precision: five thirds of that."
function double_factor_gb(log)
    said = isfile(log) ? collect(eachmatch(r"factor_memory_kb=(\d+)", read(log, String))) : RegexMatch[]
    return isempty(said) ? Inf : parse(Float64, last(said)[1]) * 5 / 3 / 1.0e6
end

function main(arguments)
    positional, options = read_options(arguments; flags=["help", "version", "collect-statements", PLAN_FLAGS...], known=OPTIONS)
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
    opts=plan_options(options)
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
    # shocks that a rule gives, as in an experiment of RunGTAP, are written out for this database; then the file is read as the
    # solver will read it: a statement it would not act on stops the call here, with its line
    given_scope = scope
    scope = printed_at_end(said -> GTAPShockRules.plain_command_file(scope, db, joinpath(model, "gtapv7.tab"); log=said))
    GTAPCommandFile.exogenous_names(scope)
    GTAPCommandFile.swap_statements(scope)
    GTAPCommandFile.shock_statements(scope; repeats=true)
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
        if opts.preview
            for source in MODEL_SOURCES
                isfile(joinpath(model,source)) || error("Missing model source $source in $model")
            end
        end
        !opts.preview && isfile(joinpath(out, "matrix", "artifact.complete")) &&
            error("$out already holds a prepared matrix; choose another folder (nothing is overwritten)")
        !opts.preview && isfile(joinpath(out, "factor", "checkpoint.complete")) &&
            error("$out already holds a factor; choose another folder (nothing is overwritten)")
    end
    !opts.preview && kind != "closure" && isfile(joinpath(store, "checkpoint.complete")) &&
        error("$store already holds a factor in $precision precision by ", factor_form(out, name),
            " (nothing is overwritten)")
    # the compiled code of the model is kept for a small database, which needs a folder for it
    small = setup_default(db, model, HERE, choice(options, "setup", SETUP_MODES, "auto"))
    kept_code = one_path(options, "kept-code", places.kept_code)
    small && folder_or_stop(kept_code, "kept-code")
    guard_limit=parse(Float64, one(options,"guard-gb","3.0"))
    speed=initial_speed()
    budget=preparation_estimate(db;speed=speed,generic=small,mode=kind,precision=precision)
    pending=small && package_pending(HERE) ? 320.0*speed : 0.0
    plan=merge(budget,(seconds=budget.seconds+pending,seconds_low=budget.seconds_low+0.5*pending,
        seconds_high=budget.seconds_high+2*pending,pending=pending,
        note=pending>0 ? "Includes a provisional first package build. Paging can extend the wait." : budget.note,
        details=JsonObject(["time_scale"=>speed,"assembly_seconds"=>budget.assemble_seconds,
            "factor_seconds"=>budget.factor_seconds,"possible_scratch_gib"=>budget.scratch_gib,
            "compilation_seconds"=>pending])))
    room=budgets(out)
    extra=String[]
    if kind!="closure" && form=="best" && budget.disk_gib<=room.disk<budget.scratch_gib
        push!(extra,"An additional factor trial could need up to $(gib(budget.scratch_gib)) free.")
    end
    decision,estimate=select_plan(plan,opts,db,[scope],out,guard_limit;scope_only=true,model_dir=model,
        available=room,extra_warnings=extra,advice_options=(;speed,precision,run=false,
            welfare=false,reports=false,large_shock=false,groups=0,count=1))
    if decision!=:run
        println(json(JsonObject(["estimate_only"=>decision==:preview,"cancelled"=>decision==:stop,"estimate"=>estimate])))
        return decision==:preview ? 0 : 2
    end
    kind=="factor" || model_files(model,HERE)
    tag = String(last(split(basename(tempname()), '_')))            # of this call alone
    if kind == "factor"
        # beside a matrix that is prepared: its check file has a name that a run reads, the logs take one that is free
        check_file = joinpath(out, name * "_check.toml")
        isfile(check_file) && !is_check_file(check_file) && error("$check_file is there already and is not a check file of ",
            "the solver, which would write to it: move it away (nothing was touched)")
        refuse_files_of_others(store, FACTOR_FILES)
        # a factor is made in a folder of another name and takes this one when it is finished, so what is here without the
        # mark of a finished factor was not left by this version, and its name does not say whose it is
        unfinished = contents(store)
        isempty(unfinished) || error("$store has ", listed(unfinished), " in it and is not a finished factor: move it away, or ",
            "delete it if a version of the solver before 2.0.0 left it there when it was stopped (nothing was touched)")
        clear_unfinished(store)
        left = filter(entry -> occursin(r"^factor\w*_being_made_", entry), contents(out))
        isempty(left) || println("note: left in $out by a preparation that was stopped, and not needed: ", join(left, ", "))
    else
        take_folder(out)
        mkpath(out)
        mark_folder(out, ["prepared_by" => "gtap-fast-solver", "solver_version" => solver_version(HERE), "prepared" => kind,
            "scope" => given_scope, "database" => db, "model" => model, "finished" => false, "process" => getpid(), "tag" => tag])
    end
    trial = free_name(out, name * "_trial", ("", ".log", "_check.toml"))
    # the folder of a factor in double precision, should the one in single precision be too weak; none if the call names
    # the precision
    spare = kind == "standard" && !haskey(options, "factor-precision") ? factor_base("double") : ""

    guard = start_guard(guard_limit)
    # A small database (small_database, launcher_common.jl) is prepared through the solver package
    # (package\prepare_run.jl), with the code of the model in its generic form: compiled with the solver for the
    # standard model, kept for any other.  Nothing of the model is compiled or interpreted, which was nearly all
    # of the time of such a preparation; the matrix and the factor are made in one process.  A large database
    # keeps the worker that loads the scripts as files, a process for each step.
    # (what Julia compiled in the preparation is of interest to this call only)
    trace = joinpath(mktempdir(), "compile_trace.txt")
    worker = small ?
        [julia_program(), "--threads=4", "--startup-file=no", "--trace-compile=$trace", "--project=$PACKAGE",
            joinpath(PACKAGE, "prepare_run.jl")] :
        [julia_program(), "--threads=4", "--startup-file=no", "--project=$PACKAGE", joinpath(PACKAGE, "prepare_worker.jl")]
    environment = small ? ["GTAP_GENERATED_CODE_GENERIC" => "1", "GTAP_COMPILED_CODE" => kept_code] : nothing
    record = JsonObject(["prepared" => kind, "setup" => (small ? "generic" : "specialized"), "out" => out, "scope" => given_scope, "model" => model_label(model, HERE),
        "solver_version" => solver_version(HERE),"estimate"=>estimate])
    status = 0
    build_seconds = keep_seconds = collected = nothing
    kept_lines = String[]
    # the solver package is built before the first step that runs through it (after a change of the scripts)
    function ensure_package(log)
        small || return nothing
        built = tracked_setup(()->prepare_package(HERE,project,kept_code,log,guard),pending,opts.mode)
        built === nothing || (build_seconds = something(build_seconds, 0.0) + built)
        return nothing
    end
    # the environment of the solver package is written once, before the first step that needs it
    function ensure_environment(log)
        isfile(joinpath(PACKAGE, "Manifest.toml")) && return nothing
        made = run_child([julia_program(), "--startup-file=no", joinpath(PACKAGE, "make_environment.jl"), project], log;
            guard=guard)
        made == 0 || error("the environment of the solver package could not be written (see the log in $out)")
        return nothing
    end
    if kind != "factor"
        open(joinpath(out, "assemble.log"), "w") do log
            ensure_environment(log)
            ensure_package(log)
            started = time()
            # small and standard: the worker also makes the factor (and the trial by columns after a perturbed
            # pivot) before it ends; each step writes the log it has in a preparation step by step
            steps = small && kind == "standard" ?
                vcat(["small", model, db, scope, out, precision, form, name, trial, tag], filter(!isempty, [spare])) :
                ["assemble", model, db, scope, out]
            duration=small && kind=="standard" ? budget.seconds : budget.assemble_seconds
            status=tracked_child(vcat(worker,steps),log,joinpath(out,"assemble.log"),[duration],[0],0.0,
                opts.mode,guard,environment;kind=:assemble)
            push!(record, "assemble_exit" => status, "assemble_seconds" => seconds_since(started))
            if small && status == 0
                if haskey(options, "collect-statements")
                    collected = collect_statements(HERE, trace)
                    collected > 0 && ensure_package(log)
                end
                # the generic code of a model that is met for the first time is compiled and kept here, once
                # for all small databases of that model, so that no run has to
                keep_seconds, kept_lines = keep_code(HERE, kept_code, trace, log, guard;mode=opts.mode,estimate=17*speed)
            end
        end
    end
    assembled = isfile(joinpath(out, "matrix", "artifact.complete")) && isfile(joinpath(out, "structure.jls"))
    push!(record, "matrix_complete" => assembled)
    factor_log = Ref(joinpath(out, name * ".log"))           # what is looked at when the factor fails
    # what the solver guards by itself in this database (a region that does not export a commodity, and the like)
    guarded = assembled ? guarded_note(out) : nothing
    guarded === nothing || (println("note: this database lacks flows the model counts on, and the solver guards ",
        "them itself: ", guarded, " (", joinpath(out, "guarded.txt"), ")"); push!(record, "guarded" => guarded))
    if status == 0 && assembled && kind != "closure"
        # each factor has a log of its own name (factor.log, factor_double.log, factor_rows.log), so that the log
        # of the first factor stays, and one that is there is not written over (factor_rows_2.log)
        own_logs = Dict{String,String}()
        log_of(folder) = get(own_logs, folder, joinpath(out, folder * ".log"))
        new_log(base) = joinpath(out, free_name(out, base, (".log",)) * ".log")
        function keep_log(folder, base)                   # gives the log of a factor another name
            isfile(log_of(folder)) && mv(log_of(folder), new_log(base))
            delete!(own_logs, folder)
            return nothing
        end
        function factorize(in_precision, as_form, folder)
            # made already by the worker of a small database
            isfile(joinpath(out, folder, "checkpoint.complete")) && isfile(joinpath(out, folder * "_check.toml")) &&
                return 0
            exit_code = 1
            own_logs[folder] = new_log(folder)
            open(own_logs[folder], "w") do log
                ensure_environment(log)
                ensure_package(log)
                exit_code=tracked_child(vcat(worker,["factor",scope,out,in_precision,as_form,folder,tag]),log,
                    own_logs[folder],[budget.factor_seconds],[0],0.0,opts.mode,guard,environment;kind=:factor)
            end
            return exit_code
        end
        # whether a factor that was not made is one that failed its check solve: that says something of the factor
        failed_check(folder) = isfile(log_of(folder)) && occursin("check solve", read(log_of(folder), String))
        # what the check solve of a stored factor says of its quality: perturbed pivots, iterations
        function quality(folder)
            file = joinpath(out, folder * "_check.toml")
            isfile(file) || return nothing
            check = TOML.parsefile(file)
            return (perturbed=Int(get(check, "perturbed_pivots", 0)), iterations=Int(get(check, "iterations", 0)))
        end
        # a factor this call made (its folder was not there before) and does not keep; its check file stays when it
        # records a trial
        discard(folder; keep_check=false) = (GTAPModelFolder.remove_folder(joinpath(out, folder));
            keep_check || rm(joinpath(out, folder * "_check.toml"); force=true))
        # The factor in the folder `name`: by rows or by columns, the better of the two where `form` leaves it open (the one
        # that is tried beside it has the folder `trial`).  Returns the exit code, the form, and why if there was a choice
        function make_factor(in_precision, name, trial)
            local status, kept, why                       # and not those of the caller
            made = form == "columns" ? "columns" : "rows"
            status = factorize(in_precision, made, name)
            kept, why = made, nothing
            failed_by_rows = "the factor by rows failed its check solve (it is not kept)"
            if status != 0 && form == "best" && failed_check(name)
                # A factor that fails its check solve is not left behind.  By rows it can fail where by columns it
                # passes: the pivots come in another order.  So the other form is made.
                if adding
                    # a folder of before keeps the factor by columns it has
                    status, kept, why = 0, "columns", failed_by_rows * ": nothing was added"
                else
                    keep_log(name, name * "_by_rows")
                    status = factorize(in_precision, "columns", name)
                    status == 0 && ((kept, why) = ("columns", failed_by_rows * "; the factor by columns passes it and is kept"))
                end
            elseif status == 0 && form == "best" && !adding && factor_form(out, name) == "columns"
                # the worker of a small database met the same and made the factor by columns itself
                kept, why = "columns", failed_by_rows * "; the factor by columns passes it and is kept"
            elseif status == 0 && form == "best"
                own = quality(name)
                if adding
                    # a folder of before: its factor by columns stays if it is the better preconditioner
                    there = quality(factor_base(in_precision))
                    if own !== nothing && there !== nothing && own.iterations > there.iterations
                        discard(name; keep_check=true)      # the record that the other form was tried
                        kept = "columns"
                        why = "the factor by columns of this folder is the better preconditioner for this database (" *
                            "$(there.iterations) iterations in the check solve against $(own.iterations) by rows): " *
                            "nothing was added"
                    end
                elseif own !== nothing && own.perturbed > 0
                    # a perturbed pivot costs iterations in every solve: see whether the other form has none
                    if factorize(in_precision, "columns", trial) == 0
                        other = quality(trial)
                        # the better preconditioner: fewer iterations in the check solve; with as many (in double
                        # precision both forms can pass the check without one), fewer perturbed pivots.  A perturbed
                        # pivot the check solve does not feel still spoils the correction of a closure with swaps.
                        if other !== nothing && (other.iterations < own.iterations ||
                                (other.iterations == own.iterations && other.perturbed < own.perturbed))
                            discard(name)
                            GTAPModelFolder.rename_folder(joinpath(out, trial), joinpath(out, name))
                            mv(joinpath(out, trial * "_check.toml"), joinpath(out, name * "_check.toml"))
                            # the logs follow: that of the factor that is kept under its name, the other beside it
                            keep_log(name, name * "_by_rows")
                            keep_log(trial, name)
                            kept = "columns"
                            why = "the factor by rows has $(own.perturbed) perturbed pivot" * (own.perturbed == 1 ? "" : "s") *
                                " and its check solve needs $(own.iterations) iterations, the factor by columns " *
                                (other.iterations < own.iterations ? "$(other.iterations)" :
                                 "as many with $(other.perturbed == 0 ? "none" : string(other.perturbed)) perturbed") *
                                ": the factor by columns is kept"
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
            return status, kept, why
        end
        started = time()
        # (by the worker of a small database, which goes on to double precision by itself)
        in_double = !isempty(spare) && isfile(joinpath(out, spare, "checkpoint.complete"))
        status, kept, why = in_double ? (1, "", nothing) : make_factor(precision, name, trial)
        if in_double || !isempty(spare) && status != 0 && failed_check(name) && double_factor_gb(log_of(name)) < SMALL_FACTOR_GB
            precision, name, trial, store = "double", spare, spare * "_trial", joinpath(out, spare)
            status, kept, choice_of_form = make_factor(precision, name, trial)
            why = "in single precision none passes its check solve; " * (status != 0 ? "nor does one in double precision" :
                "one in double precision does, and the runs of this folder take it (" * name * "\\)") *
                (choice_of_form === nothing ? "" : "; " * choice_of_form)
        end
        why === nothing || println("factor: ", why)
        factor_log[] = log_of(name)
        push!(record, "factor_precision" => precision, "factor_form" => kept,
            "factor_folder" => (adding && kept == "columns" ? factor_base(precision) : name),
            "factor_exit" => status, "factor_seconds" => seconds_since(started))
        factor_done = isfile(joinpath(store, "checkpoint.complete")) || (adding && kept == "columns")
        push!(record, "factor_complete" => factor_done)
    end
    guard.active = false
    guard.stopped && println("the preparation was stopped by the memory guard")
    # a factor in the making when its process was stopped (by the guard, say): made by this call, and of no use.  Not one
    # with checkpoint.complete: it has passed its check, and only its name is missing (rename_folder,
    # scripts\gtap_model_folder.jl)
    for folder in being_made(out, tag)
        isfile(joinpath(folder, "checkpoint.complete")) && continue
        try
            GTAPModelFolder.remove_folder(folder)
        catch problem
            println("note: ", sprint(showerror, problem))
        end
    end
    foreach(println, kept_lines)
    build_seconds === nothing || push!(record, "build_seconds" => build_seconds)
    keep_seconds === nothing || push!(record, "keep_seconds" => keep_seconds)
    collected === nothing || push!(record, "statements_collected" => collected)
    done = assembled && (kind == "closure" || isfile(joinpath(store, "checkpoint.complete")) ||
        (adding && get(Dict(record), "factor_form", "") == "columns" && get(Dict(record), "factor_exit", 1) == 0))
    if !(status == 0 && done)
        # what the logs of a failed preparation point to (scripts\gtap_failure_diagnosis.jl), where it is known
        logs = join([read(path, String) for path in (joinpath(out, "assemble.log"), factor_log[]) if isfile(path)], "\n")
        known = GTAPFailureDiagnosis.known_errors(logs; scenarios=[scope], scope=scope, guard_stopped=guard.stopped)
        println()
        if isempty(known)
            # the error as the log has it
            failure = match(r"ERROR: (?:LoadError: )?([^\r\n]+)", logs)
            println("the preparation failed", failure === nothing ? "" : ": " * failure[1], " (its logs are in $out)")
        else
            println("DIAGNOSIS OF THE PREPARATION")
            foreach(println, known)
        end
    end
    kind != "factor" && status == 0 && done && mark_folder(out, vcat(["prepared_by" => "gtap-fast-solver"], record,
        ["database" => db, "finished" => true]))
    println(json(record))
    return status == 0 && done ? 0 : 1
end

if !@isdefined(COMPILED_LAUNCHER) && started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "prepare.jl"))
end
