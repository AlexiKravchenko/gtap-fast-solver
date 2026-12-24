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
#   accurate   4 intervals x 3 sweeps; linear solves of the first sweep to 1e-6, later sweeps to 1e-8 (the
#              residual with every equation divided by the size of its row)
#   fast       4 intervals x 2 sweeps, the second to 1e-7 (gaps up to 0.002 percentage point)
#   reference  8 intervals x 6 sweeps (an interval stops sooner once its residuals are below 0.0001): the finer
#              run that the other two are judged by; about four times the work of "accurate"
#   Below 10,000 unknowns the first sweep has the tolerance of the later ones (stages_in_turn, launcher_common.jl)
# Options that change the method
#   --shock-path geometric|level    how a shock grows from nothing to its full size: at a constant rate of growth
#                                   (the default) or on a straight line in levels, as GEMPACK moves it.  The
#                                   solution is the same; results added up along the path (welfare decomposition,
#                                   price and quantity indices) differ a little
#   --welfare off|on                the welfare decomposition: what brought the equivalent variation of each
#                                   region, down to each tax on each flow, in welfare.har (RunGTAP's welfare view
#                                   and ViewHAR read it) and by region in welfare_by_region.csv, with volume.har
#                                   and every contribution variable in the solution file.  Off by default.  Its
#                                   parts are sums along the path of the shocks, which is then a straight line in
#                                   levels (level) unless --shock-path says otherwise
#   --subtotals on|off              results by group of shocks, for a scenario file with Subtotal statements
#                                   (`Subtotal tms("Food","SSA","EU") = EU tariff on food ;`): every result split
#                                   into what each group of shocks brought, in subtotals.csv; with --welfare on a
#                                   welfare file for each group as well.  On by default; a file without the
#                                   statement costs nothing, one with it a set of linear solves for each group at
#                                   every stage of the path.  These parts are sums along the path too, so the
#                                   shocks take the level path unless --shock-path says otherwise
#   --acceleration off|on           the acceleration step at the last sweep of an interval; off by default
#   --kept-directions on|off        the linear solves of a run leave the directions they found to later solves:
#                                   half the applications of the factor on GTAP 12b at the same tolerance of the
#                                   residual, for about 3 GB more memory.  On by default
# An option that changes the work of the linear solves, not the method
#   --factor-precision single|double   which factor of the standard closure serves as preconditioner: the one in
#                                   single precision (the default, if the folder has one; 14.5 GB for GTAP 12b, a run
#                                   fits in 64 GB of memory) or the one in double precision (about 24.5 GB; made with
#                                   `prepare.jl factor --factor-precision double`; for a machine with more memory).
#                                   Every linear solve is tested against the matrix in double precision either
#                                   way, so the results agree to the tolerance of the solves; what differs is the
#                                   number of iterations and the time of each.
# What is needed, prepared once with prepare.jl: the assembled matrix, its pattern and the factor of the standard
# closure (--standard) and, for a closure with swaps, its assembled folder (--closure).
# Results: <out>\<name>\results; log: <out>\<name>\solve.log (with several scenarios: in the folder of the first).
# A run takes the place of an earlier run of the name: the files the solver wrote there go when the new run has its
# results, and wait in <out>\<name>\replaced_run until then.  Any other file stays.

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
    compiled_launcher === nothing || exit(Base.invokelatest(compiled_launcher.run_fast, ARGS))
end

@isdefined(COMPILED_LAUNCHER) || include(joinpath(@__DIR__, "launcher_common.jl"))
include(joinpath(@__DIR__, "scripts", "gtap_shock_rules.jl"))
include(joinpath(@__DIR__, "setup.jl"))
include(joinpath(@__DIR__, "preparation_estimate.jl"))
include(joinpath(@__DIR__, "aggregation_advice.jl"))
include(joinpath(@__DIR__, "planning.jl"))
include(joinpath(@__DIR__, "calibration.jl"))
include(joinpath(@__DIR__, "run_estimate.jl"))
include(joinpath(@__DIR__, "low_memory.jl"))
include(joinpath(@__DIR__, "reduced_cache.jl"))
include(joinpath(@__DIR__, "run_cleanup.jl"))
include(joinpath(@__DIR__, "session.jl"))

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
const OPTIONS = ["setup", "calibrate", "stage-mode", "expected-runs", "name", "scenario", "setting", "shock-path", "acceleration", "kept-directions", "factor-precision", "factor-form", "standard",
    "closure", "scope", "db", "base-cmf", "model-dir", "project", "out", "correction-store", "heap-hint", "guard-gb",
    "from-files", "kept-code", "keep-work", "memory-mode", "collect-statements", "dry-run", "paths", "integrated-reports", "extra-sweeps",
    "refine-limit", "behaviour-check", "diagnose", "welfare", "subtotals", "session", "version", "help", PLAN_OPTIONS...]

const HELP = """
julia run_fast.jl --name NAME [NAME ...] --scenario FILE [FILE ...] [options]

$PLAN_HELP
  An estimate needs no --name. Without preparation it includes a provisional preparation budget.

  --setup auto|generic|specialized|stock   code selection (default auto, stock uses the old size rule)
  --calibrate auto|now|off  reuse or measure local timings, force a paired pilot, or bypass timing profiles
  --expected-runs N         similar cases planned, including this batch (default number of scenarios)
  --stage-mode auto|sequential|batched    optional scheduling override above the one-thread range
  --memory-mode auto|standard|reduced    choose a smaller cached factor under memory pressure (default auto)
                            reduced defaults to sequential stages and 8G. A saved reduced factor
                            can also run with --stage-mode batched and a default 12G hint
  --name NAME ...           name of the run (its folder under --out; a run takes the place of an earlier one of
                            the name); several names, with as many scenario files, run one after another in one
                            solver process
  --session                 read the commands from standard input, one a line, with the options of this list, and keep
                            the solver loaded between them: for one scenario after another on a small database.
                            Options given with it hold for every command.  `release` ends the solver process, before a
                            prepared folder is deleted; `quit` or the end of the input ends the session
  --scenario FILE ...       scenario file: the swaps and shocks, in GEMPACK's command-file language; an experiment
                            of RunGTAP (.exp) is one, its shocks by target%, rate%, select or uniform included
  --scope FILE              scope file of the prepared matrix; the scenario is padded to it with zero shocks
  --closure FOLDER          prepared closure with swaps (matrix\\, structure.jls); omit for the standard closure
  --setting accurate|fast|reference   4 intervals x 3 sweeps (default), 4 x 2, or 8 x 6 (a reference run)
  --shock-path geometric|level   path of the shocks: growth at a constant rate, or a straight line in levels
  --welfare off|on          the welfare decomposition: welfare.har, volume.har, the contributions to the EV of
                            each region (welfare_by_region.csv), every contribution variable (cnt*) in the
                            solution file and the check of their sums (default off).  The shocks then take the
                            level path unless --shock-path is given.  A model of your own has to keep the sets,
                            variables and formulas of the welfare section of GTAP v7
  --subtotals on|off        results by group of shocks, when the scenario file has Subtotal statements
                            (`Subtotal tms("Food","SSA","EU") = EU tariff on food ;`): subtotals.csv, and with
                            --welfare on a welfare file for each group (default on; off leaves the statements
                            unread).  Such a scenario takes the level path unless --shock-path is given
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
  --factor-precision single|double   the factor of the standard closure to use: in single precision (factor\\) or in
                            double precision (factor_double\\, made with prepare.jl factor --factor-precision
                            double; about 24.5 GB for GTAP 12b, for more than 64 GB of memory).  Without the
                            option: in single precision, or the other where the folder has that one only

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
  --keep-work               retain native scratch files even after a successful run (for debugging)
  --dry-run                 write the command files and the settings of the run, print the launch command, start
                            nothing (refused under the name of a run that is there: it removes nothing; and for a
                            model of your own that is not condensed as it stands: prepare it first)
  --version                 print the version of the solver (file VERSION; CHANGELOG.md says what it added)
"""

# --- the scenario's command file ---------------------------------------------------------------------------------

# The statements are read by scripts\gtap_command_file.jl, as the solver reads them: a Shock statement the solver
# would not act on, or a component shocked twice, stops the launcher with the line.

"The variables a scenario file shocks by something other than zero (lower case)."
shocked_variables(scenario) =
    Set{String}(shock.variable for shock in GTAPCommandFile.shock_statements(scenario) if shock.value != 0.0)

"""
Shock statements of a command file: key (variable, labels) in the order of the file => its left-hand side.  A
scope file only names the components a scenario may shock (`scope=true`): one named twice there is taken once.
"""
function shock_columns(path; scope=false)
    keys, columns = Tuple{String,Vector{String}}[], Dict{Tuple{String,Vector{String}},String}()
    for shock in GTAPCommandFile.shock_statements(path; repeats=scope)
        key = (shock.variable, lowercase.(shock.labels))
        push!(keys, key)
        columns[key] = shock.target
    end
    return keys, columns
end

"""
The zero shocks that bring a scenario to the width of its scope: a line for every shock column of the scope that the
scenario leaves out.  Stops on a shock outside the scope.
"""
function zero_shocks(scenario_cmf, scope_cmf)
    scope_keys, scope = shock_columns(scope_cmf; scope=true)
    own_keys, _ = shock_columns(scenario_cmf)
    own = Set(own_keys)
    in_scope = Set(scope_keys)
    outside = [key for key in own_keys if !(key in in_scope)]
    isempty(outside) || error("the scenario shocks a variable outside the scope file ", scope_cmf, ": ",
        join([string(key[1], "(", join(key[2], ","), ")") for key in outside[1:min(5, end)]], ", "),
        length(outside) > 5 ? " and $(length(outside) - 5) more" : "",
        ".  Add a Shock line for each to the scope file (any value) and prepare again with prepare.jl, " *
        "into a new folder; a prepared matrix carries the shock columns of its scope only")
    return ["Shock $(scope[key]) = 0;\n" for key in scope_keys if !(key in own)]
end

"Text of a command file.  Stops, with the line, on a character outside ASCII: the command file of a run is plain text."
function plain_text(path)
    text = read_lines_text(path)
    for (number, line) in enumerate(split(text, '\n'))
        isascii(line) || error("line $number of $path has a character outside ASCII (`", strip(line), "`): the ",
            "command file of a run is plain text; write a straight apostrophe for a curly one, and the like")
    end
    return text
end

"The command file of a run: the base command file, the scenario and its zero shocks."
command_text(base, scenario, zeros_added) = base * "\n" * plain_text(scenario) * (isempty(zeros_added) ? "" :
    "\n! zero shocks for the remaining shock columns of the assembly scope\n" * join(zeros_added))

# --- the run -------------------------------------------------------------------------------------------------------

"""
A run solves the closure of the base command file with the Swap statements of the scenario.  A scenario file with
Exogenous lists of its own has to hold that closure (a whole command file of GEMPACK, say); another one would be
read as none of the two.
"""
function refuse_other_closure(scenarios, base_cmf)
    base = GTAPCommandFile.exogenous_names(base_cmf)
    for scenario in scenarios
        own = GTAPCommandFile.own_closure(scenario)
        (own === nothing || own == base) && continue
        only_own, only_base = sort!(collect(setdiff(own, base))), sort!(collect(setdiff(base, own)))
        listed(names) = isempty(names) ? "none" : join(names[1:min(12, end)], " ") * (length(names) > 12 ? " ..." : "")
        error("the Exogenous list of $scenario is not the closure of $base_cmf (only in the scenario: ",
            listed(only_own), "; only in the base: ", listed(only_base), ").  The solver runs the closure of the ",
            "base file with the Swap statements of the scenario: leave the list out and write the differences as ",
            "Swap statements, in the scope file too")
    end
    return nothing
end

# A scenario file with Subtotal statements.
has_subtotals(path) = !isempty(GTAPCommandFile.subtotal_statements(path))

# Whether a scenario adds results up along the path of its shocks: the welfare decomposition, or groups of shocks.
along_path(options, scenario) = choice(options, "welfare", ACCELERATION, "off") == "on" ||
    (choice(options, "subtotals", ACCELERATION, "on") == "on" && has_subtotals(scenario))

"What a run writes into its folder beside results\\ and work\\."
run_files(name) = (name * ".cmf", "cases.csv", "configuration.json", "solve.log", "compile_trace.txt",
    "batch_timings.csv", "cases_batch_timings.csv")

# What a run writes into results\, this version and every one before it.  A file that is missing here would stay
# when a run takes the place of an earlier one (tests\regression.jl looks for one).
const RESULT_FILES = Set(["julia_integrated_solution.csv", "integrated_solution_limitations.txt", "summary.csv",
    "setup_timings.csv", "nonlinear_passes.csv", "collocation_accuracy.csv", "collocation_convergence.csv",
    "interval_accuracy.csv", "rk_step_accuracy.csv", "gragg_convergence.csv", "behaviour_check.csv",
    "behaviour_check_summary.txt", "diagnosis.txt", "welfare.har", "volume.har", "welfare_by_region.csv",
    "welfare_checks.csv", "welfare_summary.txt", "subtotals.csv", "subtotal_groups.csv", "subtotals_summary.txt",
    "qfe.csv", "qxs.csv", "closure_control.csv", "closure_stages.csv"])
const NUMBERED_RESULT_FILES =
    r"^(julia_[a-z0-9]+_updated\.har|welfare_subtotal_[0-9]+\.har|checkpoint_interval_[0-9]+\.(har|jls))$"
is_result_file(name) = name in RESULT_FILES || occursin(NUMBERED_RESULT_FILES, name)

"Those of `names` that `root` has: files, and folders with something in them."
present(root, names) =
    [name for name in names if isfile(joinpath(root, name)) || !isempty(contents(joinpath(root, name)))]

"Whether the launcher, of any version, wrote the folder of a run: it leaves its configuration there."
function written_by_launcher(root)
    file = joinpath(root, "configuration.json")
    return isfile(file) && occursin(r"\"launcher\"\s*:\s*\"run_fast", read(file, String))
end

"""
Whether a run, and not a dry run alone, was asked for in a folder of the launcher: what it left is there, or its
configuration says so (that of a run that was not started, because one before it in the call stopped the process).
"""
has_run(root) = !isempty(present(root, ("solve.log", "results", "work"))) ||
    occursin(r"\"dry_run\"\s*:\s*false", read(joinpath(root, "configuration.json"), String))

# Where the files of an earlier run of the name wait until the run that takes its place has its results.
const REPLACED = "replaced_run"
# Where a run that ended after that one waits while the next run of the name is made (put_aside).
const ATTEMPT = "replaced_attempt"

"""
A run has a folder of its own, <out>\\<name>: a new one, or that of an earlier run of the name, whose place it takes
(put_aside).  This stops the call, before anything is touched, on a folder that the solver did not write
and that has something a run would write to (a results\\ or work\\ of another program, a scenario file of that
name), and for a dry run on a name that has been run: a dry run starts nothing and replaces nothing but the files
of another dry run.
"""
function refuse_folder(root, name; dry_run=false)
    ispath(root) && !isdir(root) && error("$root is a file: give the run another --name, or another --out")
    for waiting in joinpath.(root, (REPLACED, ATTEMPT))
        (isdir(waiting) ? isempty(contents(waiting)) || written_by_launcher(waiting) : !ispath(waiting)) || error("$waiting was ",
            "not written by this solver, and a run would keep the files of an earlier run of its name there: give the run ",
            "another --name, or another --out")
    end
    if !written_by_launcher(root)
        there = present(root, (run_files(name)..., "results", "work"))
        isempty(there) || error("$root was not written by this solver and has ", join(there, ", "), " in it, which ",
            "a run would write to: give the run another --name, or another --out")
    elseif dry_run && has_run(root)
        error("a run named $name is in $root, and a dry run would replace its command files and its configuration: ",
            "give the dry run another --name")
    end
    return nothing
end

"The files that a run of the name left in `root`, by their paths in it: those of its folder and its results."
left_by_run(root, name) = vcat([file for file in run_files(name) if isfile(joinpath(root, file))],
    joinpath.("results", filter(is_result_file, contents(joinpath(root, "results")))))

"Removes what a run of the name left in `folder`, by the names of its files; the configuration last, or not (`keep_mark`)."
function remove_run(folder, name; keep_mark=false)
    mark = "configuration.json"
    foreach(file -> file == mark || rm(joinpath(folder, file); force=true), left_by_run(folder, name))
    keep_mark || rm(joinpath(folder, mark); force=true)
    return nothing
end

"""
Whether a run has its results: summary.csv, which it writes last, is there and whole, and the solution file has the rows
that it says.  One that is empty or cut off (a full disk, a power cut) is none: what the run replaces must not go for it.
"""
function has_results(root)
    summary, solution = (joinpath(root, "results", name) for name in ("summary.csv", "julia_integrated_solution.csv"))
    isfile(summary) && isfile(solution) || return false
    text = read(summary, String)
    lines = [csv_fields(line) for line in split(text, r"\r?\n"; keepempty=false)]
    endswith(text, '\n') && length(lines) == 2 && length(lines[1]) == length(lines[2]) || return false
    record = Dict(zip(lines[1], lines[2]))
    tryparse(Float64, get(record, "total_wall_seconds", "")) === nothing && return false
    # (versions before 2.0.0 do not say how many rows the solution has)
    return !haskey(record, "solution_rows") || tryparse(Int, record["solution_rows"]) == countlines(solution) - 1
end

"""
Makes way for a run in the folder of an earlier run of its name: read as this run's, a welfare file, the parts of groups of
shocks or a diagnosis of before would be wrong.  The files of a run that ended are put aside, into replaced_run\\, until
this run has its results and has passed its checks (settle_replaced): a call that fails takes nothing away.  Where a run
waits there already, the run that ended after it did not pass its checks; it is put aside too, into replaced_attempt\\,
until this run has its results.  Those of a run that did not end are removed, and what waits then stays where it is; those of
one whose results are not whole are put aside if nothing is there.  Only files the solver wrote are moved or removed, by
their names; anything else in the folder stays.  The configuration stays in its place until it is written over, since it
says whose folder this is.  Returns whether there were results, and what stays in results\\.
"""
function put_aside(root, name)
    results, waiting, attempt = joinpath(root, "results"), joinpath(root, REPLACED), joinpath(root, ATTEMPT)
    there = contents(results)
    ours = filter(is_result_file, there)
    moved = Pair{String,String}[]
    place = ""
    # the files of the run of this folder into another, from which those of a run before it go first
    function set_aside(into)
        place = into
        remove_run(into, name)                               # of a run before that one
        mkpath(joinpath(into, "results"))
        cp(joinpath(root, "configuration.json"), joinpath(into, "configuration.json"); force=true)
        for file in left_by_run(root, name)
            file == "configuration.json" && continue
            move_file(joinpath(root, file), joinpath(into, file))
            push!(moved, joinpath(root, file) => joinpath(into, file))
        end
    end
    try
        if !has_results(waiting) && (has_results(root) ||
                isfile(joinpath(results, "summary.csv")) && !written_by_launcher(waiting))
            set_aside(waiting)
        elseif has_results(root)
            # A run waits already, kept because the run that ended after it did not pass its checks.  That run has
            # whole results too, and they were removed here, before the next run had any: one that then failed or
            # was stopped had taken them.
            set_aside(attempt)
        else
            remove_run(root, name; keep_mark=true)
        end
    catch problem
        # as it was: the files that were moved go back
        foreach(((from, to),) -> move_file(to, from), reverse(moved))
        # (and the folder they were to wait in: left empty, it would be taken for a folder of another program)
        isempty(place) || try remove_waiting(place, name) catch; end
        error("the files of the earlier run named $name in $root cannot be moved (", sprint(showerror, problem),
            "): close the program that has a file of it open, or give the run another --name")
    end
    return !isempty(ours), setdiff(there, ours)
end

"Removes what a run of the name left where it waited, and the folder when nothing else is in it."
function remove_waiting(folder, name)
    remove_run(folder, name)
    foreach(place -> isdir(place) && isempty(contents(place)) && rm(place; recursive=true),
        (joinpath(folder, "results"), folder))
    return nothing
end

"The same, after a run: one that cannot be removed is said to be there, and is not needed."
function discard_waiting(folder, name)
    try
        remove_waiting(folder, name)
    catch problem
        println("note: the files of the earlier run named $name in $folder could not be removed (",
            sprint(showerror, problem), "); they are not needed")
    end
    return nothing
end

"""
After a run: the run that ended before it and waited in replaced_attempt\\ goes when this one has its results; the run in
replaced_run\\ goes when this one has its results and has passed its checks (`accepted`).  What stays is said, with where it is.
"""
function settle_replaced(root, name, accepted=true)
    waiting, attempt = joinpath(root, REPLACED), joinpath(root, ATTEMPT)
    whole = has_results(root)
    if written_by_launcher(attempt)
        whole ? discard_waiting(attempt, name) :
            println("run $name has no results; those of the run before it are kept in $attempt")
    end
    written_by_launcher(waiting) || return nothing
    if !whole || !accepted
        println("run $name ", whole ? "did not pass all checks" : "has no results",
            "; those of the earlier run of this name are kept in $waiting")
        return nothing
    end
    discard_waiting(waiting, name)
    return nothing
end

function settings_of(options)
    names = get(options, "name", String[])
    scenarios = [normpath(path) for path in get(options, "scenario", String[])]
    if isempty(names) && (haskey(options,"estimate-only") || haskey(options,"suggest-map"))
        names=["preview_$i" for i in eachindex(scenarios)]
    end
    isempty(names) && error("--name is required (julia run_fast.jl --help)")
    isempty(scenarios) && error("--scenario is required (julia run_fast.jl --help)")
    length(names) == length(scenarios) || error("one --scenario file for every --name")
    # a name is the name of a folder under --out (Windows takes no account of case in it, nor of a dot or a space at
    # its end)
    allunique(lowercase.(names)) || error("the names must differ")
    foreach(name -> occursin(r"^[^\\/:*?\"<>|]*[^\\/:*?\"<>|. ]$", name) ||
        error("--name $name: the name of a run is the name of its folder, and this cannot be one"), names)
    foreach(path -> isfile(path) || error("no scenario file at $path"), scenarios)
    closure = one_path(options, "closure", nothing)
    places = installation(HERE, one_path(options, "paths", nothing))
    out = folder_or_stop(one_path(options, "out", places.out), "out")
    # the model: the one that comes with the solver unless a folder is named; a folder named for this call brings
    # its own base command file if it has one
    model_dir = one_path(options, "model-dir", places.model_dir)
    base_default = haskey(options, "model-dir") ? base_cmf_of(model_dir, HERE) : places.base_cmf
    standard = folder_or_stop(one_path(options, "standard", places.standard), "standard")
    db = folder_or_stop(one_path(options, "db", places.db), "db")
    # shocks that a rule gives, as in an experiment of RunGTAP, are written out for this database, once for a file that is
    # scenario and scope; from here on the files are read as the solver will read them: a statement it would not act on
    # stops the call here, with its line
    given_scenarios, given_scope = scenarios, one_path(options, "scope", nothing)
    plain = Dict{String,String}()
    in_plain(path) = get!(() -> printed_at_end(said -> GTAPShockRules.plain_command_file(path, db,
        joinpath(model_dir, "gtapv7.tab"); log=said)), plain, normpath(abspath(path)))
    scenarios = in_plain.(given_scenarios)
    for path in scenarios
        GTAPCommandFile.shock_statements(path)
        GTAPCommandFile.swap_statements(path)
    end
    expected = tryparse(Int, one(options, "expected-runs", string(length(names))))
    expected !== nothing && expected >= length(names) || error("--expected-runs must be an integer at least as large as this batch")
    return (
        setup=choice(options,"setup",SETUP_MODES,"auto"),
        memory_mode=choice(options,"memory-mode",MEMORY_MODES,"auto"),
        stage_mode=choice(options,"stage-mode",STAGE_MODES,"auto"),
        calibrate=choice(options,"calibrate",("auto","now","off"),"auto"), expected=expected,
        names=names, scenarios=scenarios, given_scenarios=given_scenarios,
        setting=choice(options, "setting", sort(collect(keys(SETTINGS))), "accurate"),
        # the parts of a welfare decomposition and of groups of shocks are sums along the path, and the path taken
        # for them is the straight line in levels.  Each scenario has its own path: one with groups does not move
        # those run beside it
        shock_paths=[choice(options, "shock-path", SHOCK_PATHS, along_path(options, scenario) ? "level" : "geometric")
            for scenario in scenarios],
        welfare=choice(options, "welfare", ACCELERATION, "off"),
        subtotals=choice(options, "subtotals", ACCELERATION, "on"),
        acceleration=choice(options, "acceleration", ACCELERATION, "off"),
        kept_directions=choice(options, "kept-directions", ACCELERATION, "on"),
        integrated_reports=choice(options, "integrated-reports", ACCELERATION, "off"),
        extra_sweeps=parse(Int, one(options, "extra-sweeps", "3")),
        refine_limit=parse(Float64, one(options, "refine-limit", "0.005")),
        behaviour_check=choice(options, "behaviour-check", ACCELERATION, "on"),
        diagnose=choice(options, "diagnose", ACCELERATION, "on"),
        factor_precision=choice(options, "factor-precision", FACTOR_PRECISIONS, prepared_precision(standard)),
        factor_form=choice(options, "factor-form", ("best", "rows", "columns"), "best"),
        standard=standard,
        closure=closure, scope=given_scope === nothing || !isfile(given_scope) ? given_scope : in_plain(given_scope),
        db=db,
        base_cmf=one_path(options, "base-cmf", base_default),
        model_dir=model_dir,
        project=one_path(options, "project", places.project),
        out=out, correction_store=one_path(options, "correction-store", nothing),
        heap_hint=one(options, "heap-hint", "18G"), guard_gb=parse(Float64, one(options, "guard-gb", "3.0")),
        from_files=haskey(options, "from-files"), keep_work=haskey(options,"keep-work"),
        kept_code=folder_or_stop(one_path(options, "kept-code", places.kept_code), "kept-code"),
        collect=haskey(options, "collect-statements"), dry_run=haskey(options, "dry-run"),
    )
end

function main(arguments; retry=nothing, attempt=nothing)
    "--session" in arguments && return session(arguments)
    return with_pending_factor() do pending
        launch_scenarios(arguments,retry,pending)
    end
end

function launch_scenarios(arguments,retry,pending)
    positional, options = read_options(arguments; many=["name", "scenario"],
        flags=["from-files", "keep-work", "collect-statements", "dry-run", "version", "help", PLAN_FLAGS...], known=OPTIONS)
    if haskey(options, "version")
        println("gtap-fast-solver ", solver_version(HERE))
        return 0
    end
    if haskey(options, "help") || isempty(arguments)
        print(HELP)
        return 0
    end
    isempty(positional) || error("unexpected argument ", positional[1], " (julia run_fast.jl --help)")
    opts = plan_options(options)
    if retry !== nothing
        options["memory-mode"] = ["standard"]
        options["stage-mode"] = ["sequential"]
        options["calibrate"] = ["off"]
        get!(options,"heap-hint",["8G"])
    end
    args = settings_of(options)
    opts.preview && args.dry_run && error("Use either --estimate-only or --dry-run")
    args.extra_sweeps >= 0 || error("--extra-sweeps takes a number from 0 up")
    args.refine_limit > 0.0 || error("--refine-limit takes a positive number")
    spec = SETTINGS[args.setting]
    accelerate = args.acceleration == "on"
    isfile(args.base_cmf) || error("no base command file at $(args.base_cmf)")
    refuse_other_closure(args.scenarios, args.base_cmf)
    own = args.closure === nothing ? args.standard : args.closure
    # the factor of the standard closure: factor\, or factor_double\ for the one in double precision; the factor by
    # rows that was added to an older preparation (factor_rows\) if there is one
    factor = factor_folder(args.standard, args.factor_precision; form=args.factor_form)
    if opts.preview && !isfile(joinpath(factor,"checkpoint.complete"))
        args.memory_mode == "reduced" && error("A reduced estimate needs a prepared standard row factor. ",
            "Prepare it first with prepare.jl standard --factor-form rows --factor-precision single.")
        args.scope===nothing || foreach(s->zero_shocks(s,args.scope),args.scenarios)
        shape=setup_shape(args.db)
        generic=setup_default(args.db,args.model_dir,HERE,args.setup)
        stage=args.stage_mode=="auto" ? (shape.rows<SMALL_SYSTEM_UNKNOWNS ? "sequential" : "batched") : args.stage_mode
        info=JsonObject(["route"=>(generic ? "generic_" : "specialized_")*stage])
        plan=run_estimate(args,factor,"preview",fill("",length(args.names)),info;prepared=false)
        _,estimate=select_plan(plan,opts,args.db,vcat(args.base_cmf,args.scenarios),args.out,args.guard_gb;
            model_dir=args.model_dir,advice_options=plan.advice_options)
        println(json(JsonObject(["estimate_only"=>true,"estimate"=>estimate])))
        return 0
    end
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
    if args.from_files
        for folder in unique((args.standard, own))
            isfile(joinpath(folder, WRITTEN_THROUGH)) && error("$folder was prepared through the solver ",
                "package (a small database), and a run from the script files cannot read its structure.jls.  ",
                "Prepare the database into another folder with GTAP_SMALL_DATABASE=no in the environment and ",
                "name that folder with --standard (--closure), or run without --from-files")
        end
    end
    # the folders were prepared from this database?  The solver looks again when it has the matrix, and at the matrix itself
    # for a folder of an earlier version (gtap_database_identity.jl); here nothing is started or touched yet
    for folder in unique((args.standard, own))
        GTAPDatabaseIdentity.refuse_another_database(folder,
            GTAPDatabaseIdentity.prepared_identifier(joinpath(folder, "matrix")),
            joinpath.(args.db, GTAPDatabaseIdentity.FILES)...)
    end
    # stops with what a model folder holds if a file is missing, or if its compiled files are not those of its model
    # file; a folder without files of TABLO is condensed here (gtapv7.jct/gtapv7.jcs), but for a dry run, which makes
    # nothing of a model.  After the prepared folders: without them there is no run to condense it for
    model = (tab=joinpath(args.model_dir,"gtapv7.tab"),sti=joinpath(args.model_dir,"gtapv7.sti"))
    if args.dry_run || !isfile(model.tab) || !isfile(model.sti)
        model_files(args.model_dir,HERE;condense=false)
    end
    roots = [joinpath(args.out, name) for name in args.names]
    first_root = roots[1]
    # a small system takes the stages of a sweep one after another (stages_in_turn, launcher_common.jl)
    stages = stages_in_turn(args.standard, basename(factor))

    # every run in a folder of its own.  Everything is read, and everything that can stop the call looked at, before
    # a file in the folder is touched: a scenario may be the command file of the run that this one replaces
    opts.preview || foreach((name, root) -> refuse_folder(root, name; dry_run=args.dry_run), args.names, roots)
    opts.preview || foreach(check_work_path, roots)
    base = plain_text(args.base_cmf)
    padding = [args.scope === nothing ? String[] : zero_shocks(scenario, args.scope) for scenario in args.scenarios]
    texts = [command_text(base, scenario, lines) for (scenario, lines) in zip(args.scenarios, padding)]
    shocked = [sort(collect(shocked_variables(scenario))) for scenario in args.scenarios]
    # by these the comparison knows two runs that must have the same results
    model_sum = model_digest(model)
    closure_sums = [closure_digest(args.base_cmf, scenario) for scenario in args.scenarios]
    small, in_turn, setup_info = calibration_choice(args,options,factor,model_sum,closure_sums,stages;preview=true)
    plan=run_estimate(args,factor,model_sum,closure_sums,setup_info)
    cache = reduced_location(args,factor,model_sum,closure_sums)
    eligible = cache !== nothing && form=="rows" && args.factor_precision=="single" &&
        args.closure === nothing && is_builtin_model(args.model_dir,HERE) && !args.collect &&
        all(==(first(closure_sums)),closure_sums) && isfile(joinpath(factor,"handle.pds")) &&
        all(path -> isempty(GTAPCommandFile.swap_statements(path)),args.scenarios)
    mode = memory_choice(args,options,plan; eligible,ready=cache !== nothing && ispath(cache),factor)
    if mode.reduced
        if may_overlap_reduced(args,mode,in_turn,plan)
            hint = haskey(options,"heap-hint") ? args.heap_hint : "12G"
            candidate = merge(mode.args,(;stage_mode="batched",heap_hint=hint))
            _,_,info = calibration_choice(candidate,options,factor,model_sum,closure_sums,stages;preview=true)
            trial = run_estimate(candidate,factor,model_sum,closure_sums,info;speed=plan.speed)
            if standard_fits(trial,args.guard_gb)
                mode = merge(mode,(;args=candidate))
            end
        end
        args = mode.args
        small,in_turn,setup_info = calibration_choice(args,options,factor,model_sum,closure_sums,stages;preview=true)
        plan = run_estimate(args,factor,model_sum,closure_sums,setup_info;speed=plan.speed)
    elseif retry !== nothing && !standard_fits(plan,args.guard_gb)
        println(stderr,"Standard fallback would exceed available memory. Keep the previous results and try an aggregation.")
        # (the record of the attempt with the reduced factor closes the call: a program that reads the closing
        # line had nothing without it)
        attempt === nothing || println(json(push!(attempt,
            "standard_fallback" => "not started: the standard factor would exceed the available memory")))
        return 2
    end
    push!(setup_info,"memory_mode"=>(mode.reduced ? "reduced" : "standard"),"memory_reason"=>mode.reason)
    retry === nothing || push!(setup_info,"standard_fallback"=>retry)
    decision,estimate=select_plan(plan,opts,args.db,vcat(args.base_cmf,args.scenarios),args.out,args.guard_gb;
        model_dir=args.model_dir,dry=args.dry_run,advice_options=plan.advice_options,extra_warnings=mode.warnings)
    if decision!=:run
        println(json(JsonObject(["estimate_only"=>decision==:preview,"cancelled"=>decision==:stop,"estimate"=>estimate])))
        return decision==:preview ? 0 : 2
    end
    model=model_files(args.model_dir,HERE;condense=!args.dry_run)
    if plan.pilot>0
        meter=start_progress("",[plan.pilot],[0],0.0;mode=opts.mode,kind=:calibrate)
        ok=false
        try
            ordinary = merge(options,Dict("memory-mode"=>["standard"]))
            small,in_turn,setup_info=calibration_choice(args,ordinary,factor,model_sum,closure_sums,stages)
            push!(setup_info,"memory_mode"=>"standard","memory_reason"=>mode.reason)
            ok=haskey(Dict(setup_info),"pilot_seconds")
        finally
            finish_progress(meter,ok)
        end
        plan=run_estimate(args,factor,model_sum,closure_sums,setup_info;speed=plan.speed)
        opts.mode=="off" || println("Updated estimate after the trial  ~",progress_time(plan.seconds)," left.")
    end
    stages = merge(stages,(in_turn=in_turn,))
    # the solver's options: the same for every scenario of the process
    settings = Pair{String,String}[
        "batch-manifest" => joinpath(first_root, "cases.csv"), "model-dir" => args.model_dir,
        "basedata" => joinpath(args.db, "basedata.har"), "parameter" => joinpath(args.db, "default.prm"),
        "native-tab" => model.tab, "native-sti" => model.sti, "native-axt" => model.table,
        "native-axs" => model.statements, "native-sets" => joinpath(args.db, "sets.har"),
        "native-matrix-cache" => joinpath(args.standard, "structure.jls"),
        "coefficient-provider" => "native", "backend" => "pardiso-gmres",
        "artifact" => joinpath(args.standard, "matrix"), "checkpoint" => factor,
        "integrator" => "gauss", "state-coordinate" => "log",
        "collocation-stages" => "3", "collocation-iterations" => string(spec.sweeps),
        "collocation-minimum-iterations" => "2", "collocation-scaled-tolerance" => "0.0001",
        "collocation-accelerated-endpoint" => accelerate ? "true" : "false",
        "collocation-initial-predictor" => "frozen-gauss", "collocation-dense-predictor" => "true",
        "collocation-acceleration" => accelerate ? "anderson" : "none",
        "trajectory-workers" => "1", "threads" => stages.threads, "blas-threads" => "2",
        "pardiso-preconditioner-refinement" => "0", "gmres-tolerance" => spec.tolerance, "gmres-restart" => "32",
        "gmres-maxiter" => "120", "gmres-flexible" => "true", "gmres-warm-start" => "true",
        "gmres-recycle-depth" => "3", "gmres-recycle-scope" => "global", "gmres-reuse-workspace" => "true",
        "gmres-kept-directions" => (args.kept_directions == "on" ? KEPT_DIRECTIONS : "0"),
        "gmres-kept-directions-most" => (args.kept_directions == "on" ? KEPT_DIRECTIONS_MOST : "0"),
        "gmres-residual-norm" => "rows",
        "cge301-integrate-reports" => (args.integrated_reports == "on" ? "true" : "false"),
        "welfare-decomposition" => (args.welfare == "on" ? "true" : "false"),
        "subtotals" => (args.subtotals == "on" ? "true" : "false"),
        "write-interval-checkpoints" => "false",
        # more sweeps for an interval that ends above the limit.  The limit goes to the solver whatever the number of
        # extra sweeps, none included: its summary (stage_refinement_needed) then says of a run what the launcher says
        "collocation-refinement-limit" => string(args.refine_limit),
        "collocation-refinement-iterations" => string(args.extra_sweeps),
    ]
    # the scenario's own options (column runner_args of the list of cases): the intervals, the closure's matrix
    case = Pair{String,String}[
        "intervals" => join(string.(spec.intervals), ","),
        "collocation-iteration-schedules" => join(fill(string(spec.sweeps), length(spec.intervals)), ","),
        "artifact" => joinpath(own, "matrix"), "native-matrix-cache" => joinpath(own, "structure.jls"),
        "gmres-warm-start-mode" => "polynomial", "gmres-warm-start-points" => "3",
        "collocation-gmres-tolerance-schedule" =>
            (stages.one_tolerance ? join(fill(spec.tolerance, spec.sweeps), ",") : spec.schedule),
        "collocation-stage-batch" => (stages.in_turn ? "false" : "true"),
        "trajectory-workers" => (stages.in_turn ? "1" : "3"), "pardiso-batch-size" => (stages.in_turn ? "1" : "3"),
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

    # the options of each scenario: those of the list above and its own path of the shocks
    cases = [vcat(case, ["shock-path" => path]) for path in args.shock_paths]

    trace = joinpath(first_root, "compile_trace.txt")
    if args.from_files
        launch = [julia_program(), "--heap-size-hint=$(args.heap_hint)", "--threads=$(solver_threads(factor))", "--startup-file=no",
            "--project=$(args.project)", joinpath(HERE, "scripts", "run_gtap_gragg_condensed_batch.jl")]
        environment = Pair{String,String}[]
    else
        launch = [julia_program(), "--heap-size-hint=$(args.heap_hint)", "--threads=$(solver_threads(factor))", "--startup-file=no",
            "--trace-compile=$trace", "--project=$PACKAGE", joinpath(PACKAGE, "run.jl")]
        environment = ["GTAP_COMPILED_CODE" => args.kept_code]
        push!(environment, "GTAP_GENERATED_CODE_GENERIC" => (small ? "1" : "0"))
    end
    staged = reduced_environment!(environment,mode,cache,args.dry_run)
    mode.cold && !args.dry_run && (pending[] = staged)
    for (key, value) in settings
        push!(launch, "--" * key, value)
    end
    log_path = joinpath(first_root, "solve.log")
    guard = build_seconds = keep_seconds = collected = nothing
    kept_lines = String[]
    status, seconds = 1, 0.0
    scratch = RunScratch[]
    workdirs = String[]
    try
        for (name, root, scenario, zeros_added, shock_path, own_case, closure_sum) in
                zip(args.names, roots, args.given_scenarios, length.(padding), args.shock_paths, cases, closure_sums)
            if !args.dry_run
                replaced, left = put_aside(root, name)
                replaced && println("run $name: the results of an earlier run of this name are replaced")
                isempty(left) || println("run $name: left in ", joinpath(root, "results"), ", not files of the solver: ",
                    join(left[1:min(8, end)], ", "), length(left) > 8 ? " and $(length(left) - 8) more" : "")
            end
            # the configuration first: it marks the folder as the solver's
            work = scenario_work(root, args.dry_run)
            push!(workdirs, work)
            write(joinpath(root, "configuration.json"), json(JsonObject([
                    "work_dir" => work, "keep_work" => args.keep_work,
                    "reduced_factor" => (mode.reduced ? cache : nothing),
                    "estimate"=>estimate, "setup" => setup_info, "name" => name, "setting" => args.setting, "shock_path" => shock_path,
                    "welfare" => args.welfare, "subtotals" => args.subtotals,
                    "acceleration" => args.acceleration, "kept_directions" => args.kept_directions,
                    "factor_precision" => args.factor_precision,
                    "factor_form" => form, "factor" => factor,
                    "scenario" => scenario, "zero_shocks_added" => zeros_added,
                    "start" => args.from_files ? "files" : "package",
                    "kept_code" => args.from_files ? nothing : args.kept_code, "log" => log_path,
                    "in_one_process_with" => [other for other in args.names if other != name],
                    "settings" => JsonObject([key => value for (key, value) in settings]),
                    "run_options" => JsonObject([key => value for (key, value) in own_case]), "launch" => launch,
                    "launcher" => "run_fast.jl", "model" => model_label(args.model_dir, HERE),
                    "model_sha256" => model_sum, "closure_sha256" => closure_sum, "dry_run" => args.dry_run,
                    "solver_version" => solver_version(HERE), "extra_sweeps_allowed" => args.extra_sweeps,
                    "refine_limit" => args.refine_limit,
                ]); indent=2))
        end
        open(joinpath(first_root, "cases.csv"), "w") do stream
            write(stream, csv_line(["label", "scenario_cmf", "work_dir", "out_dir", "runner_args",
                "behaviour_check_shocked"]), "\r\n")
            for (name, root, work, text, variables, own_case) in zip(args.names, roots, workdirs, texts, shocked, cases)
                cmf = joinpath(root, name * ".cmf")
                write_ascii(cmf, text)
                # the behaviour check is made by the solver process at the end of the scenario: the variables the
                # scenario shocks go with the case (joined with +; - for none); an empty field means no check there
                write(stream, csv_line([name, cmf, work, joinpath(root, "results"),
                    join(("$key=$value" for (key, value) in own_case), ";"),
                    args.behaviour_check == "off" ? "" : (isempty(variables) ? "-" : join(variables, "+"))]), "\r\n")
            end
        end
        if args.dry_run
            println(json(JsonObject(["dry_run" => true, "estimate"=>estimate, "setup" => setup_info, "names" => args.names, "cases" => joinpath(first_root, "cases.csv"),
                "launch" => launch])))
            return 0
        end
        args.from_files || rm(trace; force=true)

        guard = start_guard(args.guard_gb)
        open(log_path, "w") do log
            if !args.from_files
                build_seconds=tracked_setup(()->prepare_package(HERE,args.project,args.kept_code,log,guard),plan.pending,opts.mode)
            end
            if !args.keep_work
                for (root,work) in zip(roots,workdirs)
                    push!(scratch, reserve_scratch(root,work,!stages.in_turn))
                end
            end
            started = time()
            status = tracked_child(launch,log,log_path,plan.costs,
                fill(spec.sweeps*length(spec.intervals),length(args.names)),
                plan.startup+(args.from_files ? plan.cold : plan.cold/2),opts.mode,guard,environment)
            seconds = seconds_since(started)
            if !args.from_files && status == 0
                refresh = String[]
                if args.collect
                    collected = collect_statements(HERE, trace)
                    if collected > 0
                        # the list changed: build the package now, then the kept code this run used, against it
                        flush(log)
                        text = read(log_path, String)
                        refresh = sort(unique(String(found[1]) for found in eachmatch(KEPT_LOADED, text)))
                        again = prepare_package(HERE, args.project, args.kept_code, log, guard)
                        build_seconds = something(build_seconds, 0.0) + something(again, 0.0)
                    end
                end
                keep_seconds, kept_lines = keep_code(HERE,args.kept_code,trace,log,guard,refresh;
                    mode=opts.mode,estimate=plan.cold>0 ? plan.cold/2 : NaN)
            end
        end
    catch
        args.dry_run || foreach((root,name) -> settle_replaced(root,name,false), roots, args.names)
        rethrow()
    finally
        guard === nothing || (guard.active = false)
    end

    solves = Union{Nothing,Float64}[]
    for root in roots
        summary = joinpath(root, "results", "summary.csv")
        solve = nothing
        if has_results(root)
            lines = split(read_lines_text(summary), '\n')
            column = findfirst(==("total_wall_seconds"), csv_fields(lines[1]))
            solve = parse(Float64, csv_fields(lines[2])[column])
            solve = round(solve; digits=solve < 1.0 ? 3 : 1)
        end
        push!(solves, solve)
    end

    # The acceptance check: a run whose stage residual after the last sweep of an interval is above this limit
    # finished, but its result is not accepted until a finer setting confirms it (README, "Check a run").
    threshold = args.refine_limit
    refine, unsettled = String[], Set{Int}()            # what is said of them, and the runs by number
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
                cmf = joinpath(root, name * ".cmf")
                shocked = shocked_variables(cmf)
                function check_summary()
                    header, values = readlines(joinpath(results, "summary.csv"))
                    return Dict(zip(csv_fields(header), csv_fields(values)))
                end
                run = (file=cmf, command=GTAPCommandFile, summary=check_summary)
                groups = GTAPBehaviourCheck.check(results, args.db, model.tab, model.sti, shocked; run=run)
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
    # the welfare decomposition of each run (--welfare on): what the solver process wrote of its checks; and,
    # with or without it, a model file whose welfare section is not the standard one
    welfare = Any[]
    for (name, root) in zip(args.names, roots)
        outcome = nothing
        report = joinpath(root, "results", "welfare_summary.txt")
        if args.welfare == "on" && status == 0 && isfile(report)
            try
                fields = split(read_lines_text(report), '\n')
                println(length(args.names) > 1 ? "run $name: " : "", fields[1])
                # contributions that miss EV for a reason of the model file
                isempty(strip(fields[12])) || println(length(args.names) > 1 ? "run $name: " : "", fields[12])
                outcome = Pair{String,Any}["path" => String(fields[7]),
                    "recovered_variables" => parse(Int, fields[8]), "cells" => parse(Int, fields[9]),
                    "ev_against_contributions" => parse(Float64, fields[10]),
                    "ev_against_contributions_relative" => parse(Float64, fields[11]),
                    "ev_against_ev_alt" => parse(Float64, fields[4]),
                    "ev_against_ev_alt_relative" => parse(Float64, fields[5]),
                    "ev_alt_against_contributions" => parse(Float64, fields[6]),
                    "largest_identity_gap" => parse(Float64, fields[2]),
                    "largest_identity_gap_relative" => parse(Float64, fields[3]),
                    "welfare_file" => joinpath(root, "results", "welfare.har"),
                    "volume_file" => joinpath(root, "results", "volume.har"),
                    "by_region" => joinpath(root, "results", "welfare_by_region.csv")]
            catch problem
                println("welfare decomposition: its summary could not be read for run $name (", sprint(showerror, problem), ")")
            end
        end
        push!(welfare, outcome)
    end
    # the results by group of shocks of each run (a scenario file with Subtotal statements)
    subtotals = Any[]
    for (name, root) in zip(args.names, roots)
        outcome = nothing
        report = joinpath(root, "results", "subtotals_summary.txt")
        if args.subtotals == "on" && status == 0 && isfile(report)
            try
                fields = split(read_lines_text(report), '\n')
                println(length(args.names) > 1 ? "run $name: " : "", fields[1])
                # two lines only: the parts could not be made (the first line says why)
                outcome = length(fields) < 8 ? Pair{String,Any}["groups" => parse(Int, fields[2]), "made" => false] :
                    Pair{String,Any}["groups" => parse(Int, fields[2]), "made" => true,
                    "take_every_shock_once" => fields[3] == "true",
                    "adding_up_gap_percent" => parse(Float64, fields[4]),
                    "adding_up_gap_usd_million" => parse(Float64, fields[5]),
                    "seconds" => round(parse(Float64, fields[6]); digits=2),
                    "linear_solves" => parse(Int, fields[7]),
                    "parts_not_settled" => length(fields) < 9 ? 0 : parse(Int, fields[9]),
                    "file" => joinpath(root, "results", "subtotals.csv")]
            catch problem
                println("results by group of shocks: their summary could not be read for run $name (",
                    sprint(showerror, problem), ")")
            end
        end
        push!(subtotals, outcome)
    end
    # what the preparation guarded in this database (a region that does not export a commodity, and the like)
    guarded = guarded_note(own)
    guarded === nothing || status != 0 || println("note: this database lacks flows the model counts on, and the ",
        "solver guards them itself: ", guarded, " (", joinpath(own, "guarded.txt"), ")")
    accuracy_ok = falses(length(roots))
    for (number, (name, root)) in enumerate(zip(args.names, roots))
        accuracy = joinpath(root, "results", "collocation_accuracy.csv")
        isfile(accuracy) || continue
        lines = split(read_lines_text(accuracy), '\n')
        header = csv_fields(lines[1])
        residual_column = findfirst(==("maximum_scaled_stage_residual"), header)
        interval_column = findfirst(==("interval"), header)
        (residual_column === nothing || interval_column === nothing) && continue
        intervals_seen = 0
        valid = true
        for line in lines[2:end]
            isempty(strip(line)) && continue
            fields = csv_fields(line)
            if mode.reduced && (length(fields) < max(interval_column,residual_column) ||
                    tryparse(Float64,fields[residual_column]) === nothing)
                valid = false
                break
            end
            value = parse(Float64, fields[residual_column])
            intervals_seen += 1
            valid &= isfinite(value) && 0 <= value <= threshold && fields[interval_column] == string(intervals_seen)
            value > threshold || continue
            push!(unsettled, number)
            push!(refine, "needs refinement: run $name, interval $(fields[interval_column]), stage residual " *
                "$(round(value; sigdigits=2)) above $threshold; confirm with a finer setting before using " *
                "the results")
        end
        accuracy_ok[number] = valid && intervals_seen == length(spec.intervals)
    end
    foreach(println, refine)
    # a run that stopped or did not settle: what its part of the log and the database point to, and the swap to try.
    # The runs of one call are looked at one by one; those that ended well have nothing to be said of them
    diagnosis = nothing
    if args.diagnose == "on" && (status != 0 || !isempty(refine) || guard.stopped)
        restore_module_options!()
        several = length(args.names) > 1
        parts = GTAPFailureDiagnosis.parts_of_log(isfile(log_path) ? read(log_path, String) : "", length(args.names))
        # the run in which the process stopped: the one that was begun and not ended, or the last one, after its end
        stopped_at = status == 0 && !guard.stopped ? nothing :
            something(findlast(part -> part.started && !part.completed, parts), findlast(part -> part.started, parts))
        for (number, (name, root, scenario, part)) in enumerate(zip(args.names, roots, args.scenarios, parts))
            if stopped_at !== nothing && !part.started
                # said in its folder too, which has no results
                line = "run $name: not started, since the process stopped in run $(args.names[stopped_at])"
                println(line)
                mkpath(joinpath(root, "results"))
                write(joinpath(root, "results", "diagnosis.txt"), line, "\n")
                continue
            end
            number == stopped_at || number in unsettled || continue
            try
                report, suggestions, _ = GTAPFailureDiagnosis.diagnose(part.text, args.db, scenario;
                    limit=threshold, tab=model.tab, scope=args.scope, closure=args.closure,
                    guard_stopped=guard.stopped && number == stopped_at)
                println()
                several && println("run $name:")
                print(report)
                mkpath(joinpath(root, "results"))
                write(joinpath(root, "results", "diagnosis.txt"), report)
                diagnosis = something(diagnosis, JsonObject[])
                append!(diagnosis, [JsonObject(vcat(several ? Pair{String,Any}["run" => name] : Pair{String,Any}[],
                    Pair{String,Any}["region" => item.region, "pattern" => item.pattern, "swap" => item.swap]))
                    for item in suggestions])
            catch problem
                println("diagnosis: not made for run $name (", sprint(showerror, problem), ")")
            end
        end
    end
    foreach(println, kept_lines)
    compiled = length(compile_lines(trace))
    # (the estimate and the choices of the launcher stand behind what says how the run went: at the head of the
    # record they pushed its name and its exit code out of sight)
    record = JsonObject([
        "name" => args.names[1], "setting" => args.setting, "shock_path" => args.shock_paths[1],
        "welfare" => args.welfare,
        "acceleration" => args.acceleration, "kept_directions" => args.kept_directions,
        "factor_precision" => args.factor_precision, "factor_form" => form,
        "exit" => status, "process_seconds" => seconds,
        "solve_seconds" => solves[1], "results" => joinpath(first_root, "results"),
        "start" => args.from_files ? "files" : "package", "build_seconds" => build_seconds,
        "keep_seconds" => keep_seconds, "methods_compiled_in_run" => compiled == 0 ? nothing : compiled,
        "statements_collected" => collected, "model" => model_label(args.model_dir, HERE),
        "needs_refinement" => !isempty(refine), "extra_sweeps" => extra_taken[1],
        "behaviour_check" => behaviour[1], "solver_version" => solver_version(HERE),
        "estimate" => estimate, "setup" => setup_info,
    ])
    welfare[1] === nothing || push!(record, "welfare_decomposition" => JsonObject(welfare[1]))
    subtotals[1] === nothing || push!(record, "subtotals" => JsonObject(subtotals[1]))
    guarded === nothing || push!(record, "guarded" => guarded)
    diagnosis === nothing || push!(record, "suggested_swaps" => diagnosis)
    if length(args.names) > 1
        push!(record, "runs" => [JsonObject(["name" => name, "shock_path" => shock_path, "solve_seconds" => solve,
            "results" => joinpath(root, "results"), "extra_sweeps" => taken, "behaviour_check" => checked,
            "welfare_decomposition" => (found === nothing ? nothing : JsonObject(found)),
            "subtotals" => (parts === nothing ? nothing : JsonObject(parts))])
            for (name, shock_path, root, solve, taken, checked, found, parts) in
                zip(args.names, args.shock_paths, roots, solves, extra_taken, behaviour, welfare, subtotals)])
    end
    guard.stopped && println("the run was stopped by the memory guard")
    form == "columns" && status == 0 && args.factor_form == "best" &&
        !factor_form_chosen(args.standard, args.factor_precision) &&
        println("note: this folder was prepared before version 1.6.0 and has its factor by columns.  ",
            "`julia prepare.jl factor --scope FILE` tries a factor by rows, which is applied on all threads, and ",
            "keeps it beside the other if it is the better one (once; for GTAP 12b it takes as long as the ",
            "factor of the preparation did, 7 minutes on a fast machine and 30 on a 32 GB laptop, and 15.6 GB of ",
            "disk; runs then take an eighth to a quarter less time)")
    accepted = status == 0 && !guard.stopped && isempty(refine) &&
        accepted_batch(args, roots, solves, accuracy_ok, length(spec.intervals), behaviour, welfare, subtotals)
    # (the time of a run in a session has no start of a process in it, which the history of later calls would miss)
    if accepted && !args.collect && (args.from_files || plan.cold==0) && KEPT_SOLVER[] === nothing
        record_times(plan,solves,seconds;log=log_path)
    end
    # The reduced factor has served when the solver process ended well.  What the checks of the run then say (an
    # interval that needs refinement, a gap of the behaviour check) is a matter of the scenario and of the setting:
    # every linear solve is tested on the full matrix, whichever factor preconditions it.  Such a run kept its factor
    # from being stored and was solved a second time with the standard factor, to end as it had ended.
    served = status == 0 && !guard.stopped
    if mode.reduced
        outcome = mode.cold ? finish_reduced_cache(staged,cache,served) : (served ? "reused" : "rejected")
        pending[] = ""
        push!(record,"reduced_factor"=>cache,"reduced_cache"=>outcome)
    end
    foreach((root,name) -> settle_replaced(root,name,accepted), roots, args.names)
    cleanup = cleanup_runs(args, roots, scratch, accepted)
    # passed_checks: the run ended, no interval needs refinement, and the checks that were asked for (of behaviour,
    # of the welfare decomposition, of the groups of shocks) found nothing.  It decides what is cleared away.
    push!(record, "passed_checks" => accepted, "cleanup" => cleanup)
    if mode.reduced && !served && !guard.stopped
        # A fresh worker releases every byte of the rejected factor before
        # loading the ordinary one. Keep the failed attempt for diagnosis.
        saved = mktempdir(first(workdirs);prefix="reduced_attempt_",cleanup=false)
        cp(log_path,joinpath(saved,"solve.log"))
        cp(joinpath(first_root,"configuration.json"),joinpath(saved,"configuration.json"))
        write(joinpath(saved,"attempt.json"),json(record))
        # a saved factor that the solver refuses is refused at every later call, and nothing but this names it
        refused = !mode.cold && occursin(r"Reduced (checkpoint|matrix|factor)[^\n]*(failed|mismatch)", read(log_path, String))
        println(stderr,"Reduced solve was not accepted. Checking the standard fallback. Attempt saved in ",saved,
            refused ? ". The saved reduced factor in $cache was refused: delete that folder to have it made again" : "")
        return main(arguments;retry=saved,attempt=record)
    end
    println(json(record))
    flush(stdout)
    return status
end

if !@isdefined(COMPILED_LAUNCHER) && started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "run_fast.jl"))
end
