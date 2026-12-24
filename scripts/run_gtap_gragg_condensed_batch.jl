include(joinpath(@__DIR__, "run_gtap_gragg_condensed.jl"))
include(joinpath(@__DIR__, "gtap_behaviour_check.jl"))

"""
The check of the demand equations in levels for a finished scenario (gtap_behaviour_check.jl), made in this process:
its code is compiled here, and a launcher would compile it again for every call.  Writes the table and a short
summary for the launcher into the results folder.  If anything goes wrong it writes no summary, and the launcher
makes the check itself.  `shocked_text`: the shocked variables joined with +, or - for none.
"""
function behaviour_check_files(results_dir, common, shocked_text, scenario)
    summary_path = joinpath(results_dir, "behaviour_check_summary.txt")
    try
        option = name -> begin
            position = findfirst(==("--" * name), common)
            position === nothing ? "" : common[position + 1]
        end
        tab, sti, basedata = option("native-tab"), option("native-sti"), option("basedata")
        (isempty(tab) || isempty(sti) || isempty(basedata)) && return nothing
        shocked = Set{String}(String(name) for name in split(shocked_text, '+') if !isempty(name) && name != "-")
        started = time()
        function read_summary()
            fields = ["shock_path", "continuation_complete", "final_lambda"]
            row = only(CSV.Rows(joinpath(results_dir, "summary.csv"); select=fields))
            return Dict(name => String(row[Symbol(name)]) for name in fields)
        end
        run = (file=scenario, command=GTAPCondensedEQ4.GTAPCommandFile, summary=read_summary)
        groups = GTAPBehaviourCheck.check(results_dir, dirname(abspath(basedata)), tab, sti, shocked; run=run)
        line, largest, above = GTAPBehaviourCheck.summary(groups)
        write(joinpath(results_dir, "behaviour_check.csv"), GTAPBehaviourCheck.table(groups))
        write(summary_path, join((line, isnan(largest) ? "" : string(largest), above,
            count(item -> item.cells > 0, groups), length(groups), GTAPBehaviourCheck.TOLERANCE,
            round(time() - started; digits=2)), '\n') * "\n")
    catch
        rm(summary_path; force=true)
    end
    return nothing
end

function split_batch_args(args)
    common = String[]
    manifest = nothing
    index = 1
    forbidden = Set(["scenario-cmf", "work-dir", "out-dir"])
    while index <= length(args)
        startswith(args[index], "--") || error("Expected an option, got $(args[index])")
        index == length(args) && error("Missing value for $(args[index])")
        name = args[index][3:end]
        value = args[index + 1]
        if name == "batch-manifest"
            manifest === nothing || error("Batch manifest was specified more than once")
            manifest = abspath(value)
        elseif name in forbidden
            error("Batch rows, not common arguments, must provide --$name")
        else
            append!(common, (args[index], value))
        end
        index += 2
    end
    manifest === nothing && error("Missing --batch-manifest")
    return manifest, common
end

function batch_value(row, name; required=false)
    symbol = Symbol(name)
    raw = symbol in propertynames(row) ? getproperty(row, symbol) : missing
    value = ismissing(raw) ? "" : strip(string(raw))
    required && isempty(value) && error("Batch row is missing $name")
    return value
end

function append_runner_overrides!(scenario_args, raw_overrides)
    text = strip(String(raw_overrides))
    isempty(text) && return scenario_args
    forbidden = Set(["batch-manifest", "scenario-cmf", "work-dir", "out-dir"])
    exclusive_alias = Dict(
        "collocation-gmres-tolerance-schedule" =>
            "collocation-gmres-tolerance-schedules",
        "collocation-gmres-tolerance-schedules" =>
            "collocation-gmres-tolerance-schedule",
    )
    for item in split(text, ';')
        pair = split(strip(item), '='; limit=2)
        length(pair) == 2 || error(
            "Batch runner_args entries must use option=value: $item",
        )
        name = lowercase(strip(pair[1]))
        value = strip(pair[2])
        startswith(name, "--") && (name = name[3:end])
        isempty(name) && error("Batch runner_args contains an empty option name")
        name in forbidden && error("Batch runner_args cannot override --$name")
        isempty(value) && error("Batch runner_args contains an empty value for --$name")
        inherited_alias = get(exclusive_alias, name, nothing)
        if inherited_alias !== nothing
            for index in reverse(1:2:length(scenario_args))
                scenario_args[index] == "--$inherited_alias" || continue
                deleteat!(scenario_args, index:(index + 1))
            end
        end
        append!(scenario_args, ("--$name", value))
    end
    return scenario_args
end

# `kept`: the matrices and factors that a session keeps from one call to the next (run_session, package\src); without
# it they live as long as the call.
function batch_main(args=ARGS, kept=nothing)
    manifest, common = split_batch_args(args)
    isfile(manifest) || error("Batch manifest does not exist: $manifest")
    rows = collect(CSV.File(manifest))
    isempty(rows) && error("Batch manifest has no scenarios: $manifest")
    manifest_stem = splitext(basename(manifest))[1]
    timings_path = joinpath(dirname(manifest), "$(manifest_stem)_batch_timings.csv")
    cache = kept === nothing ? ResidentSolverCache() : kept
    completed = NamedTuple[]
    try
        for (index, row) in enumerate(rows)
            scenario = abspath(batch_value(row, "scenario_cmf"; required=true))
            work_dir = abspath(batch_value(row, "work_dir"; required=true))
            out_dir = batch_value(row, "out_dir")
            label = batch_value(row, "label")
            isempty(label) && (label = "scenario_$index")
            scenario_args = copy(common)
            append!(scenario_args, ("--scenario-cmf", scenario, "--work-dir", work_dir))
            isempty(out_dir) || append!(scenario_args, ("--out-dir", abspath(out_dir)))
            runner_args = batch_value(row, "runner_args")
            append_runner_overrides!(scenario_args, runner_args)
            println("batch scenario=$index label=$label started")
            flush(stdout)
            output_dir = ""
            seconds = @elapsed output_dir = main(
                scenario_args;
                resident_cache=cache,
            )
            push!(completed, (
                scenario=index,
                label=label,
                seconds=seconds,
                scenario_cmf=scenario,
                output_dir=output_dir,
            ))
            CSV.write(timings_path, DataFrame(completed))
            # Retain the original location for callers that consume the latest batch.
            CSV.write(joinpath(dirname(manifest), "batch_timings.csv"), DataFrame(completed))
            println(
                "batch scenario=$index label=$label completed " *
                "seconds=$(round(seconds; digits=3)) output=$output_dir",
            )
            flush(stdout)
            # the behaviour check of this scenario, if the launcher asked for it with the case
            shocked_text = batch_value(row, "behaviour_check_shocked")
            isempty(shocked_text) || isempty(output_dir) || behaviour_check_files(output_dir, common, shocked_text, scenario)
        end
    finally
        # a scenario that stopped while its factor was still being read: the reading comes to its end first
        settle_early_factor_restores()
        # the tables of a scenario that stopped, whose last rows the files do not hold yet
        write_waiting_tables()
        kept === nothing && close_resident_cache!(cache)
    end
    return 0
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    exit(batch_main())
end
