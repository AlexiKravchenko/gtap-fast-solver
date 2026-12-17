# Two solutions compared result by result.  Julia only.
#
#   julia compare_runs.jl <first> <second> [--tolerance yardstick|exact] [--settled <third>] [--cells FILE] [--out FILE]
#
# Each of the two is a run of the solver (its folder or its results folder) or a header array file: a solution
# of GEMPACK written out by its program SLTOHT, or a welfare or volume file.  Every result the two share is
# compared (643,184 for GTAP 12b: the 558,424 unknowns of the solver and the demand for endowments by sector),
# matched by variable and element names.
#
# Two runs are compared in every result that both were asked for:
#   always                      julia_integrated_solution.csv
#   groups of shocks            the part of every group in every result (subtotals.csv)
#   --welfare on                every array of welfare.har and volume.har, and of the welfare file of each group.  On a
#                               large database the solution file leaves the largest arrays of the decomposition to them
#   --integrated-reports on     qfe.csv and qxs.csv
# What a run was asked for is taken from its own record (summary.csv, which a run writes last, and
# configuration.json), not from the files that are there.  A file that the record calls for and that is missing or not
# complete is said, and the comparison does not pass, however well the rest agrees; nor does it when a run could not
# make the parts of its groups, or the groups of the two take other shocks.  The folder of a run that did not end is
# refused, and so is a file of a run in which a result stands twice.
# Two runs of one model and one closure (their configurations have the digests of both) must have the same results: one
# that only one of them has does not pass.  Between other runs, and with a file of GEMPACK, the results found on one side
# only are counted and said.  A variable that one run has as a change and the other in per cent (two models that declare it
# differently) cannot be compared, and the comparison does not pass either.
# Not compared: the updated database (julia_gauss_updated.har), which a run works out along with its results, the
# tables in which a run reports on itself (residuals, iterations, times, checks), and closure_control.csv, which only
# the closures of the Section 301 study write.
#
# Two tolerances, both counted, one of them deciding (--tolerance):
#   yardstick  (the default) a result is outside when the two values differ by more than a floor AND by more than
#              2 per cent of the larger of the two.  The floor is 0.01 for what is in per cent (percentage
#              changes; the tax rates and price changes of a welfare file), 1.0 for USD million (EV, its
#              decomposition, the trade balances; all else in a welfare or volume file) and 0.000001 for changes
#              in ratios.  A variable that a model of your own declares as a change has a unit that only its author
#              knows: its floor is a ten-thousandth of its largest value, 1.0 at most and 0.000001 at least.  The
#              yardstick asks whether two results tell the same story.
#   exact      a result is outside when the two values differ by more than 0.00001 + 0.0001 x |second value|:
#              one part in ten thousand of a large value, 0.00001 for one near zero.  It asks whether two results
#              are the same number, cell by cell (name the reference second).
# Two runs of the same setting already differ in the last digits (the linear solves stop at a tolerance and the
# threads add in a different order): up to 0.0006 of a percentage point and USD 0.03 million in the runs of the
# technical paper.  GEMPACK's own results move by more than the exact tolerance with its number of steps, so
# a comparison at that tolerance wants a second GEMPACK run, with twice the steps:
#   --settled <third>   a second run of the reference (the same kinds of file as the other two).  A result in
#              which the second and the third differ by more than the exact tolerance is one the reference has
#              not settled; the results outside the exact tolerance are counted with and without those, and
#              only those in settled results decide.  It is a run of its own, not one of the two.  Parts of groups
#              and welfare files that it does not have are judged without it, and counted apart.
#
# Typical use: run a new kind of scenario at both settings and compare the two.  If nothing is outside, the fast
# setting is enough for scenarios of that kind.
#   --cells FILE   write the results that are outside the deciding tolerance to a CSV file
#   --out FILE     write the summary table to a CSV file
# The exit code is 0 when no result is outside the deciding tolerance; 1 when one is, when something that both have
# could not be compared, when one of two runs of the same model and closure has results that the other lacks, or when
# there was nothing to compare; 2 when a file cannot be read, is not complete or has a result twice.

# The compiled launcher (launcher\).  Started as a script, this file hands the call to its compiled form, as run_fast.jl
# does: compiling the script afresh took four to five seconds of every call (GTAP_LAUNCHER=plain in the environment:
# never).  If the package cannot be loaded, the file runs as it is.
if !@isdefined(COMPILED_LAUNCHER) && !isempty(PROGRAM_FILE) &&
        lowercase(abspath(PROGRAM_FILE)) == lowercase(@__FILE__) && get(ENV, "GTAP_LAUNCHER", "") != "plain"
    compiled_launcher = try
        pushfirst!(LOAD_PATH, joinpath(@__DIR__, "launcher"))
        Base.require(Base.PkgId(Base.UUID("2b01fda0-ab18-4007-afb7-9ab51bc9cf95"), "GTAPLauncher"))
    catch
        nothing
    end
    compiled_launcher === nothing || exit(Base.invokelatest(compiled_launcher.compare_runs, ARGS))
end

@isdefined(COMPILED_LAUNCHER) || include(joinpath(@__DIR__, "launcher_common.jl"))
include(joinpath(@__DIR__, "scripts", "gtap_har_io.jl"))

# The changes of the standard model, by name: in ratios, in USD million, and the contributions to the equivalent variation,
# in USD million too.  All its other variables are in per cent.  Which variables of a run are changes its solution file
# shows (unit_in_row); the names say what kind of change, and stand in for the unit where there is no such file.  They are
# written out: a variable of a model of one's own may begin as they do (tests\regression.jl compares the lists with the
# model file).
const RATIOS = Set(["del_tbalry", "del_indtaxr", "del_taxrexp", "del_taxrfu", "del_taxrgc", "del_taxric", "del_taxrimp",
    "del_taxrinc", "del_taxriu", "del_taxrout", "del_taxrpc", "del_ttaxr"])
const MONEY = Set(["ev", "wev", "ev_alt", "wev_alt", "del_tbal", "del_tbalc"])
const CONTRIBUTIONS = Set(["cntalleffcr", "cntalleffr", "cntdpar", "cntendw", "cntendwr", "cntkb", "cntpinv", "cntpop",
    "cntqca", "cntqe", "cntqea", "cntqfd", "cntqfe", "cntqfeer", "cntqfer", "cntqfm", "cntqfr", "cntqgd", "cntqgm", "cntqgr",
    "cntqia", "cntqid", "cntqim", "cntqms", "cntqmsr", "cntqo", "cntqor", "cntqpd", "cntqpm", "cntqpr", "cntqxs", "cntqxsr",
    "cnttech_af", "cnttech_afe", "cnttech_aint", "cnttech_ams", "cnttech_ao", "cnttech_atmfsd", "cnttech_ava", "cnttechr",
    "cnttotr"])
is_ratio(variable) = variable in RATIOS
is_money(variable) = variable in MONEY || variable in CONTRIBUTIONS

const EXACT_ABSOLUTE, EXACT_RELATIVE = 1.0e-5, 1.0e-4
const TOLERANCES = ("yardstick", "exact")
const FILE_MONEY, FILE_PERCENT = "welfare and volume files, USD million", "welfare files, per cent"
# The elements of the welfare file whose cells are in per cent: the tax rates before and after (COL), the contributions
# to the terms of trade (FORM) and the price changes of investment and saving (COLM).  Every other cell of a welfare
# or volume file is in USD million.
const PERCENT_ELEMENTS = Set(["taxrateb", "taxrateu", "percent", "p_cgds", "p_save"])

# The part that a group of shocks brought to a variable goes by the name `peb (group 1)`: with the floor of the
# variable, and a row of its own in the table.
part_name(variable, group) = "$variable (group $group)"
is_part(variable) = occursin(r" \(group [0-9]+\)$", variable)
whole_name(variable) = replace(variable, r" \(group [0-9]+\)$" => "")
const PARTS = "part of a group of shocks"
const OWN_CHANGE = "change of the model's own, in its unit"

"""
The unit of a variable: `:percent`, `:money`, `:ratio` or, for a change that the standard model does not have, `:own`.
`units`: those that the solution files show, by variable (`:percent` or `:change`).
"""
function unit_of(variable, units)
    name = whole_name(variable)
    shown = get(units, name, :unknown)
    shown === :percent && return :percent
    is_ratio(name) && return :ratio
    is_money(name) && return :money
    return shown === :change ? :own : :percent
end

const KINDS = Dict(:percent => "percentage change", :ratio => "change in a ratio", :own => OWN_CHANGE)
kind_of(variable, unit) = is_part(variable) ? PARTS :
    unit !== :money ? KINDS[unit] :
    variable in CONTRIBUTIONS ? "welfare decomposition, USD million" : "EV and trade balance, USD million"

"The floor of the yardstick for a variable with the cells `a` and `b`."
function floor_of(unit, a, b)
    unit === :own || return unit === :ratio ? 1.0e-6 : unit === :money ? 1.0 : 0.01
    largest(table) = maximum(abs, Iterators.filter(isfinite, cell_values(table)); init=0.0)
    return clamp(1.0e-4 * max(largest(a), largest(b)), 1.0e-6, 1.0)
end

results_folder(path) = isfile(joinpath(path, "julia_integrated_solution.csv")) ? path : joinpath(path, "results")
"The file the values of one side come from, by its full name (as given, when there is no such file)."
function solution_file(path)
    file = isfile(path) ? path : joinpath(results_folder(path), "julia_integrated_solution.csv")
    return isfile(file) ? realpath(file) : path
end

"""
A table as a header array file has it: the names of the elements by dimension, in lower case, and the values.  Two
tables with the same names are compared place by place, without a label for every cell: the welfare file of GTAP 12b
has 36 million.
"""
struct NamedArray
    names::Vector{Vector{String}}
    values::Vector{Float32}
end
const Table = Union{Dict{String,Float64},NamedArray}

"The label of a cell, its element names joined by `|`.  `place`: its number in a NamedArray, or the label itself."
cell_label(table, place::String) = place
function cell_label(table::NamedArray, place::Int)
    index = CartesianIndices(Tuple(length.(table.names)))[place]
    return join((table.names[axis][index[axis]] for axis in eachindex(table.names)), "|")
end
cell_values(table::Dict{String,Float64}) = values(table)
cell_values(table::NamedArray) = table.values
by_label(table::Dict{String,Float64}) = table
by_label(table::NamedArray) =
    Dict{String,Float64}(cell_label(table, place) => Float64(table.values[place]) for place in eachindex(table.values))

"""
The arrays of a header array file, by name.  A solution written by SLTOHT has numbers for headers and the name of the
variable at the head of the long name; any other file is taken by its headers.  Returns the arrays, the names left
out because their cells cannot be matched (a name occurs twice, or there are no element names), and whether the file
is a solution.
"""
function arrays_of(path)
    arrays = try
        [array for array in GTAPHarIO.read_har(path) if array.kind == :real]
    catch problem
        problem isa ErrorException ? error("$path cannot be read: $(problem.msg)") : rethrow()
    end
    numbered(array) = !isempty(strip(array.header)) && all(isdigit, strip(array.header))
    solution = count(numbered, arrays) > length(arrays) ÷ 2
    found, left_out = Dict{String,Table}(), Set{String}()
    for array in arrays
        solution && !numbered(array) && continue
        name = String(lowercase(strip(solution ? first(split(array.longname, '#')) : array.header)))
        isempty(name) && continue
        names = [[String(lowercase(strip(element))) for element in elements] for elements in array.labels]
        haskey(found, name) && push!(left_out, name)
        (isempty(names) ? length(array.values) == 1 : all(allunique, names)) || push!(left_out, name)
        found[name] = NamedArray(names, vec(array.values))
    end
    foreach(name -> delete!(found, name), left_out)
    return found, sort!(collect(left_out)), solution
end

"Stops when a table of a run does not end with the end of a line, as all of them do: its last row is cut then."
function check_last_row(file, side)
    whole = filesize(file) > 0 && open(stream -> read(seek(stream, filesize(file) - 1), UInt8), file) == UInt8('\n')
    whole || error("the $(basename(file)) of $side is not complete: its last row is cut")
    return nothing
end

"""
What a run says of itself: summary.csv by column, which a run writes last; empty for a file named by itself.  Stops when
the folder has none, since the run did not end then, and when the run stopped before the end of the path.
"""
function record_of(path, side)
    isdir(path) || return Dict{String,String}()
    folder = results_folder(path)
    file = joinpath(folder, "summary.csv")
    isfile(file) || error("$side did not end: there is no summary.csv in $folder, which a run writes last (to " *
        "compare its solution file as it is, name the file itself)")
    lines = [csv_fields(line) for line in split(read_lines_text(file), '\n'; keepempty=false)]
    length(lines) == 2 && length(lines[1]) == length(lines[2]) ||
        error("the summary.csv of $side is not complete ($folder)")
    record = Dict{String,String}(zip(lines[1], lines[2]))
    # what every version writes there and the comparison goes by; without it a file that is missing would not be missed
    version = tryparse(VersionNumber, something(configured(path, "solver_version"), ""))
    wanted = vcat(["integrator", "shock_path", "rows", "continuation_complete"],
        version === nothing || version < v"2.0.0" ? String[] : ["welfare_decomposition", "subtotal_groups", "solution_rows"])
    whole(name) = !isempty(get(record, name, "")) && (!(name in ("rows", "subtotal_groups", "solution_rows")) ||
        tryparse(Int, record[name]) !== nothing) && (!(name in ("continuation_complete", "welfare_decomposition")) ||
        record[name] in ("true", "false"))
    gone = filter(!whole, wanted)
    isempty(gone) || error("the summary.csv of $side is not as a run writes it: it does not say ", join(gone, ", "), " ($folder)")
    configured(path, "welfare-decomposition") == "true" && !has_welfare(record) &&
        error("$side was made with --welfare on, and its summary.csv says that it has no welfare decomposition ($folder)")
    get(record, "continuation_complete", "true") == "false" && error("$side stopped before the end of the path: its " *
        "solution is not that of the whole shock ($folder)")
    return record
end

"""
Stops when the solution file of a run is not what the run wrote.  `rows`: those it has.  The record has their number
(`solution_rows`); that of an earlier version has the unknowns (`rows`), all of which its solution file holds.
"""
function check_rows(folder, record, rows, side)
    check_last_row(joinpath(folder, "julia_integrated_solution.csv"), side)
    exact = haskey(record, "solution_rows")
    wrote = parse(Int, get(record, exact ? "solution_rows" : "rows", "0"))
    (exact ? rows == wrote : rows >= wrote) ||
        error("the solution file of $side is not complete: it has $rows rows, and the run wrote $wrote ($folder)")
    return nothing
end

# The files of --integrated-reports on: the variable, the columns of its label and of its value, and a variable of the
# solution over the same sets, by which the number of rows is known.
const REPORT_FILES = [
    (file="qfe.csv", variable="qfe", labels=("factor", "activity", "region"), value="value", like="qes"),
    (file="qxs.csv", variable="qxs", labels=("commodity", "source"), value="pct", like="qxw")]

"Stops on a result that a file of a run has twice: which of the two is the run's cannot be known."
refuse_twice(file, side, variable, label) = error("the $file of $side has $variable(", replace(label, '|' => ','),
    ") twice: it is not as the run wrote it")

"How many cells the sets of a table have: the elements at each place of its labels, multiplied."
function full_size(cells)
    places = Dict{Int,Set{SubString{String}}}()
    for label in keys(cells), (place, name) in enumerate(eachsplit(label, '|'))
        push!(get!(Set{SubString{String}}, places, place), name)
    end
    return prod(length, values(places); init=1)
end

"""
The tables of the integrated reports of a run, by the names they are compared under: `qfe` where the solution file does
not have it (so that it meets GEMPACK's), otherwise the name of the variable with that of the file.
"""
function reports_of(path, solution, side)
    folder = results_folder(path)
    found = Dict{String,Dict{String,Float64}}()
    asked = configured(path, "cge301-integrate-reports") == "true"
    for report in REPORT_FILES
        file = joinpath(folder, report.file)
        if !isfile(file)
            asked && error("$side was made with --integrated-reports on and has no $(report.file)")
            continue
        end
        check_last_row(file, side)
        cells = Dict{String,Float64}()
        once!(label) = haskey(cells, label) ? refuse_twice(report.file, side, report.variable, label) : label
        open(file) do stream
            header = csv_fields(readline(stream))
            columns = [something(findfirst(==(name), header), 0) for name in (report.labels..., report.value)]
            0 in columns && error("the $(report.file) of $side does not have the columns it should")
            for (row, line) in enumerate(eachline(stream))
                fields = split(line, ',')
                length(fields) == length(header) || error("the $(report.file) of $side is not complete: row $row is cut")
                cells[once!(label_of(fields, columns[1:end-1]))] = parse(Float64, fields[columns[end]])
            end
        end
        wanted = haskey(solution, report.like) ? full_size(solution[report.like]) : max(1, length(cells))
        length(cells) == wanted ||
            error("the $(report.file) of $side is not complete: it has $(length(cells)) of $wanted rows")
        own_name = report.variable == "qfe" && !haskey(solution, "qfe")
        found[own_name ? report.variable : "$(report.variable) ($(report.file))"] = cells
    end
    return found
end

"""
The unit that a row of a solution file shows.  It has the result, the sum of the rates and the percentage change that the
sum makes: the result is the second for a change (`:change`) and the third for a variable in per cent (`:percent`).  The
two are one for a result of zero, which shows nothing (`:unknown`); a result that is none of them is `:neither`.
"""
unit_in_row(result, sum_of_rates, percentage) = sum_of_rates == percentage ? :unknown :
    result == percentage ? :percent : result == sum_of_rates ? :change : :neither

"""
The results of one side, a run of the solver or a header array file: `tables` (variable => its cells), `left_out` (the
arrays of a header array file whose cells cannot be matched, a name occurring twice), `solution`: whether the names are
variables of a solution (false: headers of a welfare or volume file), `apart`: the variables that are not from the
solution file, and `units`: what the rows of the solution file show of them (unit_in_row).  `record`: what the run says of
itself (record_of).
"""
function solution_of(path, record, side)
    units = Dict{String,Symbol}()
    if isfile(path) && lowercase(last(splitext(path))) != ".csv"
        tables, left_out, solution = arrays_of(path)
        return (tables=tables, left_out=left_out, solution=solution, apart=String[], units=units)
    end
    folder = isfile(path) ? dirname(path) : results_folder(path)
    file = isfile(path) ? path : joinpath(folder, "julia_integrated_solution.csv")
    isfile(file) || error("no julia_integrated_solution.csv in $path")
    found, rows = Dict{String,Dict{String,Float64}}(), 0
    open(file) do stream
        header = csv_fields(readline(stream))
        position = Dict(name => index for (index, name) in enumerate(header))
        columns = [get(position, name, 0) for name in ("variable", "dim1", "dim2", "dim3", "dim4", "value",
            "integrated_log_percent", "level_percent_change")]
        0 in columns && error("$file does not have the columns of a solution file")
        for line in eachline(stream)
            isempty(line) && continue
            rows += 1
            fields = occursin('"', line) ? csv_fields(line) : split(line, ',')
            length(fields) == length(header) || error("row $rows of $file is not complete")
            variable = lowercase(fields[columns[1]])
            label = label_of(fields, columns[2:5])
            cells = get!(() -> Dict{String,Float64}(), found, variable)
            haskey(cells, label) && refuse_twice("solution file", side, variable, label)
            cells[label] = parse(Float64, fields[columns[6]])
            unit = unit_in_row(fields[columns[6]], fields[columns[7]], fields[columns[8]])
            unit === :unknown || unit !== :neither && get!(units, variable, unit) === unit ||
                error("the solution file of $side is not as the run wrote it: $variable($(replace(label, '|' => ','))) is ",
                    unit === :neither ? "neither the change nor the percentage change of its row" : unit === :change ?
                    "a change, and other rows of $variable are in per cent" : "in per cent, and other rows of $variable are changes")
        end
    end
    reports = Dict{String,Dict{String,Float64}}()
    if isdir(path)
        check_rows(folder, record, rows, side)
        reports = reports_of(path, found, side)
        merge!(found, reports)
    end
    return (tables=Dict{String,Table}(found), left_out=String[], solution=true, apart=collect(keys(reports)), units=units)
end

"The label of a row of a CSV file: the element names in `columns`, joined by `|` (without sets: the empty text)."
function label_of(fields, columns)
    label = lowercase(fields[columns[1]])
    for column in columns[2:end]
        isempty(fields[column]) || (label = label * "|" * lowercase(fields[column]))
    end
    return label
end

"What the configuration in the folder of a run says under `key`, as text; nothing for anything else than a run."
function configured(path, key)
    isdir(path) || return nothing
    for folder in (path, dirname(abspath(rstrip(path, ['\\', '/']))))        # the folder of the run, or its results\
        file = joinpath(folder, "configuration.json")
        isfile(file) || continue
        found = match(Regex("\"$key\"\\s*:\\s*(?:\"([^\"]*)\"|([^\",}\\s]+))"), read(file, String))
        found === nothing || return String(something(found.captures...))
    end
    return nothing
end

"""
Whether two runs must have the same results: one model, one closure (by the digests in their configurations) and the
welfare decomposition in both or in neither.  False when it is not known (a file; a run of an earlier version).
"""
function same_results_expected(first_path, second_path, with_welfare)
    both(key) = (one = configured(first_path, key); one !== nothing && one == configured(second_path, key))
    return both("model_sha256") && both("closure_sha256") && with_welfare[1] == with_welfare[2]
end

"Whether a run ended an interval with a residual above its limit, the launcher's `needs refinement`; nothing: unknown."
function needs_refinement(path)
    isdir(path) || return false
    file = joinpath(results_folder(path), "collocation_accuracy.csv")
    isfile(file) || return nothing
    lines = split(read_lines_text(file), '\n'; keepempty=false)
    column = findfirst(==("maximum_scaled_stage_residual"), csv_fields(lines[1]))
    limit = parse(Float64, something(configured(path, "refine_limit"), "0.005"))
    return column !== nothing && any(line -> !(parse(Float64, csv_fields(line)[column]) <= limit), lines[2:end])
end

"""
What a run has of groups of shocks: whether its scenario `asked` for them (the record has their number), whether their
parts are there (`made`; `why` not otherwise), and for each group the fingerprint of the components it shocks
(subtotal_groups.csv).  Descriptions are not looked at: two groups are the same when they take the same shocks.
"""
function groups_of(path, record)
    number = parse(Int, get(record, "subtotal_groups", "0"))
    number == 0 && return (asked=false, made=false, why="", components=String[])
    folder = results_folder(path)
    not_made(why) = (asked=true, made=false, why=why, components=String[])
    summary = joinpath(folder, "subtotals_summary.txt")
    isfile(summary) && occursin("not made", readline(summary)) &&
        return not_made("could not make them (subtotals_summary.txt in the results says why)")
    gone = [name for name in ("subtotals.csv", "subtotal_groups.csv") if !isfile(joinpath(folder, name))]
    isempty(gone) || return not_made("has $number groups and no " * join(gone, " and no "))
    rows = [csv_fields(line) for line in readlines(joinpath(folder, "subtotal_groups.csv")) if !isempty(strip(line))]
    column = isempty(rows) ? nothing : findfirst(==("components"), rows[1])
    column === nothing && return not_made("has a subtotal_groups.csv that does not say which shocks its groups take")
    length(rows) - 1 == number && all(row -> length(row) == length(rows[1]), rows) ||
        return not_made("has a subtotal_groups.csv that is not complete: $(length(rows) - 1) of its $number groups")
    return (asked=true, made=true, why="", components=[row[column] for row in rows[2:end]])
end

"""
Whether the parts of two runs can be compared, and if not, why: `(compare, why, failed)`; `failed` when both runs were
asked for parts, so that a comparison without them has not looked at what it was made for.
"""
function parts_comparable(first_groups, second_groups)
    first_groups.asked || second_groups.asked || return (false, "", false)
    first_groups.asked && second_groups.asked ||
        return (false, "only the $(first_groups.asked ? "first" : "second") run has groups", false)
    whys = ["the $which run $(groups.why)" for (which, groups) in (("first", first_groups), ("second", second_groups))
            if !groups.made]
    isempty(whys) || return (false, join(whys, ", "), true)
    first_groups.components == second_groups.components ||
        return (false, "the groups of the two runs do not take the same shocks", true)
    return (true, "", false)
end

"""
The parts of the groups of shocks of a run, by `qo (group 1)`.  subtotals.csv has to be whole: a part for each of the
`groups`, and a row with the result itself for every result of the solution file (`source`: solution_of).
"""
function parts_of(path, source, groups, side)
    file = joinpath(results_folder(path), "subtotals.csv")
    check_last_row(file, side)
    whole = Dict{String,Dict{String,Float64}}()
    parts = [Dict{String,Dict{String,Float64}}() for _ in 1:groups]
    open(file) do stream
        header = csv_fields(readline(stream))
        columns = ["variable", "dim_count", "dim1", "dim2", "dim3", "dim4", "total"]
        header == vcat(columns, ["subtotal_$group" for group in 1:groups]) ||
            error("the subtotals.csv of $side is not complete: its columns are not those of $groups groups")
        for (row, line) in enumerate(eachline(stream))
            isempty(line) && continue
            fields = occursin('"', line) ? csv_fields(line) : split(line, ',')
            length(fields) == length(header) || error("the subtotals.csv of $side is not complete: row $row is cut")
            variable, label = lowercase(fields[1]), label_of(fields, 3:6)
            totals = get!(() -> Dict{String,Float64}(), whole, variable)
            haskey(totals, label) && refuse_twice("subtotals.csv", side, variable, label)
            totals[label] = parse(Float64, fields[7])
            for group in 1:groups
                get!(() -> Dict{String,Float64}(), parts[group], variable)[label] = parse(Float64, fields[7 + group])
            end
        end
    end
    results = without_row = 0
    for (variable, cells) in source.tables
        variable in source.apart && continue
        for (label, result) in by_label(cells)
            results += 1
            said = haskey(whole, variable) ? get(whole[variable], label, nothing) : nothing
            if said === nothing
                without_row += 1
            elseif !isequal(said, result)
                error("the subtotals.csv of $side is not of its solution file: ",
                    "$variable($(replace(label, '|' => ','))) is $said there and $result in the solution")
            end
        end
    end
    without_row == 0 ||
        error("the subtotals.csv of $side is not complete: $without_row of its $results results have no row")
    return Dict{String,Table}(
        part_name(variable, group) => cells for group in 1:groups for (variable, cells) in parts[group])
end

# The files of the welfare decomposition (--welfare on) and the number of their arrays (gtap_welfare_decomposition.jl).
const WELFARE_FILES = ["welfare.har" => 30, "volume.har" => 12]
group_welfare_files(groups) = ["welfare_subtotal_$group.har" => last(WELFARE_FILES[1]) for group in 1:groups]

has_welfare(record) = get(record, "welfare_decomposition", "false") == "true"

"The arrays of a welfare file of a run, by `welfare.har a231`."
function welfare_arrays(path, name, arrays, side)
    file = joinpath(results_folder(path), name)
    isfile(file) || error("$side has the welfare decomposition and no $name")
    found, left_out, _ = arrays_of(file)
    isempty(left_out) ||
        error("the $name of $side has arrays in which an element name occurs twice: $(join(left_out, ", "))")
    length(found) == arrays || error("the $name of $side is not complete: it has $(length(found)) of $arrays arrays")
    return Dict{String,Table}("$name $header" => table for (header, table) in found)
end

# ------------------------------------------------------------------------------------------------ the comparison

mutable struct Tally
    cells::Int
    outside::Int                  # outside the yardstick
    outside_exact::Int
    not_numbers::Int              # NaN or infinite in one of the two: outside by both measures
    # with a second run of the reference (--settled)
    unsettled::Int                # it differs from the reference by more than the exact tolerance, or lacks the result
    absent::Int                   # of these: it lacks the result
    alone::Int                    # judged without it: it has no such file or groups
    alone_outside::Int            # of these: outside the exact tolerance
    deciding::Int                 # outside the exact tolerance, the results not settled left out
    largest::Float64
    variable::String
    cell::String
    total::Float64
end
Tally() = Tally(0, 0, 0, 0, 0, 0, 0, 0, 0, -1.0, "", "", 0.0)

# the results in which the reference and its second run agree, and how many of them are outside the exact tolerance
agreed(tally) = tally.cells - tally.not_numbers - tally.unsettled - tally.alone
agreed_outside(tally) = tally.deciding - tally.not_numbers - tally.alone_outside

const GROUPS = ["all", "percentage change", "EV and trade balance, USD million",
    "welfare decomposition, USD million", "change in a ratio", OWN_CHANGE, "EV alone, USD million", PARTS, FILE_MONEY,
    FILE_PERCENT]

"""
What a comparison has found: the tallies by group of results (GROUPS), the results outside the deciding tolerance
(`flagged`, when they are asked for), the variables and the results of shared variables that one side alone has,
and what could not be compared: `notes` where one of the two was not asked for it, `failures` where the comparison
cannot pass for that reason, whatever the results.
"""
struct Findings
    exact::Bool
    keep_flagged::Bool
    tallies::Dict{String,Tally}
    flagged::Vector{Vector{String}}
    variables_alone::Vector{Int}            # found in the first only, in the second only
    cells_alone::Vector{Int}
    names_alone::Vector{String}             # the first three of them
    notes::Vector{String}
    failures::Vector{String}
end

# One result, into the tallies of its variable.  `z`: what the second run of the reference has (nothing: it lacks the
# result); `second_run`: :none (there is none), :asked, or :lacking (it has nothing of this kind, so the result is
# judged without it).
# A result that is not a number cannot agree with anything, whatever the second run says.  (The comparisons below are
# all false for NaN, and an infinite value is not above 2 per cent of itself: such results would pass.)
@inline function judge!(findings, tallies, variable, limit, table, place, x, y, z, second_run)
    numbers = isfinite(x) && isfinite(y)
    gap = numbers ? abs(x - y) : Inf
    within = EXACT_ABSOLUTE + EXACT_RELATIVE * abs(y)
    outside = !numbers || (gap > limit && gap > 0.02 * max(abs(x), abs(y)))
    outside_exact = !numbers || gap > within
    unsettled = numbers && second_run === :asked && (z === nothing || !(abs(z - y) <= within))
    alone = numbers && second_run === :lacking
    for tally in tallies
        tally.cells += 1
        tally.outside += outside
        tally.outside_exact += outside_exact
        tally.not_numbers += !numbers
        tally.unsettled += unsettled
        tally.absent += unsettled && z === nothing
        tally.alone += alone
        tally.alone_outside += alone && outside_exact
        tally.deciding += outside_exact && !unsettled
        numbers || continue                                 # the largest and the mean gap are of numbers
        tally.total += gap
        if gap > tally.largest
            tally.largest, tally.variable, tally.cell = gap, variable, cell_label(table, place)
        end
    end
    findings.keep_flagged && (findings.exact ? outside_exact && !unsettled : outside) &&
        push!(findings.flagged, [variable, cell_label(table, place), string(x), string(y)])
    return nothing
end

"Which cells of an array of a welfare file are in per cent: a function of the place in it, or of the label."
function in_percent(table::NamedArray)
    axis = findfirst(names -> any(in(PERCENT_ELEMENTS), names), table.names)
    axis === nothing && return Returns(false)
    step = prod(length, table.names[1:axis-1]; init=1)
    percent = [name in PERCENT_ELEMENTS for name in table.names[axis]]
    return place -> percent[mod1(cld(place, step), length(percent))]
end
in_percent(table::Dict{String,Float64}) = label -> any(in(PERCENT_ELEMENTS), eachsplit(label, '|'))

"""
The cells of one variable that two tables share.  `rule`: for a table, the function that gives a cell its tallies and its
floor.  Returns how many cells each has alone.
"""
function compare_cells!(findings, rule, variable, a::NamedArray, b::NamedArray, c, second_run)
    a.names == b.names && (c === nothing || (c isa NamedArray && c.names == a.names)) &&
        return compare_places!(findings, rule(a), variable, a, b, c, second_run)
    return compare_cells!(findings, rule, variable, by_label(a), by_label(b), c, second_run)
end
function compare_cells!(findings, rule, variable, a::Table, b::Table, c, second_run)
    first_cells, third_cells = by_label(a), c === nothing ? nothing : by_label(c)
    return compare_labels!(findings, rule(first_cells), variable, first_cells, by_label(b), third_cells, second_run)
end

function compare_places!(findings, rule, variable, a, b, c, second_run)
    for place in eachindex(a.values)
        tallies, limit = rule(place)
        judge!(findings, tallies, variable, limit, a, place, Float64(a.values[place]), Float64(b.values[place]),
            c === nothing ? nothing : Float64(c.values[place]), second_run)
    end
    return 0, 0
end

function compare_labels!(findings, rule, variable, a, b, c, second_run)
    matched = 0
    alone(label) = length(findings.names_alone) < 3 &&
        push!(findings.names_alone, isempty(label) ? variable : "$variable($(replace(label, '|' => ',')))")
    for (label, x) in a
        y = get(b, label, nothing)
        y === nothing && (alone(label); continue)
        matched += 1
        tallies, limit = rule(label)
        judge!(findings, tallies, variable, limit, a, label, x, y, c === nothing ? nothing : get(c, label, nothing),
            second_run)
    end
    length(b) == matched || foreach(label -> haskey(a, label) || alone(label), keys(b))
    return length(a) - matched, length(b) - matched
end

"""
Every variable that the tables `a` and `b` share.  `c`: those of the second run of the reference, or nothing;
`units`: of the variables of a solution, each with a floor of its own (nothing: arrays of a welfare or volume file, whose
cells are in USD million or in per cent); `other_units`: the variables that have another unit in each, which are passed over.
"""
function compare_tables!(findings, a, b, c, second_run; units=nothing, other_units=String[])
    tallies_of(names...) = [findings.tallies[name] for name in names]
    money, percent = tallies_of("all", FILE_MONEY), tallies_of("all", FILE_PERCENT)
    function of_file(table)
        per_cent = in_percent(table)
        return cell -> per_cent(cell) ? (percent, 0.01) : (money, 1.0)
    end
    for variable in sort!(collect(intersect(keys(a), keys(b))))
        whole_name(variable) in other_units && continue
        rule = if units !== nothing
            unit = unit_of(variable, units)
            kind = kind_of(variable, unit)
            names = variable == "ev" ? ("all", kind, "EV alone, USD million") : ("all", kind)
            fixed = (tallies_of(names...), floor_of(unit, a[variable], b[variable]))
            table -> Returns(fixed)
        else
            of_file
        end
        findings.cells_alone .+= compare_cells!(findings, rule, variable, a[variable], b[variable],
            c === nothing ? nothing : get(c, variable, nothing), second_run)
    end
    only_first, only_second = setdiff(keys(a), keys(b)), setdiff(keys(b), keys(a))
    findings.variables_alone .+= (length(only_first), length(only_second))
    for variable in Iterators.flatten((only_first, only_second))
        length(findings.names_alone) < 3 && push!(findings.names_alone, variable)
    end
    return nothing
end

"""
Compare two runs, or a run with a header array file.  `tolerance`: the deciding one, yardstick or exact; `settled`: a
second run of the reference, or nothing.  Returns the Findings, the arrays left out because their cells cannot be
matched, and the records of the runs.

A result that the second run of the reference lacks is not settled.  What it has nothing of, the parts of these groups
or the welfare files, is judged without it: all of it would count as not settled, and none would decide.
"""
function compare(first_path, second_path; tolerance="yardstick", settled=nothing, keep_flagged=false)
    paths = settled === nothing ? [first_path, second_path] : [first_path, second_path, settled]
    sides = ["the first run", "the second run", "the second run of the reference"][1:length(paths)]
    findings = Findings(tolerance == "exact", keep_flagged, Dict(name => Tally() for name in GROUPS), Vector{String}[],
        [0, 0], [0, 0], String[], String[], String[])
    second_run(has) = settled === nothing ? :none : has ? :asked : :lacking
    third(tables) = length(tables) < 3 ? nothing : tables[3]
    records = [record_of(path, side) for (path, side) in zip(paths, sides)]
    sources = [solution_of(path, record, side) for (path, record, side) in zip(paths, records, sides)]
    tables = [source.tables for source in sources]
    # the unit of a variable, where the file of one of the two shows it.  (A variable that has another unit in each of the
    # two has no results in common; the unit taken decided on the first or the second run, whichever was named first)
    units = merge(sources[1].units, sources[2].units)
    other_units = sort!([variable for (variable, unit) in sources[1].units if units[variable] !== unit])
    isempty(other_units) || push!(findings.failures, "$(join(other_units, ", ")): a change in one of the two, in per cent in the " *
        "other, so that the results cannot be compared")
    compare_tables!(findings, tables[1], tables[2], third(tables), second_run(true);
        units=sources[1].solution && sources[2].solution ? units : nothing,     # else headers of a welfare or volume file
        other_units=other_units)
    # an array that both have, whose names occur twice on one side
    everything(side) = union(keys(tables[side]), sources[side].left_out)
    unmatched = sort!(collect(intersect(union(sources[1].left_out, sources[2].left_out), everything(1), everything(2))))
    isempty(unmatched) || push!(findings.failures,
        "both have $(join(unmatched, ", ")), whose cells cannot be matched (a name occurs twice, or there are no names)")

    # the parts of groups of shocks
    all_groups = [groups_of(path, record) for (path, record) in zip(paths, records)]
    groups = all_groups[1]
    with_parts, why, failed = parts_comparable(groups, all_groups[2])
    with_groups = [1, 2]                                             # the sides that have these groups
    settled !== nothing && all_groups[3] == groups && push!(with_groups, 3)
    if with_parts
        try
            parts = [parts_of(paths[side], sources[side], length(groups.components), sides[side]) for side in with_groups]
            compare_tables!(findings, parts[1], parts[2], third(parts), second_run(3 in with_groups); units=units,
                other_units=other_units)
        catch problem
            problem isa ErrorException || rethrow()
            with_parts, why, failed = false, problem.msg, true
        end
    end
    isempty(why) || push!(findings.notes, "the parts of groups of shocks are not compared: $why")
    failed && push!(findings.failures, "both runs were asked for the parts of groups of shocks, which could not be compared")

    # the files of the welfare decomposition
    with_welfare = has_welfare.(records)
    if with_welfare[1] && with_welfare[2]
        try
            for (files, has) in ((WELFARE_FILES, settled !== nothing && with_welfare[3]),
                    (with_parts ? group_welfare_files(length(groups.components)) : empty(WELFARE_FILES),
                        settled !== nothing && with_welfare[3] && 3 in with_groups)), (name, count) in files
                arrays = [welfare_arrays(paths[side], name, count, sides[side]) for side in (has ? (1, 2, 3) : (1, 2))]
                compare_tables!(findings, arrays[1], arrays[2], third(arrays), second_run(has))
            end
        catch problem
            problem isa ErrorException || rethrow()
            push!(findings.notes, "the files of the welfare decomposition are not compared, or not all: $(problem.msg)")
            push!(findings.failures,
                "both runs were asked for the files of the welfare decomposition, which could not be compared")
        end
    elseif isdir(first_path) && isdir(second_path) && (with_welfare[1] || with_welfare[2])
        push!(findings.notes, "the files of the welfare decomposition are not compared: only the " *
            "$(with_welfare[1] ? "first" : "second") run has them")
    end

    # runs of one model and one closure: what only one of them has (the integrated reports apart, which are asked for)
    if same_results_expected(first_path, second_path, with_welfare)
        apart = length(symdiff(sources[1].apart, sources[2].apart))
        if sum(findings.cells_alone) > 0 || sum(findings.variables_alone) > apart
            some = join(setdiff(findings.names_alone, sources[1].apart, sources[2].apart), ", ")
            push!(findings.failures, "the two are runs of one model and one closure, and one has results that the other " *
                "lacks" * (isempty(some) ? "" : " ($some" * (length(findings.names_alone) < 3 ? ")" : ", ...)")))
        end
    end
    return findings, sort(unique(vcat(sources[1].left_out, sources[2].left_out))), records
end

function main(arguments)
    positional, options = read_options(arguments; flags=["help"],
        known=["tolerance", "settled", "cells", "out", "help"])
    if haskey(options, "help") || length(positional) != 2
        println("julia compare_runs.jl <first> <second> [--tolerance yardstick|exact] [--settled <third>] [--cells FILE] [--out FILE]")
        println("  <first>, <second>: a run of the solver (its folder), or a header array file (a solution of")
        println("  GEMPACK written by SLTOHT; a welfare or volume file).  exact: 0.00001 + 0.0001 x |second value|")
        println("  --settled <third>: a second run of the reference; only results in which it agrees with the")
        println("  second decide at the exact tolerance")
        return haskey(options, "help") ? 0 : 2
    end
    tolerance = choice(options, "tolerance", TOLERANCES, "yardstick")
    settled = one_path(options, "settled", nothing)
    if solution_file(positional[1]) == solution_file(positional[2])
        println("the two are one and the same run (", solution_file(positional[1]), "): nothing compared")
        return 1
    end
    for option in ("out", "cells")
        # a slip that would write the table over a file of the runs
        target = one_path(options, option, nothing)
        target === nothing || !isfile(target) || !any(path -> realpath(isfile(path) ? path : results_folder(path)) in
            (realpath(target), dirname(realpath(target))), filter(ispath, vcat(positional, something(settled, String[])))) ||
            error("--$option $target is there, among the files that are compared: name another file")
        # a table of an earlier comparison makes way, and nothing else: the configuration of a run lies beside its results
        target === nothing || !ispath(target) || isfile(target) && (filesize(target) == 0 ||
            startswith(readline(target), option == "out" ? "results,cells,outside_yardstick," : "variable,cell,first,second")) ||
            error("--$option $target is there and is not a table that this program wrote: name another file")
    end
    settled !== nothing && solution_file(settled) in solution_file.(positional) &&
        error("--settled names one of the two runs; it takes a second run of the reference: another file or folder, " *
            "from a run with more steps")
    findings, left_out, records = compare(positional[1], positional[2]; tolerance=tolerance, settled=settled,
        keep_flagged=haskey(options, "cells"))
    tallies = findings.tallies
    header = ["results", "cells", "outside_yardstick", "outside_exact"]
    settled === nothing || append!(header, ["outside_exact_deciding", "reference_not_settled"])
    rows = [vcat(header, ["largest_gap", "mean_gap", "largest_gap_variable", "largest_gap_cell"])]
    for name in GROUPS
        tally = tallies[name]
        tally.cells == 0 && continue
        counts = [name, string(tally.cells), string(tally.outside), string(tally.outside_exact)]
        settled === nothing || append!(counts, [string(tally.deciding), string(tally.unsettled)])
        numbers = tally.cells - tally.not_numbers        # the largest and the mean gap are of these
        push!(rows, vcat(counts, numbers == 0 ? ["", "", "", ""] :
            [string(tally.largest), string(tally.total / numbers), tally.variable, tally.cell]))
    end
    widths = [maximum(length(row[column]) for row in rows) for column in eachindex(rows[1])]
    for row in rows
        println(join((rpad(row[column], widths[column]) for column in eachindex(row)), "  "))
    end
    isempty(left_out) ||
        println("left out (a name occurs twice, or the cells have no names): ", join(left_out, ", "))
    for (what, (first_only, second_only)) in ("variables in one run only" => findings.variables_alone,
            "results of variables that both have, found in one only (not compared)" => findings.cells_alone)
        first_only + second_only == 0 ||
            println(what, ": ", first_only, " in the first, ", second_only, " in the second")
    end
    foreach(println, findings.notes)
    sides = [("the first run", positional[1]), ("the second run", positional[2])]
    settled === nothing || push!(sides, ("the second run of the reference", settled))
    for (which, path) in sides
        unsettled = needs_refinement(path)
        unsettled === nothing && println("note: $which has no collocation_accuracy.csv: whether it settled is not known")
        unsettled === true && println("note: $which needs refinement; only a finer run that has settled can confirm it")
    end
    both(column) = [get(record, column, "") for record in records[1:2]]
    intervals, shock_paths = both("intervals"), both("shock_path")
    "" in intervals || intervals[1] != intervals[2] || println("note: both runs take the shocks in the same ",
        count(==(','), intervals[1]) + 1, " intervals, so the error that comes from the intervals does not show here; ",
        "a run with more of them shows it")
    "" in shock_paths || shock_paths[1] == shock_paths[2] || println("note: the shocks of the two runs take different ",
        "paths (", shock_paths[1], ", ", shock_paths[2], "); what is added up along the path (the welfare ",
        "decomposition, the parts of groups of shocks, price and quantity indices) differs for that reason alone")
    if haskey(options, "out")
        open(io -> foreach(row -> println(io, csv_line(row)), rows), only(options["out"]), "w")
    end
    if haskey(options, "cells")
        open(only(options["cells"]), "w") do io
            println(io, "variable,cell,first,second")
            foreach(row -> println(io, csv_line(row)), sort(findings.flagged))
        end
    end
    total = tallies["all"]
    if total.cells == 0
        println("the two have no result in common: nothing compared")
        return 1
    end
    outside, what = tolerance == "exact" ?
        (total.outside_exact, "the exact tolerance (0.00001 + 0.0001 x |second value|)") :
        (total.outside, "the yardstick")
    println(outside == 0 ? "no result outside $what" : "$outside results outside $what", " (", total.cells,
        " compared)")
    total.not_numbers == 0 || println(total.not_numbers, " of them are not numbers (NaN or infinite) in one of the ",
        "two: such a result is outside, whatever the other value")
    if settled !== nothing
        println("the reference and its second run differ by more than the exact tolerance in ", total.unsettled,
            " results", total.absent == 0 ? "" : " ($(total.absent) of them the second run does not have)",
            "; outside it where they agree: ", agreed_outside(total), " of ", agreed(total))
        lacking = [name for name in (PARTS, FILE_MONEY, FILE_PERCENT) if tallies[name].alone > 0]
        isempty(lacking) || println("judged without the second run of the reference, which does not have them (",
            join(lacking, "; "), "): ", total.alone_outside, " of ", total.alone, " outside the exact tolerance")
        if tolerance == "exact"
            outside = total.deciding
            if agreed(total) == 0 && total.not_numbers == 0
                println("the reference and its second run agree in no result: nothing decides")
                return 1
            end
        end
    end
    foreach(why -> println("the comparison does not pass: ", why), findings.failures)
    return outside == 0 && isempty(findings.failures) ? 0 : 1
end

if !@isdefined(COMPILED_LAUNCHER) && started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "compare_runs.jl"))
end
