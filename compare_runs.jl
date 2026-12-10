# Two solutions compared result by result.  Julia only.
#
#   julia compare_runs.jl <run or results folder> <run or results folder> [--cells FILE] [--out FILE]
#
# Every result the two runs share is compared (643,184 for GTAP 12b: the 558,424 unknowns of the solver and the
# demand for endowments by sector).  A result counts as outside the yardstick when the two values differ by more
# than a floor AND by more than 2 per cent of the larger of the two.  The floor is 0.01 for percentage changes,
# 1.0 for results in USD million (EV, its decomposition, the trade balances) and 0.000001 for changes in ratios.
# Two runs of the same setting already differ in the last digits (the linear solves stop at a tolerance and the
# threads add in a different order): up to 0.0006 of a percentage point and USD 0.03 million in the runs of the
# technical paper.
#
# Typical use: run a new kind of scenario at both settings and compare the two.  If nothing is outside, the fast
# setting is enough for scenarios of that kind.
#   --cells FILE   write the results that are outside to a CSV file
#   --out FILE     write the summary table to a CSV file
# The exit code is 0 when no result is outside, 1 otherwise.

include(joinpath(@__DIR__, "launcher_common.jl"))

const RATIO_PREFIXES = ("del_tbalry", "del_indtax", "del_tax", "del_ttax")     # changes in ratios, not money
const MONEY_PREFIXES = ("ev", "wev", "del_tbal", "cnt")                         # USD million

is_ratio(variable) = any(prefix -> startswith(variable, prefix), RATIO_PREFIXES)
is_money(variable) = any(prefix -> startswith(variable, prefix), MONEY_PREFIXES)
floor_of(variable) = is_ratio(variable) ? 1.0e-6 : is_money(variable) ? 1.0 : 0.01

function kind_of(variable)
    is_ratio(variable) && return "change in a ratio"
    startswith(variable, "cnt") && return "welfare decomposition, USD million"
    is_money(variable) && return "EV and trade balance, USD million"
    return "percentage change"
end

results_folder(path) = isfile(joinpath(path, "julia_integrated_solution.csv")) ? path : joinpath(path, "results")

"variable => (label => value) for one run; a variable with a repeated label is left out, as it cannot be matched."
function solution_of(path)
    folder = results_folder(path)
    file = joinpath(folder, "julia_integrated_solution.csv")
    isfile(file) || error("no julia_integrated_solution.csv in $path")
    found, repeated = Dict{String,Dict{String,Float64}}(), Set{String}()
    open(file) do stream
        header = csv_fields(readline(stream))
        position = Dict(name => index for (index, name) in enumerate(header))
        columns = [position[name] for name in ("variable", "dim1", "dim2", "dim3", "dim4", "value")]
        for line in eachline(stream)
            isempty(line) && continue
            fields = occursin('"', line) ? csv_fields(line) : split(line, ',')
            variable = lowercase(fields[columns[1]])
            label = lowercase(fields[columns[2]])
            for column in columns[3:5]
                part = fields[column]
                isempty(part) || (label = label * "|" * lowercase(part))
            end
            cells = get!(() -> Dict{String,Float64}(), found, variable)
            haskey(cells, label) && push!(repeated, variable)
            cells[label] = parse(Float64, fields[columns[6]])
        end
    end
    extra = joinpath(folder, "qfe.csv")             # demand for endowments by sector, written beside the solution
    if isfile(extra) && !haskey(found, "qfe")
        cells = Dict{String,Float64}()
        open(extra) do stream
            header = csv_fields(readline(stream))
            position = Dict(name => index for (index, name) in enumerate(header))
            columns = [position[name] for name in ("factor", "activity", "region", "value")]
            for line in eachline(stream)
                isempty(line) && continue
                fields = split(line, ',')
                label = join((lowercase(fields[column]) for column in columns[1:3]), "|")
                haskey(cells, label) && push!(repeated, "qfe")
                cells[label] = parse(Float64, fields[columns[4]])
            end
        end
        found["qfe"] = cells
    end
    foreach(variable -> delete!(found, variable), repeated)
    return found, sort(collect(repeated))
end

mutable struct Tally
    cells::Int
    outside::Int
    largest::Float64
    variable::String
    cell::String
    total::Float64
end
Tally() = Tally(0, 0, -1.0, "", "", 0.0)

function add!(tally::Tally, gap, outside, variable, label)
    tally.cells += 1
    tally.outside += outside
    tally.total += gap
    if gap > tally.largest
        tally.largest, tally.variable, tally.cell = gap, variable, label
    end
    return tally
end

const GROUPS = ["all", "percentage change", "EV and trade balance, USD million",
    "welfare decomposition, USD million", "change in a ratio", "EV alone, USD million"]

"""
Compare two runs.  Returns the tallies by group of results (GROUPS), the results outside the yardstick, the
variables left out because a label occurs twice, and the numbers of variables found in one run only.
"""
function compare(first_path, second_path)
    (first_run, first_skipped), (second_run, second_skipped) = solution_of(first_path), solution_of(second_path)
    tallies = Dict(name => Tally() for name in GROUPS)
    flagged = Vector{String}[]
    for variable in sort(collect(intersect(keys(first_run), keys(second_run))))
        a, b = first_run[variable], second_run[variable]
        limit, kind = floor_of(variable), kind_of(variable)
        for (label, x) in a
            y = get(b, label, nothing)
            y === nothing && continue
            gap = abs(x - y)
            outside = gap > limit && gap > 0.02 * max(abs(x), abs(y))
            add!(tallies["all"], gap, outside, variable, label)
            add!(tallies[kind], gap, outside, variable, label)
            variable == "ev" && add!(tallies["EV alone, USD million"], gap, outside, variable, label)
            outside && push!(flagged, [variable, label, string(x), string(y)])
        end
    end
    skipped = sort(unique(vcat(first_skipped, second_skipped)))
    only_first = length(setdiff(keys(first_run), keys(second_run)))
    only_second = length(setdiff(keys(second_run), keys(first_run)))
    return (tallies=tallies, flagged=flagged, skipped=skipped, only_first=only_first, only_second=only_second)
end

function main(arguments)
    positional, options = read_options(arguments; flags=["help"], known=["cells", "out", "help"])
    if haskey(options, "help") || length(positional) != 2
        println("julia compare_runs.jl <run or results folder> <run or results folder> [--cells FILE] [--out FILE]")
        return haskey(options, "help") ? 0 : 2
    end
    tallies, flagged, skipped, only_first, only_second = compare(positional[1], positional[2])
    rows = [["results", "cells", "outside_yardstick", "largest_gap", "mean_gap", "largest_gap_variable",
        "largest_gap_cell"]]
    for name in GROUPS
        tally = tallies[name]
        tally.cells == 0 && continue
        push!(rows, [name, string(tally.cells), string(tally.outside), string(tally.largest),
            string(tally.total / tally.cells), tally.variable, tally.cell])
    end
    widths = [maximum(length(row[column]) for row in rows) for column in 1:7]
    for row in rows
        println(join((rpad(row[column], widths[column]) for column in 1:7), "  "))
    end
    isempty(skipped) || println("left out (a label occurs twice): ", join(skipped, ", "))
    (only_first + only_second) == 0 ||
        println("variables in one run only: ", only_first, " in the first, ", only_second, " in the second")
    if haskey(options, "out")
        open(io -> foreach(row -> println(io, csv_line(row)), rows), only(options["out"]), "w")
    end
    if haskey(options, "cells")
        open(only(options["cells"]), "w") do io
            println(io, "variable,cell,first,second")
            foreach(row -> println(io, csv_line(row)), sort(flagged))
        end
    end
    total = tallies["all"]
    println(total.outside == 0 ? "no result outside the yardstick" :
            string(total.outside, " results outside the yardstick"), " (", total.cells, " compared)")
    return total.outside == 0 ? 0 : 1
end

if started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "compare_runs.jl"))
end
