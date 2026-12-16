module GTAPSubtotals

# Results by group of shocks.
#
# A scenario file may name groups of its shocks:
#     Subtotal tms("Food","SSA","EU") tms("Mnfcs","SSA","EU") = tariffs of the EU on SSA ;
#     Subtotal to = output taxes ;
# and every result is then also split into what each group brought: the change of a variable is the sum along
# the path of the shocks of (its response to each shock) x (the step of that shock), and the part of a group is
# that sum over the shocks of the group (Harrison, Horridge and Pearson, 2000).  The parts of groups that take
# every shock once add up to the result.  For a variable in per cent a part is in points of the percentage
# change of its level: the group's rate at a point of the path, times the level there relative to the start,
# added up over the whole of the path and not at its stages alone (path_weights!).
#
# What it takes.  At a stage of the path the linear system is solved once more for each group, with the shocks of
# the group alone on its right-hand side, and everything a run works out from a solution is worked out from the
# group's (the welfare block, the recipes of the welfare decomposition).  The run does this after an interval is
# accepted, at the states of its last sweep, and adds the rates up with the weights of the interval
# (run_gtap_gragg_condensed.jl); the results of the run itself are not touched, and a group whose linear system
# cannot be solved ends the parts, not the run.  A scenario file without the statement costs nothing.

using LinearAlgebra: SymTridiagonal, eigen
using SHA: sha256
using ..GTAPCondensedEQ4: component_labels, GTAPCommandFile

"""
    parse_cmf_subtotals(path) -> Vector of (description, items)

The Subtotal statements of a command file, in its order.  An item is a variable with its selectors: none (every
component), an element in quotation marks, or the name of a set, as `tms(COMM,"SSA",REG)`.
"""
# (read strictly, gtap_command_file.jl: a Subtotal statement of another form stops the reader, with its line)
parse_cmf_subtotals(path::AbstractString) =
    NamedTuple[(description=statement.description, items=statement.items)
               for statement in GTAPCommandFile.subtotal_statements(path)]

function _selected(selectors, labels, sets, variable)
    isempty(selectors) && return true
    length(selectors) == length(labels) || error(
        "a Subtotal statement gives $variable $(length(selectors)) arguments; it has $(length(labels))",
    )
    for (selector, label) in zip(selectors, labels)
        if startswith(selector, '"') || startswith(selector, '\'')
            lowercase(strip(selector, ['"', '\''])) == lowercase(label) || return false
        else
            elements = get(sets, lowercase(selector), nothing)
            elements === nothing && error(
                "a Subtotal statement gives $variable the argument $selector, which is not a set of the " *
                "model; an element goes in quotation marks",
            )
            lowercase(label) in elements || return false
        end
    end
    return true
end

"""
    subtotal_members(statements, shocks, system) -> Vector{Vector{Int}}

For each statement, the places in `shocks` (the shocks of the scenario, one component each) that it takes.
Stops on a variable the scenario does not shock and on a statement that takes no shock.
"""
function subtotal_members(statements, shocks, system)
    sets = Dict(lowercase(name) => Set(lowercase.(elements))
        for (name, elements) in zip(system.set_names, system.set_elements))
    members = Vector{Int}[]
    for (number, statement) in pairs(statements)
        found = Int[]
        for item in statement.items
            any(shock -> shock.variable == item.variable, shocks) || error(
                "Subtotal statement $number ($(statement.description)) names $(item.variable), which the " *
                "scenario does not shock",
            )
            for (place, shock) in pairs(shocks)
                shock.variable == item.variable || continue
                _selected(item.selectors, shock.labels, sets, item.variable) && push!(found, place)
            end
        end
        isempty(found) && error("Subtotal statement $number ($(statement.description)) takes no shock of the scenario")
        push!(members, sort!(unique!(found)))
    end
    return members
end

"""
Do the groups take every shock that is not zero exactly once?  Then their parts add up to the result.
"""
function partition(members, shocks)
    taken = zeros(Int, length(shocks))
    for group in members, place in group
        taken[place] += 1
    end
    return all(place -> taken[place] == 1 || (taken[place] == 0 && iszero(shocks[place].value)), eachindex(shocks))
end

"Points and weights of Gauss-Legendre integration from 0 to 1."
function integration_points(count)
    found = eigen(SymTridiagonal(zeros(count), [k / sqrt(4.0 * k^2 - 1.0) for k in 1:(count - 1)]))
    return (found.values .+ 1.0) ./ 2.0, vec(found.vectors[1, :] .^ 2)
end

# numbers of points an interval is integrated with, one after the other until the weights stay (path_weights!)
const POINT_COUNTS = (4, 8, 16, 32, 64)
const WEIGHT_TOLERANCE = 1.0e-10

"""
The polynomials through the stages of an interval at each set of points of POINT_COUNTS: for every point its
weight, the value there of the polynomial of each stage (one at its stage, zero at the others) and the integral
of that polynomial from the start of the interval to the point.
"""
function stage_polynomials(nodes)
    stages = length(nodes)
    coefficients = inv([node^power for node in nodes, power in 0:(stages - 1)])
    return map(POINT_COUNTS) do count
        points, weights = integration_points(count)
        values = [sum(coefficients[power + 1, stage] * point^power for power in 0:(stages - 1))
            for stage in 1:stages, point in points]
        integrals = [sum(coefficients[power + 1, stage] * point^(power + 1) / (power + 1) for power in 0:(stages - 1))
            for stage in 1:stages, point in points]
        (weights=weights, values=values, integrals=integrals)
    end
end

"""
    path_weights!(weights, start, rates, interval, b, polynomials, percent_rows) -> Int

What the rates of each stage of an interval count for in the parts of the groups (`weights`: added-up quantities x
stages).  `start`: the log-percentages at the start of the interval; `rates`: the rates of the solution by stage;
`b`: the weights of the interval.  Returns for how many quantities the last of POINT_COUNTS did not settle them.

A change is added up with the weights of the interval.  The part of a variable in per cent is the integral over the
interval of its level, relative to the start of the run, times the rate of the group.  Between its stages the
solution of an interval is the polynomial through the rates of the stages, and the integral is that of this
polynomial, for the level and for the groups alike; the rates of the stages enter it linearly, so it comes down to
a weight for each stage.  The numbers of points are taken one after the other until two things hold: each weight is
what it was with half the points, and the weights applied to the whole rate give the change of the level itself (which
the parts of groups that take every shock once have to add up to).  The second alone is not enough: where a level
falls and comes back within an interval the whole change is right at any number of points, the errors of the fall and
of the recovery taking each other out, and the parts of the two are wrong.

The level at the stages alone would do where it changes by little within an interval.  It misses a price that
nearly vanishes within one: under the United States tariffs of April 2025 the rent of Panama's coal falls by 99 per
cent, and parts weighted at the stages summed to 67.
"""
function path_weights!(weights, start, rates, interval, b, polynomials, percent_rows)
    rows, stages = size(weights)
    unsettled = Threads.Atomic{Int}(0)
    Threads.@threads for share in collect(Iterators.partition(1:rows, max(1, cld(rows, 4 * Threads.nthreads()))))
        before = Vector{Float64}(undef, stages)                  # the weights of one quantity with half the points
        left = 0
        for row in share
            if percent_rows[row]
                left += !level_weights!(weights, before, row, start, rates, interval, b, polynomials)
            else
                for stage in 1:stages
                    @inbounds weights[row, stage] = interval * b[stage]
                end
            end
        end
        Threads.atomic_add!(unsettled, left)
    end
    return unsettled[]
end

# one variable in per cent; returns whether its weights are settled
function level_weights!(weights, before, row, start, rates, interval, b, polynomials)
    stages = length(rates)
    @inbounds begin
        from = start[row] / 100.0
        growth = 0.0
        for stage in 1:stages
            growth += interval * b[stage] * rates[stage][row] / 100.0
        end
        level = exp(from)
        change = level * expm1(growth)
        for (set, polynomial) in enumerate(polynomials)
            for stage in 1:stages
                before[stage] = weights[row, stage]
                weights[row, stage] = 0.0
            end
            for point in eachindex(polynomial.weights)
                exponent = 0.0
                for stage in 1:stages
                    exponent += polynomial.integrals[stage, point] * rates[stage][row]
                end
                share = interval * polynomial.weights[point] * exp(from + interval * exponent / 100.0)
                for stage in 1:stages
                    weights[row, stage] += share * polynomial.values[stage, point]
                end
            end
            set == 1 && continue                                 # nothing to compare the first set with
            moved = whole = found = terms = 0.0
            for stage in 1:stages
                moved += abs(weights[row, stage] - before[stage])
                whole += abs(weights[row, stage])
                term = weights[row, stage] * rates[stage][row] / 100.0
                found += term
                terms += abs(term)
            end
            moved <= WEIGHT_TOLERANCE * whole &&
                abs(found - change) <= WEIGHT_TOLERANCE * (max(level, level + change) + terms) && return true
        end
    end
    return false
end

"What a stage of an interval adds to the parts: its rates by group, times what the stage counts for (path_weights!)."
function add_parts!(parts, weights, stage, rates)
    Threads.@threads for group in axes(parts, 2)
        @inbounds @simd for row in axes(parts, 1)
            parts[row, group] += weights[row, stage] * rates[row, group]
        end
    end
    return parts
end

"""
    write_subtotals(path, system, integrated, parts, changes; recovered=nothing)

`subtotals.csv`: the rows of the solution file with the result and the part of each group
(`variable,dim_count,dim1..dim4,total,subtotal_1,...`).  `integrated`: the sums of the solution; `parts`: the
parts by row and group, in the unit of the result; `changes`: the variables that are changes, not percentages.
"""
function write_subtotals(path, system, integrated, parts, changes; recovered=nothing)
    groups = size(parts, 2)
    open(path, "w") do io
        println(io, "variable,dim_count,dim1,dim2,dim3,dim4,total,", join(("subtotal_$group" for group in 1:groups), ','))
        for variable in system.endogenous_variables
            for component in 1:variable.component_count
                column = system.global_to_endogenous[variable.global_offset + component - 1]
                column == 0 && continue
                labels = component_labels(system, variable, component)
                padded = vcat(labels, fill("", max(0, 4 - length(labels))))
                value = integrated[column]
                total = variable.name in changes ? value : 100.0 * expm1(value / 100.0)
                print(io, variable.name, ',', length(labels), ',', padded[1], ',', padded[2], ',', padded[3], ',',
                    padded[4], ',', repr(total))
                for group in 1:groups
                    print(io, ',', repr(parts[column, group]))
                end
                println(io)
            end
        end
        recovered === nothing || recovered(io)
    end
    return nothing
end

"""
The rows of `subtotals.csv` for the variables the welfare decomposition recovered (`welfare`: its pass),
arrays of more than `most_cells` cells left out as in the solution file.
"""
function write_recovered_subtotals(io, welfare, provider, integrated, parts, appended_from; most_cells=200_000)
    layouts = provider.state.variable_layouts
    groups = size(parts, 2)
    for (name, number, range) in zip(welfare.names, welfare.numbers, welfare.ranges)
        layout = layouts[number]
        length(range) <= most_cells || continue
        sets = [provider.state.sets[set_number] for set_number in layout.set_numbers]
        for (position, index) in enumerate(CartesianIndices(Tuple(layout.dimensions)))
            labels = [sets[axis][index[axis]] for axis in eachindex(sets)]
            padded = vcat(labels, fill("", max(0, 4 - length(labels))))
            row = appended_from + range[position]
            value = integrated[row]
            total = name in provider.changes ? value : 100.0 * expm1(value / 100.0)
            print(io, name, ',', length(labels), ',', padded[1], ',', padded[2], ',', padded[3], ',', padded[4], ',',
                repr(total))
            for group in 1:groups
                print(io, ',', repr(parts[row, group]))
            end
            println(io)
        end
    end
    return nothing
end

"""
Which components a group shocks, as a fingerprint: the same for two groups that shock the same ones (by something
other than zero), whatever the groups are called and however their statements name them.
"""
function fingerprint(shocks, group)
    components = sort!([lowercase(join((shocks[place].variable, shocks[place].labels...), '|'))
        for place in group if !iszero(shocks[place].value)])
    return bytes2hex(sha256(join(components, '\n')))[1:16]
end

"""
`subtotal_groups.csv`: the number of each group, its description, how many shocks it takes, their variables and the
fingerprint of the shocked components (by which compare_runs.jl knows the same groups in two runs).
"""
function write_groups(path, statements, members, shocks)
    quoted(text) = "\"" * replace(text, "\"" => "\"\"") * "\""
    open(path, "w") do io
        println(io, "subtotal,description,shocks,shocks_not_zero,variables,components")
        for (number, (statement, group)) in enumerate(zip(statements, members))
            variables = sort!(unique(shocks[place].variable for place in group))
            println(io, number, ',', quoted(statement.description), ',', length(group), ',',
                count(place -> !iszero(shocks[place].value), group), ',', quoted(join(variables, ' ')), ',',
                fingerprint(shocks, group))
        end
    end
    return nothing
end

"""
How far the parts of the groups are from adding up to the results, over the quantities in `ranges`: the largest gap of
a variable in per cent, in percentage points, and the largest of a change (US\$ million, or a ratio), each with its
row.  A gap that is not a number counts as infinite.
"""
function adding_up(ranges, integrated, parts, percent_rows)
    gaps, rows = [-1.0, -1.0], [0, 0]
    for range in ranges, row in range
        value = integrated[row]
        total = percent_rows[row] ? 100.0 * expm1(value / 100.0) : value
        together = 0.0
        for group in axes(parts, 2)
            together += parts[row, group]
        end
        gap = abs(total - together)
        isnan(gap) && (gap = Inf)
        kind = percent_rows[row] ? 1 : 2
        gap > gaps[kind] && ((gaps[kind], rows[kind]) = (gap, row))
    end
    return (percent=max(gaps[1], 0.0), percent_row=rows[1], change=max(gaps[2], 0.0), change_row=rows[2])
end

"Name and elements of a quantity the welfare decomposition recovered (`welfare`: its pass), by its place there."
function recovered_label(welfare, provider, place)
    which = findfirst(range -> place in range, welfare.ranges)
    layout = provider.state.variable_layouts[welfare.numbers[which]]
    index = CartesianIndices(Tuple(layout.dimensions))[place - first(welfare.ranges[which]) + 1]
    elements = [provider.state.sets[number][index[axis]] for (axis, number) in enumerate(layout.set_numbers)]
    return isempty(elements) ? String(welfare.names[which]) : string(welfare.names[which], "(", join(elements, ','), ")")
end

export parse_cmf_subtotals, subtotal_members, write_subtotals, write_recovered_subtotals, write_groups

end
