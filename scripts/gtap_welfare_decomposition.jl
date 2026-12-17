module GTAPWelfareDecomposition

# The welfare decomposition of a run of the standard GTAP model, version 7: every contribution variable of the
# model (CNT*), its welfare file (WELVIEW, "welfare.har") and its volume file (GTAPVOL, "volume.har").
#
# What it takes.  A contribution is not a function of the end state: it is a sum along the path of the shocks,
#     CNTx = integral over the path of [0.01 * EVSCALFACT] * (a tax or a value) * (the change of a quantity),
# so each cell has to be added up at every stage of every interval, with the weights the solution itself is
# added up with.  The condensation (gtapv7.sti) substitutes most of these variables out; the run recovers
# them here at each stage, from the model's own equations as the model file states them (the recipes of the
# condensed model, the same ones that recover qfe or qxs for the update of the data), and appends their rates
# to the rates of the solution, so that every rule of the integrator applies to them unchanged.
#
# Three things make the sums right:
#   - the scaling factor EVSCALFACT, which the refresh of the coefficients leaves at one (the coefficients it
#     is made of are carried by the run as part of its state, gtap_nonlinear_state.jl), is put in before the
#     recipes run, so each recipe scales by the region the model file names (the source for CNTqxs and
#     CNTtech_ams, the destination for CNTqms and CNTtech_atmfsd).  The condensation folds the factor into
#     coefficients of its own (the sum of a tax over commodities times the factor, as the multiplier of pop
#     in the recipe of a parent): those are worked out again from the factor of the stage, in copies, with
#     the model's own formulas.  Left as the refresh made them, a parent and its cells disagree as soon as
#     the factor leaves one;
#   - the parents are recovered by their own equations, after their leaves, as in the model file;
#   - the sums depend on the path of the shocks: the launcher takes a straight line in levels, the path on which
#     decompositions of the GTAP model are usually made.
#
# For a model of the user's own (gtap_model_text.jl) the first of the three is done already: the factor of the stage is
# in the matrix and in the arrays.
#
# The tables of the welfare file are arithmetic on the sums, the data before and the data after.  They are
# written out by hand from the model file (gtapv7.tab, "Welfare summary and post-simulation calculations"),
# division by zero included, and so hold for a model that adds its contributions up as the standard one does
# (welfare_section_kept, checked by the run).

using SparseArrays
using ..GTAPAXTCompiler
using ..GTAPAXTNative
using ..GTAPNativeCondensed
using ..GTAPHarIO

const AC = GTAPAXTCompiler
const AN = GTAPAXTNative
const NC = GTAPNativeCondensed

# substituted variables the tables need beside the contributions: the quantities of the explanatory
# columns and of the volume file, and the terms-of-trade parts by commodity
const QUANTITY_NAMES = (
    "qfd", "qfm", "qpd", "qpm", "qgd", "qgm", "qid", "qim", "qxs", "qfe", "qds", "qc", "qo", "qes", "pinv", "psave",
)
const TERMS_OF_TRADE_NAMES = ("c1_cr", "c2_cr", "c3_cr")
const SCALING_COEFFICIENT = "evscalfact"

struct WelfarePass
    pass::Union{Nothing,AN.CompiledAXTBacksolvePass}
    names::Vector{String}              # the variables added up, in the order of the appended rates
    numbers::Vector{Int}               # their numbers in the model
    ranges::Vector{UnitRange{Int}}     # their places in the appended rates
    still::Vector{String}              # substituted variables that cannot move in this run: zero, not added up
    scaling_number::Int                # the coefficient EVSCALFACT
    scaled_numbers::Vector{Int}        # coefficients of the condensation that hold the factor: made again at a stage
    formulas_left_out::Vector{Bool}    # per formula of the condensation: true when it does not make one of those
    coefficient_numbers::Vector{Int}   # the coefficient arrays a stage has to hold for all this
    count::Int                         # length of the appended rates
end

is_contribution(name) = startswith(lowercase(name), "cnt")

function _recipes_by_target(provider)
    recipes = AC.parse_all_backsolves(provider.state.axt)
    return Dict(Int(recipe.variable_number) => recipe for recipe in recipes)
end

# The substituted variables of the decomposition, as the model has them.
function welfare_variable_numbers(provider)
    recipes = _recipes_by_target(provider)
    numbers = Int[]
    for (number, layout) in pairs(provider.state.variable_layouts)
        haskey(recipes, number) || continue
        name = lowercase(layout.name)
        (is_contribution(name) || name in QUANTITY_NAMES || name in TERMS_OF_TRADE_NAMES) && push!(numbers, number)
    end
    return sort!(numbers)
end

# A variable can move in a run when one of its components is an unknown of the system or is shocked, or when
# its recipe reads a variable that can move.  A technology contribution of a run without a technology shock
# cannot, and is then neither recovered nor added up: on a large database those are its largest arrays.
function _movers(provider, system, shocked_columns)
    recipes = _recipes_by_target(provider)
    offsets = provider.static_pass.variable_offsets
    layouts = provider.state.variable_layouts
    known = Dict{Int,Bool}()
    function moves(number::Int)
        haskey(known, number) && return known[number]
        known[number] = false                      # a recipe that reads itself adds nothing
        offset = Int(offsets[number])
        result = if offset > 0
            columns = offset:(offset + layouts[number].component_count - 1)
            any(column -> system.global_to_endogenous[column] > 0 || column in shocked_columns, columns)
        elseif haskey(recipes, number)
            references = AN._variable_references!(Set{Int32}(), recipes[number].expression)
            any(reference -> moves(Int(reference)), references)
        else
            false                                  # omitted by the condensation: zero
        end
        known[number] = result
        return result
    end
    return moves
end

"""
    compile_welfare_pass(provider, system, shocked_columns; every=false) -> WelfarePass

The recipes that recover the substituted variables of the decomposition, compiled for one run:
`shocked_columns` are the columns of the variables' components that the scenario shocks by other than zero.
`every`: recover every variable, also those that cannot move.  The code is then the same for every scenario
of a model, which is what the generic form of the model's code needs (gtap_generated_code.jl: one piece,
compiled with the solver package); for a small database the arrays left out would save nothing.
"""
function compile_welfare_pass(provider, system, shocked_columns; every=false)
    layouts = provider.state.variable_layouts
    moves = _movers(provider, system, Set{Int}(shocked_columns))
    names, numbers, ranges, still = String[], Int[], UnitRange{Int}[], String[]
    count = 0
    for number in welfare_variable_numbers(provider)
        name = lowercase(layouts[number].name)
        if every || moves(number)
            push!(names, name)
            push!(numbers, number)
            push!(ranges, (count + 1):(count + layouts[number].component_count))
            count += layouts[number].component_count
        else
            push!(still, name)
        end
    end
    scaling_number = something(
        findfirst(layout -> lowercase(layout.name) == SCALING_COEFFICIENT, provider.state.coefficient_layouts),
        0,
    )
    pass = isempty(names) ? nothing : AN.compile_axt_backsolve_pass(provider.state, names)
    coefficient_numbers = isempty(names) ? Int[] : AN.axt_backsolve_coefficient_numbers(provider.state, names)
    scaled_numbers, formulas_left_out, formula_inputs = _scaled_coefficients(provider, scaling_number)
    if any(is_contribution, names)
        (scaling_number in coefficient_numbers || !isdisjoint(scaled_numbers, coefficient_numbers)) || error(
            "The contribution variables of this model do not read the coefficient EVSCALFACT: its welfare " *
            "section is not that of the standard GTAP model, and the decomposition is not written for it",
        )
    end
    held = sort!(collect(union(coefficient_numbers, scaled_numbers, formula_inputs, scaling_number)))
    return WelfarePass(pass, names, numbers, ranges, still, scaling_number, scaled_numbers, formulas_left_out,
        held, count)
end

# The coefficients that the condensation makes from the scaling factor, directly or through one another, the
# formulas that make them (every formula that writes one of them, so that an array written in pieces is whole)
# and the coefficients those formulas read.
function _scaled_coefficients(provider, scaling_number)
    formulas = AN.generated_formulas(provider.state)
    count = provider.state.generated_formula_pass.formula_count
    scaling_number > 0 || return Int[], fill(true, count), Int[]
    length(formulas) == count || error(
        "The formulas of the condensation are not the ones the run compiled ($(length(formulas)) against $count)",
    )
    reads = [AN._coefficient_references!(Set{Int32}(), formula.expression) for formula in formulas]
    scaled = Set{Int32}()
    holds_factor(number) = number == scaling_number || number in scaled
    changed = true
    while changed
        changed = false
        for (formula, read) in zip(formulas, reads)
            target = formula.target.number
            (target in scaled || !any(holds_factor, read)) && continue
            push!(scaled, target)
            changed = true
        end
    end
    left_out = [!(formula.target.number in scaled) for formula in formulas]
    inputs = Set{Int32}()
    for (formula, read, out) in zip(formulas, reads, left_out)
        out && continue
        formula.target.number in read && error(
            "A coefficient of the condensation that holds the scaling factor is made from itself " *
            "($(provider.state.coefficient_layouts[formula.target.number].name)): the welfare decomposition " *
            "cannot make it again at a stage",
        )
        union!(inputs, read)
    end
    return sort!(Int.(collect(scaled))), left_out, sort!(Int.(collect(inputs)))
end

"""
    welfare_rates(welfare, provider, system, solution, applied_shocks, evscalfact; coefficients=nothing)

The rates of the variables of `welfare` at one stage, as one vector.  `solution`: the rates of the unknowns
after the correction of the welfare block (the contributions kept in the system already scaled);
`evscalfact`: the scaling factor by region at this stage, or nothing where the arrays have it (own text);
`coefficients`: the arrays as they were when the system of this stage was refreshed (stage batching), default the
provider's own.
"""
function welfare_rates(
    welfare::WelfarePass,
    provider,
    system,
    solution,
    applied_shocks,
    evscalfact;
    coefficients=nothing,
)
    output = zeros(Float64, welfare.count)
    pass = welfare.pass
    pass === nothing && return output
    layouts = provider.state.variable_layouts
    rates = [Float64[] for _ in eachindex(layouts)]
    to_endogenous = system.global_to_endogenous
    to_exogenous = system.global_to_exogenous
    ranges = Tuple{Int,Int,Int}[]
    for number in pass.required_variable_numbers
        values = zeros(Float64, layouts[number].component_count)
        offset = Int(provider.static_pass.variable_offsets[number])
        if offset > 0
            NC._retained_rates!(values, solution, to_endogenous, offset)
            push!(ranges, (offset, length(values), Int(number)))
        end
        rates[number] = values
    end
    NC._shocked_rates!(rates, applied_shocks, sort!(ranges), to_endogenous, to_exogenous)
    source = coefficients === nothing ? provider.state.coefficients : coefficients
    used = copy(source)                      # the list of arrays, not the arrays
    if welfare.scaling_number > 0 && evscalfact !== nothing
        length(evscalfact) == length(source[welfare.scaling_number]) || error(
            "The scaling factor of the welfare decomposition has the wrong length",
        )
        used[welfare.scaling_number] = evscalfact
        # the coefficients of the condensation that hold the factor, made again in arrays of their own
        for number in welfare.scaled_numbers
            used[number] = copy(source[number])
        end
        isempty(welfare.scaled_numbers) || AN.evaluate_generated_formulas!(
            provider.state.generated_formula_pass,
            used,
            welfare.formulas_left_out,
        )
    end
    AN.evaluate_axt_backsolves!(pass, provider.state, rates; coefficients=used)
    for (number, range) in zip(welfare.numbers, welfare.ranges)
        copyto!(output, first(range), rates[number], 1, length(range))
    end
    return output
end

# ------------------------------------------------------- unknowns that appear in one equation only

# A good part of the unknowns of the condensed system are reports: the thirteen contribution variables that the
# condensation keeps, the trade balances, the world and regional indices, the summaries of utility (235 of the
# 716 unknowns of the 3 x 3 example).  Each appears in one equation only, its own, and no other equation reads
# it: its rate follows from that equation once the other rates are known.  Two things follow.
#
# - After each linear solve these rates are taken from their own equations, exactly:
#       x[column] = (rhs[row] - sum of the row's other terms) / A[row, column],
#   worked out as x[column] + (rhs[row] - (A x)[row]) / A[row, column], from one product of the matrix with
#   the solution.  The row's residual becomes zero and no other row changes.  The linear solver gave them to
#   its tolerance, which is coarse for a cell of a few thousand dollars beside cells of billions (the
#   income-tax contributions of a database with next to no such tax came out 20 per cent off).
# - Their equations do not count in what a linear solve is held to (core_share): they hold exactly afterwards,
#   and their right-hand sides can be large beside all others.  The contribution of population is 0.01 x
#   regional income x the change of population: with every equation divided by the size of its row, a
#   population shock of a few per cent put 350,000 on the right-hand side of one such equation where the
#   equations of the economy held 40.  A tolerance of 1e-8 relative to that left the economy solved to 1e-4.
#
# They are found in the matrix of each solve as it stands, from its column pointers alone: a refresh drops the
# coefficients that are zero at its state, so the stored pattern of the full database differs a little from
# solve to solve (51,838,535 to 51,861,171 entries in one run), and lists of the other entries of each such
# equation, made again at every solve, cost a run of GTAP 12b eight seconds, half of them in the collector.
struct OwnEquationRows
    columns::Vector{Int}                 # the unknowns that appear in one equation
    rows::Vector{Int}                    # that equation
    own::Vector{Int}                     # place of A[row, column] among the stored values
    is_row::BitVector                    # by equation: is it one of `rows`
end

function own_equation_rows(system)
    matrix = system.matrix
    row_values = rowvals(matrix)
    pointers = SparseArrays.getcolptr(matrix)
    unknowns = size(matrix, 2)
    taken = zeros(UInt8, size(matrix, 1))          # such unknowns in an equation: none, one, more
    found = 0
    @inbounds for column in 1:unknowns
        pointers[column + 1] - pointers[column] == 1 || continue
        row = row_values[pointers[column]]
        taken[row] = min(taken[row] + 0x01, 0x02)
        found += 1
    end
    columns, rows, own = Int[], Int[], Int[]
    foreach(list -> sizehint!(list, found), (columns, rows, own))
    is_row = falses(size(matrix, 1))
    @inbounds for column in 1:unknowns
        pointers[column + 1] - pointers[column] == 1 || continue
        place = Int(pointers[column])
        row = row_values[place]
        taken[row] == 0x01 || continue           # two such unknowns in one equation: both stay as solved
        push!(columns, column)
        push!(rows, row)
        push!(own, place)
        is_row[row] = true
    end
    return OwnEquationRows(columns, rows, own, is_row)
end

"""
    take_from_own_equations!(solution, exact, matrix, rhs, image) -> largest change

The unknowns of `exact` set from their own equations of `matrix * solution = rhs`, given `image = matrix *
solution`: each has its one coefficient in its own equation, so what that equation lacks, divided by the
coefficient, closes it and touches no other.
"""
function take_from_own_equations!(solution, exact::OwnEquationRows, matrix, rhs, image)
    values = nonzeros(matrix)
    largest = 0.0
    @inbounds for position in eachindex(exact.columns)
        pivot = values[exact.own[position]]
        iszero(pivot) && continue
        row = exact.rows[position]
        change = (rhs[row] - image[row]) / pivot
        largest = max(largest, abs(change))
        solution[exact.columns[position]] += change
    end
    return largest
end

"""
    core_share(exact, rhs, scale) -> number in (0, 1]

The size of the right-hand side without the equations of `exact`, as a share of its whole size, both with every
equation weighted by `scale` (nothing: unweighted).  A linear solve is held to its tolerance times this share:
the tolerance then is relative to the equations that the solve has to get right.  Not below 1e-8 of the whole
(a right-hand side that enters those equations alone).
"""
function core_share(exact::OwnEquationRows, rhs::Vector{Float64}, scale)
    whole, core = 0.0, 0.0
    is_row = exact.is_row
    length(is_row) == length(rhs) || return 1.0
    @inbounds for row in eachindex(rhs)
        value = scale === nothing ? rhs[row] : scale[row] * rhs[row]
        square = value * value
        whole += square
        is_row[row] || (core += square)
    end
    whole > 0.0 || return 1.0
    return max(sqrt(core / whole), 1.0e-8)
end

# ------------------------------------------------------------------------------------------ results

"""
The cumulative results the tables need, each as an array of its own dimensions, by lower-case name:
contributions in US\$ million, the other variables in per cent.  `integrated`: the sums of the solution (the
unknowns first, the appended rates from `appended_from`).  A component that is not an unknown is exogenous:
its result is its shock (`shock_by_column`: column of the component => the shock of the scenario), or zero.
`reported`: the sums are results already (the parts of a group of shocks), not sums of rates.
"""
function welfare_results(welfare::WelfarePass, provider, system, integrated, appended_from, shock_by_column;
        reported=false)
    layouts = provider.state.variable_layouts
    results = Dict{String,Array{Float64}}()
    percent(name, value) = reported || name in provider.changes ? value : 100.0 * expm1(value / 100.0)
    for (name, number, range) in zip(welfare.names, welfare.numbers, welfare.ranges)
        values = [percent(name, integrated[appended_from + index]) for index in range]
        results[name] = reshape(values, Tuple(layouts[number].dimensions))
    end
    for number in welfare_variable_numbers(provider)
        name = lowercase(layouts[number].name)
        haskey(results, name) || (results[name] = zeros(Float64, Tuple(layouts[number].dimensions)))
    end
    for variable in system.variables
        name = variable.name
        haskey(results, name) && continue
        dimensions = [length(system.set_elements[number]) for number in variable.set_numbers]
        values = zeros(Float64, variable.component_count)
        for component in 1:variable.component_count
            global_column = variable.global_offset + component - 1
            column = system.global_to_endogenous[global_column]
            values[component] = column > 0 ? percent(name, integrated[column]) :
                get(shock_by_column, global_column, 0.0)
        end
        results[name] = reshape(values, Tuple(dimensions))
    end
    return results
end

# The rows of the solution file for the recovered variables: the columns of write_integrated_solution.  An
# array of more than `most_cells` cells is left to the welfare file.
function write_recovered_rows(io, welfare::WelfarePass, provider, integrated, appended_from; most_cells=200_000)
    layouts = provider.state.variable_layouts
    written = String[]
    for (name, number, range) in zip(welfare.names, welfare.numbers, welfare.ranges)
        layout = layouts[number]
        length(range) <= most_cells || continue
        sets = [provider.state.sets[set_number] for set_number in layout.set_numbers]
        for (position, index) in enumerate(CartesianIndices(Tuple(layout.dimensions)))
            labels = [sets[axis][index[axis]] for axis in eachindex(sets)]
            padded = vcat(labels, fill("", max(0, 4 - length(labels))))
            value = integrated[appended_from + range[position]]
            is_change = name in provider.changes
            level_change = 100.0 * expm1(value / 100.0)
            reported = is_change ? value : level_change
            isfinite(reported) || error("Non-finite result: $name($(join(labels, ','))) is $reported, from a sum of the ",
                "rates along the path of $value.  The run has no results")
            println(io, join((name, length(labels), padded[1], padded[2], padded[3], padded[4],
                repr(reported), repr(value), is_change ? "NaN" : repr(level_change)), ','))
        end
        push!(written, name)
    end
    return written
end

# ------------------------------------------------------------------------------------------- tables

# The names GEMPACK gives the elements of a product of sets (UNITA x ACTS, UNITC x COMM): the two names joined
# by an underscore; where one of them would pass twelve characters, every name takes the initial of the second
# set and the place of its element before as much of the name as fits (a_A1GrainsCr, ..., a_A10OthServ).
function product_names(unit, initial, names)
    joined = unit .* "_" .* names
    all(name -> length(name) <= 12, joined) && return joined
    return [(prefix = string(unit, "_", initial, place); prefix * first(name, 12 - length(prefix)))
        for (place, name) in pairs(names)]
end

# GEMPACK's division in the welfare module: where the divisor is zero the result is the reciprocal of the
# number of regions ("Zerodivide default RNREG", for zero by zero before the simulation and for any division
# by zero after it).
divide(numerator, denominator, default) = iszero(denominator) ? default : numerator / denominator

struct Labels
    reg::Vector{String}
    comm::Vector{String}
    acts::Vector{String}
    endw::Vector{String}
    marg::Vector{String}
end

"""
    file_labels(labels, sets_path) -> Labels

The element names as the sets file spells them, which is how GEMPACK writes them, where the sets file has the
sets of the data in the same order; the names of the data otherwise.
"""
function file_labels(labels::Labels, sets_path)
    found = Dict{String,Vector{String}}()
    try
        for array in read_har(sets_path)
            array.kind == :strings && (found[uppercase(strip(array.header))] = String.(strip.(array.values)))
        end
    catch
        return labels
    end
    function spelled(header, own)
        other = get(found, header, nothing)
        return other !== nothing && lowercase.(other) == lowercase.(own) ? other : own
    end
    return Labels(spelled("REG", labels.reg), spelled("COMM", labels.comm), spelled("ACTS", labels.acts),
        spelled("ENDW", labels.endw), spelled("MARG", labels.marg))
end

const DIR = ["domestic", "imported"]
const ALLTAX = ["prodtax", "pfacttax", "inctax", "inputtax", "contax", "invtax", "govtax", "xtax", "mtax"]
const TECHTYPE = ["output", "primfac", "v_added", "ininput", "invest", "transp", "import"]
const COLUMN = ["alloc_A1", "ENDWB1", "tech_C1", "pop_D1", "tot_E1", "IS_F1", "pref_G1"]
const TYPE = ["xtax", "mtax"]
const PRICES = ["pworld", "pexport", "pimport"]
const ACTIVITY = ["firm", "private", "investment", "govt"]
const COL = ["welcnt", "dvol", "taxrateb", "taxrateu"]
const DIREC = ["import", "export"]
const FORM = ["percent", "value"]
const COLM = ["ISbal", "p_cgds", "p_save"]

function _data(state, labels::Labels)
    nc, na, nr, ne = length(labels.comm), length(labels.acts), length(labels.reg), length(labels.endw)
    car(key) = reshape(state[key], nc, na, nr)
    ear(key) = reshape(state[key], ne, na, nr)
    cr(key) = reshape(state[key], nc, nr)
    csd(key) = reshape(state[key], nc, nr, nr)
    return (
        vdfb=car("vdfb"), vmfb=car("vmfb"), vdfp=car("vdfp"), vmfp=car("vmfp"),
        evos=ear("evos"), evfb=ear("evfb"), evfp=ear("evfp"),
        maks=car("maks"), makb=car("makb"),
        vdgb=cr("vdgb"), vmgb=cr("vmgb"), vdgp=cr("vdgp"), vmgp=cr("vmgp"),
        vdpb=cr("vdpb"), vmpb=cr("vmpb"), vdpp=cr("vdpp"), vmpp=cr("vmpp"),
        vdib=cr("vdib"), vmib=cr("vmib"), vdip=cr("vdip"), vmip=cr("vmip"),
        save=vec(state["save"]), vdep=vec(state["vdep"]),
        vxsb=csd("vxsb"), vfob=csd("vfob"), vcif=csd("vcif"), vmsb=csd("vmsb"),
        vst=reshape(state["vst"], length(labels.marg), nr),
    )
end

_sum(array, dims) = dropdims(sum(array; dims=dims); dims=dims)

"""
The seven contributions to the equivalent variation of each region (regions x COLUMN), as the summary of the welfare
file has them: allocative efficiency, endowments, technology, population, terms of trade, investment and saving,
preferences.
"""
function summary_columns(results)
    regional(name) = vec(results[name])
    return hcat(vec(sum(results["cntalleffr"]; dims=2)), regional("cntendwr"), vec(sum(results["cnttechr"]; dims=1)),
        regional("cntpop"), regional("cnttotr"), regional("cntpinv"), regional("cntdpar"))
end

"""
    welfare_tables(results, base, final, labels) -> Vector{HarArray}

The 30 arrays of the model's welfare file, in its order, with its headers, names and sets.  `results`: the
cumulative results by name (welfare_results); `base`, `final`: the data before and after, as the run holds
them (header in lower case => values).
"""
function welfare_tables(results, base, final, labels::Labels)
    b, u = _data(base, labels), _data(final, labels)
    nc, na, nr, ne = length(labels.comm), length(labels.acts), length(labels.reg), length(labels.endw)
    rnreg = 1.0 / nr
    get_result(name) = results[name]
    cntqca, cntqo = get_result("cntqca"), get_result("cntqo")
    cntqea, cntqfe = get_result("cntqea"), get_result("cntqfe")
    cntqe, cntqfeer = get_result("cntqe"), get_result("cntqfeer")
    cntqfd, cntqfm = get_result("cntqfd"), get_result("cntqfm")
    cntqpd, cntqpm = get_result("cntqpd"), get_result("cntqpm")
    cntqgd, cntqgm = get_result("cntqgd"), get_result("cntqgm")
    cntqid, cntqim = get_result("cntqid"), get_result("cntqim")
    cntqxs, cntqms = get_result("cntqxs"), get_result("cntqms")
    cntalleffr, cntalleffcr = get_result("cntalleffr"), get_result("cntalleffcr")
    cnttechr, cntendw = get_result("cnttechr"), get_result("cntendw")
    cntkb, cnttotr = vec(get_result("cntkb")), vec(get_result("cnttotr"))
    qo, qes, qfe = get_result("qo"), get_result("qes"), get_result("qfe")
    qfd, qfm, qxs = get_result("qfd"), get_result("qfm"), get_result("qxs")
    pinv, psave = vec(get_result("pinv")), vec(get_result("psave"))
    c1, c2, c3 = get_result("c1_cr"), get_result("c2_cr"), get_result("c3_cr")
    size(cntalleffr) == (nr, length(ALLTAX)) || error("CNTalleffr does not have the sets REG and ALLTAX")
    size(cnttechr) == (length(TECHTYPE), nr) || error("CNTtechr does not have the sets TECHTYPE and REG")
    real(header, longname, coefficient, sets, names, values) =
        har_real(header, longname, coefficient, sets, names, values)
    tables = HarArray[]
    R, C, A, E = labels.reg, labels.comm, labels.acts, labels.endw

    # C-A: summary
    push!(tables, real("A", "EV Decomposition: Summary", "WELFARE", ["REG", "COLUMN"], [R, COLUMN],
        summary_columns(results)))

    # C-A1: allocative efficiency by endowment, activity and commodity
    alloceff = vcat(E, product_names("a", "A", A), product_names("c", "C", C))
    cntalleff = zeros(ne + na + nc, nr)
    cntalleff[1:ne, :] = cntqfeer .+ cntqe
    cntalleff[(ne + 1):(ne + na), :] = _sum(cntqca, 1)
    cntalleff[(ne + na + 1):end, :] = cntalleffcr
    push!(tables, real("A1", "Allocative Efficiency Effect: Summary", "CNTalleff", ["ALLOCEFF", "REG"],
        [alloceff, R], cntalleff))
    push!(tables, real("A2", "Allocative Efficiency Effect: Tax Type Summary", "CNTalleffkr",
        ["REG", "ALLTAX"], [R, ALLTAX], cntalleffr))

    # C-A21, C-A211: output tax
    push!(tables, real("A21", "Output Tax Effect", "OTAX", ["ACTS", "REG"], [A, R], cntqo))
    output = zeros(nc, na, nr, 4)
    for r in 1:nr, a in 1:na, c in 1:nc
        output[c, a, r, 1] = cntqca[c, a, r]
        output[c, a, r, 2] = b.makb[c, a, r] * qo[a, r] / 100
        output[c, a, r, 3] = divide(b.makb[c, a, r] - b.maks[c, a, r], b.maks[c, a, r], rnreg) * 100
        output[c, a, r, 4] = divide(u.makb[c, a, r] - u.maks[c, a, r], u.maks[c, a, r], rnreg) * 100
    end
    push!(tables, real("A211", "Output Tax Effect: Explanatory Factors", "OUTPUT",
        ["COMM", "ACTS", "REG", "COL"], [C, A, R, COL], output))

    # C-A22: domestic taxes
    atax = zeros(nc, 4, nr, 2)
    atax[:, 1, :, 1] = _sum(cntqfd, 2)
    atax[:, 2, :, 1] = cntqpd
    atax[:, 3, :, 1] = cntqid
    atax[:, 4, :, 1] = cntqgd
    atax[:, 1, :, 2] = _sum(cntqfm, 2)
    atax[:, 2, :, 2] = cntqpm
    atax[:, 3, :, 2] = cntqim
    atax[:, 4, :, 2] = cntqgm
    push!(tables, real("A22", "Domestic Tax Effect: Summary", "ATAX", ["COMM", "ACTIVITY", "REG", "DIR"],
        [C, ACTIVITY, R, DIR], atax))
    stax = cat(cntqfd, cntqfm; dims=4)
    push!(tables, real("A221", "Intermed. Input Tax Effect", "STAX", ["COMM", "ACTS", "REG", "DIR"],
        [C, A, R, DIR], stax))
    itax = cat(cntqid, cntqim; dims=3)
    push!(tables, real("A222", "Investment Intermed. Input Tax Effect", "ITAX", ["COMM", "REG", "DIR"],
        [C, R, DIR], itax))

    firm = zeros(nc, na, nr, 2, 4)
    firm[:, :, :, :, 1] = stax
    for r in 1:nr, a in 1:na, c in 1:nc
        firm[c, a, r, 1, 2] = b.vdfb[c, a, r] * qfd[c, a, r] / 100
        firm[c, a, r, 1, 3] = divide(100 * (b.vdfp[c, a, r] - b.vdfb[c, a, r]), b.vdfb[c, a, r], rnreg)
        firm[c, a, r, 1, 4] = divide(100 * (u.vdfp[c, a, r] - u.vdfb[c, a, r]), u.vdfb[c, a, r], rnreg)
        firm[c, a, r, 2, 2] = b.vmfb[c, a, r] * qfm[c, a, r] / 100
        firm[c, a, r, 2, 3] = divide(100 * (b.vmfp[c, a, r] - b.vmfb[c, a, r]), b.vmfb[c, a, r], rnreg)
        firm[c, a, r, 2, 4] = divide(100 * (u.vmfp[c, a, r] - u.vmfb[c, a, r]), u.vmfb[c, a, r], rnreg)
    end
    push!(tables, real("A22F", "Intermed. Input Tax Effect: Explanatory Factors", "FIRM",
        ["COMM", "ACTS", "REG", "DIR", "COL"], [C, A, R, DIR, COL], firm))

    # private, government and investment demand: the same table from four flows and two quantities
    function demand_table(activity, quantity_domestic, quantity_imported, basic_domestic, purchaser_domestic,
            basic_imported, purchaser_imported)
        table = zeros(nc, nr, 2, 4)
        table[:, :, 1, 1] = atax[:, activity, :, 1]
        table[:, :, 2, 1] = atax[:, activity, :, 2]
        qd, qm = get_result(quantity_domestic), get_result(quantity_imported)
        for r in 1:nr, c in 1:nc
            bdb, bdp = getfield(b, basic_domestic)[c, r], getfield(b, purchaser_domestic)[c, r]
            bmb, bmp = getfield(b, basic_imported)[c, r], getfield(b, purchaser_imported)[c, r]
            udb, udp = getfield(u, basic_domestic)[c, r], getfield(u, purchaser_domestic)[c, r]
            umb, ump = getfield(u, basic_imported)[c, r], getfield(u, purchaser_imported)[c, r]
            table[c, r, 1, 2] = bdb * qd[c, r] / 100
            table[c, r, 1, 3] = divide(100 * (bdp - bdb), bdb, rnreg)
            table[c, r, 1, 4] = divide(100 * (udp - udb), udb, rnreg)
            table[c, r, 2, 2] = bmb * qm[c, r] / 100
            table[c, r, 2, 3] = divide(100 * (bmp - bmb), bmb, rnreg)
            table[c, r, 2, 4] = divide(100 * (ump - umb), umb, rnreg)
        end
        return table
    end
    sets4, names4 = ["COMM", "REG", "DIR", "COL"], [C, R, DIR, COL]
    push!(tables, real("A22P", "Private Cons. Tax Effect: Explanatory Factors", "PRIVATE", sets4, names4,
        demand_table(2, "qpd", "qpm", :vdpb, :vdpp, :vmpb, :vmpp)))
    push!(tables, real("A22G", "Government Cons. Tax Effect: Explanatory Factors", "GOVT", sets4, names4,
        demand_table(4, "qgd", "qgm", :vdgb, :vdgp, :vmgb, :vmgp)))
    push!(tables, real("A22I", "Investment Tax Effect: Explanatory Factors", "INVESTMENT", sets4, names4,
        demand_table(3, "qid", "qim", :vdib, :vdip, :vmib, :vmip)))

    # C-A23, C-A231: trade taxes
    ttax = cat(cntqxs, cntqms; dims=4)
    push!(tables, real("A23", "Trade Tax Effect", "TTAX", ["COMM", "REG", "REG", "TYPE"], [C, R, R, TYPE], ttax))
    trade = zeros(nc, nr, nr, 4, 2)
    for d in 1:nr, s in 1:nr, c in 1:nc
        volume = b.vxsb[c, s, d] * qxs[c, s, d] / 100
        trade[c, s, d, 1, 2] = cntqxs[c, s, d]
        trade[c, s, d, 2, 2] = volume
        trade[c, s, d, 3, 2] = divide(b.vfob[c, s, d] - b.vxsb[c, s, d], b.vxsb[c, s, d], rnreg) * 100
        trade[c, s, d, 4, 2] = divide(u.vfob[c, s, d] - u.vxsb[c, s, d], u.vxsb[c, s, d], rnreg) * 100
        trade[c, s, d, 1, 1] = cntqms[c, s, d]
        trade[c, s, d, 2, 1] = volume
        trade[c, s, d, 3, 1] = divide(b.vmsb[c, s, d] - b.vcif[c, s, d], b.vcif[c, s, d], rnreg) * 100
        trade[c, s, d, 4, 1] = divide(u.vmsb[c, s, d] - u.vcif[c, s, d], u.vcif[c, s, d], rnreg) * 100
    end
    push!(tables, real("A231", "Trade Tax Effect: Explanatory Factors", "TRADE",
        ["COMM", "REG", "REG", "COL", "DIREC"], [C, R, R, COL, DIREC], trade))

    # C-A24, C-A241: endowment taxes;  C-A25, C-A251: income taxes
    push!(tables, real("A24", "Endowment Tax Effect", "FACTAX", ["ENDW", "REG"], [E, R], _sum(cntqfe, 2)))
    factortax, incometax = zeros(ne, na, nr, 4), zeros(ne, na, nr, 4)
    for r in 1:nr, a in 1:na, e in 1:ne
        factortax[e, a, r, 1] = cntqfe[e, a, r]
        factortax[e, a, r, 2] = b.evfb[e, a, r] * qfe[e, a, r] / 100
        factortax[e, a, r, 3] = divide(b.evfp[e, a, r] - b.evfb[e, a, r], b.evfb[e, a, r], rnreg) * 100
        factortax[e, a, r, 4] = divide(u.evfp[e, a, r] - u.evfb[e, a, r], u.evfb[e, a, r], rnreg) * 100
        incometax[e, a, r, 1] = cntqea[e, a, r]
        incometax[e, a, r, 2] = b.evfb[e, a, r] * qes[e, a, r] / 100
        incometax[e, a, r, 3] = divide(b.evfb[e, a, r] - b.evos[e, a, r], b.evos[e, a, r], rnreg) * 100
        incometax[e, a, r, 4] = divide(u.evfb[e, a, r] - u.evos[e, a, r], u.evos[e, a, r], rnreg) * 100
    end
    sets_e, names_e = ["ENDW", "ACTS", "REG", "COL"], [E, A, R, COL]
    push!(tables, real("A241", "Endowment Tax Effect: Explanatory Factors", "FACTORTAX", sets_e, names_e,
        factortax))
    push!(tables, real("A25", "Income Tax Effect", "YTAX", ["ENDW", "REG"], [E, R], _sum(cntqea, 2)))
    push!(tables, real("A251", "Income Tax Effect: Explanatory Factors", "INCOMETAX", sets_e, names_e,
        incometax))

    # C-B: endowments;  C-C: technical change
    push!(tables, real("B1", "Endowment Effect, Gross of Depreciation", "CNTendowment", ["REG", "ENDW"],
        [R, E], permutedims(cntendw, (2, 1))))
    push!(tables, real("B2", "Endowment Effect: Depreciation", "CNTkb", ["REG"], [R], cntkb))
    push!(tables, real("C1", "Technical Change Effect: Summary", "CNTtech", ["REG", "TECHTYPE"],
        [R, TECHTYPE], permutedims(cnttechr, (2, 1))))
    M = labels.marg
    for (header, longname, coefficient, name, sets, names) in (
        ("C11", "(ao) Output Augm. Tech. Change Effect", "CNTtech_ao", "cnttech_ao", ["ACTS", "REG"], [A, R]),
        ("C12", "(afe) Primary Factor Augm. Tech. Change Effect", "CNTtech_afe", "cnttech_afe",
            ["ENDW", "ACTS", "REG"], [E, A, R]),
        ("C13", "(ava) Value Added Augm. Tech. Change Effect", "CNTtech_ava", "cnttech_ava",
            ["ACTS", "REG"], [A, R]),
        ("C14", "(aint) Composite Intermed. Input Augm. Tech. Change Effect", "CNTtech_aint", "cnttech_aint",
            ["ACTS", "REG"], [A, R]),
        ("C15", "(afa) Intermed. Input Augm. Tech. Change Effect", "CNTtech_af", "cnttech_af",
            ["COMM", "ACTS", "REG"], [C, A, R]),
        ("C16", "(atmfsd) Internat. Margin Augm. Tech. Change Effect", "CNTtech_atmf", "cnttech_atmfsd",
            ["MARG", "COMM", "REG", "REG"], [M, C, R, R]),
        ("C17", "(ams) Bilateral Import Augm. Tech. Change Effect", "CNTtech_ams", "cnttech_ams",
            ["COMM", "REG", "REG"], [C, R, R]),
    )
        push!(tables, real(header, longname, coefficient, sets, names, get_result(name)))
    end

    # C-E1: terms of trade by commodity and price
    wtot = zeros(nc, nr, 3, 2)
    wtot[:, :, 1, 1] = c1
    wtot[:, :, 2, 1] = c2
    wtot[:, :, 3, 1] = -c3
    for r in 1:nr
        total = sum(@view wtot[:, r, :, 1])
        for c in 1:nc
            wtot[c, r, 1, 2] = divide(cnttotr[r] * c1[c, r], total, rnreg)
            wtot[c, r, 2, 2] = divide(cnttotr[r] * c2[c, r], total, rnreg)
            wtot[c, r, 3, 2] = divide(-c3[c, r] * cnttotr[r], total, rnreg)
        end
    end
    push!(tables, real("E1", "Terms of Trade Effect", "WTOT", ["COMM", "REG", "PRICES", "FORM"],
        [C, R, PRICES, FORM], wtot))

    # C-F1: investment and saving
    netinv = vec(sum(b.vdip .+ b.vmip; dims=1)) .- b.vdep
    cgdscomp = hcat(netinv .- b.save, pinv, psave)
    push!(tables, real("F1", "I-S Effect: Explanatory Factors", "CGDSCOMP", ["REG", "COLM"], [R, COLM], cgdscomp))
    return tables
end

"""
    volume_tables(results, base, labels) -> Vector{HarArray}

The model's volume file (GTAPVOL): the change of each quantity at the prices of the data before.
"""
function volume_tables(results, base, labels::Labels)
    b = _data(base, labels)
    nc, nr = length(labels.comm), length(labels.reg)
    R, C, A, E = labels.reg, labels.comm, labels.acts, labels.endw
    margin_of = Dict(name => index for (index, name) in enumerate(lowercase.(labels.marg)))
    vdb = _sum(b.vdfb, 2) .+ b.vdpb .+ b.vdgb .+ b.vdib
    vcb = vdb .+ _sum(b.vxsb, 3)
    for c in 1:nc
        m = get(margin_of, lowercase(C[c]), 0)
        m > 0 && (vcb[c, :] .+= b.vst[m, :])
    end
    vos = _sum(b.evfp, 1) .+ _sum(b.vmfp .+ b.vdfp, 1)
    dqxs = results["qxs"] ./ 100 .* b.vxsb
    # the long name of an array is the label of its coefficient in the model file as GEMPACK keeps it: with the
    # blank after its opening sign, cut to 70 characters
    volume(header, label, sets, names, values) =
        har_real(header, first(" ch. in vol. of " * label * " at initial basic prices", 70), header, sets, names, values)
    return HarArray[
        volume("DQXS", "exports of c from region s to d", ["COMM", "REG", "REG"], [C, R, R], dqxs),
        volume("DQDS", "domestic sales of com. c in r", ["COMM", "REG"], [C, R], results["qds"] ./ 100 .* vdb),
        volume("DQFE", "endowment e by activity a in r", ["ENDW", "ACTS", "REG"], [E, A, R],
            results["qfe"] ./ 100 .* b.evfb),
        volume("DQFM", "imp. intermed. c by act. a in r", ["COMM", "ACTS", "REG"], [C, A, R],
            results["qfm"] ./ 100 .* b.vmfb),
        volume("DQFD", "dom. intermed. c by act. a in r", ["COMM", "ACTS", "REG"], [C, A, R],
            results["qfd"] ./ 100 .* b.vdfb),
        volume("DQPM", "priv. hhld cons. for imp. c in r", ["COMM", "REG"], [C, R], results["qpm"] ./ 100 .* b.vmpb),
        volume("DQPD", "priv. hhld cons. for dom. c in r", ["COMM", "REG"], [C, R], results["qpd"] ./ 100 .* b.vdpb),
        volume("DTOT", "total exports from region s to d", ["REG", "REG"], [R, R], _sum(dqxs, 1)),
        volume("DQO", "output by activity a in r", ["ACTS", "REG"], [A, R], results["qo"] ./ 100 .* vos),
        volume("DQC", "supply of com. c in r", ["COMM", "REG"], [C, R], results["qc"] ./ 100 .* vcb),
        volume("DQGD", "government cons. for dom. c in r", ["COMM", "REG"], [C, R], results["qgd"] ./ 100 .* b.vdgb),
        volume("DQGM", "government cons. for imp. c in r", ["COMM", "REG"], [C, R], results["qgm"] ./ 100 .* b.vmgb),
    ]
end

# ------------------------------------------------------------------------------------------- checks

"""
    welfare_checks(results) -> Vector{NamedTuple}

The checks of the decomposition on the results of a run.  `gap` is the largest difference over the cells
compared (US\$ million), `size` the largest magnitude compared.  Four kinds:
- `identity`: a parent against the sum of its parts.  These hold at every stage, so the gap is rounding.
- `accuracy`: EV against EV computed the alternative way (EV_ALT).  The two are worked out differently, EV from
  the utility function and EV_ALT from one equation with every term of the decomposition; their gap measures how
  finely the path was followed.
- `contributions`: EV against the sum of the seven columns of the summary, which is what a reader of the welfare file
  adds up.  It is the gap above and the next one together.
- `model file`: EV_ALT against that sum.  No solution closes it, since the equations of the model file are not the
  same on the two sides:
    ams      the contribution of a bilateral import-augmenting technical change (E_CNTtech_ams) is scaled by the factor
             of the source region, its term in EV_ALT by that of the destination.  With such a shock the gap can be
             several per cent of EV.  It belongs to that contribution.
    pxwwld   the price index of world trade is taken off the terms of trade and off the term of investment and saving,
             and cancels where the accounts of a region balance (saving less net investment against exports less
             imports).  The gap is the index times what a region's accounts are off by: thousandths of a million.
"""
function welfare_checks(results)
    rows = NamedTuple[]
    function check(name, left, right; kind="identity")
        gap, position = findmax(abs.(left .- right))
        push!(rows, (kind=kind, check=name, gap=gap, size=max(maximum(abs, left), maximum(abs, right)),
            left=left[position], right=right[position], cell=position))
    end
    r = name -> results[name]
    regional(array, dims) = vec(sum(array; dims=dims))
    allocative = vec(sum(r("cntalleffr"); dims=2))
    columns = vec(sum(summary_columns(results); dims=2))
    check("ev against ev_alt", vec(r("ev")), vec(r("ev_alt")); kind="accuracy")
    check("ev against the sum of the seven columns", vec(r("ev")), columns; kind="contributions")
    check("ev_alt against the sum of the seven columns", vec(r("ev_alt")), columns; kind="model file")
    check("cntqor against its activities (cntqo)", vec(r("cntqor")), regional(r("cntqo"), 1))
    check("cntqo against its commodities (cntqca)", vec(r("cntqo")), vec(sum(r("cntqca"); dims=1)))
    check("cntqfer against its cells (cntqfe)", vec(r("cntqfer")), regional(r("cntqfe"), (1, 2)))
    check("cntqxsr against its cells (cntqxs)", vec(r("cntqxsr")), regional(r("cntqxs"), (1, 3)))
    check("cntqmsr against its cells (cntqms)", vec(r("cntqmsr")), regional(r("cntqms"), (1, 2)))
    check("cntqpr against its cells (cntqpd, cntqpm)", vec(r("cntqpr")),
        vec(hcat(regional(r("cntqpd"), 1), regional(r("cntqpm"), 1))))
    check("cntqia against its cells (cntqid, cntqim)", vec(r("cntqia")),
        vec(hcat(regional(r("cntqid"), 1), regional(r("cntqim"), 1))))
    check("cntendwr against its endowments and depreciation (cntendw, cntkb)", vec(r("cntendwr")),
        regional(r("cntendw"), 1) .+ vec(r("cntkb")))
    check("allocative effect by tax type against by commodity, activity and endowment", allocative,
        regional(r("cntalleffcr"), 1) .+ regional(r("cntqca"), (1, 2)) .+ regional(r("cntqe"), 1) .+
            regional(r("cntqfeer"), 1))
    return rows
end

"""
`welfare_by_region.csv`: for each region EV, its seven contributions and their sum, and what EV differs by from that sum
and from EV_ALT (US\$ million).
"""
function write_by_region(path, results, labels::Labels)
    ev, ev_alt, columns = vec(results["ev"]), vec(results["ev_alt"]), summary_columns(results)
    open(path, "w") do io
        println(io, "region,ev,", join(COLUMN, ','), ",sum_of_contributions,ev_less_sum,ev_alt,ev_less_ev_alt")
        for (place, region) in enumerate(labels.reg)
            together = sum(@view columns[place, :])
            println(io, region, ',', join(repr.((ev[place], columns[place, :]..., together, ev[place] - together,
                ev_alt[place], ev[place] - ev_alt[place])), ','))
        end
    end
    return nothing
end

"""
What to say of contributions that do not add up to EV for a reason of the model file (`checks`: welfare_checks): nothing
(an empty text) when the gap is less than one part in ten thousand of EV, or than US\$ 0.01 million.  `own`: the equations of
the welfare section in which a model of the user's own differs from the standard one.  The reasons of the standard model
are given only for what it has of its equations.
"""
function contributions_note(checks, results, labels::Labels, own=String[])
    gap = only(row for row in checks if row.kind == "model file")
    gap.gap > max(0.01, 1.0e-4 * gap.size) || return ""
    place = gap.cell
    money(value) = string(round(value; digits=1))
    ev, together = results["ev"][place], gap.right
    scaled = any(!iszero, results["cnttech_ams"]) && !("e_cnttech_ams" in lowercase.(own))
    return "note: the seven contributions of the welfare file do not add up to EV; the largest gap is that of " *
        "$(labels.reg[place]): US\$ $(money(together)) million against $(money(ev)). " * (isempty(own) ?
        "It is the arithmetic of the model file, not an error of the solution: " :
        "The welfare section of your model file has other equations than the standard model (" *
        join(own[1:min(end, 8)], ", ") * (length(own) > 8 ? ", ..." : "") * "), and the welfare file adds the " *
        "contributions up as the standard model does: look there first" * (scaled ? ". Besides, " : "")) * (scaled ?
        "the file scales the contribution of a bilateral import-augmenting technical change (ams) by the factor of the " *
        "exporting region, and the same term of EV by that of the importing one. The gap belongs to that contribution, " *
        "in the column tech_C1 (model\\README.md has the remedy)" : !isempty(own) ? "" :
        "the file takes the price index of world trade off terms that cancel only where the accounts of a region " *
        "balance, and in this database they do not") * ". By region: welfare_by_region.csv"
end

export WelfarePass, compile_welfare_pass, welfare_rates, welfare_results, welfare_tables, volume_tables
export welfare_checks, write_recovered_rows
export write_by_region, contributions_note
export OwnEquationRows, own_equation_rows, take_from_own_equations!, core_share, file_labels

end
