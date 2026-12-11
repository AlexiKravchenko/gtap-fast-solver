module GTAPAXTNative

using SparseArrays
using ..GTAPAXTReader
using ..GTAPAXTCompiler
using ..GTAPHARState
using ..GTAPTabCompiler
using ..GTAPTabFormulaCodegen
using ..GTAPGeneratedCode: generated_function  # (change 10)

const AR = GTAPAXTReader
const AC = GTAPAXTCompiler
const HS = GTAPHARState
const TC = GTAPTabCompiler
const FC = GTAPTabFormulaCodegen

struct AXTResolvedLayout
    name::String
    set_numbers::Vector{Int32}
    dimensions::Vector{Int64}
    component_count::Int64
end

struct CompiledAXTFormulaPass
    partition_runs::Vector{Function}
    formula_count::Int64
    threaded_formula_count::Int64
end

struct CompiledAXTSubmatrixPass
    run!::Function
    partition_runs::Vector{Function}
    partition_symbolic_counts::Vector{Int64}
    row_count::Int64
    column_count::Int64
    retained_equation_numbers::Vector{Int32}
    retained_variable_numbers::Vector{Int32}
    equation_offsets::Vector{Int64}
    variable_offsets::Vector{Int64}
    block_count::Int64
end

struct CompiledAXTBacksolvePass
    run!::Function
    requested_variable_numbers::Vector{Int32}
    required_variable_numbers::Vector{Int32}
    target_variable_numbers::Vector{Int32}
    recipe_count::Int64
end

# (change 10) read when a formula pass is compiled, not when this file is loaded: as a package the file is
# loaded once, when its compiled form is built
function default_generated_formulas_per_partition()
    value = parse(Int, get(ENV, "GTAP_NATIVE_FORMULAS_PER_PARTITION", "32"))
    value > 0 || error("GTAP_NATIVE_FORMULAS_PER_PARTITION must be positive")
    return value
end

struct NativeTripletEmitter end
struct NativePatternEmitter end
struct NativeValueEmitter end

@inline function _emit_native!(
    ::NativeTripletEmitter,
    row_indices,
    column_indices,
    output_values,
    row,
    column,
    value,
)
    iszero(value) && return nothing
    push!(row_indices, Int32(row))
    push!(column_indices, Int32(column))
    push!(output_values, value)
    return nothing
end

@inline function _emit_native!(
    ::NativePatternEmitter,
    row_indices,
    column_indices,
    output_values,
    row,
    column,
    value,
)
    push!(row_indices, Int32(row))
    push!(column_indices, Int32(column))
    push!(output_values, value)
    return nothing
end

@inline function _emit_native!(
    ::NativeValueEmitter,
    row_indices,
    column_indices,
    output_values,
    row,
    column,
    value,
)
    push!(output_values, value)
    return nothing
end

# (FTA benchmark task, change 7) values written by position into a slice of a preallocated array, in place of
# one push! per value.  `limit` is the last position of the slice.
mutable struct NativeValueSink{T}
    values::Vector{T}
    position::Int
    limit::Int
end
Base.eltype(::Type{NativeValueSink{T}}) where {T} = T

@inline function _emit_native!(
    ::NativeValueEmitter,
    row_indices,
    column_indices,
    sink::NativeValueSink,
    row,
    column,
    value,
)
    sink.position < sink.limit || error(
        "Native coefficient sparsity changed: more values than the stored structure holds",
    )
    sink.position += 1
    @inbounds sink.values[sink.position] = value
    return nothing
end

# (change 7) true if any column of a variable is wanted: selected as endogenous, or shocked
function _columns_selected(column_mapping, first_column, column_count)
    column_mapping[first_column] > 0 && return true
    return maximum(@view(column_mapping[first_column:(first_column + column_count - 1)])) > 0
end

mutable struct AXTNativeState
    axt::AXTProgram
    sets::Vector{Vector{String}}
    set_positions::Vector{Dict{String,Int64}}
    coefficient_layouts::Vector{AXTResolvedLayout}
    variable_layouts::Vector{AXTResolvedLayout}
    equation_layouts::Vector{AXTResolvedLayout}
    tab_context::TabEvaluationContext
    source_formula_pass::CompiledTabFormulaPass
    generated_formula_pass::CompiledAXTFormulaPass
    coefficients::Vector{Vector{Float64}}
    source_coefficient_numbers::Vector{Int32}
    scalar_source_coefficient_numbers::Vector{Int32}
end

struct _AXTIndexBinding
    expression::Any
    set_number::Int32
end

function _read_string_sets(path, wanted)
    bytes = read(path)
    records = AR._records(bytes)
    positions, _ = AR._outer_fields(bytes, records)
    output = Dict{String,Vector{String}}()
    for raw_name in wanted
        name = uppercase(String(raw_name))
        output[lowercase(name)] = lowercase.(
            AR._read_outer_1c(bytes, records, positions, name),
        )
    end
    return output
end

function gtap_runtime_sets(axt::AXTProgram, sets_path, parameter_path)
    named = _read_string_sets(sets_path, ("REG", "COMM", "MARG", "ACTS", "ENDW"))
    for (name, elements) in zip(axt.set_names, axt.set_elements)
        isempty(elements) || (named[lowercase(name)] = lowercase.(elements))
    end
    margins = Set(named["marg"])
    named["nmrg"] = [element for element in named["comm"] if !(element in margins)]

    mobility_field = HS.load_har_template(
        parameter_path,
        Set(["eflg"]);
        writable=false,
    ).fields["eflg"]
    isempty(mobility_field.dimensions) && error("Invalid GTAP endowment flag dimensions")
    mobility = reshape(mobility_field.values, Tuple(mobility_field.dimensions))
    size(mobility, 1) == length(named["endw"]) || error(
        "GTAP endowment flags do not match ENDW",
    )
    size(mobility, 2) >= 3 || error("GTAP endowment flags require three mobility types")
    named["endwm"] = [
        named["endw"][index] for index in eachindex(named["endw"])
        if !iszero(mobility[index, 1])
    ]
    named["endws"] = [
        named["endw"][index] for index in eachindex(named["endw"])
        if !iszero(mobility[index, 2])
    ]
    # TABLO set addition preserves operand order. ENDWMS is declared as
    # ENDWM + ENDWS, which need not match the parent ENDW ordering.
    named["endwms"] = vcat(named["endwm"], named["endws"])
    mobile_or_sluggish = Set(named["endwms"])
    named["endwf"] = [element for element in named["endw"] if !(element in mobile_or_sluggish)]
    named["demd"] = vcat(named["endw"], named["comm"])

    # These product sets have one unit dimension and retain the second axis order.
    named["uact"] = copy(named["acts"])
    named["ucom"] = copy(named["comm"])

    sets = Vector{Vector{String}}(undef, length(axt.set_names))
    for (number, raw_name) in pairs(axt.set_names)
        name = lowercase(raw_name)
        sets[number] = copy(get(named, name, String[]))
    end
    # A set that is neither worked out above nor listed with its elements in the model file stays empty.  In the
    # standard model four sets are (ALLOCEFF, ENDWACTS, COSTS, GDPIN); only three report coefficients range over
    # them.  A variable or an equation over such a set cannot be laid out (until 11 December 2026 the solver
    # stopped later with "Unresolved AXT layout ..."), so a changed model that has one is refused here, with the
    # reason (model\README.md, what a changed model may contain).
    unfilled = Set(number for (number, raw_name) in pairs(axt.set_names) if !haskey(named, lowercase(raw_name)))
    for (kind, layouts) in (("variable", axt.variables), ("equation", axt.equations))
        for layout in layouts
            index = findfirst(in(unfilled), layout.set_numbers)
            index === nothing && continue
            error("the $kind $(layout.name) of the model ranges over the set ",
                axt.set_names[layout.set_numbers[index]], ", whose elements the solver cannot work out.  It knows ",
                "the sets read from the database (REG, COMM, MARG, ACTS, ENDW), those the standard model derives ",
                "from them (NMRG, ENDWM, ENDWS, ENDWMS, ENDWF, DEMD, UACT, UCOM) and sets whose elements are ",
                "listed in the model file; see model\\README.md")
        end
    end
    return sets
end

function _resolve_layouts(layouts, sets)
    output = AXTResolvedLayout[]
    sizehint!(output, length(layouts))
    for layout in layouts
        dimensions = Int64[length(sets[number]) for number in layout.set_numbers]
        count = isempty(dimensions) ? Int64(1) :
            any(iszero, dimensions) ? Int64(0) : prod(dimensions)
        push!(output, AXTResolvedLayout(
            layout.name,
            copy(layout.set_numbers),
            dimensions,
            count,
        ))
    end
    return output
end

function _load_tab_context(tab_path, basedata_path, parameter_path, sets)
    program = TC.parse_tab_program_file(tab_path)
    data_reads = [read_spec for read_spec in program.reads if read_spec.file_name == "gtapdata"]
    parameter_reads = [
        read_spec for read_spec in program.reads if read_spec.file_name == "gtapparm"
    ]
    data = HS.load_har_template(
        basedata_path,
        Set(read_spec.header for read_spec in data_reads);
        writable=false,
    )
    parameters = HS.load_har_template(
        parameter_path,
        Set(read_spec.header for read_spec in parameter_reads);
        writable=false,
    )
    inputs = Dict{String,Any}()
    for read_spec in data_reads
        inputs[read_spec.name] = data.fields[read_spec.header].values
    end
    for read_spec in parameter_reads
        inputs[read_spec.name] = parameters.fields[read_spec.header].values
    end
    return program, inputs
end

function _map_index_expression(expression, source_set, target_set, sets, positions)
    source_set == target_set && return expression
    source_elements = sets[source_set]
    target_positions = positions[target_set]
    mapping = Int64[
        get(target_positions, element, 0) for element in source_elements
    ]
    all(>(0), mapping) || error(
        "AXT set $(source_set) is not a subset of target set $(target_set)",
    )
    # (FTA benchmark task, change 7) the positions as an array, not as a tuple literal at the place of use:
    # indexing a tuple literal of more than 32 entries costs in proportion to its length
    return :($(mapping)[$expression])
end

function _compile_index_source(index::AXTBoundIndex, environment, sets, positions)
    binding = get(environment, index.number, nothing)
    binding === nothing && error("Unbound AXT index I$(index.number)")
    return binding.expression, binding.set_number
end

function _compile_index_source(index::AXTElementIndex, environment, sets, positions)
    1 <= index.set_number <= length(sets) || error("Invalid AXT element set")
    1 <= index.element_number <= length(sets[index.set_number]) || error(
        "AXT element E$(index.element_number) is outside set S$(index.set_number)",
    )
    return Int(index.element_number), index.set_number
end

function _compile_index_source(index::AXTProjectedIndex, environment, sets, positions)
    expression, source_set = _compile_index_source(index.source, environment, sets, positions)
    mapped = _map_index_expression(
        expression,
        source_set,
        index.target_set_number,
        sets,
        positions,
    )
    return mapped, index.target_set_number
end

function _compile_index(index, target_set, environment, sets, positions)
    expression, source_set = _compile_index_source(index, environment, sets, positions)
    return _map_index_expression(expression, source_set, target_set, sets, positions)
end

function _linear_component(arguments, layout, environment, sets, positions)
    length(arguments) == length(layout.set_numbers) || error(
        "AXT reference $(layout.name) has the wrong argument count",
    )
    component = 1
    stride = 1
    for (argument, set_number) in zip(arguments, layout.set_numbers)
        position = _compile_index(argument, set_number, environment, sets, positions)
        component = :($component + ($position - 1) * $stride)
        stride *= length(sets[set_number])
    end
    return component
end

function _compile_expression(expr::AXTNumber, environment, state)
    return expr.value
end

function _compile_expression(expr::AXTCoefficientRef, environment, state)
    layout = state.coefficient_layouts[expr.number]
    component = _linear_component(
        expr.arguments,
        layout,
        environment,
        state.sets,
        state.positions,
    )
    return :($(state.coefficient_locals[expr.number])[$component])
end

function _compile_expression(expr::AXTVariableRef, environment, state)
    state.variable_locals === nothing && error("AXT variable used in a coefficient expression")
    layout = state.variable_layouts[expr.number]
    component = _linear_component(
        expr.arguments,
        layout,
        environment,
        state.sets,
        state.positions,
    )
    return :($(state.variable_locals[expr.number])[$component])
end

function _compile_expression(expr::AXTIndexValue, environment, state)
    value, _ = _compile_index_source(expr.index, environment, state.sets, state.positions)
    return value
end

function _compile_expression(expr::AXTUnary, environment, state)
    operand = _compile_expression(expr.operand, environment, state)
    expr.operator == :- || error("Unsupported AXT unary operator $(expr.operator)")
    return :(-$operand)
end

function _compile_expression(expr::AXTBinary, environment, state)
    left = _compile_expression(expr.left, environment, state)
    right = _compile_expression(expr.right, environment, state)
    expr.operator == :+ && return :($left + $right)
    expr.operator == :- && return :($left - $right)
    expr.operator == :* && return :($left * $right)
    expr.operator == :/ && return :($left / $right)
    expr.operator == :and && return :($left && $right)
    expr.operator == :eq && return :($left == $right)
    expr.operator == :ne && return :($left != $right)
    expr.operator == :gt && return :($left > $right)
    expr.operator == :ge && return :($left >= $right)
    expr.operator == :lt && return :($left < $right)
    error("Unsupported AXT binary operator $(expr.operator)")
end

function _compile_expression(expr::AXTSum, environment, state)
    index_symbol = gensym(Symbol("i", expr.index_number))
    nested = copy(environment)
    nested[expr.index_number] = _AXTIndexBinding(index_symbol, expr.set_number)
    body = _compile_expression(expr.body, nested, state)
    accumulator = gensym(:total)
    count = length(state.sets[expr.set_number])
    return :(let $accumulator = 0.0
        for $index_symbol in 1:$count
            $accumulator += $body
        end
        $accumulator
    end)
end

function _compile_expression(expr::AXTConditional, environment, state)
    condition = _compile_expression(expr.condition, environment, state)
    body = _compile_expression(expr.body, environment, state)
    return :($condition ? $body : 0.0)
end

function _compile_expression(expr::AXTFunction, environment, state)
    expr.name == :loge || error("Unsupported AXT function $(expr.name)")
    argument = _compile_expression(expr.argument, environment, state)
    return :(log($argument))
end

_coefficient_references!(output, expression::AXTExpr) = output

function _coefficient_references!(output, expression::AXTCoefficientRef)
    push!(output, expression.number)
    return output
end

_coefficient_references!(output, expression::AXTNumber) = output
_coefficient_references!(output, expression::AXTIndexValue) = output

function _coefficient_references!(output, expression::AXTUnary)
    return _coefficient_references!(output, expression.operand)
end

function _coefficient_references!(output, expression::AXTFunction)
    return _coefficient_references!(output, expression.argument)
end

function _coefficient_references!(output, expression::AXTBinary)
    _coefficient_references!(output, expression.left)
    return _coefficient_references!(output, expression.right)
end

function _coefficient_references!(output, expression::AXTSum)
    return _coefficient_references!(output, expression.body)
end

function _coefficient_references!(output, expression::AXTConditional)
    _coefficient_references!(output, expression.condition)
    return _coefficient_references!(output, expression.body)
end

_variable_references!(output, expression::AXTExpr) = output

function _variable_references!(output, expression::AXTVariableRef)
    push!(output, expression.number)
    return output
end

function _variable_references!(output, expression::AXTUnary)
    return _variable_references!(output, expression.operand)
end

function _variable_references!(output, expression::AXTFunction)
    return _variable_references!(output, expression.argument)
end

function _variable_references!(output, expression::AXTBinary)
    _variable_references!(output, expression.left)
    return _variable_references!(output, expression.right)
end

function _variable_references!(output, expression::AXTSum)
    return _variable_references!(output, expression.body)
end

function _variable_references!(output, expression::AXTConditional)
    _variable_references!(output, expression.condition)
    return _variable_references!(output, expression.body)
end

_expression_work(expression, state) = 1.0
_expression_work(expression::AXTUnary, state) = _expression_work(expression.operand, state)
_expression_work(expression::AXTFunction, state) = _expression_work(expression.argument, state)
_expression_work(expression::AXTBinary, state) =
    _expression_work(expression.left, state) + _expression_work(expression.right, state)
_expression_work(expression::AXTConditional, state) =
    _expression_work(expression.condition, state) + _expression_work(expression.body, state)
_expression_work(expression::AXTSum, state) =
    length(state.sets[expression.set_number]) * _expression_work(expression.body, state)

function _parallel_formula_loop(formula, state; minimum_work=100_000.0)
    Threads.nthreads() > 1 || return nothing
    isempty(formula.loops) && return nothing
    references = _coefficient_references!(Set{Int32}(), formula.expression)
    formula.target.number in references && return nothing
    direct_indices = Set{Int32}(
        index.number for index in formula.target.arguments if index isa AXTBoundIndex
    )
    all(loop -> loop.index_number in direct_indices, formula.loops) || return nothing
    loop_work = prod(
        Float64(length(state.sets[loop.set_number])) for loop in formula.loops;
        init=1.0,
    )
    loop_work * _expression_work(formula.expression, state) >= minimum_work || return nothing
    return findlast(
        loop -> length(state.sets[loop.set_number]) >= Threads.nthreads(),
        formula.loops,
    )
end

# --- additions of the FTA benchmark task, change 9: what was left of the refresh profile ------------------
# Switches, environment variables read when the solver starts (0: off): GTAP_NATIVE_FUSED_SUMS and
# GTAP_NATIVE_ZERO_FORMULAS here, GTAP_NATIVE_THREADED_ADD in gtap_native_condensed.jl.
const FUSED_SUMS = Ref(get(ENV, "GTAP_NATIVE_FUSED_SUMS", "1") != "0")
const ZERO_FORMULAS = Ref(get(ENV, "GTAP_NATIVE_ZERO_FORMULAS", "1") != "0")
const FUSED_SUM_MINIMUM_TERMS = 100_000.0
const FUSED_SUM_MAXIMUM_ELEMENTS = 64.0
const FUSED_SUM_CHUNKS = 16

# (change 9b) A small target whose every element is a large nest of sums, for example
# C00418(m1,m2) = SUM{c,s,d} VTMUSESHR(m1,c,s,d) * ESUBM(c,d) * TRNSHR(c,s,d) * VTFSD_MSH(m2,c,s,d): 9 elements
# of 1.7 million terms each.  The plain code runs the sums one element after another on one thread, innermost
# loop over the last index of the arrays.  Here: one pass over the terms in memory order (the index with the
# largest step in memory outermost), all elements of the target accumulated together, the outermost loop cut
# into a fixed number of chunks that run on the Julia threads; the chunk totals are added in order, so the
# result does not depend on the number of threads.  The terms are the same as in the plain code; the order in
# which they are added differs, so the result differs from the plain code's by rounding.
function _fused_sum_nest(formula, state)
    sums = AXTSum[]
    body = formula.expression
    while body isa AXTSum
        push!(sums, body)
        body = body.body
    end
    length(sums) >= 2 || return nothing
    terms = prod(Float64(length(state.sets[item.set_number])) for item in sums)
    terms >= FUSED_SUM_MINIMUM_TERMS || return nothing
    elements = prod(
        Float64(length(state.sets[loop.set_number])) for loop in formula.loops;
        init=1.0,
    )
    1.0 <= elements <= FUSED_SUM_MAXIMUM_ELEMENTS || return nothing
    formula.target.number in _coefficient_references!(Set{Int32}(), formula.expression) &&
        return nothing
    direct = Set{Int32}(
        index.number for index in formula.target.arguments if index isa AXTBoundIndex
    )
    all(loop -> loop.index_number in direct, formula.loops) || return nothing
    numbers = Int32[item.index_number for item in sums]
    append!(numbers, Int32[loop.index_number for loop in formula.loops])
    allunique(numbers) || return nothing
    return sums, body
end

_bound_index_number(index) = nothing
_bound_index_number(index::AXTBoundIndex) = index.number
_bound_index_number(index::AXTProjectedIndex) = _bound_index_number(index.source)

# The largest step in memory, in elements, that each index makes in the arrays the expression reads.
_index_strides!(strides, expression::AXTExpr, state) = strides

function _index_strides!(strides, expression::AXTCoefficientRef, state)
    layout = state.coefficient_layouts[expression.number]
    stride = 1.0
    for (argument, set_number) in zip(expression.arguments, layout.set_numbers)
        number = _bound_index_number(argument)
        number === nothing || (strides[number] = max(get(strides, number, 0.0), stride))
        stride *= length(state.sets[set_number])
    end
    return strides
end

_index_strides!(strides, expression::AXTUnary, state) =
    _index_strides!(strides, expression.operand, state)
_index_strides!(strides, expression::AXTFunction, state) =
    _index_strides!(strides, expression.argument, state)
_index_strides!(strides, expression::AXTSum, state) =
    _index_strides!(strides, expression.body, state)

function _index_strides!(strides, expression::AXTBinary, state)
    _index_strides!(strides, expression.left, state)
    return _index_strides!(strides, expression.right, state)
end

function _index_strides!(strides, expression::AXTConditional, state)
    _index_strides!(strides, expression.condition, state)
    return _index_strides!(strides, expression.body, state)
end

function _compile_fused_sum_formula(formula, state)
    nest = _fused_sum_nest(formula, state)
    nest === nothing && return nothing
    sums, body = nest
    environment = Dict{Int32,_AXTIndexBinding}()
    bindings = Pair{AXTLoop,_AXTIndexBinding}[]
    for loop in formula.loops
        binding = _AXTIndexBinding(gensym(Symbol("i", loop.index_number)), loop.set_number)
        environment[loop.index_number] = binding
        push!(bindings, loop => binding)
    end
    layout = state.coefficient_layouts[formula.target.number]
    component = _linear_component(
        formula.target.arguments,
        layout,
        environment,
        state.sets,
        state.positions,
    )
    target = :($(state.coefficient_locals[formula.target.number])[$component])
    # place of a target element in the accumulator: the loop indices, first index fastest
    slot = 1
    element_count = 1
    for (loop, binding) in bindings
        slot = :($slot + ($(binding.expression) - 1) * $element_count)
        element_count *= length(state.sets[loop.set_number])
    end
    strides = _index_strides!(Dict{Int32,Float64}(), body, state)
    ordered = sort(sums; by=item -> -get(strides, item.index_number, 0.0), alg=MergeSort)
    sum_symbols = Symbol[]
    for item in ordered
        symbol = gensym(Symbol("i", item.index_number))
        environment[item.index_number] = _AXTIndexBinding(symbol, item.set_number)
        push!(sum_symbols, symbol)
    end
    term = _compile_expression(body, environment, state)
    accumulator = gensym(:accumulator)
    partials = gensym(:partials)
    chunk = gensym(:chunk)
    total = gensym(:total)
    statement = :($accumulator[$slot] += $term)
    for (loop, binding) in reverse(bindings)
        count = length(state.sets[loop.set_number])
        statement = :(for $(binding.expression) in 1:$count
            $statement
        end)
    end
    for position in length(ordered):-1:2
        count = length(state.sets[ordered[position].set_number])
        statement = :(for $(sum_symbols[position]) in 1:$count
            $statement
        end)
    end
    outer_count = length(state.sets[ordered[1].set_number])
    chunks = min(outer_count, FUSED_SUM_CHUNKS)
    outer_range = :(
        (div(($chunk - 1) * $outer_count, $chunks) + 1):div($chunk * $outer_count, $chunks)
    )
    statement = :(for $(sum_symbols[1]) in $outer_range
        $statement
    end)
    assignment = quote
        local $total = 0.0
        for $chunk in 1:$chunks
            $total += $partials[$chunk][$slot]
        end
        $target = $total
    end
    for (loop, binding) in reverse(bindings)
        count = length(state.sets[loop.set_number])
        assignment = :(for $(binding.expression) in 1:$count
            $assignment
        end)
    end
    return quote
        let $partials = Vector{Vector{Float64}}(undef, $chunks)
            Base.Threads.@threads :dynamic for $chunk in 1:$chunks
                let $accumulator = zeros(Float64, $element_count)
                    @inbounds $statement
                    $partials[$chunk] = $accumulator
                end
            end
            $assignment
        end
    end
end

function _compile_formula(formula, state)
    if FUSED_SUMS[]
        fused = _compile_fused_sum_formula(formula, state)
        fused === nothing || return fused, true
    end
    environment = Dict{Int32,_AXTIndexBinding}()
    bindings = Pair{AXTLoop,_AXTIndexBinding}[]
    for loop in formula.loops
        binding = _AXTIndexBinding(gensym(Symbol("i", loop.index_number)), loop.set_number)
        environment[loop.index_number] = binding
        push!(bindings, loop => binding)
    end
    layout = state.coefficient_layouts[formula.target.number]
    component = _linear_component(
        formula.target.arguments,
        layout,
        environment,
        state.sets,
        state.positions,
    )
    target = :($(state.coefficient_locals[formula.target.number])[$component])
    value = _compile_expression(formula.expression, environment, state)
    statement = :($target = $value)
    parallel_position = _parallel_formula_loop(formula, state)
    if parallel_position === nothing
        for (loop, binding) in reverse(bindings)
            count = length(state.sets[loop.set_number])
            statement = :(for $(binding.expression) in 1:$count
                $statement
            end)
        end
    else
        for position in eachindex(bindings)
            position == parallel_position && continue
            loop, binding = bindings[position]
            count = length(state.sets[loop.set_number])
            statement = :(for $(binding.expression) in 1:$count
                $statement
            end)
        end
        loop, binding = bindings[parallel_position]
        count = length(state.sets[loop.set_number])
        statement = :(Base.Threads.@threads :dynamic for $(binding.expression) in 1:$count
            @inbounds $statement
        end)
    end
    return statement, parallel_position !== nothing
end

function compile_generated_formula_pass(
    axt::AXTProgram,
    sets;
    first_formula=310,
    formulas_per_partition=default_generated_formulas_per_partition(),
)
    formulas_per_partition > 0 || error("Formula partition size must be positive")
    positions = [
        Dict{String,Int64}(element => index for (index, element) in pairs(elements))
        for elements in sets
    ]
    coefficient_layouts = _resolve_layouts(axt.coefficients, sets)
    coefficient_locals = [gensym(Symbol("c", index)) for index in eachindex(axt.coefficients)]
    compile_state = (
        sets=sets,
        positions=positions,
        coefficient_layouts=coefficient_layouts,
        variable_layouts=AXTResolvedLayout[],
        coefficient_locals=coefficient_locals,
        variable_locals=nothing,
    )
    formulas = AC.parse_generated_formulas(axt; first_formula=first_formula)
    setup = Expr[
        :(local $(coefficient_locals[index]) = coefficients[$index])
        for index in eachindex(coefficient_locals)
    ]
    compiled = [_compile_formula(formula, compile_state) for formula in formulas]
    # (change 9c) every formula can be left out by its flag
    statements = Expr[
        :(if !skip[$position]
            $(first(result))
        end) for (position, result) in pairs(compiled)
    ]
    threaded_formula_count = count(last, compiled)
    partition_runs = Function[]
    for first_index in 1:formulas_per_partition:length(statements)
        last_index = min(first_index + formulas_per_partition - 1, length(statements))
        partition = @view statements[first_index:last_index]
        body = Expr(:block, setup..., :(@inbounds begin $(partition...) end), :(nothing))
        push!(partition_runs, generated_function(@__MODULE__, :((coefficients, skip) -> $body)))
    end
    return CompiledAXTFormulaPass(
        partition_runs,
        length(formulas),
        threaded_formula_count,
    )
end

function evaluate_generated_formulas!(pass::CompiledAXTFormulaPass, coefficients, skip=nothing)
    # (change 9c) `skip`: one flag per formula, true to leave it out
    flags = skip === nothing ? fill(false, pass.formula_count) : skip
    length(flags) == pass.formula_count || error("One flag per generated formula is required")
    for run! in pass.partition_runs
        Base.invokelatest(run!, coefficients, flags)
    end
    return coefficients
end

function _selected_backsolves(axt, requested_names)
    name_to_number = Dict(
        lowercase(layout.name) => Int32(number) for (number, layout) in pairs(axt.variables)
    )
    requested_numbers = Int32[]
    for raw_name in requested_names
        name = lowercase(String(raw_name))
        number = get(name_to_number, name, Int32(0))
        number > 0 || error("Unknown AXT backsolve variable $name")
        push!(requested_numbers, number)
    end
    unique!(requested_numbers)

    recipes = AC.parse_all_backsolves(axt)
    recipe_by_target = Dict(recipe.variable_number => recipe for recipe in recipes)
    temporary = Set{Int32}()
    permanent = Set{Int32}()
    required = Set(requested_numbers)
    ordered = AXTBacksolve[]

    function visit(number::Int32)
        number in permanent && return
        number in temporary && error(
            "Cyclic AXT backsolve dependency at $(axt.variables[number].name)",
        )
        recipe = get(recipe_by_target, number, nothing)
        recipe === nothing && return
        push!(temporary, number)
        references = _variable_references!(Set{Int32}(), recipe.expression)
        union!(required, references)
        for dependency in sort!(collect(references))
            haskey(recipe_by_target, dependency) && visit(dependency)
        end
        delete!(temporary, number)
        push!(permanent, number)
        push!(ordered, recipe)
        return
    end

    for number in requested_numbers
        visit(number)
    end
    return requested_numbers, sort!(collect(required)), ordered
end

function _parallel_backsolve_loop(backsolve, state; minimum_work=100_000.0)
    Threads.nthreads() > 1 || return nothing
    isempty(backsolve.loops) && return nothing
    references = _variable_references!(Set{Int32}(), backsolve.expression)
    backsolve.target.number in references && return nothing
    direct_indices = Set{Int32}(
        index.number for index in backsolve.target.arguments if index isa AXTBoundIndex
    )
    all(loop -> loop.index_number in direct_indices, backsolve.loops) || return nothing
    loop_work = prod(
        Float64(length(state.sets[loop.set_number])) for loop in backsolve.loops;
        init=1.0,
    )
    loop_work * _expression_work(backsolve.expression, state) >= minimum_work || return nothing
    return findlast(
        loop -> length(state.sets[loop.set_number]) >= Threads.nthreads(),
        backsolve.loops,
    )
end

function _compile_backsolve(backsolve, state)
    environment = Dict{Int32,_AXTIndexBinding}()
    bindings = Pair{AXTLoop,_AXTIndexBinding}[]
    for loop in backsolve.loops
        binding = _AXTIndexBinding(gensym(Symbol("i", loop.index_number)), loop.set_number)
        environment[loop.index_number] = binding
        push!(bindings, loop => binding)
    end
    layout = state.variable_layouts[backsolve.target.number]
    component = _linear_component(
        backsolve.target.arguments,
        layout,
        environment,
        state.sets,
        state.positions,
    )
    target = :($(state.variable_locals[backsolve.target.number])[$component])
    value = _compile_expression(backsolve.expression, environment, state)
    statement = :($target = $value)
    parallel_position = _parallel_backsolve_loop(backsolve, state)
    if parallel_position === nothing
        for (loop, binding) in reverse(bindings)
            count = length(state.sets[loop.set_number])
            statement = :(for $(binding.expression) in 1:$count
                $statement
            end)
        end
    else
        for position in eachindex(bindings)
            position == parallel_position && continue
            loop, binding = bindings[position]
            count = length(state.sets[loop.set_number])
            statement = :(for $(binding.expression) in 1:$count
                $statement
            end)
        end
        loop, binding = bindings[parallel_position]
        count = length(state.sets[loop.set_number])
        statement = :(Base.Threads.@threads :dynamic for $(binding.expression) in 1:$count
            @inbounds $statement
        end)
    end
    return statement
end

# Coefficient arrays read by the backsolves of the requested variables (addition of the FTA benchmark task):
# what a caller must keep if it wants to run the backsolve later, after the state has moved on.
function axt_backsolve_coefficient_numbers(state::AXTNativeState, requested_names)
    _, _, backsolves = _selected_backsolves(state.axt, requested_names)
    numbers = Set{Int32}()
    for backsolve in backsolves
        _coefficient_references!(numbers, backsolve.expression)
    end
    return sort!(Int.(collect(numbers)))
end

function compile_axt_backsolve_pass(state::AXTNativeState, requested_names)
    requested_numbers, required_numbers, backsolves = _selected_backsolves(
        state.axt,
        requested_names,
    )
    coefficient_locals = [
        gensym(Symbol("c", index)) for index in eachindex(state.coefficient_layouts)
    ]
    variable_locals = [
        gensym(Symbol("v", index)) for index in eachindex(state.variable_layouts)
    ]
    compile_state = (
        sets=state.sets,
        positions=state.set_positions,
        coefficient_layouts=state.coefficient_layouts,
        variable_layouts=state.variable_layouts,
        coefficient_locals=coefficient_locals,
        variable_locals=variable_locals,
    )
    setup = Expr[
        (
            :(local $(coefficient_locals[index]) = coefficients[$index])
            for index in eachindex(coefficient_locals)
        )...,
        (
            :(local $(variable_locals[index]) = variables[$index])
            for index in eachindex(variable_locals)
        )...,
    ]
    statements = Expr[_compile_backsolve(backsolve, compile_state) for backsolve in backsolves]
    body = Expr(:block, setup..., :(@inbounds begin $(statements...) end), :(nothing))
    run! = generated_function(@__MODULE__, :((coefficients, variables) -> $body))
    return CompiledAXTBacksolvePass(
        run!,
        requested_numbers,
        required_numbers,
        Int32[backsolve.variable_number for backsolve in backsolves],
        length(backsolves),
    )
end

function evaluate_axt_backsolves!(
    pass::CompiledAXTBacksolvePass,
    state::AXTNativeState,
    variables;
    coefficients=state.coefficients,
)
    length(variables) == length(state.variable_layouts) || error(
        "AXT backsolve variable vector has the wrong family count",
    )
    for number in pass.required_variable_numbers
        length(variables[number]) == state.variable_layouts[number].component_count || error(
            "AXT backsolve variable $(state.variable_layouts[number].name) has the wrong component count",
        )
    end
    Base.invokelatest(pass.run!, coefficients, variables)
    return variables
end

function _compile_emission(emission, environment, state, row_expression, column_offset)
    nested = copy(environment)
    bindings = Pair{AXTLoop,_AXTIndexBinding}[]
    for loop in emission.loops
        binding = _AXTIndexBinding(gensym(Symbol("i", loop.index_number)), loop.set_number)
        nested[loop.index_number] = binding
        push!(bindings, loop => binding)
    end
    coefficient = _compile_expression(emission.coefficient, nested, state)
    layout = state.variable_layouts[emission.variable.number]
    component = _linear_component(
        emission.variable.arguments,
        layout,
        nested,
        state.sets,
        state.positions,
    )
    column = :($column_offset + $component - 1)
    value = gensym(:value)
    output_column = gensym(:output_column)
    statement = quote
        # (change 7) look whether the column is wanted before computing the value
        local $output_column = column_mapping[$column]
        if $output_column > 0
            local $value = $coefficient
            _emit_native!(
                emitter,
                row_indices,
                column_indices,
                output_values,
                $row_expression,
                $output_column,
                Tv($value),
            )
        end
    end
    for (loop, binding) in reverse(bindings)
        count = length(state.sets[loop.set_number])
        statement = :(for $(binding.expression) in 1:$count
            $statement
        end)
    end
    return statement
end

function _compile_submatrix_block(block, state, row_offset, column_offset, expected_rows)
    environment = Dict{Int32,_AXTIndexBinding}()
    bindings = Pair{AXTLoop,_AXTIndexBinding}[]
    for loop in block.row_loops
        binding = _AXTIndexBinding(gensym(Symbol("i", loop.index_number)), loop.set_number)
        environment[loop.index_number] = binding
        push!(bindings, loop => binding)
    end
    row_component = gensym(:row_component)
    row_expression = :($row_offset + $row_component - 1)
    emissions = Expr[
        _compile_emission(emission, environment, state, row_expression, column_offset)
        for emission in block.emissions
    ]
    row_body = quote
        $row_component += 1
        $(emissions...)
    end
    for (loop, binding) in reverse(bindings)
        count = length(state.sets[loop.set_number])
        row_body = :(for $(binding.expression) in 1:$count
            $row_body
        end)
    end
    block_body = quote
        local $row_component = 0
        $row_body
        $row_component == $expected_rows || error(
            "AXT block $(block.recipe_name) emitted ",
            $row_component,
            " rows; expected ",
            $expected_rows,
        )
    end
    # (change 7) a block whose variable has no wanted column writes nothing: skip it
    selected = haskey(state, :variable_selected) ?
        get(state.variable_selected, block.variable_number, nothing) : nothing
    selected === nothing && return block_body
    return :(if $selected
        $block_body
    end)
end

function _retained_layout_numbers(state::AXTNativeState, sti)
    substituted_variables = Set(substitution.variable for substitution in sti.substitutions)
    substituted_equations = Set(substitution.equation for substitution in sti.substitutions)
    omitted_variables = Set(sti.omitted)
    retained_equations = Int32[
        number for (number, layout) in pairs(state.equation_layouts)
        if !(lowercase(layout.name) in substituted_equations)
    ]
    retained_variables = Int32[
        number for (number, layout) in pairs(state.variable_layouts)
        if !(lowercase(layout.name) in substituted_variables) &&
            !(lowercase(layout.name) in omitted_variables)
    ]
    return retained_equations, retained_variables
end

function _layout_offsets(layouts, retained_numbers)
    offsets = zeros(Int64, length(layouts))
    next_offset = Int64(1)
    for number in retained_numbers
        count = layouts[number].component_count
        count > 0 || error("Unresolved AXT layout $(layouts[number].name)")
        offsets[number] = next_offset
        next_offset += count
    end
    return offsets, next_offset - 1
end

function _submatrix_symbolic_count(block, state)
    rows = prod(
        Int64(length(state.sets[loop.set_number])) for loop in block.row_loops;
        init=Int64(1),
    )
    entries_per_row = sum(
        prod(
            Int64(length(state.sets[loop.set_number])) for loop in emission.loops;
            init=Int64(1),
        ) for emission in block.emissions;
        init=Int64(0),
    )
    return rows * entries_per_row
end

function _balanced_contiguous_ranges(weights, partition_count)
    isempty(weights) && return UnitRange{Int}[]
    partition_count = clamp(partition_count, 1, length(weights))
    total = sum(weights)
    ranges = UnitRange{Int}[]
    first_index = 1
    cumulative = Int64(0)
    for partition in 1:(partition_count - 1)
        target = total * partition / partition_count
        last_index = first_index
        while last_index < length(weights) - (partition_count - partition)
            cumulative + weights[last_index] >= target && break
            cumulative += weights[last_index]
            last_index += 1
        end
        push!(ranges, first_index:last_index)
        cumulative += weights[last_index]
        first_index = last_index + 1
    end
    push!(ranges, first_index:length(weights))
    return ranges
end

function compile_axt_submatrix_pass(state::AXTNativeState, sti)
    retained_equations, retained_variables = _retained_layout_numbers(state, sti)
    equation_offsets, row_count = _layout_offsets(state.equation_layouts, retained_equations)
    variable_offsets, column_count = _layout_offsets(state.variable_layouts, retained_variables)
    parsed = AC.parse_all_submatrices(state.axt)
    coefficient_locals = [
        gensym(Symbol("c", index)) for index in eachindex(state.coefficient_layouts)
    ]
    compile_state = (
        sets=state.sets,
        positions=state.set_positions,
        coefficient_layouts=state.coefficient_layouts,
        variable_layouts=state.variable_layouts,
        coefficient_locals=coefficient_locals,
        variable_locals=nothing,
        # (change 7) one flag per variable: is any of its columns wanted in the selection of the run
        variable_selected=Dict{Int32,Symbol}(
            Int32(block.variable_number) => gensym(Symbol("selected", block.variable_number))
            for block in parsed
        ),
    )
    setup = Expr[
        :(local $(coefficient_locals[index]) = coefficients[$index])
        for index in eachindex(coefficient_locals)
    ]
    blocks = Expr[]
    symbolic_counts = Int64[]
    for block in parsed
        row_offset = equation_offsets[block.equation_number]
        column_offset = variable_offsets[block.variable_number]
        row_offset > 0 || error("AXT block $(block.recipe_name) targets a removed equation")
        column_offset > 0 || error("AXT block $(block.recipe_name) targets a removed variable")
        expected_rows = state.equation_layouts[block.equation_number].component_count
        push!(blocks, _compile_submatrix_block(
            block,
            compile_state,
            row_offset,
            column_offset,
            expected_rows,
        ))
        push!(symbolic_counts, _submatrix_symbolic_count(block, state))
    end
    # (change 7) more partitions than threads balance the threads when many blocks are skipped
    partitions_per_thread = parse(Int, get(ENV, "GTAP_NATIVE_SUBMATRIX_PARTITIONS_PER_THREAD", "1"))
    partitions_per_thread >= 1 || error("GTAP_NATIVE_SUBMATRIX_PARTITIONS_PER_THREAD must be positive")
    ranges = _balanced_contiguous_ranges(symbolic_counts, Threads.nthreads() * partitions_per_thread)
    partition_runs = Function[]
    partition_symbolic_counts = Int64[]
    for range in ranges
        selection_setup = Expr[
            :(local $(compile_state.variable_selected[number]) = _columns_selected(
                column_mapping,
                $(variable_offsets[number]),
                $(state.variable_layouts[number].component_count),
            ))
            for number in unique(Int32(block.variable_number) for block in @view(parsed[range]))
        ]
        body = quote
            $(setup...)
            $(selection_setup...)
            local Tv = eltype(output_values)
            @inbounds begin
                $(blocks[range]...)
            end
            nothing
        end
        push!(partition_runs, generated_function(
            @__MODULE__,
            :((coefficients, column_mapping, row_indices, column_indices, output_values, emitter) -> $body),
        ))
        push!(partition_symbolic_counts, sum(@view symbolic_counts[range]))
    end
    runner = function (
        coefficients,
        column_mapping,
        row_indices,
        column_indices,
        output_values,
        emitter,
    )
        for partition_run in partition_runs
            Base.invokelatest(
                partition_run,
                coefficients,
                column_mapping,
                row_indices,
                column_indices,
                output_values,
                emitter,
            )
        end
        return nothing
    end
    return CompiledAXTSubmatrixPass(
        runner,
        partition_runs,
        partition_symbolic_counts,
        row_count,
        column_count,
        retained_equations,
        retained_variables,
        equation_offsets,
        variable_offsets,
        length(parsed),
    )
end

function evaluate_axt_submatrices(
    pass::CompiledAXTSubmatrixPass,
    state::AXTNativeState;
    output_value_type::Type{Tv}=Float64,
    expected_nnz::Integer=0,
) where {Tv<:AbstractFloat}
    row_indices = Int32[]
    column_indices = Int32[]
    values = Tv[]
    if expected_nnz > 0
        sizehint!(row_indices, expected_nnz)
        sizehint!(column_indices, expected_nnz)
        sizehint!(values, expected_nnz)
    end
    Base.invokelatest(
        pass.run!,
        state.coefficients,
        Int32.(1:pass.column_count),
        row_indices,
        column_indices,
        values,
        NativeTripletEmitter(),
    )
    matrix = sparse(
        row_indices,
        column_indices,
        values,
        pass.row_count,
        pass.column_count,
        +,
    )
    dropzeros!(matrix)
    return matrix
end

function _allocate_coefficients(axt, layouts, tab_context)
    coefficients = Vector{Vector{Float64}}(undef, length(layouts))
    source_numbers = Int32[]
    scalar_numbers = Int32[]
    for (number, layout) in pairs(layouts)
        source = get(tab_context.values, lowercase(layout.name), nothing)
        if source isa TC.TabArray
            length(source.values) == layout.component_count || error(
                "TAB coefficient $(layout.name) has $(length(source.values)) values; " *
                "AXT expects $(layout.component_count)",
            )
            coefficients[number] = source.values
            push!(source_numbers, Int32(number))
        elseif source isa Real
            layout.component_count == 1 || error("Scalar TAB coefficient $(layout.name) is not scalar in AXT")
            coefficients[number] = Float64[source]
            push!(source_numbers, Int32(number))
            push!(scalar_numbers, Int32(number))
        else
            coefficients[number] = zeros(Float64, layout.component_count)
        end
    end
    return coefficients, source_numbers, scalar_numbers
end

"The names of the coefficients and variables an expression of the model file refers to, lower case."
function _tab_names!(found::Set{String}, expression)
    if expression isa TC.TabIdentifier
        push!(found, lowercase(expression.name))
    elseif expression isa TC.TabCall
        push!(found, lowercase(expression.name))
        foreach(argument -> _tab_names!(found, argument), expression.arguments)
    elseif expression isa TC.TabUnary
        _tab_names!(found, expression.operand)
    elseif expression isa TC.TabBinary
        _tab_names!(found, expression.left)
        _tab_names!(found, expression.right)
    elseif expression isa TC.TabSum
        _tab_names!(found, expression.body)
    elseif expression isa TC.TabIf
        _tab_names!(found, expression.condition)
        _tab_names!(found, expression.when_true)
        _tab_names!(found, expression.when_false)
    end
    return found
end

"""
(11 December 2026) The formulas of the model file are evaluated up to its last equation (`through`).  A coefficient
that an equation uses and that gets its values only from a formula after that point would stay at zero; TABLO
merely warns about such an order.  Refused here, with the coefficient named.
"""
function _check_tab_formula_order(program, through)
    used = Set{String}()
    foreach(equation -> _tab_names!(used, equation.expression), program.equations)
    assigned = Set{String}(lowercase(read.name) for read in program.reads)
    for formula in program.formulas
        formula.source_index <= through && push!(assigned, lowercase(formula.target.name))
    end
    for formula in program.formulas
        formula.source_index > through || continue
        target = lowercase(formula.target.name)
        target in used && !(target in assigned) && error("the coefficient $target of gtapv7.tab gets its values ",
            "only from a formula after the last equation of the model, and an equation uses it.  The solver ",
            "evaluates the formulas up to the last equation: put the formula before the equations that use ",
            "$target and compile the model again (model\\README.md, what a changed model may contain).")
    end
    return nothing
end

function prepare_axt_native_state(
    axt_path,
    tab_path,
    sets_path,
    basedata_path,
    parameter_path,
    ;
    timings=nothing,
)
    started = time_ns()
    axt = AR.read_axt(axt_path)
    axt_done = time_ns()
    sets = gtap_runtime_sets(axt, sets_path, parameter_path)
    sets_done = time_ns()
    set_positions = [
        Dict{String,Int64}(element => index for (index, element) in pairs(elements))
        for elements in sets
    ]
    tab_program, inputs = _load_tab_context(tab_path, basedata_path, parameter_path, sets)
    tab_inputs_done = time_ns()
    named_sets = Dict(
        lowercase(name) => elements for (name, elements) in zip(axt.set_names, sets)
        if !isempty(elements)
    )
    tab_context = TC.initialize_tab_context(tab_program, named_sets; inputs=inputs)
    tab_context_done = time_ns()
    through = maximum(equation.source_index for equation in tab_program.equations)
    _check_tab_formula_order(tab_program, through)
    source_formula_pass = try
        FC.compile_tab_formula_pass(
            tab_context;
            through_source_index=through,
        )
    catch problem
        # (11 December 2026) the formulas of the reports at the end of the standard model (welfare summary,
        # volumes, data checks) cannot be evaluated here; they come into the pass when an equation is put after
        # them
        occursin("Unknown compiled TAB array", sprint(showerror, problem)) || rethrow()
        error(sprint(showerror, problem), ".  The solver evaluates the formulas of gtapv7.tab up to the last ",
            "equation of the model, and cannot evaluate those of the reports that follow the comment \"END OF ",
            "GTAP model equations\" in the standard model.  Put new statements before that comment and compile ",
            "the model again (model\\README.md, what a changed model may contain).")
    end
    source_compile_done = time_ns()
    coefficient_layouts = _resolve_layouts(axt.coefficients, sets)
    variable_layouts = _resolve_layouts(axt.variables, sets)
    equation_layouts = _resolve_layouts(axt.equations, sets)
    coefficients, source_numbers, scalar_numbers = _allocate_coefficients(
        axt,
        coefficient_layouts,
        tab_context,
    )
    layouts_done = time_ns()
    generated_formula_pass = compile_generated_formula_pass(axt, sets)
    generated_compile_done = time_ns()
    state = AXTNativeState(
        axt,
        sets,
        set_positions,
        coefficient_layouts,
        variable_layouts,
        equation_layouts,
        tab_context,
        source_formula_pass,
        generated_formula_pass,
        coefficients,
        source_numbers,
        scalar_numbers,
    )
    refresh_axt_coefficients!(state)
    refresh_done = time_ns()
    if timings !== nothing
        timings[:read_axt] = (axt_done - started) / 1e9
        timings[:runtime_sets] = (sets_done - axt_done) / 1e9
        timings[:load_tab_inputs] = (tab_inputs_done - sets_done) / 1e9
        timings[:initialize_tab_context] = (tab_context_done - tab_inputs_done) / 1e9
        timings[:compile_source_formulas] = (source_compile_done - tab_context_done) / 1e9
        timings[:resolve_layouts] = (layouts_done - source_compile_done) / 1e9
        timings[:compile_generated_formulas] =
            (generated_compile_done - layouts_done) / 1e9
        timings[:initial_coefficient_refresh] =
            (refresh_done - generated_compile_done) / 1e9
    end
    return state
end

# (change 9c) Formulas whose result is zero in every element because a factor is zero in every element (ESUBC and
# ESUBT in the GTAP 12b parameter file) are left out.  `_surely_zero!`: is the expression zero whenever the
# coefficients for which `known_zero` holds are zero throughout?  A product with such a factor, a quotient with
# such a numerator, a sum or difference of such terms.  The coefficients relied on are added to `support`.
_surely_zero!(support, expression::AXTExpr, known_zero) = false
_surely_zero!(support, expression::AXTNumber, known_zero) = iszero(expression.value)

function _surely_zero!(support, expression::AXTCoefficientRef, known_zero)
    known_zero(expression.number) || return false
    push!(support, expression.number)
    return true
end

_surely_zero!(support, expression::AXTUnary, known_zero) =
    _surely_zero!(support, expression.operand, known_zero)
_surely_zero!(support, expression::AXTSum, known_zero) =
    _surely_zero!(support, expression.body, known_zero)
_surely_zero!(support, expression::AXTConditional, known_zero) =
    _surely_zero!(support, expression.body, known_zero)

function _surely_zero!(support, expression::AXTBinary, known_zero)
    if expression.operator == :*
        for side in (expression.left, expression.right)
            trial = Set{Int32}()
            if _surely_zero!(trial, side, known_zero)
                union!(support, trial)
                return true
            end
        end
        return false
    elseif expression.operator == :/
        return _surely_zero!(support, expression.left, known_zero)
    elseif expression.operator == :+ || expression.operator == :-
        trial = Set{Int32}()
        (_surely_zero!(trial, expression.left, known_zero) &&
            _surely_zero!(trial, expression.right, known_zero)) || return false
        union!(support, trial)
        return true
    end
    return false
end

mutable struct _ZeroFormulaRecord
    skip::Vector{Bool}        # per formula: can be left out while the support is zero throughout
    none::Vector{Bool}        # all false
    support::Vector{Int32}    # coefficients whose being zero throughout makes those formulas zero
    targets::Vector{Int32}    # coefficients those formulas write
    analysed::Bool
    armed::Bool               # the targets hold the zeros of a full evaluation made while the support was zero
end

const _ZERO_FORMULA_RECORDS = WeakKeyDict{Any,_ZeroFormulaRecord}()
const _ZERO_FORMULA_LOCK = ReentrantLock()

function _zero_formula_record(state::AXTNativeState)
    return lock(_ZERO_FORMULA_LOCK) do
        get!(_ZERO_FORMULA_RECORDS, state) do
            count = state.generated_formula_pass.formula_count
            _ZeroFormulaRecord(fill(false, count), fill(false, count), Int32[], Int32[], false, false)
        end
    end
end

# After a full evaluation: which formulas can be left out.  A target qualifies if every generated formula that
# writes it is surely zero, it is not a coefficient of the model file, and it is zero in every element now.
function _analyse_zero_formulas!(record::_ZeroFormulaRecord, state::AXTNativeState)
    record.analysed = true
    formulas = AC.parse_generated_formulas(state.axt)
    length(formulas) == length(record.skip) || return record
    coefficients = state.coefficients
    written = Set{Int32}(formula.target.number for formula in formulas)
    sources = Set{Int32}(state.source_coefficient_numbers)
    zero_now = Dict{Int32,Bool}()
    all_zero(number) = get!(() -> all(iszero, coefficients[number]), zero_now, number)
    zero_targets = Set{Int32}()
    known_zero(number) = number in zero_targets || (!(number in written) && all_zero(number))
    by_target = Dict{Int32,Vector{Int}}()
    for (position, formula) in pairs(formulas)
        push!(get!(() -> Int[], by_target, formula.target.number), position)
    end
    support = Set{Int32}()
    changed = true
    while changed
        changed = false
        for (target, positions) in by_target
            (target in zero_targets || target in sources) && continue
            trial = Set{Int32}()
            all(
                position -> _surely_zero!(trial, formulas[position].expression, known_zero),
                positions,
            ) || continue
            all_zero(target) || continue
            push!(zero_targets, target)
            union!(support, trial)
            changed = true
        end
    end
    setdiff!(support, zero_targets)
    for (position, formula) in pairs(formulas)
        record.skip[position] = formula.target.number in zero_targets
    end
    record.support = sort!(collect(support))
    record.targets = sort!(collect(zero_targets))
    return record
end

function _evaluate_generated_formulas_skipping_zeros!(state::AXTNativeState)
    pass = state.generated_formula_pass
    coefficients = state.coefficients
    ZERO_FORMULAS[] || return evaluate_generated_formulas!(pass, coefficients)
    record = _zero_formula_record(state)
    throughout_zero(numbers) = all(number -> all(iszero, coefficients[number]), numbers)
    support_zero = record.analysed && !isempty(record.targets) && throughout_zero(record.support)
    if record.armed && support_zero
        return evaluate_generated_formulas!(pass, coefficients, record.skip)
    end
    evaluate_generated_formulas!(pass, coefficients, record.none)
    if !record.analysed
        _analyse_zero_formulas!(record, state)
        support_zero = !isempty(record.targets)
    end
    record.armed = support_zero && throughout_zero(record.targets)
    return coefficients
end

function refresh_axt_coefficients!(state::AXTNativeState; timings=nothing)
    started = time_ns()
    FC.evaluate_compiled_tab_formulas!(state.source_formula_pass, state.tab_context)
    source_done = time_ns()
    for number in state.scalar_source_coefficient_numbers
        name = lowercase(state.coefficient_layouts[number].name)
        state.coefficients[number][1] = state.tab_context.values[name]
    end
    scalars_done = time_ns()
    _evaluate_generated_formulas_skipping_zeros!(state)
    generated_done = time_ns()
    if timings !== nothing
        timings[:source_formulas] = (source_done - started) / 1e9
        timings[:scalar_sources] = (scalars_done - source_done) / 1e9
        timings[:generated_formulas] = (generated_done - scalars_done) / 1e9
    end
    return state
end

export AXTNativeState, AXTResolvedLayout, CompiledAXTBacksolvePass
export CompiledAXTFormulaPass, CompiledAXTSubmatrixPass
export NativePatternEmitter, NativeTripletEmitter, NativeValueEmitter
export compile_axt_backsolve_pass, compile_axt_submatrix_pass, compile_generated_formula_pass
export evaluate_axt_backsolves!, evaluate_axt_submatrices, evaluate_generated_formulas!
export gtap_runtime_sets
export prepare_axt_native_state, refresh_axt_coefficients!

end
