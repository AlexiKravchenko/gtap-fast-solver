module GTAPAXTCompiler

using ..GTAPAXTReader

const AR = GTAPAXTReader

abstract type AXTExpr end
abstract type AXTIndexExpr end

struct AXTNumber <: AXTExpr
    value::Float64
end

struct AXTCoefficientRef <: AXTExpr
    number::Int32
    arguments::Vector{AXTIndexExpr}
end

struct AXTVariableRef <: AXTExpr
    number::Int32
    arguments::Vector{AXTIndexExpr}
end

struct AXTUnary <: AXTExpr
    operator::Symbol
    operand::AXTExpr
end

struct AXTBinary <: AXTExpr
    operator::Symbol
    left::AXTExpr
    right::AXTExpr
end

struct AXTSum <: AXTExpr
    index_number::Int32
    set_number::Int32
    body::AXTExpr
end

struct AXTConditional <: AXTExpr
    condition::AXTExpr
    body::AXTExpr
end

struct AXTFunction <: AXTExpr
    name::Symbol
    argument::AXTExpr
end

struct AXTIndexValue <: AXTExpr
    index::AXTIndexExpr
end

struct AXTBoundIndex <: AXTIndexExpr
    number::Int32
end

struct AXTElementIndex <: AXTIndexExpr
    element_number::Int32
    set_number::Int32
end

struct AXTProjectedIndex <: AXTIndexExpr
    source::AXTIndexExpr
    target_set_number::Int32
end

struct AXTLoop
    index_number::Int32
    set_number::Int32
end

struct AXTFormula
    recipe_name::String
    loops::Vector{AXTLoop}
    target::AXTCoefficientRef
    expression::AXTExpr
end

struct AXTEmission
    loops::Vector{AXTLoop}
    coefficient::AXTExpr
    variable::AXTVariableRef
end

struct AXTSubmatrix
    recipe_name::String
    equation_number::Int32
    variable_number::Int32
    row_loops::Vector{AXTLoop}
    emissions::Vector{AXTEmission}
end

struct AXTBacksolve
    recipe_name::String
    equation_number::Int32
    variable_number::Int32
    loops::Vector{AXTLoop}
    target::AXTVariableRef
    expression::AXTExpr
end

mutable struct AXTTokenParser
    program::AXTProgram
    recipe::AXTRecipe
    next::Int64
end

_done(parser) = parser.next > length(parser.recipe.tokens)
_peek(parser) = _done(parser) ? "" : parser.recipe.tokens[parser.next]

function _take!(parser)
    _done(parser) && error("Unexpected end of AXT recipe $(parser.recipe.name)")
    token = parser.recipe.tokens[parser.next]
    parser.next += 1
    return token
end

function _expect!(parser, expected)
    actual = _take!(parser)
    actual == expected || error(
        "Expected $expected in AXT recipe $(parser.recipe.name), got $actual at token " *
        "$(parser.next - 1)",
    )
    return nothing
end

function _numbered_token(token, prefix)
    startswith(token, prefix) || return nothing
    suffix = token[(ncodeunits(prefix) + 1):end]
    isempty(suffix) && return nothing
    all(isdigit, suffix) || return nothing
    return parse(Int32, suffix)
end

function _parse_loop!(parser, opener)
    _expect!(parser, opener)
    index_number = _numbered_token(_take!(parser), "I")
    index_number === nothing && error("Invalid AXT loop index in $(parser.recipe.name)")
    set_number = _numbered_token(_take!(parser), "S")
    set_number === nothing && error("Invalid AXT loop set in $(parser.recipe.name)")
    1 <= set_number <= length(parser.program.set_names) || error(
        "AXT loop set $set_number is outside the program metadata",
    )
    return AXTLoop(index_number, set_number)
end

function _parse_index!(parser)
    token = _take!(parser)
    if token == "p"
        source = _parse_index!(parser)
        target = _numbered_token(_take!(parser), "S")
        target === nothing && error("Invalid projected AXT index in $(parser.recipe.name)")
        return AXTProjectedIndex(source, target)
    end
    bound = _numbered_token(token, "I")
    bound === nothing || return AXTBoundIndex(bound)
    element = _numbered_token(token, "E")
    if element !== nothing
        set_number = _numbered_token(_take!(parser), "S")
        set_number === nothing && error("Invalid AXT element index in $(parser.recipe.name)")
        return AXTElementIndex(element, set_number)
    end
    error("Invalid AXT index token $token in $(parser.recipe.name)")
end

function _parse_real!(parser, first_token)
    raw = first_token[2:end]
    while startswith(_peek(parser), "*")
        raw *= _take!(parser)[2:end]
    end
    normalized = replace(raw, 'd' => 'e', 'D' => 'E')
    return AXTNumber(parse(Float64, normalized))
end

const _BINARY_OPERATORS = Dict(
    "OAND" => (:and, 1),
    "OEQ" => (:eq, 2),
    "ONE" => (:ne, 2),
    "OGT" => (:gt, 2),
    "OGE" => (:ge, 2),
    "OLT" => (:lt, 2),
    "OR+" => (:+, 3),
    "OR-" => (:-, 3),
    "O*" => (:*, 4),
    "O/" => (:/, 4),
)

function _parse_reference!(parser, token)
    coefficient_number = _numbered_token(token, "C")
    if coefficient_number !== nothing
        1 <= coefficient_number <= length(parser.program.coefficients) || error(
            "Coefficient $token is outside the AXT metadata in $(parser.recipe.name)",
        )
        argument_count = length(parser.program.coefficients[coefficient_number].set_numbers)
        return AXTCoefficientRef(
            coefficient_number,
            AXTIndexExpr[_parse_index!(parser) for _ in 1:argument_count],
        )
    end
    variable_number = _numbered_token(token, "V")
    if variable_number !== nothing
        1 <= variable_number <= length(parser.program.variables) || error(
            "Variable $token is outside the AXT metadata in $(parser.recipe.name)",
        )
        argument_count = length(parser.program.variables[variable_number].set_numbers)
        return AXTVariableRef(
            variable_number,
            AXTIndexExpr[_parse_index!(parser) for _ in 1:argument_count],
        )
    end
    return nothing
end

function _parse_primary!(parser, stop_tokens)
    token = _take!(parser)
    if startswith(token, "R")
        return _parse_real!(parser, token)
    elseif token == "ORN"
        return AXTUnary(:-, _parse_primary!(parser, stop_tokens))
    elseif token == "O("
        expression = _parse_expression!(parser, Set(["O)"]))
        _expect!(parser, "O)")
        return expression
    elseif token == "XRSU"
        parser.next -= 1
        loop = _parse_loop!(parser, "XRSU")
        body = _parse_expression!(parser, Set(["XESU"]))
        _expect!(parser, "XESU")
        return AXTSum(loop.index_number, loop.set_number, body)
    elseif token == "OBCE"
        _expect!(parser, "XBCO")
        condition = _parse_expression!(parser, Set(["XECO"]))
        _expect!(parser, "XECO")
        body = _parse_expression!(parser, Set(["OECE"]))
        _expect!(parser, "OECE")
        return AXTConditional(condition, body)
    elseif startswith(token, "f")
        function_name = token[2:end]
        while startswith(_peek(parser), "*")
            function_name *= _take!(parser)[2:end]
        end
        _expect!(parser, "O(")
        _expect!(parser, "XBFA")
        argument = _parse_expression!(parser, Set(["XEFA"]))
        _expect!(parser, "XEFA")
        _expect!(parser, "O)")
        uppercase(function_name) == "LOGE" || error(
            "Unsupported AXT function $function_name in $(parser.recipe.name)",
        )
        return AXTFunction(:loge, argument)
    end
    if token == "p" || _numbered_token(token, "I") !== nothing ||
        _numbered_token(token, "E") !== nothing
        parser.next -= 1
        return AXTIndexValue(_parse_index!(parser))
    end
    reference = _parse_reference!(parser, token)
    reference === nothing || return reference
    token in stop_tokens && error(
        "Missing AXT expression before $token in $(parser.recipe.name)",
    )
    error("Unsupported AXT expression token $token in $(parser.recipe.name)")
end

function _parse_expression!(parser, stop_tokens::Set{String}, minimum_precedence::Int=1)
    left = _parse_primary!(parser, stop_tokens)
    while !_done(parser)
        token = _peek(parser)
        token in stop_tokens && break
        operator = get(_BINARY_OPERATORS, token, nothing)
        operator === nothing && break
        symbol, precedence = operator
        precedence < minimum_precedence && break
        _take!(parser)
        right = _parse_expression!(parser, stop_tokens, precedence + 1)
        left = AXTBinary(symbol, left, right)
    end
    return left
end

function parse_axt_formula(program::AXTProgram, recipe::AXTRecipe)
    parser = AXTTokenParser(program, recipe, 1)
    _expect!(parser, "OBFM")
    loops = AXTLoop[]
    while _peek(parser) == "OALL"
        push!(loops, _parse_loop!(parser, "OALL"))
    end
    target_token = _take!(parser)
    target = _parse_reference!(parser, target_token)
    target isa AXTCoefficientRef || error("AXT formula $(recipe.name) has no coefficient target")
    _expect!(parser, "O:=")
    expression = _parse_expression!(parser, Set(["XEAL", "OEFM"]))
    for _ in loops
        _expect!(parser, "XEAL")
    end
    _expect!(parser, "OEFM")
    _done(parser) || error("Unused tokens in AXT formula $(recipe.name)")
    return AXTFormula(recipe.name, loops, target, expression)
end

function _scale_emissions(emissions, scale::AXTExpr)
    return AXTEmission[
        AXTEmission(
            emission.loops,
            AXTBinary(:*, scale, emission.coefficient),
            emission.variable,
        )
        for emission in emissions
    ]
end

_negate_emissions(emissions) = _scale_emissions(emissions, AXTNumber(-1.0))

function _parenthesized_variable_expression(parser)
    _peek(parser) == "O(" || return false
    depth = 0
    cursor = parser.next
    while cursor <= length(parser.recipe.tokens)
        token = parser.recipe.tokens[cursor]
        token == "O(" && (depth += 1)
        token == "O)" && (depth -= 1)
        if depth > 0 && (
            _numbered_token(token, "V") !== nothing ||
            token in ("OVN", "OV+", "OV-", "XVSU")
        )
            return true
        end
        depth == 0 && return false
        cursor += 1
    end
    error("Unclosed AXT parenthesis in $(parser.recipe.name)")
end

function _parse_variable_primary!(parser, inherited_loops)
    token = _peek(parser)
    if token == "OVN"
        _take!(parser)
        return _negate_emissions(_parse_variable_primary!(parser, inherited_loops))
    elseif token == "XVSU"
        loop = _parse_loop!(parser, "XVSU")
        nested_loops = copy(inherited_loops)
        push!(nested_loops, loop)
        output = _parse_variable_expression!(parser, nested_loops, Set(["XESU"]))
        _expect!(parser, "XESU")
        return output
    elseif token == "O(" && _parenthesized_variable_expression(parser)
        _take!(parser)
        output = _parse_variable_expression!(parser, inherited_loops, Set(["O)"]))
        _expect!(parser, "O)")
        return output
    elseif _numbered_token(token, "V") !== nothing
        variable = _parse_reference!(parser, _take!(parser))
        variable isa AXTVariableRef || error("Invalid AXT variable in $(parser.recipe.name)")
        return AXTEmission[
            AXTEmission(copy(inherited_loops), AXTNumber(1.0), variable),
        ]
    end

    coefficient = _parse_expression!(parser, Set(["OSM"]))
    _expect!(parser, "OSM")
    variable_part = _parse_variable_primary!(parser, inherited_loops)
    return _scale_emissions(variable_part, coefficient)
end

function _parse_variable_expression!(parser, inherited_loops, stop_tokens::Set{String})
    output = _parse_variable_primary!(parser, inherited_loops)
    while !_done(parser) && !(_peek(parser) in stop_tokens)
        operator = _take!(parser)
        operator in ("OV+", "OV-") || error(
            "Expected an AXT variable operator in $(parser.recipe.name), got $operator",
        )
        right = _parse_variable_primary!(parser, inherited_loops)
        operator == "OV-" && (right = _negate_emissions(right))
        append!(output, right)
    end
    return output
end

function _recipe_pair(name, prefix)
    matched = match(Regex("^" * prefix * raw"(\d+)V(\d+)$"), name)
    matched === nothing && error("Invalid AXT recipe name $name")
    return parse(Int32, matched.captures[1]), parse(Int32, matched.captures[2])
end

function parse_axt_submatrix(program::AXTProgram, recipe::AXTRecipe)
    equation_number, variable_number = _recipe_pair(recipe.name, "SME")
    parser = AXTTokenParser(program, recipe, 1)
    _expect!(parser, "OBEQ")
    row_loops = AXTLoop[]
    while _peek(parser) == "OALL"
        push!(row_loops, _parse_loop!(parser, "OALL"))
    end
    row_stop = isempty(row_loops) ? "OEEQ" : "XEAL"
    emissions = _parse_variable_expression!(parser, AXTLoop[], Set([row_stop]))
    for _ in row_loops
        _expect!(parser, "XEAL")
    end
    _expect!(parser, "OEEQ")
    _done(parser) || error("Unused tokens in AXT submatrix $(recipe.name)")
    all(emission -> emission.variable.number == variable_number, emissions) || error(
        "AXT submatrix $(recipe.name) references another variable family",
    )
    return AXTSubmatrix(
        recipe.name,
        equation_number,
        variable_number,
        row_loops,
        emissions,
    )
end

function parse_axt_backsolve(program::AXTProgram, recipe::AXTRecipe)
    equation_number, variable_number = _recipe_pair(recipe.name, "BSE")
    parser = AXTTokenParser(program, recipe, 1)
    _expect!(parser, "OBEQ")
    loops = AXTLoop[]
    while _peek(parser) == "OALL"
        push!(loops, _parse_loop!(parser, "OALL"))
    end
    target_token = _take!(parser)
    target = _parse_reference!(parser, target_token)
    target isa AXTVariableRef || error("AXT backsolve $(recipe.name) has no variable target")
    target.number == variable_number || error("AXT backsolve target mismatch in $(recipe.name)")
    _expect!(parser, "O:=")
    expression = _parse_expression!(parser, Set(["XEAL", "OEEQ"]))
    for _ in loops
        _expect!(parser, "XEAL")
    end
    _expect!(parser, "OEEQ")
    _done(parser) || error("Unused tokens in AXT backsolve $(recipe.name)")
    return AXTBacksolve(
        recipe.name,
        equation_number,
        variable_number,
        loops,
        target,
        expression,
    )
end

function parse_generated_formulas(program::AXTProgram; first_formula::Integer=310)
    1 <= first_formula <= length(program.formulas) + 1 || throw(BoundsError(program.formulas, first_formula))
    return AXTFormula[
        parse_axt_formula(program, recipe)
        for recipe in @view program.formulas[first_formula:end]
    ]
end

parse_all_submatrices(program::AXTProgram) =
    AXTSubmatrix[parse_axt_submatrix(program, recipe) for recipe in program.submatrices]

parse_all_backsolves(program::AXTProgram) =
    AXTBacksolve[parse_axt_backsolve(program, recipe) for recipe in program.backsolves]

export AXTBacksolve, AXTBinary, AXTBoundIndex, AXTCoefficientRef, AXTConditional
export AXTElementIndex, AXTEmission, AXTExpr, AXTFormula, AXTFunction, AXTIndexExpr
export AXTIndexValue, AXTLoop, AXTNumber, AXTProjectedIndex, AXTSubmatrix, AXTSum, AXTUnary
export AXTVariableRef, parse_all_backsolves, parse_all_submatrices
export parse_axt_backsolve, parse_axt_formula, parse_axt_submatrix, parse_generated_formulas

end
