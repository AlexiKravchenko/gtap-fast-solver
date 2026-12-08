module GTAPTabCompiler

abstract type TabExpr end

struct TabNumber <: TabExpr
    value::Float64
end

struct TabString <: TabExpr
    value::String
end

struct TabIdentifier <: TabExpr
    name::String
end

struct TabCall <: TabExpr
    name::String
    arguments::Vector{TabExpr}
end

struct TabUnary <: TabExpr
    operator::Symbol
    operand::TabExpr
end

struct TabBinary <: TabExpr
    operator::Symbol
    left::TabExpr
    right::TabExpr
end

struct TabSum <: TabExpr
    index::String
    set_name::String
    body::TabExpr
end

struct TabIf <: TabExpr
    condition::TabExpr
    when_true::TabExpr
    when_false::TabExpr
end

struct TabQualifier
    index::String
    set_name::String
    condition::Union{Nothing,TabExpr}
end

TabQualifier(index::String, set_name::String) = TabQualifier(index, set_name, nothing)

struct TabDeclaration
    name::String
    qualifiers::Vector{TabQualifier}
    options::Vector{String}
end

struct TabAssignment
    qualifiers::Vector{TabQualifier}
    options::Vector{String}
    target::TabExpr
    expression::TabExpr
    zero_divide_default::Union{Nothing,TabExpr}
    source_index::Int64
end

struct TabEquation
    name::String
    qualifiers::Vector{TabQualifier}
    expression::TabExpr
    source_index::Int64
end

struct TabRead
    name::String
    file_name::String
    header::String
end

struct TabProgram
    coefficients::Vector{TabDeclaration}
    variables::Vector{TabDeclaration}
    formulas::Vector{TabAssignment}
    equations::Vector{TabEquation}
    reads::Vector{TabRead}
end

struct TabToken
    kind::Symbol
    text::String
    position::Int64
end

mutable struct TabExpressionParser
    tokens::Vector{TabToken}
    next::Int64
    source::String
end

struct TabArray
    axes::Vector{String}
    dimensions::Vector{Int64}
    values::Vector{Float64}
    positions::Vector{Dict{String,Int64}}
end

mutable struct TabEvaluationContext
    program::TabProgram
    sets::Dict{String,Vector{String}}
    values::Dict{String,Any}
    bindings::Dict{String,String}
end

struct TabFormulaReport
    evaluated::Int64
    skipped::Vector{NamedTuple}
end

normalize_tab_name(value) = lowercase(String(value))

function strip_tab_comments(source::AbstractString)
    text = replace(String(source), r"(?s)!.*?!" => " ")
    return replace(text, r"(?s)#.*?#" => " ")
end

function _tab_is_identifier_start(character::Char)
    return isletter(character) || character == '_' || character == '$'
end

function _tab_is_identifier_character(character::Char)
    return isletter(character) || isdigit(character) || character in ('_', '@', '$')
end

function tokenize_tab_expression(source::AbstractString)
    text = String(source)
    tokens = TabToken[]
    index = firstindex(text)
    while index <= lastindex(text)
        character = text[index]
        if isspace(character)
            index = nextind(text, index)
            continue
        end
        if _tab_is_identifier_start(character)
            stop = index
            cursor = nextind(text, index)
            while cursor <= lastindex(text) && _tab_is_identifier_character(text[cursor])
                stop = cursor
                cursor = nextind(text, cursor)
            end
            push!(tokens, TabToken(:identifier, text[index:stop], index))
            index = cursor
            continue
        end
        if isdigit(character) || (
            character == '.' &&
            nextind(text, index) <= lastindex(text) &&
            isdigit(text[nextind(text, index)])
        )
            stop = index
            cursor = nextind(text, index)
            seen_exponent = false
            while cursor <= lastindex(text)
                current = text[cursor]
                if isdigit(current) || current == '.'
                    stop = cursor
                    cursor = nextind(text, cursor)
                elseif !seen_exponent && current in ('e', 'E', 'd', 'D')
                    seen_exponent = true
                    stop = cursor
                    cursor = nextind(text, cursor)
                    if cursor <= lastindex(text) && text[cursor] in ('+', '-')
                        stop = cursor
                        cursor = nextind(text, cursor)
                    end
                else
                    break
                end
            end
            push!(tokens, TabToken(:number, text[index:stop], index))
            index = cursor
            continue
        end
        if character == '"'
            cursor = nextind(text, index)
            buffer = IOBuffer()
            closed = false
            while cursor <= lastindex(text)
                current = text[cursor]
                if current == '"'
                    following = nextind(text, cursor)
                    if following <= lastindex(text) && text[following] == '"'
                        write(buffer, '"')
                        cursor = nextind(text, following)
                        continue
                    end
                    closed = true
                    cursor = following
                    break
                end
                write(buffer, current)
                cursor = nextind(text, cursor)
            end
            closed || error("Unterminated TAB string at character $index")
            push!(tokens, TabToken(:string, String(take!(buffer)), index))
            index = cursor
            continue
        end
        if character in ('<', '>', '!')
            following = nextind(text, index)
            if following <= lastindex(text) && (
                text[following] == '=' || (character == '<' && text[following] == '>')
            )
                push!(tokens, TabToken(:punctuation, text[index:following], index))
                index = nextind(text, following)
            else
                push!(tokens, TabToken(:punctuation, string(character), index))
                index = following
            end
            continue
        end
        if character in ('(', ')', '[', ']', '{', '}', ',', '+', '-', '*', '/', '=')
            push!(tokens, TabToken(:punctuation, string(character), index))
            index = nextind(text, index)
            continue
        end
        error("Unsupported TAB expression character '$character' at character $index in $text")
    end
    push!(tokens, TabToken(:end, "", ncodeunits(text) + 1))
    return tokens
end

function _tab_peek(parser::TabExpressionParser)
    return parser.tokens[parser.next]
end

function _tab_take!(parser::TabExpressionParser)
    token = _tab_peek(parser)
    parser.next += 1
    return token
end

function _tab_accept!(parser::TabExpressionParser, text::AbstractString)
    token = _tab_peek(parser)
    lowercase(token.text) == lowercase(String(text)) || return false
    parser.next += 1
    return true
end

function _tab_expect!(parser::TabExpressionParser, text::AbstractString)
    _tab_accept!(parser, text) && return nothing
    token = _tab_peek(parser)
    error("Expected '$text' at character $(token.position), got '$(token.text)' in $(parser.source)")
end

function _tab_expect_identifier!(parser::TabExpressionParser)
    token = _tab_take!(parser)
    token.kind == :identifier || error(
        "Expected an identifier at character $(token.position), got '$(token.text)' in $(parser.source)",
    )
    return normalize_tab_name(token.text)
end

function _tab_binary_operator(token::TabToken)
    value = lowercase(token.text)
    value == "or" && return (:or, 1)
    value == "and" && return (:and, 2)
    value in ("=", "eq") && return (:eq, 3)
    value in ("ne", "<>", "!=") && return (:ne, 3)
    value in ("gt", ">") && return (:gt, 3)
    value in ("ge", ">=") && return (:ge, 3)
    value in ("lt", "<") && return (:lt, 3)
    value in ("le", "<=") && return (:le, 3)
    value == "in" && return (:in, 3)
    value == "+" && return (:+, 4)
    value == "-" && return (:-, 4)
    value == "*" && return (:*, 5)
    value == "/" && return (:/, 5)
    return nothing
end

function _tab_parse_primary!(parser::TabExpressionParser)
    token = _tab_take!(parser)
    if token.kind == :number
        normalized = replace(lowercase(token.text), 'd' => 'e')
        return TabNumber(parse(Float64, normalized))
    elseif token.kind == :string
        return TabString(normalize_tab_name(token.text))
    elseif token.text in ("+", "-")
        return TabUnary(Symbol(token.text), _tab_parse_expression!(parser, 6))
    elseif token.text == "(" || token.text == "["
        closing = token.text == "(" ? ")" : "]"
        expression = _tab_parse_expression!(parser, 1)
        _tab_expect!(parser, closing)
        return expression
    elseif token.kind != :identifier
        error("Unexpected token '$(token.text)' at character $(token.position) in $(parser.source)")
    end

    name = normalize_tab_name(token.text)
    if name == "sum" && (_tab_peek(parser).text == "{" || _tab_peek(parser).text == "(")
        opening = _tab_take!(parser).text
        closing = opening == "{" ? "}" : ")"
        index_name = _tab_expect_identifier!(parser)
        _tab_expect!(parser, ",")
        set_name = _tab_expect_identifier!(parser)
        _tab_expect!(parser, ",")
        body = _tab_parse_expression!(parser, 1)
        _tab_expect!(parser, closing)
        return TabSum(index_name, set_name, body)
    elseif name == "if" && _tab_accept!(parser, "[")
        condition = _tab_parse_expression!(parser, 1)
        _tab_expect!(parser, ",")
        when_true = _tab_parse_expression!(parser, 1)
        when_false = _tab_accept!(parser, ",") ?
            _tab_parse_expression!(parser, 1) : TabNumber(0.0)
        _tab_expect!(parser, "]")
        return TabIf(condition, when_true, when_false)
    elseif _tab_accept!(parser, "(")
        arguments = TabExpr[]
        if !_tab_accept!(parser, ")")
            while true
                push!(arguments, _tab_parse_expression!(parser, 1))
                _tab_accept!(parser, ")") && break
                _tab_expect!(parser, ",")
            end
        end
        return TabCall(name, arguments)
    end
    return TabIdentifier(name)
end

function _tab_parse_expression!(parser::TabExpressionParser, minimum_precedence::Int)
    left = _tab_parse_primary!(parser)
    while true
        operator = _tab_binary_operator(_tab_peek(parser))
        operator === nothing && break
        symbol, precedence = operator
        precedence < minimum_precedence && break
        _tab_take!(parser)
        right = _tab_parse_expression!(parser, precedence + 1)
        left = TabBinary(symbol, left, right)
    end
    return left
end

function parse_tab_expression(source::AbstractString)
    parser = TabExpressionParser(tokenize_tab_expression(source), 1, String(source))
    expression = _tab_parse_expression!(parser, 1)
    token = _tab_peek(parser)
    token.kind == :end || error(
        "Unexpected trailing token '$(token.text)' at character $(token.position) in $(parser.source)",
    )
    return expression
end

function _tab_matching_parenthesis(text::AbstractString, start::Int)
    text[start] == '(' || error("Expected opening parenthesis")
    depth = 0
    in_string = false
    index = start
    while index <= lastindex(text)
        character = text[index]
        if character == '"'
            in_string = !in_string
        elseif !in_string
            character == '(' && (depth += 1)
            if character == ')'
                depth -= 1
                depth == 0 && return index
            end
        end
        index = nextind(text, index)
    end
    error("Unclosed parenthesized TAB option in $text")
end

function consume_tab_prefix_groups(source::AbstractString)
    rest = String(strip(String(source)))
    qualifiers = TabQualifier[]
    options = String[]
    while startswith(rest, "(")
        stop = _tab_matching_parenthesis(rest, firstindex(rest))
        content = strip(rest[nextind(rest, firstindex(rest)):prevind(rest, stop)])
        qualifier_match = match(
            r"(?is)^all\s*,\s*([A-Za-z_][A-Za-z0-9_]*)\s*,\s*([A-Za-z_][A-Za-z0-9_]*)(?:\s*:\s*(.+))?$",
            content,
        )
        if qualifier_match !== nothing
            condition_text = qualifier_match.captures[3]
            push!(qualifiers, TabQualifier(
                normalize_tab_name(qualifier_match.captures[1]),
                normalize_tab_name(qualifier_match.captures[2]),
                condition_text === nothing ? nothing : parse_tab_expression(strip(condition_text)),
            ))
        else
            push!(options, lowercase(content))
        end
        following = nextind(rest, stop)
        rest = following > lastindex(rest) ? "" : String(strip(rest[following:end]))
    end
    return qualifiers, options, rest
end

function split_tab_assignment(source::AbstractString)
    text = String(source)
    round_depth = 0
    square_depth = 0
    curly_depth = 0
    in_string = false
    index = firstindex(text)
    while index <= lastindex(text)
        character = text[index]
        if character == '"'
            in_string = !in_string
        elseif !in_string
            character == '(' && (round_depth += 1)
            character == ')' && (round_depth -= 1)
            character == '[' && (square_depth += 1)
            character == ']' && (square_depth -= 1)
            character == '{' && (curly_depth += 1)
            character == '}' && (curly_depth -= 1)
            if character == '=' && round_depth == 0 && square_depth == 0 && curly_depth == 0
                left_stop = prevind(text, index)
                right_start = nextind(text, index)
                left = left_stop < firstindex(text) ? "" : strip(text[firstindex(text):left_stop])
                right = right_start > lastindex(text) ? "" : strip(text[right_start:end])
                return left, right
            end
        end
        index = nextind(text, index)
    end
    error("TAB assignment has no top-level equals sign: $text")
end

function _tab_declaration(source::AbstractString)
    qualifiers, options, rest = consume_tab_prefix_groups(source)
    match_result = match(
        r"^\s*([A-Za-z_][A-Za-z0-9_]*)(?:\s*\(([^)]*)\))?",
        rest,
    )
    match_result === nothing && error("Cannot parse TAB declaration: $source")
    argument_text = match_result.captures[2]
    if argument_text !== nothing
        arguments = normalize_tab_name.(strip.(split(argument_text, ',')))
        qualifier_by_index = Dict(qualifier.index => qualifier for qualifier in qualifiers)
        all(haskey(qualifier_by_index, argument) for argument in arguments) || error(
            "TAB declaration arguments do not match qualifiers: $source",
        )
        length(arguments) == length(qualifiers) || error(
            "TAB declaration has a different number of arguments and qualifiers: $source",
        )
        qualifiers = [qualifier_by_index[argument] for argument in arguments]
    end
    return TabDeclaration(normalize_tab_name(match_result.captures[1]), qualifiers, options)
end

function _tab_assignment(source, zero_divide_default, source_index)
    qualifiers, options, rest = consume_tab_prefix_groups(source)
    left, right = split_tab_assignment(rest)
    return TabAssignment(
        qualifiers,
        options,
        parse_tab_expression(left),
        parse_tab_expression(right),
        zero_divide_default,
        Int64(source_index),
    )
end

function _tab_equation(source::AbstractString, source_index::Integer)
    _pre_options, _, rest = consume_tab_prefix_groups(source)
    name_match = match(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\b(.*)$"s, rest)
    name_match === nothing && error("Cannot parse TAB equation declaration: $source")
    name = normalize_tab_name(name_match.captures[1])
    qualifiers, _options, equation_text = consume_tab_prefix_groups(name_match.captures[2])
    left, right = split_tab_assignment(equation_text)
    expression = TabBinary(:-, parse_tab_expression(left), parse_tab_expression(right))
    return TabEquation(name, qualifiers, expression, Int64(source_index))
end

function _tab_leading_keyword(statement::AbstractString)
    text = String(statement)
    match_result = match(r"^\s*([A-Za-z]+)\b(.*)$"s, text)
    match_result === nothing && return nothing, text
    keyword = lowercase(match_result.captures[1])
    recognized = Set([
        "coefficient", "formula", "variable", "equation", "read", "write",
        "update", "zerodivide", "set", "subset", "file", "assertion",
        "postsim", "mapping",
    ])
    keyword in recognized || return nothing, text
    return keyword, strip(match_result.captures[2])
end

function parse_tab_program(source::AbstractString)
    clean = strip_tab_comments(source)
    statements = [strip(statement) for statement in split(clean, ';') if !isempty(strip(statement))]
    coefficients = TabDeclaration[]
    variables = TabDeclaration[]
    formulas = TabAssignment[]
    equations = TabEquation[]
    reads = TabRead[]
    mode = ""
    zero_divide_default = nothing

    for (source_index, statement) in pairs(statements)
        keyword, rest = _tab_leading_keyword(statement)
        if keyword !== nothing
            mode = keyword
        else
            rest = statement
        end
        if mode == "coefficient" && keyword == "coefficient"
            push!(coefficients, _tab_declaration(rest))
        elseif mode == "variable" && keyword == "variable"
            push!(variables, _tab_declaration(rest))
        elseif mode == "formula"
            isempty(rest) || push!(formulas, _tab_assignment(
                rest,
                zero_divide_default,
                source_index,
            ))
        elseif mode == "equation" && keyword == "equation"
            push!(equations, _tab_equation(rest, source_index))
        elseif mode == "read" && keyword == "read"
            _qualifiers, _options, read_text = consume_tab_prefix_groups(rest)
            match_result = match(
                r"(?is)^\s*([A-Za-z_][A-Za-z0-9_]*)\s+from\s+file\s+([A-Za-z_][A-Za-z0-9_]*)\s+header\s+\"([^\"]+)\"",
                read_text,
            )
            match_result === nothing || push!(reads, TabRead(
                normalize_tab_name(match_result.captures[1]),
                normalize_tab_name(match_result.captures[2]),
                normalize_tab_name(strip(match_result.captures[3])),
            ))
        elseif mode == "zerodivide" && keyword == "zerodivide"
            _qualifiers, _options, directive = consume_tab_prefix_groups(rest)
            if startswith(lowercase(directive), "off")
                zero_divide_default = nothing
            else
                match_result = match(r"(?is)^\s*default\s+(.+)$", directive)
                match_result === nothing && error("Unsupported Zerodivide directive: $statement")
                zero_divide_default = parse_tab_expression(strip(match_result.captures[1]))
            end
        end
    end
    return TabProgram(coefficients, variables, formulas, equations, reads)
end

parse_tab_program_file(path::AbstractString) = parse_tab_program(read(path, String))

function TabArray(axes::Vector{String}, sets::Dict{String,Vector{String}}; values=nothing)
    normalized_axes = normalize_tab_name.(axes)
    dimensions = Int64[length(sets[axis]) for axis in normalized_axes]
    count = prod(dimensions; init=1)
    storage = if values === nothing
        zeros(Float64, count)
    elseif values isa Vector{Float64}
        values
    else
        vec(Float64.(values))
    end
    length(storage) == count || throw(DimensionMismatch(
        "TAB array has $(length(storage)) values; expected $count for axes $(join(normalized_axes, ','))",
    ))
    positions = [
        Dict{String,Int64}(normalize_tab_name(label) => index for (index, label) in pairs(sets[axis]))
        for axis in normalized_axes
    ]
    return TabArray(normalized_axes, dimensions, storage, positions)
end

function _tab_array_component(array::TabArray, labels::Vector{String})
    length(labels) == length(array.axes) || throw(DimensionMismatch(
        "TAB array $(join(array.axes, ',')) received $(length(labels)) indices",
    ))
    component = 1
    stride = 1
    @inbounds for dimension in eachindex(labels)
        position = get(array.positions[dimension], normalize_tab_name(labels[dimension]), 0)
        position > 0 || error(
            "Element $(labels[dimension]) is absent from TAB axis $(array.axes[dimension])",
        )
        component += (position - 1) * stride
        stride *= array.dimensions[dimension]
    end
    return component
end

function _tab_eval(expr::TabNumber, context::TabEvaluationContext, zero_default)
    return expr.value
end

function _tab_eval(expr::TabString, context::TabEvaluationContext, zero_default)
    return expr.value
end

function _tab_eval(expr::TabIdentifier, context::TabEvaluationContext, zero_default)
    haskey(context.bindings, expr.name) && return context.bindings[expr.name]
    haskey(context.values, expr.name) && return context.values[expr.name]
    error("Unknown TAB identifier $(expr.name)")
end

function _tab_call_labels(expr::TabCall, context::TabEvaluationContext, zero_default)
    labels = String[]
    for argument in expr.arguments
        value = _tab_eval(argument, context, zero_default)
        value isa AbstractString || error("TAB array index for $(expr.name) is not a set element")
        push!(labels, normalize_tab_name(value))
    end
    return labels
end

function _tab_eval(expr::TabCall, context::TabEvaluationContext, zero_default)
    if expr.name == "loge"
        length(expr.arguments) == 1 || error("TAB loge expects one argument")
        return log(_tab_eval(only(expr.arguments), context, zero_default))
    end
    value = get(context.values, expr.name, nothing)
    value === nothing && error("Unknown TAB array $(expr.name)")
    value isa TabArray || error("TAB scalar $(expr.name) was indexed")
    labels = _tab_call_labels(expr, context, zero_default)
    return value.values[_tab_array_component(value, labels)]
end

function _tab_eval(expr::TabUnary, context::TabEvaluationContext, zero_default)
    value = _tab_eval(expr.operand, context, zero_default)
    expr.operator == :+ && return value
    expr.operator == :- && return -value
    error("Unsupported TAB unary operator $(expr.operator)")
end

function _tab_bool(value)
    value isa Bool && return value
    value isa Number && return !iszero(value)
    error("TAB condition is not Boolean or numeric: $value")
end

function _tab_divide(numerator, denominator, context, zero_default)
    if denominator == 0
        zero_default === nothing && error("TAB division by zero with Zerodivide off")
        return _tab_eval(zero_default, context, nothing)
    end
    return numerator / denominator
end

function _tab_eval(expr::TabBinary, context::TabEvaluationContext, zero_default)
    if expr.operator == :and
        return _tab_bool(_tab_eval(expr.left, context, zero_default)) &&
            _tab_bool(_tab_eval(expr.right, context, zero_default))
    elseif expr.operator == :or
        return _tab_bool(_tab_eval(expr.left, context, zero_default)) ||
            _tab_bool(_tab_eval(expr.right, context, zero_default))
    elseif expr.operator == :in
        left = _tab_eval(expr.left, context, zero_default)
        expr.right isa TabIdentifier || error("Right side of TAB 'in' must be a set")
        elements = get(context.sets, expr.right.name, nothing)
        elements === nothing && error("Unknown TAB set $(expr.right.name)")
        return normalize_tab_name(left) in elements
    end
    left = _tab_eval(expr.left, context, zero_default)
    right = _tab_eval(expr.right, context, zero_default)
    expr.operator == :+ && return left + right
    expr.operator == :- && return left - right
    expr.operator == :* && return left * right
    expr.operator == :/ && return _tab_divide(left, right, context, zero_default)
    expr.operator == :eq && return left == right
    expr.operator == :ne && return left != right
    expr.operator == :gt && return left > right
    expr.operator == :ge && return left >= right
    expr.operator == :lt && return left < right
    expr.operator == :le && return left <= right
    error("Unsupported TAB binary operator $(expr.operator)")
end

function _tab_eval(expr::TabSum, context::TabEvaluationContext, zero_default)
    elements = get(context.sets, expr.set_name, nothing)
    elements === nothing && error("Unknown TAB set $(expr.set_name)")
    previous = get(context.bindings, expr.index, nothing)
    had_previous = haskey(context.bindings, expr.index)
    total = 0.0
    try
        for element in elements
            context.bindings[expr.index] = element
            total += _tab_eval(expr.body, context, zero_default)
        end
    finally
        if had_previous
            context.bindings[expr.index] = previous
        else
            delete!(context.bindings, expr.index)
        end
    end
    return total
end

function _tab_eval(expr::TabIf, context::TabEvaluationContext, zero_default)
    condition = _tab_bool(_tab_eval(expr.condition, context, zero_default))
    return _tab_eval(condition ? expr.when_true : expr.when_false, context, zero_default)
end

function _tab_assign!(target::TabIdentifier, value, context, zero_default)
    context.values[target.name] = Float64(value)
    return nothing
end

function _tab_assign!(target::TabCall, value, context, zero_default)
    array = get(context.values, target.name, nothing)
    array isa TabArray || error("Unknown or scalar TAB assignment target $(target.name)")
    labels = _tab_call_labels(target, context, zero_default)
    array.values[_tab_array_component(array, labels)] = Float64(value)
    return nothing
end

function _tab_each_qualifier!(callback, qualifiers, context, position=1)
    if position > length(qualifiers)
        callback()
        return
    end
    qualifier = qualifiers[position]
    elements = get(context.sets, qualifier.set_name, nothing)
    elements === nothing && error("Unknown TAB set $(qualifier.set_name)")
    previous = get(context.bindings, qualifier.index, nothing)
    had_previous = haskey(context.bindings, qualifier.index)
    try
        for element in elements
            context.bindings[qualifier.index] = element
            if qualifier.condition === nothing ||
                _tab_bool(_tab_eval(qualifier.condition, context, nothing))
                _tab_each_qualifier!(callback, qualifiers, context, position + 1)
            end
        end
    finally
        if had_previous
            context.bindings[qualifier.index] = previous
        else
            delete!(context.bindings, qualifier.index)
        end
    end
end

function initialize_tab_context(
    program::TabProgram,
    sets::AbstractDict;
    inputs::AbstractDict=Dict{String,Any}(),
)
    normalized_sets = Dict{String,Vector{String}}(
        normalize_tab_name(name) => normalize_tab_name.(collect(elements))
        for (name, elements) in sets
    )
    values = Dict{String,Any}()
    declarations = Dict(declaration.name => declaration for declaration in program.coefficients)
    for declaration in program.coefficients
        axes = [qualifier.set_name for qualifier in declaration.qualifiers]
        if isempty(axes)
            values[declaration.name] = 0.0
        elseif all(haskey(normalized_sets, axis) for axis in axes)
            values[declaration.name] = TabArray(axes, normalized_sets)
        end
    end
    for (raw_name, raw_value) in inputs
        name = normalize_tab_name(raw_name)
        declaration = get(declarations, name, nothing)
        declaration === nothing && error("Input $name has no TAB coefficient declaration")
        axes = [qualifier.set_name for qualifier in declaration.qualifiers]
        if isempty(axes)
            values[name] = raw_value isa Number ? Float64(raw_value) : Float64(only(vec(raw_value)))
        else
            values[name] = TabArray(axes, normalized_sets; values=raw_value)
        end
    end
    return TabEvaluationContext(program, normalized_sets, values, Dict{String,String}())
end

function evaluate_tab_formulas!(
    context::TabEvaluationContext;
    strict=false,
    through_source_index::Integer=typemax(Int64),
)
    skipped = NamedTuple[]
    evaluated = 0
    for formula in context.program.formulas
        formula.source_index <= through_source_index || continue
        target_name = formula.target isa TabIdentifier ? formula.target.name :
            formula.target isa TabCall ? formula.target.name : ""
        if isempty(target_name) || !haskey(context.values, target_name)
            push!(skipped, (
                source_index=formula.source_index,
                target=target_name,
                error="target unavailable",
            ))
            continue
        end
        try
            _tab_each_qualifier!(formula.qualifiers, context) do
                value = _tab_eval(formula.expression, context, formula.zero_divide_default)
                _tab_assign!(formula.target, value, context, formula.zero_divide_default)
            end
            evaluated += 1
        catch error_value
            strict && rethrow()
            push!(skipped, (
                source_index=formula.source_index,
                target=target_name,
                error=sprint(showerror, error_value),
            ))
        end
    end
    return TabFormulaReport(evaluated, skipped)
end

function tab_equation_row_count(program::TabProgram, sets::AbstractDict; excluded=Set{String}())
    normalized_sets = Dict(normalize_tab_name(name) => collect(elements) for (name, elements) in sets)
    normalized_excluded = Set(normalize_tab_name.(collect(excluded)))
    total = 0
    for equation in program.equations
        equation.name in normalized_excluded && continue
        count = 1
        for qualifier in equation.qualifiers
            count *= length(normalized_sets[qualifier.set_name])
        end
        total += count
    end
    return total
end

function parse_tab_sti(source::AbstractString)
    lines = String[]
    for raw_line in split(String(source), '\n')
        line = strip(first(split(raw_line, '!'; limit=2)))
        isempty(line) || push!(lines, line)
    end
    omitted = String[]
    substitutions = NamedTuple{(:variable, :equation),Tuple{String,String}}[]
    index = 1
    while index <= length(lines)
        command = lowercase(lines[index])
        if command == "o"
            index += 1
            while index <= length(lines) && lowercase(lines[index]) ∉ ("b", "e", "a", "c")
                push!(omitted, normalize_tab_name(lines[index]))
                index += 1
            end
        elseif command == "b"
            index + 2 <= length(lines) || error("Incomplete STI substitution")
            push!(substitutions, (
                variable=normalize_tab_name(lines[index + 1]),
                equation=normalize_tab_name(lines[index + 2]),
            ))
            index += 3
        else
            index += 1
        end
    end
    return (omitted=omitted, substitutions=substitutions)
end

parse_tab_sti_file(path::AbstractString) = parse_tab_sti(read(path, String))

export TabArray, TabAssignment, TabDeclaration, TabEquation, TabEvaluationContext
export TabBinary, TabCall, TabExpr, TabFormulaReport, TabIdentifier, TabIf
export TabNumber, TabProgram, TabQualifier, TabRead, TabString, TabSum, TabUnary
export consume_tab_prefix_groups, evaluate_tab_formulas!, initialize_tab_context
export normalize_tab_name, parse_tab_expression, parse_tab_program, parse_tab_program_file
export parse_tab_sti, parse_tab_sti_file, strip_tab_comments, tab_equation_row_count
export tokenize_tab_expression

end
