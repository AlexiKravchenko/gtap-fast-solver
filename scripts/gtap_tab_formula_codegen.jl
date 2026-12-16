isdefined(@__MODULE__, :GTAPGeneratedCode) || include(joinpath(@__DIR__, "gtap_generated_code.jl"))  # (change 10)
module GTAPTabFormulaCodegen

using ..GTAPTabCompiler
using ..GTAPGeneratedCode: generated_function  # (change 10)

const TC = GTAPTabCompiler

struct TabIndexBinding
    expression::Any
    set_name::String
end

struct CompiledTabFormulaPass
    run!::Function
    formula_count::Int64
    through_source_index::Int64
end

function _tuple_expression(values)
    return Expr(:tuple, values...)
end

function _compile_index(expr, target_set, environment, context)
    target_elements = context.sets[target_set]
    if expr isa TabIdentifier
        binding = get(environment, expr.name, nothing)
        binding === nothing && error("Unbound TAB array index $(expr.name)")
        source_elements = context.sets[binding.set_name]
        source_elements == target_elements && return binding.expression
        positions = Dict(label => index for (index, label) in pairs(target_elements))
        mapping = Int64[
            get(positions, label, 1) for label in source_elements
        ]
        return :($(_tuple_expression(mapping))[$(binding.expression)])
    elseif expr isa TabString
        position = findfirst(==(expr.value), target_elements)
        position === nothing && error("Element $(expr.value) is absent from TAB set $target_set")
        return position
    end
    error("Unsupported TAB array index expression $(typeof(expr))")
end

# Two indices are the same when they stand for the same element; their places say so only within one set.  # (change 12)
function _compile_index_comparison(operator, left, right, context)  # (change 12)
    source_elements, target_elements = context.sets[left.set_name], context.sets[right.set_name]  # (change 12)
    place = left.expression  # (change 12)
    if source_elements != target_elements  # (change 12)
        positions = Dict(label => index for (index, label) in pairs(target_elements))  # (change 12)
        mapping = Int64[get(positions, label, 0) for label in source_elements]  # (change 12)
        place = :($(_tuple_expression(mapping))[$place])  # (change 12)
    end  # (change 12)
    return operator == :eq ? :($place == $(right.expression)) : :($place != $(right.expression))  # (change 12)
end  # (change 12)
  # (change 12)
function _compile_string_comparison(operator, left, right, environment, context)
    if left isa TabIdentifier && right isa TabString
        binding = get(environment, left.name, nothing)
        binding === nothing && return nothing
        position = findfirst(==(right.value), context.sets[binding.set_name])
        position === nothing && return operator == :ne
        return operator == :eq ? :($(binding.expression) == $position) : :($(binding.expression) != $position)
    elseif right isa TabIdentifier && left isa TabString
        return _compile_string_comparison(operator, right, left, environment, context)
    elseif left isa TabString && right isa TabString
        equal = left.value == right.value
        return operator == :eq ? equal : !equal
    elseif left isa TabIdentifier && right isa TabIdentifier &&  # (change 12)
            haskey(environment, left.name) && haskey(environment, right.name)  # (change 12)
        return _compile_index_comparison(operator, environment[left.name], environment[right.name], context)  # (change 12)
    end
    return nothing
end

function _compile_expression(expr::TabNumber, environment, locals, declarations, context, zero_default)
    return expr.value
end

function _compile_expression(expr::TabString, environment, locals, declarations, context, zero_default)
    return QuoteNode(expr.value)
end

function _compile_expression(expr::TabIdentifier, environment, locals, declarations, context, zero_default)
    binding = get(environment, expr.name, nothing)
    binding === nothing || return binding.expression
    local_symbol = get(locals, expr.name, nothing)
    local_symbol === nothing && error("Unknown compiled TAB identifier $(expr.name)")
    return local_symbol
end

function _compile_expression(expr::TabCall, environment, locals, declarations, context, zero_default)
    if expr.name == "loge"
        length(expr.arguments) == 1 || error("TAB loge expects one argument")
        argument = _compile_expression(
            only(expr.arguments), environment, locals, declarations, context, zero_default,
        )
        return :(log($argument))
    end
    declaration = get(declarations, expr.name, nothing)
    declaration === nothing && error("Unknown compiled TAB array $(expr.name)")
    local_symbol = locals[expr.name]
    axes = [qualifier.set_name for qualifier in declaration.qualifiers]
    length(axes) == length(expr.arguments) || error(
        "TAB array $(expr.name) has the wrong number of indices",
    )
    linear_index = 1
    stride = 1
    for (argument, axis) in zip(expr.arguments, axes)
        position = _compile_index(argument, axis, environment, context)
        linear_index = :($linear_index + ($position - 1) * $stride)
        stride *= length(context.sets[axis])
    end
    return :($local_symbol[$linear_index])
end

function _compile_expression(expr::TabUnary, environment, locals, declarations, context, zero_default)
    operand = _compile_expression(
        expr.operand, environment, locals, declarations, context, zero_default,
    )
    expr.operator == :+ && return operand
    expr.operator == :- && return :(-$operand)
    error("Unsupported compiled TAB unary operator $(expr.operator)")
end

function _compile_expression(expr::TabBinary, environment, locals, declarations, context, zero_default)
    if expr.operator == :in
        expr.left isa TabIdentifier || error("Compiled TAB membership requires an index identifier")
        expr.right isa TabIdentifier || error("Right side of TAB membership must be a set")
        binding = get(environment, expr.left.name, nothing)
        binding === nothing && error("Unbound TAB membership index $(expr.left.name)")
        source_elements = context.sets[binding.set_name]
        member_elements = Set(context.sets[expr.right.name])
        membership = [element in member_elements for element in source_elements]
        return :($(_tuple_expression(membership))[$(binding.expression)])
    elseif expr.operator in (:eq, :ne)
        comparison = _compile_string_comparison(
            expr.operator, expr.left, expr.right, environment, context,
        )
        comparison === nothing || return comparison
    end

    left = _compile_expression(expr.left, environment, locals, declarations, context, zero_default)
    right = _compile_expression(expr.right, environment, locals, declarations, context, zero_default)
    expr.operator == :+ && return :($left + $right)
    expr.operator == :- && return :($left - $right)
    expr.operator == :* && return :($left * $right)
    if expr.operator == :/
        zero_default === nothing && return :($left / $right)
        denominator = gensym(:denominator)
        fallback = _compile_expression(
            zero_default, environment, locals, declarations, context, nothing,
        )
        return :(let $denominator = $right
            iszero($denominator) ? $fallback : $left / $denominator
        end)
    end
    expr.operator == :and && return :($left && $right)
    expr.operator == :or && return :($left || $right)
    expr.operator == :eq && return :($left == $right)
    expr.operator == :ne && return :($left != $right)
    expr.operator == :gt && return :($left > $right)
    expr.operator == :ge && return :($left >= $right)
    expr.operator == :lt && return :($left < $right)
    expr.operator == :le && return :($left <= $right)
    error("Unsupported compiled TAB binary operator $(expr.operator)")
end

function _compile_expression(expr::TabSum, environment, locals, declarations, context, zero_default)
    elements = get(context.sets, expr.set_name, nothing)
    elements === nothing && error("Unknown compiled TAB set $(expr.set_name)")
    index_symbol = gensym(Symbol(expr.index))
    nested_environment = copy(environment)
    nested_environment[expr.index] = TabIndexBinding(index_symbol, expr.set_name)
    body = _compile_expression(
        expr.body, nested_environment, locals, declarations, context, zero_default,
    )
    accumulator = gensym(:total)
    count = length(elements)
    return :(let $accumulator = 0.0
        for $index_symbol in 1:$count
            $accumulator += $body
        end
        $accumulator
    end)
end

function _compile_expression(expr::TabIf, environment, locals, declarations, context, zero_default)
    condition = _compile_expression(
        expr.condition, environment, locals, declarations, context, zero_default,
    )
    when_true = _compile_expression(
        expr.when_true, environment, locals, declarations, context, zero_default,
    )
    when_false = _compile_expression(
        expr.when_false, environment, locals, declarations, context, zero_default,
    )
    return :($condition ? $when_true : $when_false)
end

function _compile_target(target::TabIdentifier, environment, locals, declarations, context)
    return locals[target.name]
end

function _compile_target(target::TabCall, environment, locals, declarations, context)
    declaration = declarations[target.name]
    axes = [qualifier.set_name for qualifier in declaration.qualifiers]
    length(axes) == length(target.arguments) || error(
        "TAB target $(target.name) has the wrong number of indices",
    )
    linear_index = 1
    stride = 1
    for (argument, axis) in zip(target.arguments, axes)
        position = _compile_index(argument, axis, environment, context)
        linear_index = :($linear_index + ($position - 1) * $stride)
        stride *= length(context.sets[axis])
    end
    return :($(locals[target.name])[$linear_index])
end

function _compile_formula(formula, locals, declarations, context)
    environment = Dict{String,TabIndexBinding}()
    loop_bindings = Pair{TabQualifier,TabIndexBinding}[]
    for qualifier in formula.qualifiers
        binding = TabIndexBinding(gensym(Symbol(qualifier.index)), qualifier.set_name)
        environment[qualifier.index] = binding
        push!(loop_bindings, qualifier => binding)
    end
    value = _compile_expression(
        formula.expression,
        environment,
        locals,
        declarations,
        context,
        formula.zero_divide_default,
    )
    target = _compile_target(formula.target, environment, locals, declarations, context)
    statement = :($target = $value)
    conditions = Any[
        _compile_expression(
            qualifier.condition,
            environment,
            locals,
            declarations,
            context,
            nothing,
        )
        for qualifier in formula.qualifiers if qualifier.condition !== nothing
    ]
    if !isempty(conditions)
        condition = reduce((left, right) -> :($left && $right), conditions)
        statement = :(if $condition
            $statement
        end)
    end
    for (qualifier, binding) in loop_bindings
        count = length(context.sets[qualifier.set_name])
        statement = :(for $(binding.expression) in 1:$count
            $statement
        end)
    end
    return statement
end

function compile_tab_formula_pass(
    context::TabEvaluationContext;
    through_source_index::Integer=maximum(
        equation.source_index for equation in context.program.equations
    ),
)
    declarations = Dict(declaration.name => declaration for declaration in context.program.coefficients)
    locals = Dict(name => gensym(Symbol(replace(name, '$' => '_'))) for name in keys(context.values))
    setup = Expr[]
    for (name, value) in context.values
        local_symbol = locals[name]
        if value isa TabArray
            push!(setup, :(local $local_symbol = (context.values[$name]::TabArray).values))
        else
            push!(setup, :(local $local_symbol = context.values[$name]::Float64))
        end
    end
    formulas = [
        formula for formula in context.program.formulas
        if formula.source_index <= through_source_index &&
            haskey(context.values, formula.target isa TabIdentifier ? formula.target.name : formula.target.name)
    ]
    statements = Expr[
        _compile_formula(formula, locals, declarations, context) for formula in formulas
    ]
    scalar_targets = unique(String[
        formula.target.name for formula in formulas if formula.target isa TabIdentifier
    ])
    writeback = Expr[
        :(context.values[$name] = $(locals[name])) for name in scalar_targets
    ]
    body = Expr(:block, setup..., :(@inbounds begin $(statements...) end), writeback..., :(nothing))
    runner = generated_function(@__MODULE__, :(context -> $body))
    return CompiledTabFormulaPass(runner, length(formulas), Int64(through_source_index))
end

evaluate_compiled_tab_formulas!(pass::CompiledTabFormulaPass, context::TabEvaluationContext) =
    Base.invokelatest(pass.run!, context)

export CompiledTabFormulaPass, compile_tab_formula_pass, evaluate_compiled_tab_formulas!

end
