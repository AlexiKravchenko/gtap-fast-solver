module GTAPTabCondenser

"""
The condensation of a GTAP model, done from its text: the model file (`gtapv7.tab`) and the condensation file
(`gtapv7.sti`).  TABLO, the compiler of GEMPACK, is not needed.

What TABLO does for the solver is algebra on the equations of the model file: it leaves out the variables the
condensation file omits, it solves the equation named with each variable to be substituted for that variable and
puts the result in every other equation, and it writes down, for each equation that is left and each variable in
it, the coefficients of the matrix (the blocks) and, for each variable substituted, how to work it out afterwards
(the backsolves).  This file does the same and writes the result in the two files the solver already reads
(`gtap_axt_reader.jl`, `gtap_axs_reader.jl`), so that everything after the readers is unchanged.

The equations must be linear in the variables, as TABLO requires of a linearised model.  Needs GTAPTabCompiler
(gtap_tab_compiler.jl) loaded first.  A new file: the code whose content enters the identity of prepared
folders is not touched.
"""

using ..GTAPTabCompiler
const TC = GTAPTabCompiler

# ---------------------------------------------------------------------------------------------------------------
# Two kinds of expression the model file does not have as such
# ---------------------------------------------------------------------------------------------------------------

"An element named in the model file, with a set that lists it."
struct CElement <: TC.TabExpr
    label::String
    set_name::String
end

"Two indices (or an index and an element) stand for the same element; both are placed in `set_name` to compare."
struct CIndexEqual <: TC.TabExpr
    left::TC.TabExpr
    right::TC.TabExpr
    set_name::String
end

"sum over `sums`, where all `conditions` hold, of `coefficient` times `variable(arguments)`"
struct Term
    sums::Vector{Tuple{String,String}}
    conditions::Vector{TC.TabExpr}
    coefficient::TC.TabExpr
    variable::String
    arguments::Vector{TC.TabExpr}
end

mutable struct LinearEquation
    name::String
    qualifiers::Vector{Tuple{String,String}}      # (index, set)
    terms::Vector{Term}                           # their sum is zero
end

struct Backsolve
    equation::String
    variable::String
    qualifiers::Vector{Tuple{String,String}}
    arguments::Vector{String}                     # the indices of the qualifiers in the order of the variable
    terms::Vector{Term}                           # the variable is their sum
end

mutable struct Model
    sets::Vector{Tuple{String,Vector{String}}}    # name, elements listed in the model file (or none)
    set_number::Dict{String,Int}
    coefficients::Vector{TC.TabDeclaration}
    coefficient_number::Dict{String,Int}
    variables::Vector{TC.TabDeclaration}
    variable_number::Dict{String,Int}
    equations::Vector{LinearEquation}             # all, in the order of the model file
    equation_number::Dict{String,Int}
    removed::Set{String}                          # equations used for a substitution
    backsolves::Vector{Backsolve}
    index_set::Dict{String,String}
    spelling::Dict{String,String}                 # names as the model file writes them
    counter::Int
    generated::Vector{Tuple{String,Vector{String},TC.TabExpr}}   # coefficients made here: name, indices, formula
    generated_by_formula::Dict{String,String}
end

function fresh!(model::Model, set_name)
    model.counter += 1
    name = "%" * string(model.counter)
    model.index_set[name] = set_name
    return name
end

# ---------------------------------------------------------------------------------------------------------------
# Reading what the parser of the solver leaves out: the sets, and the spelling of names
# ---------------------------------------------------------------------------------------------------------------

function read_sets(source::AbstractString)
    clean = TC.strip_tab_comments(source)
    sets = Tuple{String,Vector{String}}[]
    mode = ""
    for raw in split(clean, ';')
        statement = strip(raw)
        isempty(statement) && continue
        keyword, rest = TC._tab_leading_keyword(statement)
        if keyword !== nothing
            mode = keyword
        else
            rest = statement
        end
        mode == "set" || continue
        _, _, text = TC.consume_tab_prefix_groups(rest)
        found = match(r"^\s*([A-Za-z_][A-Za-z0-9_@]*)\s*(?:\(([^()]*)\))?"s, text)
        found === nothing && error("cannot read the Set statement: $statement")
        elements = found.captures[2] === nothing ? String[] :
            String[strip(element) for element in split(found.captures[2], ',') if !isempty(strip(element))]
        push!(sets, (String(found.captures[1]), elements))
    end
    return sets
end

"Every name of the model file as it is first written there (the parser keeps lower case only)."
function read_spelling(source::AbstractString)
    spelling = Dict{String,String}()
    for found in eachmatch(r"[A-Za-z_][A-Za-z0-9_@]*", TC.strip_tab_comments(source))
        get!(spelling, lowercase(found.match), String(found.match))
    end
    return spelling
end

# ---------------------------------------------------------------------------------------------------------------
# Small algebra on expressions
# ---------------------------------------------------------------------------------------------------------------

is_number(expression, value) = expression isa TC.TabNumber && expression.value == value

function negative(expression)
    expression isa TC.TabNumber && return TC.TabNumber(-expression.value)
    expression isa TC.TabUnary && expression.operator == :- && return expression.operand
    return TC.TabUnary(:-, expression)
end

function product(left, right)
    left isa TC.TabNumber && right isa TC.TabNumber && return TC.TabNumber(left.value * right.value)
    is_number(left, 1.0) && return right
    is_number(right, 1.0) && return left
    is_number(left, -1.0) && return negative(right)
    is_number(right, -1.0) && return negative(left)
    return TC.TabBinary(:*, left, right)
end

function quotient(left, right)
    is_number(right, 1.0) && return left
    is_number(right, -1.0) && return negative(left)
    return TC.TabBinary(:/, left, right)
end

"The expression with indices replaced as `map` says."
substitute(expression::TC.TabNumber, map) = expression
substitute(expression::TC.TabString, map) = expression
substitute(expression::CElement, map) = expression
substitute(expression::TC.TabIdentifier, map) = get(map, expression.name, expression)
substitute(expression::TC.TabCall, map) =
    TC.TabCall(expression.name, TC.TabExpr[substitute(argument, map) for argument in expression.arguments])
substitute(expression::TC.TabUnary, map) = TC.TabUnary(expression.operator, substitute(expression.operand, map))
substitute(expression::TC.TabBinary, map) =
    TC.TabBinary(expression.operator, substitute(expression.left, map), substitute(expression.right, map))
substitute(expression::TC.TabIf, map) = TC.TabIf(substitute(expression.condition, map),
    substitute(expression.when_true, map), substitute(expression.when_false, map))
substitute(expression::CIndexEqual, map) =
    CIndexEqual(substitute(expression.left, map), substitute(expression.right, map), expression.set_name)

function substitute(expression::TC.TabSum, map)
    index = get(map, expression.index, nothing)
    name = index === nothing ? expression.index : (index::TC.TabIdentifier).name
    return TC.TabSum(name, expression.set_name, substitute(expression.body, map))
end

"The indices of the sums inside an expression."
sum_indices!(found, expression) = found
sum_indices!(found, expression::TC.TabCall) = (foreach(a -> sum_indices!(found, a), expression.arguments); found)
sum_indices!(found, expression::TC.TabUnary) = sum_indices!(found, expression.operand)
sum_indices!(found, expression::TC.TabBinary) =
    (sum_indices!(found, expression.left); sum_indices!(found, expression.right))
sum_indices!(found, expression::TC.TabIf) = (sum_indices!(found, expression.condition);
    sum_indices!(found, expression.when_true); sum_indices!(found, expression.when_false))
sum_indices!(found, expression::CIndexEqual) = found
sum_indices!(found, expression::TC.TabSum) =
    (push!(found, (expression.index, expression.set_name)); sum_indices!(found, expression.body))

"The indices an expression depends on, in the order in which it names them (those of its own sums left out)."
function free_indices!(found::Vector{String}, model, expression, bound=Set{String}())
    if expression isa TC.TabIdentifier
        name = expression.name
        haskey(model.index_set, name) && !(name in bound) && !(name in found) && push!(found, name)
    elseif expression isa TC.TabCall
        foreach(argument -> free_indices!(found, model, argument, bound), expression.arguments)
    elseif expression isa TC.TabUnary
        free_indices!(found, model, expression.operand, bound)
    elseif expression isa TC.TabBinary
        free_indices!(found, model, expression.left, bound)
        free_indices!(found, model, expression.right, bound)
    elseif expression isa TC.TabIf
        free_indices!(found, model, expression.condition, bound)
        free_indices!(found, model, expression.when_true, bound)
        free_indices!(found, model, expression.when_false, bound)
    elseif expression isa CIndexEqual
        free_indices!(found, model, expression.left, bound)
        free_indices!(found, model, expression.right, bound)
    elseif expression isa TC.TabSum
        free_indices!(found, model, expression.body, union(bound, [expression.index]))
    end
    return found
end

"The expression as text, with the indices named as `names` says and those of its sums by their depth."
function expression_key(expression, names::Dict{String,String})
    expression isa TC.TabNumber && return repr(expression.value)
    expression isa TC.TabString && return repr(expression.value)
    expression isa TC.TabIdentifier && return get(names, expression.name, expression.name)
    expression isa CElement && return "\"" * expression.label * "\"@" * expression.set_name
    expression isa TC.TabCall && return expression.name * "(" *
        join((expression_key(argument, names) for argument in expression.arguments), ",") * ")"
    expression isa TC.TabUnary && return "(" * string(expression.operator) * expression_key(expression.operand, names) * ")"
    expression isa TC.TabBinary && return "(" * expression_key(expression.left, names) * " " *
        string(expression.operator) * " " * expression_key(expression.right, names) * ")"
    expression isa TC.TabIf && return "if[" * expression_key(expression.condition, names) * "," *
        expression_key(expression.when_true, names) * "," * expression_key(expression.when_false, names) * "]"
    expression isa CIndexEqual && return "same[" * expression_key(expression.left, names) * "," *
        expression_key(expression.right, names) * "," * expression.set_name * "]"
    if expression isa TC.TabSum
        inner = copy(names)
        inner[expression.index] = "\$" * string(length(names) + 1)
        return "sum{" * inner[expression.index] * "," * expression.set_name * "," *
            expression_key(expression.body, inner) * "}"
    end
    error("cannot write this part of an equation")
end

node_count(expression) = 1
node_count(expression::TC.TabUnary) = 1 + node_count(expression.operand)
node_count(expression::TC.TabBinary) = 1 + node_count(expression.left) + node_count(expression.right)
node_count(expression::TC.TabSum) = 1 + node_count(expression.body)
node_count(expression::TC.TabIf) =
    1 + node_count(expression.condition) + node_count(expression.when_true) + node_count(expression.when_false)

has_sum(expression) = false
has_sum(expression::TC.TabSum) = true
has_sum(expression::TC.TabUnary) = has_sum(expression.operand)
has_sum(expression::TC.TabBinary) = has_sum(expression.left) || has_sum(expression.right)
has_sum(expression::TC.TabIf) =
    has_sum(expression.condition) || has_sum(expression.when_true) || has_sum(expression.when_false)

"A number, a coefficient, or the negative of one."
is_plain(expression) = expression isa Union{TC.TabNumber,TC.TabIdentifier,TC.TabCall} ||
    (expression isa TC.TabUnary && is_plain(expression.operand))

"Expressions longer than this, and those with a sum, are worked out once as a coefficient of their own."
const LONGEST_WRITTEN_OUT = 15

"""
The expression, or, if it is long or holds a sum, a coefficient made for it: TABLO does the same when it
condenses.  The coefficient ranges over the indices the expression depends on and is worked out by a formula of
its own each time the coefficients are refreshed, so that an expression that comes back in many places of the
condensed model is evaluated once.
"""
function kept_short!(model, expression; always=false)
    is_plain(expression) && return expression
    always || has_sum(expression) || node_count(expression) > LONGEST_WRITTEN_OUT || return expression
    indices = free_indices!(String[], model, expression)
    sets = [model.index_set[index] for index in indices]
    names = Dict(index => "#" * string(position) for (position, index) in pairs(indices))
    key = expression_key(expression, names) * "|" * join(sets, ",")
    name = get!(model.generated_by_formula, key) do
        made = "jc" * lpad(length(model.generated) + 1, 5, '0')
        haskey(model.coefficient_number, made) && error("the model has a coefficient named $made")
        push!(model.generated, (made, indices, expression))
        push!(model.coefficients, TC.TabDeclaration(made,
            [TC.TabQualifier(index, set_name) for (index, set_name) in zip(indices, sets)], String[]))
        model.coefficient_number[made] = length(model.coefficients)
        made
    end
    return TC.TabCall(name, TC.TabExpr[TC.TabIdentifier(index) for index in indices])
end

"The conditions of a term as one."
function all_conditions(conditions)
    condition = conditions[1]
    for other in conditions[2:end]
        condition = TC.TabBinary(:and, condition, other)
    end
    return condition
end

"""
The term with what does not concern its variable taken into its coefficient: the sums over indices that are not
among the arguments of the variable (the coefficient becomes their sum: one value of the matrix where there
were many to add), and the conditions other than "this index is that element".
"""
function tidy(model, term)
    used = free_indices!(String[], model, TC.TabCall(term.variable, term.arguments))
    folded_sums = [item for item in term.sums if !(item[1] in used)]
    gone = Set(index for (index, _) in folded_sums)
    stays(condition) = condition isa CIndexEqual &&
        !any(in(gone), free_indices!(String[], model, condition))
    folded = TC.TabExpr[condition for condition in term.conditions if !stays(condition)]
    (isempty(folded_sums) && isempty(folded)) && return term
    coefficient = isempty(folded) ? term.coefficient :
        TC.TabIf(all_conditions(folded), term.coefficient, TC.TabNumber(0.0))
    # the index of a sum taken into the coefficient gets a new name: other terms made from the same sum keep the
    # old one among the indices of their variable, and the two must not meet when such terms are added
    renamed = Dict{String,TC.TabExpr}(index => TC.TabIdentifier(fresh!(model, set_name))
        for (index, set_name) in folded_sums)
    coefficient = substitute(coefficient, renamed)
    for (index, set_name) in reverse(folded_sums)
        coefficient = TC.TabSum(renamed[index].name, set_name, coefficient)
    end
    return Term([item for item in term.sums if item[1] in used],
        TC.TabExpr[condition for condition in term.conditions if stays(condition)], coefficient,
        term.variable, term.arguments)
end

"Terms with the same variable in the same places are added: one term, the sum of the coefficients."
function merged(model, terms)
    output = Term[]
    place = Dict{String,Int}()
    for raw in terms
        term = tidy(model, raw)
        names = Dict{String,String}()
        for index in free_indices!(String[], model, TC.TabCall(term.variable, term.arguments))
            any(item -> item[1] == index, term.sums) && (names[index] = "#" * string(length(names) + 1))
        end
        ordered = sort(term.sums; by=item -> names[item[1]])
        key = term.variable * "(" * join((expression_key(argument, names) for argument in term.arguments), ",") *
            ")|" * join((set_name for (_, set_name) in ordered), ",") * "|" *
            join(sort([expression_key(condition, names) for condition in term.conditions]), "&")
        position = get(place, key, 0)
        if position == 0
            push!(output, Term(ordered, term.conditions, term.coefficient, term.variable, term.arguments))
            place[key] = length(output)
        else
            first = output[position]
            map = Dict{String,TC.TabExpr}(index => TC.TabIdentifier(kept)
                for ((index, _), (kept, _)) in zip(ordered, first.sums))
            output[position] = Term(first.sums, first.conditions,
                TC.TabBinary(:+, first.coefficient, substitute(term.coefficient, map)), first.variable,
                first.arguments)
        end
    end
    return [Term(term.sums, term.conditions, kept_short!(model, term.coefficient), term.variable, term.arguments)
        for term in output]
end

# ---------------------------------------------------------------------------------------------------------------
# From the equations of the model file to sums of coefficient times variable
# ---------------------------------------------------------------------------------------------------------------

"A set that lists the element, the set the place is declared over if it does."
function element(model::Model, label, declared_set)
    wanted = lowercase(label)
    lists(set_name) = any(item -> lowercase(item) == wanted, model.sets[model.set_number[set_name]][2])
    haskey(model.set_number, declared_set) && lists(declared_set) && return CElement(wanted, declared_set)
    for (name, _) in model.sets
        lists(lowercase(name)) && return CElement(wanted, lowercase(name))
    end
    error("the element \"$label\" is named, and no set of the model file lists it among its elements.  A Formula can name ",
        "it: give a coefficient the value `IF[r = \"$label\", 1.0]`, which is 1 for this element and 0 for the others, and ",
        "multiply by it in the equation")
end

function declared_sets(model::Model, name)
    number = get(model.variable_number, name, 0)
    number > 0 && return [qualifier.set_name for qualifier in model.variables[number].qualifiers]
    number = get(model.coefficient_number, name, 0)
    number > 0 && return [qualifier.set_name for qualifier in model.coefficients[number].qualifiers]
    return nothing
end

# What a condition in an equation can be is little; a Formula can have the others.
const BY_A_FORMULA = ".  Give a coefficient the value 1 or 0 by a Formula with that condition, as in `Formula " *
    "(all,s,REG)(all,r,REG) OTHER(s,r) = IF[s ne r, 1.0];`, and multiply by it in the equation"

"""
The expression with every index given a name of its own (`scope`: the names in force), named elements tied to a
set, and `IF[c in SET, x(c)]` written as TABLO does: the sum over m in SET, where m is c, of x(m).
"""
function unique_indices(model::Model, expression, scope)
    if expression isa TC.TabIdentifier
        renamed = get(scope, expression.name, nothing)
        return renamed === nothing ? expression : TC.TabIdentifier(renamed)
    elseif expression isa TC.TabCall
        sets = declared_sets(model, expression.name)
        arguments = TC.TabExpr[]
        for (position, argument) in pairs(expression.arguments)
            if argument isa TC.TabString
                sets === nothing && error("an element is named in $(expression.name)(...), which is neither a ",
                    "coefficient nor a variable of the model")
                push!(arguments, element(model, argument.value, sets[position]))
            else
                push!(arguments, unique_indices(model, argument, scope))
            end
        end
        return TC.TabCall(expression.name, arguments)
    elseif expression isa TC.TabUnary
        return TC.TabUnary(expression.operator, unique_indices(model, expression.operand, scope))
    elseif expression isa TC.TabBinary
        if expression.operator in (:eq, :ne) && expression.left isa TC.TabIdentifier &&
                haskey(scope, expression.left.name) && expression.right isa TC.TabString
            index = scope[expression.left.name]
            set_name = model.index_set[index]
            same = CIndexEqual(TC.TabIdentifier(index), element(model, expression.right.value, set_name), set_name)
            expression.operator == :eq && return same
            error("an index is compared with an element by \"ne\"; not provided for in an equation", BY_A_FORMULA)
        end
        is_index(part) = part isa TC.TabIdentifier && haskey(scope, part.name)
        is_index(expression.left) && is_index(expression.right) && error("two indices are compared; not provided for in an ",
            "equation", BY_A_FORMULA)
        expression.operator == :in && error("\"in\" is provided for only as the whole condition of IF[...] in an ",
            "equation", BY_A_FORMULA)
        return TC.TabBinary(expression.operator, unique_indices(model, expression.left, scope),
            unique_indices(model, expression.right, scope))
    elseif expression isa TC.TabSum
        haskey(model.set_number, expression.set_name) || error("unknown set $(expression.set_name) in a sum")
        index = fresh!(model, expression.set_name)
        inner = copy(scope)
        inner[expression.index] = index
        return TC.TabSum(index, expression.set_name, unique_indices(model, expression.body, inner))
    elseif expression isa TC.TabIf
        condition = expression.condition
        if condition isa TC.TabBinary && condition.operator == :in
            (condition.left isa TC.TabIdentifier && haskey(scope, condition.left.name) &&
                condition.right isa TC.TabIdentifier && haskey(model.set_number, condition.right.name)) ||
                error("\"in\" in an equation must compare an index with a set")
            is_number(expression.when_false, 0.0) || error("IF[index in SET, ..., ...] with a third part in an ",
                "equation is not provided for")
            outer = scope[condition.left.name]
            index = fresh!(model, condition.right.name)
            inner = copy(scope)
            inner[condition.left.name] = index
            same = CIndexEqual(TC.TabIdentifier(index), TC.TabIdentifier(outer), model.index_set[outer])
            return TC.TabSum(index, condition.right.name,
                TC.TabIf(same, unique_indices(model, expression.when_true, inner), TC.TabNumber(0.0)))
        end
        return TC.TabIf(unique_indices(model, condition, scope), unique_indices(model, expression.when_true, scope),
            unique_indices(model, expression.when_false, scope))
    end
    return expression
end

function has_variable(model::Model, expression)
    expression isa TC.TabIdentifier && return haskey(model.variable_number, expression.name)
    expression isa TC.TabCall && return haskey(model.variable_number, expression.name) ||
        any(argument -> has_variable(model, argument), expression.arguments)
    expression isa TC.TabUnary && return has_variable(model, expression.operand)
    expression isa TC.TabBinary &&
        return has_variable(model, expression.left) || has_variable(model, expression.right)
    expression isa TC.TabSum && return has_variable(model, expression.body)
    expression isa TC.TabIf && return has_variable(model, expression.condition) ||
        has_variable(model, expression.when_true) || has_variable(model, expression.when_false)
    return false
end

scaled(term::Term, factor) =
    Term(term.sums, term.conditions, product(factor, term.coefficient), term.variable, term.arguments)

"The terms of an expression that is linear in the variables."
function linear_terms(model::Model, expression, where)
    if !has_variable(model, expression)
        is_number(expression, 0.0) && return Term[]
        error("$where: a part without a variable stands alone in the equation; the equations of the model must ",
            "be linear in its variables, without a constant")
    end
    if expression isa TC.TabIdentifier
        return [Term(Tuple{String,String}[], TC.TabExpr[], TC.TabNumber(1.0), expression.name, TC.TabExpr[])]
    elseif expression isa TC.TabCall
        number = get(model.variable_number, expression.name, 0)
        number > 0 || error("$where: a variable is used as an argument of $(expression.name)")
        length(expression.arguments) == length(model.variables[number].qualifiers) || error(
            "$where: $(expression.name) has $(length(expression.arguments)) arguments; it is declared with ",
            length(model.variables[number].qualifiers))
        for argument in expression.arguments
            argument isa Union{TC.TabIdentifier,CElement} || error(
                "$where: an argument of the variable $(expression.name) is neither an index nor an element")
        end
        return [Term(Tuple{String,String}[], TC.TabExpr[], TC.TabNumber(1.0), expression.name,
            copy(expression.arguments))]
    elseif expression isa TC.TabUnary
        terms = linear_terms(model, expression.operand, where)
        return expression.operator == :- ? [scaled(term, TC.TabNumber(-1.0)) for term in terms] : terms
    elseif expression isa TC.TabBinary
        operator = expression.operator
        if operator == :+ || operator == :-
            left = has_variable(model, expression.left) || !is_number(expression.left, 0.0) ?
                linear_terms(model, expression.left, where) : Term[]
            right = linear_terms(model, expression.right, where)
            operator == :- && (right = [scaled(term, TC.TabNumber(-1.0)) for term in right])
            return vcat(left, right)
        elseif operator == :*
            left_has, right_has = has_variable(model, expression.left), has_variable(model, expression.right)
            left_has && right_has && error("$where: two variables are multiplied; the equations of the model ",
                "must be linear in its variables")
            factor, rest = left_has ? (expression.right, expression.left) : (expression.left, expression.right)
            return [scaled(term, factor) for term in linear_terms(model, rest, where)]
        elseif operator == :/
            has_variable(model, expression.right) && error("$where: a variable is divided by; the equations of ",
                "the model must be linear in its variables")
            return [Term(term.sums, term.conditions, quotient(term.coefficient, expression.right), term.variable,
                term.arguments) for term in linear_terms(model, expression.left, where)]
        end
        error("$where: the operator $operator is applied to a variable")
    elseif expression isa TC.TabSum
        return [Term(vcat([(expression.index, expression.set_name)], term.sums), term.conditions,
            term.coefficient, term.variable, term.arguments)
            for term in linear_terms(model, expression.body, where)]
    elseif expression isa TC.TabIf
        has_variable(model, expression.condition) && error("$where: a variable is used in a condition")
        has_variable(model, expression.when_false) && error("$where: IF[...] with variables in its third part ",
            "is not provided for")
        is_number(expression.when_false, 0.0) || error("$where: IF[...] with a third part beside variables")
        return [Term(term.sums, vcat(TC.TabExpr[expression.condition], term.conditions), term.coefficient,
            term.variable, term.arguments) for term in linear_terms(model, expression.when_true, where)]
    end
    error("$where: cannot read this part of the equation")
end

"The model as read from its text, before the condensation."
function read_model(tab_source::AbstractString)
    program = TC.parse_tab_program(tab_source)
    sets = read_sets(tab_source)
    model = Model(sets, Dict(lowercase(name) => number for (number, (name, _)) in pairs(sets)),
        program.coefficients, Dict(item.name => number for (number, item) in pairs(program.coefficients)),
        program.variables, Dict(item.name => number for (number, item) in pairs(program.variables)),
        LinearEquation[], Dict{String,Int}(), Set{String}(), Backsolve[], Dict{String,String}(),
        read_spelling(tab_source), 0, Tuple{String,Vector{String},TC.TabExpr}[], Dict{String,String}())
    length(model.set_number) == length(sets) || error("a set is declared twice in the model file")
    length(model.variable_number) == length(program.variables) || error("a variable is declared twice")
    for (kind, items) in (("coefficient", program.coefficients), ("variable", program.variables))
        for item in items, qualifier in item.qualifiers
            haskey(model.set_number, qualifier.set_name) || error("the $kind $(item.name) ranges over the set ",
                qualifier.set_name, ", which the model file does not declare")
            qualifier.condition === nothing || error("the $kind $(item.name) is declared with a condition on ",
                "an index; not provided for")
        end
    end
    for equation in program.equations
        where = "equation $(get(model.spelling, equation.name, equation.name))"
        scope = Dict{String,String}()
        qualifiers = Tuple{String,String}[]
        for qualifier in equation.qualifiers
            qualifier.condition === nothing || error("$where: a condition on an index of the equation is not ",
                "provided for")
            haskey(model.set_number, qualifier.set_name) || error("$where: unknown set $(qualifier.set_name)")
            index = fresh!(model, qualifier.set_name)
            scope[qualifier.index] = index
            push!(qualifiers, (index, qualifier.set_name))
        end
        expression = try
            unique_indices(model, equation.expression, scope)
        catch problem
            problem isa ErrorException || rethrow()
            error("$where: ", problem.msg)
        end
        haskey(model.equation_number, equation.name) && error("$where is declared twice")
        push!(model.equations, LinearEquation(equation.name, qualifiers, linear_terms(model, expression, where)))
        model.equation_number[equation.name] = length(model.equations)
    end
    return model
end

# ---------------------------------------------------------------------------------------------------------------
# The condensation
# ---------------------------------------------------------------------------------------------------------------

function substitute_variable!(model::Model, variable, equation_name)
    shown(name) = get(model.spelling, name, name)
    where = "substitution of $(shown(variable)) with $(shown(equation_name))"
    haskey(model.variable_number, variable) || error("$where: the model has no variable of that name")
    haskey(model.equation_number, equation_name) || error("$where: the model has no equation of that name")
    equation_name in model.removed && error("$where: the equation was used for an earlier substitution")
    equation = model.equations[model.equation_number[equation_name]]
    own = [term for term in equation.terms if term.variable == variable]
    others = [term for term in equation.terms if term.variable != variable]
    isempty(own) && error("$where: the variable is not in the equation")
    indices = [index for (index, _) in equation.qualifiers]
    for term in own
        isempty(term.sums) || error("$where: the variable stands inside a sum in the equation")
        names = [argument isa TC.TabIdentifier ? argument.name : "" for argument in term.arguments]
        (sort(names) == sort(indices) && allunique(names)) || error("$where: the arguments of the variable in ",
            "the equation must be the indices of the equation, each once")
        names == [argument.name for argument in own[1].arguments] || error("$where: the variable is in the ",
            "equation with its arguments in two different orders")
    end
    arguments = String[argument.name for argument in own[1].arguments]
    declared = [qualifier.set_name for qualifier in model.variables[model.variable_number[variable]].qualifiers]
    declared == [model.index_set[index] for index in arguments] || error("$where: the equation must range over ",
        "the sets of the variable (", join(declared, ", "), ")")
    # the coefficient of the variable in its equation: the sum over the places where it stands, each with the
    # conditions it stands under
    divisor = guarded_coefficient(own[1])
    for term in own[2:end]
        divisor = TC.TabBinary(:+, divisor, guarded_coefficient(term))
    end
    # one over it is worked out once, as a coefficient of its own, unless it is a number
    share = if divisor isa TC.TabNumber
        coefficient -> negative(quotient(coefficient, divisor))
    else
        one_over = kept_short!(model, TC.TabBinary(:/, TC.TabNumber(1.0), divisor); always=true)
        coefficient -> negative(product(coefficient, one_over))
    end
    solved = merged(model, [Term(term.sums, term.conditions, share(term.coefficient), term.variable,
        term.arguments) for term in others])
    push!(model.backsolves, Backsolve(equation_name, variable, equation.qualifiers, arguments, solved))
    push!(model.removed, equation_name)
    for other in model.equations
        other.name in model.removed && continue
        any(term -> term.variable == variable, other.terms) || continue
        terms = Term[]
        for term in other.terms
            if term.variable != variable
                push!(terms, term)
                continue
            end
            for part in solved
                map = Dict{String,TC.TabExpr}(index => argument for (index, argument) in zip(arguments, term.arguments))
                sums = copy(term.sums)
                inner = copy(part.sums)
                foreach(condition -> sum_indices!(inner, condition), part.conditions)
                sum_indices!(inner, part.coefficient)
                for (index, set_name) in inner
                    renamed = fresh!(model, set_name)
                    map[index] = TC.TabIdentifier(renamed)
                end
                for (index, _) in part.sums
                    push!(sums, (map[index].name, model.index_set[map[index].name]))
                end
                push!(terms, Term(sums,
                    vcat(term.conditions, TC.TabExpr[substitute(condition, map) for condition in part.conditions]),
                    product(term.coefficient, substitute(part.coefficient, map)), part.variable,
                    TC.TabExpr[substitute(argument, map) for argument in part.arguments]))
            end
        end
        other.terms = merged(model, terms)
    end
    return model
end

"Read the model file, leave out and substitute as the condensation file says."
function condense(tab_source::AbstractString, sti_source::AbstractString)
    model = read_model(tab_source)
    sti = TC.parse_tab_sti(sti_source)
    omitted = Set(sti.omitted)
    for name in omitted
        haskey(model.variable_number, name) || error("the condensation file omits $name; the model has no ",
            "variable of that name")
    end
    for equation in model.equations
        filter!(term -> !(term.variable in omitted), equation.terms)
        equation.terms = merged(model, equation.terms)
    end
    for substitution in sti.substitutions
        substitution.variable in omitted && error("the condensation file omits and substitutes ",
            substitution.variable)
        substitute_variable!(model, substitution.variable, substitution.equation)
    end
    return model, sti
end

# ---------------------------------------------------------------------------------------------------------------
# Writing the result as the readers of the solver read it
# ---------------------------------------------------------------------------------------------------------------

mutable struct Numbering
    model::Model
    numbers::Dict{String,Int}
    open::Set{String}                             # the indices of the loops and sums being written
end

Numbering(model::Model) = Numbering(model, Dict{String,Int}(), Set{String}())

"An index that is opened while it is open already would be read as the outer one: never written."
function open_index!(numbering::Numbering, index)
    index in numbering.open && error("the condensation went wrong: an index is used for two sums at once ",
        "(please report this with the model file and the condensation file)")
    push!(numbering.open, index)
    return index_number!(numbering, index)
end

function index_number!(numbering::Numbering, index)
    return get!(numbering.numbers, index) do
        length(numbering.numbers) + 1
    end
end

function index_tokens(numbering::Numbering, argument)
    model = numbering.model
    if argument isa TC.TabIdentifier
        haskey(model.index_set, argument.name) || error("\"$(argument.name)\" is used as an index and is none")
        return ["I$(index_number!(numbering, argument.name))"]
    elseif argument isa CElement
        number = model.set_number[argument.set_name]
        position = findfirst(item -> lowercase(item) == argument.label, model.sets[number][2])
        return ["E$position", "S$number"]
    end
    error("an argument is neither an index nor an element")
end

real_token(value) = "R" * repr(Float64(value))

primary(tokens, expression) =
    expression isa Union{TC.TabBinary,CIndexEqual} ? vcat(["O("], tokens, ["O)"]) : tokens

const OPERATOR_TOKENS = Dict(:+ => "OR+", :- => "OR-", :* => "O*", :/ => "O/", :and => "OAND", :eq => "OEQ",
    :ne => "ONE", :gt => "OGT", :ge => "OGE", :lt => "OLT")

function expression_tokens(numbering::Numbering, expression)
    model = numbering.model
    if expression isa TC.TabNumber
        expression.value < 0 && return ["ORN", real_token(-expression.value)]
        return [real_token(expression.value)]
    elseif expression isa TC.TabIdentifier
        number = get(model.coefficient_number, expression.name, 0)
        number > 0 || error("\"$(expression.name)\" in an equation is not a coefficient of the model")
        isempty(model.coefficients[number].qualifiers) || error("the coefficient $(expression.name) is used ",
            "without its arguments")
        return ["C$number"]
    elseif expression isa TC.TabCall
        if expression.name == "loge"
            length(expression.arguments) == 1 || error("loge takes one argument")
            return vcat(["fLOGE", "O(", "XBFA"], expression_tokens(numbering, expression.arguments[1]),
                ["XEFA", "O)"])
        end
        number = get(model.coefficient_number, expression.name, 0)
        number > 0 || error("\"$(expression.name)\" in an equation is not a coefficient of the model")
        length(expression.arguments) == length(model.coefficients[number].qualifiers) || error(
            "the coefficient $(expression.name) is used with the wrong number of arguments")
        tokens = ["C$number"]
        foreach(argument -> append!(tokens, index_tokens(numbering, argument)), expression.arguments)
        return tokens
    elseif expression isa TC.TabUnary
        operand = primary(expression_tokens(numbering, expression.operand), expression.operand)
        return expression.operator == :- ? vcat(["ORN"], operand) : operand
    elseif expression isa TC.TabBinary
        operator, left, right = expression.operator, expression.left, expression.right
        operator == :le && ((operator, left, right) = (:ge, right, left))
        haskey(OPERATOR_TOKENS, operator) || error("the operator $operator in an equation is not provided for")
        return vcat(primary(expression_tokens(numbering, left), left), [OPERATOR_TOKENS[operator]],
            primary(expression_tokens(numbering, right), right))
    elseif expression isa TC.TabSum
        number = open_index!(numbering, expression.index)
        tokens = vcat(["XRSU", "I$number", "S$(model.set_number[expression.set_name])"],
            expression_tokens(numbering, expression.body), ["XESU"])
        delete!(numbering.open, expression.index)
        return tokens
    elseif expression isa TC.TabIf
        when = vcat(["OBCE", "XBCO"], expression_tokens(numbering, expression.condition), ["XECO"],
            expression_tokens(numbering, expression.when_true), ["OECE"])
        is_number(expression.when_false, 0.0) && return when
        # the third part where the condition fails: all of it, less what the condition lets through
        otherwise = expression_tokens(numbering, expression.when_false)
        return vcat(when, ["OR+"], primary(otherwise, expression.when_false), ["OR-", "OBCE", "XBCO"],
            expression_tokens(numbering, expression.condition), ["XECO"], otherwise, ["OECE"])
    elseif expression isa CIndexEqual
        set = "S$(model.set_number[expression.set_name])"
        return vcat(["p"], index_tokens(numbering, expression.left), [set, "OEQ", "p"],
            index_tokens(numbering, expression.right), [set])
    end
    error("cannot write this part of an equation")
end

"The coefficient of a term with its conditions."
function guarded_coefficient(term::Term)
    isempty(term.conditions) && return term.coefficient
    return TC.TabIf(all_conditions(term.conditions), term.coefficient, TC.TabNumber(0.0))
end

function loop_tokens(numbering::Numbering, opener, loops)
    tokens = String[]
    for (index, set_name) in loops
        append!(tokens, [opener, "I$(open_index!(numbering, index))", "S$(numbering.model.set_number[set_name])"])
    end
    return tokens
end

function variable_tokens(numbering::Numbering, term::Term)
    tokens = ["V$(numbering.model.variable_number[term.variable])"]
    foreach(argument -> append!(tokens, index_tokens(numbering, argument)), term.arguments)
    return tokens
end

"""
The order of the rows of an equation: the index written first in the equation runs fastest, as in TABLO's files.
With the same order the matrix is TABLO's entry for entry, and so is its factor.
"""
row_loops(equation::LinearEquation) = reverse(equation.qualifiers)

function block_tokens(model::Model, equation::LinearEquation, terms)
    numbering = Numbering(model)
    tokens = vcat(["OBEQ"], loop_tokens(numbering, "OALL", row_loops(equation)))
    for (position, term) in pairs(terms)
        position > 1 && push!(tokens, "OV+")
        append!(tokens, loop_tokens(numbering, "XVSU", term.sums))
        coefficient = guarded_coefficient(term)
        append!(tokens, primary(expression_tokens(numbering, coefficient), coefficient))
        push!(tokens, "OSM")
        append!(tokens, variable_tokens(numbering, term))
        append!(tokens, fill("XESU", length(term.sums)))
        foreach(item -> delete!(numbering.open, item[1]), term.sums)
    end
    append!(tokens, fill("XEAL", length(equation.qualifiers)))
    push!(tokens, "OEEQ")
    return tokens
end

function backsolve_tokens(model::Model, backsolve::Backsolve)
    numbering = Numbering(model)
    tokens = vcat(["OBEQ"], loop_tokens(numbering, "OALL", backsolve.qualifiers))
    push!(tokens, "V$(model.variable_number[backsolve.variable])")
    foreach(index -> push!(tokens, "I$(index_number!(numbering, index))"), backsolve.arguments)
    push!(tokens, "O:=")
    isempty(backsolve.terms) && push!(tokens, real_token(0.0))
    for (position, term) in pairs(backsolve.terms)
        position > 1 && push!(tokens, "OR+")
        append!(tokens, loop_tokens(numbering, "XRSU", term.sums))
        coefficient = guarded_coefficient(term)
        append!(tokens, primary(expression_tokens(numbering, coefficient), coefficient))
        push!(tokens, "O*")
        append!(tokens, variable_tokens(numbering, term))
        append!(tokens, fill("XESU", length(term.sums)))
        foreach(item -> delete!(numbering.open, item[1]), term.sums)
    end
    append!(tokens, fill("XEAL", length(backsolve.qualifiers)))
    push!(tokens, "OEEQ")
    return tokens
end

"""
A block that is one number or one coefficient times the variable, with every index of the equation and of the
sums among the arguments of the two: the form of the constant factors of the second file.
"""
function plain_block(model::Model, equation::LinearEquation, terms)
    length(terms) == 1 || return nothing
    term = only(terms)
    isempty(term.conditions) || return nothing
    coefficient, sign = term.coefficient, 1
    coefficient isa TC.TabUnary && coefficient.operator == :- && ((coefficient, sign) = (coefficient.operand, -1))
    local_indices = vcat([index for (index, _) in row_loops(equation)], [index for (index, _) in term.sums])
    positions(arguments) = all(argument -> argument isa TC.TabIdentifier, arguments) ?
        Int32[something(findfirst(==(argument.name), local_indices), 0) for argument in arguments] : nothing
    variable_positions = positions(term.arguments)
    (variable_positions === nothing || any(iszero, variable_positions)) && return nothing
    if coefficient isa TC.TabNumber
        value, number, coefficient_positions = coefficient.value, 0, Int32[]
    elseif coefficient isa TC.TabIdentifier || coefficient isa TC.TabCall
        number = get(model.coefficient_number, coefficient.name, 0)
        number > 0 || return nothing
        coefficient_positions = positions(coefficient isa TC.TabCall ? coefficient.arguments : TC.TabExpr[])
        (coefficient_positions === nothing || any(iszero, coefficient_positions)) && return nothing
        value = 0.0
    else
        return nothing
    end
    sort(unique(vcat(variable_positions, coefficient_positions))) == 1:length(local_indices) || return nothing
    return (sign=sign * (value < 0 ? -1 : 1), value=abs(value), coefficient=number,
        free=[model.set_number[set_name] for (_, set_name) in row_loops(equation)],
        sums=[model.set_number[set_name] for (_, set_name) in term.sums],
        variable_positions=variable_positions, coefficient_positions=coefficient_positions)
end

function formula_tokens(model::Model, name, indices, expression)
    numbering = Numbering(model)
    loops = [(index, model.index_set[index]) for index in indices]
    tokens = vcat(["OBFM"], loop_tokens(numbering, "OALL", loops), ["C$(model.coefficient_number[name])"])
    foreach(index -> push!(tokens, "I$(index_number!(numbering, index))"), indices)
    push!(tokens, "O:=")
    append!(tokens, expression_tokens(numbering, expression))
    append!(tokens, fill("XEAL", length(loops)))
    push!(tokens, "OEFM")
    return tokens
end

# --- the records of the two files -------------------------------------------------------------------------------

function record!(io, payload::Vector{UInt8})
    write(io, Int32(length(payload)))
    write(io, payload)
    write(io, Int32(length(payload)))
    return nothing
end

record!(io, text::AbstractString) = record!(io, Vector{UInt8}(codeunits(text)))

integers(values) = collect(reinterpret(UInt8, Int32[Int32(value) for value in values]))

function field_head!(io, header, datatype, dimensions)
    length(header) <= 4 || error("header $header is longer than four characters")
    record!(io, rpad(header, 4))
    record!(io, vcat(Vector{UInt8}(codeunits("    " * datatype * "FULL")), fill(0x20, 74), integers(dimensions)))
    return nothing
end

function strings_field!(io, header, values)
    width = max(1, maximum(ncodeunits, values; init=1))
    field_head!(io, header, "1C", (length(values), width))
    isempty(values) && return nothing
    payload = fill(0x20, 16)
    for value in values
        append!(payload, codeunits(value))
        append!(payload, fill(0x20, width - ncodeunits(value)))
    end
    record!(io, payload)
    return nothing
end

function integers_field!(io, header, values)
    field_head!(io, header, "2I", (length(values), 1))
    isempty(values) && return nothing
    record!(io, vcat(fill(0x20, 32), integers(values)))
    return nothing
end

function items_record!(io, items)
    payload = vcat(fill(0x20, 16), integers((length(items),)), fill(0x20, 12))
    for item in items
        append!(payload, integers((ncodeunits(item),)))
        append!(payload, codeunits(item))
    end
    record!(io, payload)
    return nothing
end

function recipe!(io, name, tokens)
    record!(io, "    HNAM"); record!(io, "    ----"); record!(io, "    ----")
    items_record!(io, [name])
    record!(io, "    DATA"); record!(io, "    ----"); record!(io, "    ----")
    items_record!(io, tokens)
    record!(io, "    END ")
    return nothing
end

function layout_fields!(io, model::Model, headers, names, set_lists)
    strings_field!(io, headers[1], names)
    integers_field!(io, headers[2], length.(set_lists))
    integers_field!(io, headers[3], [model.set_number[set_name] for sets in set_lists for set_name in sets])
    return nothing
end

"Stored in the table file; raise it when a change of this file changes what is written, so that it is written anew."
const CONDENSATION_VERSION = 1

"The solver takes the formulas of the first file from this number on as those made by the condensation."
const FIRST_GENERATED_FORMULA = 310

"""
Write the condensed model as the two files the solver reads (`table_path` in the place of `gtapv7.axt`,
`statements_path` in the place of `gtapv7.axs`).  The model file and the condensation file are stored in the
first, as TABLO stores them, so that the solver can tell when one of them has changed since.
"""
function write_condensed(model::Model, table_path, statements_path, tab_source, sti_source)
    shown(name) = get(model.spelling, name, name)
    blocks = Tuple{Int,Int,Vector{String}}[]
    constants = NamedTuple[]
    for (equation_number, equation) in pairs(model.equations)
        equation.name in model.removed && continue
        isempty(equation.terms) && error("nothing is left of the equation $(shown(equation.name)) after the ",
            "condensation")
        grouped = Dict{String,Vector{Term}}()
        order = String[]
        for term in merged(model, equation.terms)
            haskey(grouped, term.variable) || push!(order, term.variable)
            push!(get!(() -> Term[], grouped, term.variable), term)
        end
        for variable in order
            variable_number = model.variable_number[variable]
            constant = plain_block(model, equation, grouped[variable])
            if constant === nothing
                push!(blocks, (equation_number, variable_number, block_tokens(model, equation, grouped[variable])))
            else
                push!(constants, (equation=equation_number, variable=variable_number, constant...))
            end
        end
    end
    isempty(constants) && error("the condensed model has no block that is a number or a coefficient times a ",
        "variable; the second file of the solver cannot be written")
    # the tokens of the backsolves and of the formulas are made before the layouts are written: making them can
    # no longer add a coefficient, but the order is the safe one
    backsolves = [("BSE$(model.equation_number[backsolve.equation])V$(model.variable_number[backsolve.variable])",
        backsolve_tokens(model, backsolve)) for backsolve in model.backsolves]
    formulas = [formula_tokens(model, name, indices, expression) for (name, indices, expression) in model.generated]

    open(table_path, "w") do io
        strings_field!(io, "STNM", [name for (name, _) in model.sets])
        integers_field!(io, "SSZ", [length(elements) for (_, elements) in model.sets])
        addresses, next = Int[], 1
        for (_, elements) in model.sets
            push!(addresses, isempty(elements) ? 0 : next)
            next += length(elements)
        end
        integers_field!(io, "ELAD", addresses)
        strings_field!(io, "STEL", [element for (_, elements) in model.sets for element in elements])
        layout_fields!(io, model, ("CSNM", "CNIN", "CSTN"), [shown(item.name) for item in model.coefficients],
            [[qualifier.set_name for qualifier in item.qualifiers] for item in model.coefficients])
        layout_fields!(io, model, ("VCNM", "VNIN", "VSTN"), [shown(item.name) for item in model.variables],
            [[qualifier.set_name for qualifier in item.qualifiers] for item in model.variables])
        layout_fields!(io, model, ("EQNM", "ENIN", "ESTN"), [shown(item.name) for item in model.equations],
            [[set_name for (_, set_name) in item.qualifiers] for item in model.equations])
        strings_field!(io, "FMIN", fill("n", FIRST_GENERATED_FORMULA - 1 + length(formulas)))
        integers_field!(io, "XXVN", (0,))
        integers_field!(io, "JCVN", (CONDENSATION_VERSION,))
        strings_field!(io, "TBFL", String.(split(replace(tab_source, "\r\n" => "\n"), '\n')))
        strings_field!(io, "STFL", String.(split(replace(sti_source, "\r\n" => "\n"), '\n')))
        for number in 1:(FIRST_GENERATED_FORMULA - 1)
            recipe!(io, "FM$number", ["UNUSED"])
        end
        for (position, tokens) in pairs(formulas)
            recipe!(io, "FM$(FIRST_GENERATED_FORMULA - 1 + position)", tokens)
        end
        for (equation_number, variable_number, tokens) in blocks
            recipe!(io, "SME$(equation_number)V$(variable_number)", tokens)
        end
        for (name, tokens) in backsolves
            recipe!(io, name, tokens)
        end
    end

    open(statements_path, "w") do io
        for constant in constants
            kind = constant.coefficient == 0 ? "rc" : "cf"
            literal = constant.coefficient == 0 ? repr(Float64(constant.value)) : ""
            ncodeunits(literal) <= 20 || error("a number of the model is too long to write: $literal")
            record!(io, "    sf")
            record!(io, vcat(Vector{UInt8}(codeunits("    ")), integers((constant.equation, constant.variable)),
                Vector{UInt8}(codeunits(kind)), integers((constant.coefficient,))))
            local_sets = vcat(constant.free, constant.sums)
            record!(io, vcat(Vector{UInt8}(codeunits("    " * (constant.sign < 0 ? "-" : "+") * kind)),
                integers((ncodeunits(literal),)), Vector{UInt8}(codeunits(rpad(literal, 20))),
                integers(vcat(constant.equation, length(constant.free), length(constant.sums), length(local_sets),
                    local_sets, constant.variable, constant.variable_positions, constant.coefficient, 0, 0))))
            constant.coefficient == 0 ||
                record!(io, vcat(Vector{UInt8}(codeunits("    ")), integers(constant.coefficient_positions)))
        end
    end
    return (blocks=length(blocks), constants=length(constants), backsolves=length(model.backsolves),
        formulas=length(formulas),
        terms=sum(length(equation.terms) for equation in model.equations if !(equation.name in model.removed)))
end

"Condense the model of a folder (`gtapv7.tab`, `gtapv7.sti`) and write the two files."
function condense_files(tab_path, sti_path, table_path, statements_path)
    tab_source, sti_source = read(tab_path, String), read(sti_path, String)
    model, _ = condense(tab_source, sti_source)
    return write_condensed(model, table_path, statements_path, tab_source, sti_source)
end

export condense, condense_files, read_model, write_condensed, CONDENSATION_VERSION

end
