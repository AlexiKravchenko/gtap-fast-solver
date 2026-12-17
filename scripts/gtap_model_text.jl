module GTAPModelText

# What a model file says beyond its equations, and what of it the solver cannot follow.
#
# The solver has rules of the standard GTAP model, version 7, written out by hand: the data are carried forward by
# that model's Update statements (gtap_nonlinear_state.jl), and the equivalent variation with its contributions is
# corrected after each linear solve, because the coefficients it is made of are worked out again from their initial
# formulas at every refresh.  For the standard model this is exact.  A model of the user's own has the same Update
# statements and, beside them, anything its author wrote; there the solver goes by the text (`own_text` of the
# provider, gtap_native_condensed.jl):
#   - a variable is a change or a percentage as it is declared (change_variables), not by its name.  This holds for
#     the standard model too, whose names happen to say the same;
#   - a formula marked (initial) is worked out once, from the data before the simulation;
#   - the equations have the values that the coefficients have after all reads and formulas of the file, as in GEMPACK: a
#     formula counts wherever it stands (formulas_in_force), and a Read replaces what a formula before it gave
#     (replaced_by_reads);
#   - a coefficient moves during a run when the file has an Update statement for it, and only then;
#   - the equations of the welfare block are solved with the coefficients that the run has carried to that point, so
#     that an equation of the user's own may read the equivalent variation or its contributions.
#
# What the solver has of the standard model in its own code has to be in the model file as the standard model has it: the
# Update statements, where the data they move are read from and over which sets they range (check_updates, check_reads,
# check_declarations), and the sets that the solver works out itself (check_sets).
#
# What the solver cannot do it refuses here, with the line (check_model), where it used to go on and give wrong
# numbers: a change of what is named above, an Update statement that the standard model does not have, a set that it
# cannot fill, a formula that uses a coefficient before it has its values (check_order), levels variables and equations, a
# coefficient read from another file than the database, a statement without its keyword, a statement it does not know.
#
# Needs gtap_tab_compiler.jl loaded first.  Used by the launchers before a process is started, and by the solver.

using SHA
using ..GTAPTabCompiler
const TC = GTAPTabCompiler

export is_standard, check_model, change_variables, is_initial, updated_coefficients, welfare_section_kept
export program_in_force, optional_reads, check_indices, failed_assertions, own_equations_and_formulas
export own_welfare_equations

const STANDARD_MODEL = normpath(joinpath(@__DIR__, "..", "model", "gtapv7.tab"))
"The file model\\gtapv7.tab as it comes with the solver, byte for byte."
const STANDARD_FILE_SHA256 = "bbff19fdfaaed0615f736b377d57c1a534958850de24d328dad1236456243b1c"
"Its statements, without comments, labels, blanks and case: the same for a copy that differs in those alone."
const STANDARD_TEXT_SHA256 = "a1618d44de13f72f7118f42de1edc0cac747647711a2532d9f382eaa8cd7c4d4"

"""
    model_statements(source) -> [(keyword, given, body, text, line)]

The statements of a model file in their order.  `keyword`: the one it begins with (lower case) or, when it begins with
none (`given` is false), that of the statement before it, which TABLO lets it share.  `body`: what follows the keyword.
`text`: the whole statement without blanks and case, by which two are compared.  `line`: where it begins.
"""
function model_statements(source::AbstractString)
    lines_only(found) = " " * "\n"^count(==('\n'), found)                  # so that the lines can still be counted
    clean = replace(replace(String(source), "\r\n" => "\n"), r"(?s)!.*?!" => lines_only)
    clean = replace(clean, r"(?s)#.*?#" => lines_only)
    found = NamedTuple{(:keyword, :given, :body, :text, :line),Tuple{String,Bool,String,String,Int}}[]
    line, mode = 1, ""
    for piece in eachsplit(clean, ';')
        opening = findfirst(!isspace, piece)
        if opening !== nothing
            keyword, rest = TC._tab_leading_keyword(piece)
            keyword === nothing || (mode = keyword)
            push!(found, (keyword=mode, given=keyword !== nothing, body=String(strip(rest)),
                text=lowercase(replace(piece, r"\s+" => "")),
                line=line + count(==('\n'), SubString(piece, 1, prevind(piece, opening)))))
        end
        line += count(==('\n'), piece)
    end
    return found
end

text_digest(source) = bytes2hex(sha256(join((statement.text for statement in model_statements(source)), ';')))

"Whether a model file is that of the standard model; comments, labels, blanks and case do not count."
function is_standard(path::AbstractString)
    bytes = read(path)
    bytes2hex(sha256(bytes)) == STANDARD_FILE_SHA256 && return true
    return text_digest(String(bytes)) == STANDARD_TEXT_SHA256
end

"The statements of the standard model, which a model of the user's own is held against."
function standard_statements()
    source = isfile(STANDARD_MODEL) ? read(STANDARD_MODEL, String) : ""
    text_digest(source) == STANDARD_TEXT_SHA256 || error("$STANDARD_MODEL is not the model file that comes with the ",
        "solver, which it needs to see what a model of your own changes: restore the folder model\\ from the repository, ",
        "and keep your own model in a folder of its own")
    return model_statements(source)
end

"""
    differences(own, standard) -> (added, removed)

The statements of `own` that `standard` does not have, and those of `standard` that `own` does not have.  A statement that
was changed is in both.  The order does not count.
"""
function differences(own, standard)
    key(statement) = (statement.keyword, statement.text)
    left = Dict{Tuple{String,String},Int}()
    foreach(statement -> left[key(statement)] = get(left, key(statement), 0) + 1, standard)
    added = filter(own) do statement
        there = get(left, key(statement), 0)
        there > 0 && (left[key(statement)] = there - 1)
        return there == 0
    end
    removed = filter(standard) do statement
        there = get(left, key(statement), 0)
        there > 0 && (left[key(statement)] = there - 1)
        return there > 0
    end
    return added, removed
end

"The qualifiers of a statement that are not about its indices, one by one in lower case, and what follows them."
function qualifiers_of(statement)
    _, options, rest = TC.consume_tab_prefix_groups(statement.body)
    return String[strip(part) for option in options for part in split(option, ',')], rest
end

"The name that a statement declares or gives values to: the first after its qualifiers (lower case)."
function target_of(statement)
    name = match(r"^\s*([A-Za-z][A-Za-z0-9_]*)", last(qualifiers_of(statement)))
    return name === nothing ? "" : lowercase(name[1])
end

has_option(item, wanted) = any(option -> any(part -> strip(part) == wanted, eachsplit(option, ',')), item.options)

"The variables of a parsed model file that are declared as changes, `(change)`; all others are percentage changes."
change_variables(program::TC.TabProgram) = Set{String}(item.name for item in program.variables if has_option(item, "change"))

"The coefficients of a model file that have an Update statement: the ones that move during a simulation."
updated_coefficients(path::AbstractString) =
    Set{String}(target_of(statement) for statement in model_statements(read(path, String)) if statement.keyword == "update")

"Whether a formula is marked (initial): worked out once, before the simulation."
is_initial(formula::TC.TabAssignment) = has_option(formula, "initial")

shown(statement) = (line = uppercasefirst(replace((statement.given ? statement.keyword * " " : "") * statement.body,
    r"\s+" => " ")); length(line) > 160 ? first(line, 160) * " ..." : line)

# what a statement can be marked with beside its indices
const KNOWN_QUALIFIERS = Dict("variable" => r"^(change|percent_change|linear|orig_level\s*=.*|(ge|gt|le|lt)\s.*)$",
    "equation" => r"^linear$", "formula" => r"^(initial|always)$",
    "coefficient" => r"^(parameter|non_parameter|real|(ge|gt|le|lt)\s.*)$", "read" => r"^ifheaderexists$",
    "set" => r"^non_intertemporal$", "zerodivide" => r"^zero_by_zero$")
# what is added where a qualifier is refused
const QUALIFIER_HINTS = ["default" => ": write the qualifier that is meant with each statement.",
    "integer" => ": it works in real numbers, so leave it out.",
    "nonzero_by_zero" => ": it has one default for a division by zero, whatever is divided."]
const CONDENSING = ("omit", "substitute", "backsolve")
# what begins with a word that is no keyword: that word, then a name or a qualifier (`Equaton E_X (all,r,REG) ...`).  A
# statement that leaves its keyword to the one before begins with a qualifier or with its name, and a name is followed by
# an operator, or by `from`, `to` or `is`
const UNKNOWN_KEYWORD =
    r"^[A-Za-z_]+\s+((?!(from|to|is)\b)[A-Za-z_]|\(\s*(all|levels|linear|change|initial|always|parameter|new|default)\b)"i
# the statements that mean something to the solver; the others write, check and name files
const READ_KEYWORDS = ("variable", "equation", "coefficient", "read", "update", "set", "subset", "mapping", "zerodivide")
# those in which a set says what something ranges over
const RANGING_KEYWORDS = ("variable", "equation", "coefficient", "formula")
# the sets that the solver works out itself, as the standard model defines them (gtap_runtime_sets, gtap_axt_native.jl)
const STANDARD_SETS = ("reg", "comm", "marg", "acts", "endw", "endwt", "nmrg", "endwm", "endws", "endwms", "endwf", "demd")
const READ_FROM = r"(?is)^\s*[A-Za-z_][A-Za-z0-9_]*\s+from\s+file\s+(gtapdata|gtapparm)\s+header\s+\"[^\"]+\"\s*$"

"The coefficients a formula uses: in its expression and in the conditions on its indices."
function used_by(formula::TC.TabAssignment)
    found = names_in(formula.expression)
    foreach(qualifier -> qualifier.condition === nothing || names_in(qualifier.condition, found), formula.qualifiers)
    return found
end

"""
    formulas_in_force(program) -> places

The formulas of a model file that the equations depend on, by their places among the statements: all up to the last
equation, and of those behind it the ones for a coefficient that the equations or these formulas use.  GEMPACK works the
coefficients of the equations out from the values after all reads and formulas of the file, wherever they stand.
"""
function formulas_in_force(program::TC.TabProgram)
    through = maximum(equation.source_index for equation in program.equations)
    needed = Set{String}()
    foreach(equation -> names_in(equation.expression, needed), program.equations)
    foreach(formula -> formula.source_index <= through && union!(needed, used_by(formula)), program.formulas)
    places = Set{Int64}()
    for formula in Iterators.reverse(program.formulas)
        formula.source_index <= through || formula.target.name in needed || continue
        push!(places, formula.source_index)
        union!(needed, used_by(formula))
    end
    return places
end

"The places of the Read statements among the statements of a model file, by coefficient."
function places_of_reads(statements)
    places = Dict{String,Vector{Int}}()
    for (place, statement) in enumerate(statements)
        statement.keyword == "read" && push!(get!(() -> Int[], places, target_of(statement)), place)
    end
    return places
end

"""
    replaced_by_reads(program, statements) -> [(coefficient, place of the formula)]

The formulas whose values a Read further down replaces: the default of a parameter that the data file may have, as that
of ESUBQ in the standard model.
"""
function replaced_by_reads(program::TC.TabProgram, statements)
    reads = places_of_reads(statements)
    return [(formula.target.name, formula.source_index) for formula in program.formulas
            if any(>(formula.source_index), get(() -> Int[], reads, formula.target.name))]
end

"The coefficients that are read only if the file has their header, `Read (ifheaderexists)`."
optional_reads(path::AbstractString) = Set{String}(target_of(statement) for statement in model_statements(read(path, String))
    if statement.keyword == "read" && "ifheaderexists" in first(qualifiers_of(statement)))

"""
    program_in_force(program, path, given)

A model of the user's own with the formulas that the solver works out: those in force, without the ones whose values a
Read replaces.  `given`: the coefficients that the data files have values for.
"""
function program_in_force(program::TC.TabProgram, path::AbstractString, given)
    places = formulas_in_force(program)
    for (name, place) in replaced_by_reads(program, model_statements(read(path, String)))
        name in given && delete!(places, place)
    end
    return TC.TabProgram(program.coefficients, program.variables,
        [formula for formula in program.formulas if formula.source_index in places], program.equations, program.reads)
end

"""
    check_model(path)

Stops, with the line, on what the model file of a user has and the solver cannot follow.  Nothing is said of the standard
model.  Behind the last equation a file makes its reports, which are GEMPACK's to write; what counts there too is an Update
statement, a condensation, a formula for a coefficient that the equations use, a second declaration, a change of what the
solver has in its own code, and a statement that may be an equation in disguise (a complementarity, a misspelt keyword).
"""
function check_model(path::AbstractString)
    is_standard(path) && return nothing
    source = read(path, String)
    for (number, line) in enumerate(eachsplit(source, '\n'))
        occursin("![[!", line) || occursin("!]]!", line) || continue
        error("line $number of $path: the solver does not read strong comments, ![[! ... !]]!, and would take what stands ",
            "between the two for statements of the model: delete the passage.")
    end
    own, standard = model_statements(source), standard_statements()
    added, removed = differences(own, standard)
    is_equation(statement) = statement.keyword == "equation" || startswith(statement.text, "formula&")
    through = maximum((statement.line for statement in own if is_equation(statement)); init=0)
    counts(statement) = statement.line <= through || statement.keyword == "update"
    refuse(statement, why...) = error("line $(statement.line) of $path: ", why..., "  The statement: `", shown(statement), "`")
    for statement in added
        first_word = lowercase(something(match(r"^[A-Za-z_]+", statement.body), (match="",)).match)
        if statement.given
            # looked at below
        elseif first_word == "complementarity"
            refuse(statement, "the solver has no complementarities.")
        elseif first_word in CONDENSING
            refuse(statement, "the solver takes the condensation from gtapv7.sti, not from the model file.")
        elseif first_word in ("display", "transfer") || (!counts(statement) && first_word in ("loop", "end", "break", "cycle"))
            # the reader (gtap_tab_compiler.jl) has no such word, and takes what follows a formula for another one
            statement.keyword == "formula" || continue
            refuse(statement, "the solver has no use for it and cannot read it behind a Formula: take it out, or move it behind ",
                "a Read, a Write or an Equation.")
        elseif occursin(UNKNOWN_KEYWORD, statement.body)
            refuse(statement, "the solver does not know this statement: is its keyword misspelt?")
        elseif counts(statement) && statement.keyword in READ_KEYWORDS
            refuse(statement, "a statement has to begin with its keyword (Variable, Equation, Coefficient, Read, ...); the ",
                "solver does not read one that leaves it to the statement before.")
        end
        counts(statement) && check_qualifiers(statement, refuse)
    end
    # from its first `postsim` on a file makes its reports, whose formulas would come in with an equation behind them
    reports = findfirst(statement -> statement.keyword == "postsim", own)
    behind = reports === nothing ? nothing : findlast(is_equation, own)
    behind === nothing || behind < reports || refuse(own[behind], "the equation stands behind the reports of the model, which ",
        "begin on line $(own[reports].line) and which the solver does not work out: put new statements above the comment END ",
        "OF GTAP model equations.")
    check_names(own, refuse)
    carried = Set(target_of(statement) for statement in standard if statement.keyword == "update")
    check_updates(path, added, removed, carried, refuse)
    check_reads(path, own, standard, carried, refuse)

    program = TC.parse_tab_program(source)
    isempty(program.equations) && error("$path has no equation")
    places = formulas_in_force(program)
    late = [own[place] for place in places if own[place].line > through]
    foreach(statement -> check_qualifiers(statement, refuse), late)
    used(statement) = counts(statement) || statement in late
    check_sets(path, own, standard, used, refuse)
    check_declarations(path, own, program, standard, refuse)
    check_values(path, filter(used, added), own, program, places, carried, refuse)
    check_order(own, program, places, refuse)
    return nothing
end

function check_qualifiers(statement, refuse)
    startswith(statement.text, "formula&") && refuse(statement, "the solver does not read a formula and an equation in ",
        "one statement: write the formula and the linear equation each by itself.")
    statement.keyword == "mapping" && refuse(statement, "the solver has no mappings between sets.")
    pattern = get(KNOWN_QUALIFIERS, statement.keyword, nothing)
    pattern === nothing && return nothing
    for qualifier in first(qualifiers_of(statement))
        occursin(pattern, qualifier) && continue
        occursin("levels", qualifier) && refuse(statement, "the solver reads linear variables and equations: write ",
            "the variable as a percentage change or a change, and the equation in those.")
        hint = findfirst(item -> startswith(qualifier, first(item)), QUALIFIER_HINTS)
        refuse(statement, "the solver does not know the qualifier ($qualifier)",
            hint === nothing ? "." : last(QUALIFIER_HINTS[hint]))
    end
    return nothing
end

# A name stands for one thing: of two declarations the solver would take the last, for the statements before it too.
function check_names(own, refuse)
    declared = Dict{String,Int}()
    for statement in own
        statement.keyword in ("set", "coefficient", "variable") || continue
        name = target_of(statement)
        isempty(name) && continue
        haskey(declared, name) && refuse(statement, uppercase(name), " is declared already, on line $(declared[name]).")
        declared[name] = statement.line
    end
    return nothing
end

# The data move by the Update statements of the standard model, which the solver has in its code.
function check_updates(path, added, removed, carried, refuse)
    for statement in added
        statement.keyword == "update" || continue
        name = uppercase(target_of(statement))
        lowercase(name) in carried && refuse(statement, "the solver carries $name forward by the Update statement of the ",
            "standard model, and does not follow another one.")
        refuse(statement, "the solver carries no coefficients forward but those of the standard model, by the Update ",
            "statements of that model: $name would keep its first value during the simulation, and every equation that ",
            "reads it would be wrong.  A coefficient that has to move can be made, by a Formula, of coefficients that do ",
            "(INCOME, VDPP, EVFP, ...) and of their values before the simulation, kept by a Formula (initial).")
    end
    for statement in removed
        statement.keyword == "update" || continue
        error("$path does not have this Update statement of the standard model: `", shown(statement), "`.  The solver ",
            "carries that coefficient forward by it, whatever the model file says")
    end
    return nothing
end

# What the solver moves it has by the headers of the standard model, and so do the updated database and the welfare files:
# a coefficient that was read from another header kept its first value.  ENDOWFLAG makes the sets of the mobile, the
# sluggish and the fixed endowments, which the solver works out itself.
function check_reads(path, own, standard, carried, refuse)
    reads(statements, name) = [statement for statement in statements if statement.keyword == "read" && target_of(statement) == name]
    for name in sort!(collect(union(carried, ["endowflag"])))
        mine, theirs = reads(own, name), reads(standard, name)
        [statement.text for statement in mine] == [statement.text for statement in theirs] && continue
        as_standard = isempty(theirs) ? "The standard model gives it its first value by a Formula" :
            "The standard model has `" * shown(only(theirs)) * "`"
        other = findfirst(statement -> !any(item -> item.text == statement.text, theirs), mine)
        other === nothing && error("$path ", isempty(mine) ? "does not read " : "reads more than once ", uppercase(name),
            ", which the solver carries forward from where the standard model has it.  ", as_standard)
        refuse(mine[other], "the solver takes ", uppercase(name), " from where the standard model has it, whatever the model ",
            "file says.  ", as_standard, ": to run other values, put them there in the database.")
    end
    return nothing
end

"The elements that a Set statement lists, or nothing when it says where they come from."
function listed_elements(statement)
    found = match(r"^[A-Za-z][A-Za-z0-9_@]*\s*\(([^()]*)\)\s*$"s, last(qualifiers_of(statement)))
    return found === nothing ? nothing : String.(strip.(split(found[1], ',')))
end

# The sets of the standard model are worked out by the solver itself; of any other it has the elements when the model file
# lists them.  One that it could not fill was empty, and a sum over it zero.
function check_sets(path, own, standard, used, refuse)
    of(statements) = Dict(target_of(statement) => statement for statement in statements if statement.keyword == "set")
    mine, theirs = of(own), of(standard)
    for name in STANDARD_SETS
        as_standard = shown(theirs[name])
        haskey(mine, name) || error("$path does not have the set ", uppercase(name), " of the standard model (`", as_standard,
            "`), which the solver works out itself")
        mine[name].text == theirs[name].text || refuse(mine[name], "the solver works out the set ", uppercase(name), " as the ",
            "standard model defines it, whatever the model file says: `", as_standard, "`.")
    end
    for name in sort!(collect(setdiff(keys(mine), STANDARD_SETS)))
        statement = mine[name]
        elements = listed_elements(statement)
        if elements === nothing
            word = Regex("(?<![A-Za-z0-9_@\"])" * name * "(?![A-Za-z0-9_@\"])", "i")
            place = findfirst(other -> other.keyword in RANGING_KEYWORDS && used(other) && occursin(word, other.body), own)
            place === nothing && continue
            refuse(statement, "the solver cannot work out the elements of a set that is read from a file or made from other ",
                "sets, and the statement on line $(own[place].line) uses this one: list its elements, `Set ", uppercase(name),
                " (one, two, three);`.")
        end
        for element in elements
            occursin(r"^[A-Za-z][A-Za-z0-9_@]*$", element) || refuse(statement, "`$element` is not the name of an element: ",
                "write every element by itself, without quotes and without a range (a1-a9).")
        end
        allunique(lowercase.(elements)) || refuse(statement, "an element is in the list twice.")
    end
    return nothing
end

# What moves the data has to be what the Update statements take it for: over the same sets, and in per cent or a change as
# in the standard model.
function check_declarations(path, own, program, standard, refuse)
    names = Set{String}()
    for statement in standard
        statement.keyword == "update" || continue
        left, right = TC.split_tab_assignment(last(TC.consume_tab_prefix_groups(statement.body)))
        foreach(side -> names_in(TC.parse_tab_expression(side), names), (left, right))
    end
    of_standard = TC.parse_tab_program(read(STANDARD_MODEL, String))
    form(item, kind) = (isempty(item.qualifiers) ? "no set" :
        "(" * join((uppercase(qualifier.set_name) for qualifier in item.qualifiers), ",") * ")") *
        (kind == "coefficient" ? "" : has_option(item, "change") ? ", as a change" : ", in per cent")
    for (kind, mine, theirs) in (("coefficient", program.coefficients, of_standard.coefficients),
            ("variable", program.variables, of_standard.variables)), item in theirs
        item.name in names || continue
        place = findfirst(other -> other.name == item.name, mine)
        place === nothing && error("$path does not declare the $kind ", uppercase(item.name), " of the standard model, which ",
            "the solver needs to carry the data forward")
        form(mine[place], kind) == form(item, kind) && continue
        statement = own[findfirst(other -> other.keyword == kind && target_of(other) == item.name, own)]
        refuse(statement, "the solver carries the data forward by the Update statements of the standard model, where the ",
            "$kind ", uppercase(item.name), " is declared over ", form(item, kind), ".")
    end
    return nothing
end

# Where the coefficients of the added statements have their values from.
function check_values(path, added, own, program, places, carried, refuse)
    for statement in added
        if statement.keyword == "read" && !occursin(READ_FROM, last(qualifiers_of(statement)))
            refuse(statement, "the solver reads a coefficient by its header from the file GTAPDATA (basedata.har) or ",
                "GTAPPARM (default.prm), and from no other.")
        elseif statement.keyword == "formula" && target_of(statement) in carried
            refuse(statement, "$(uppercase(target_of(statement))) is one of the data that the solver carries forward, and a ",
                "formula for it would be lost: change the value in the database.")
        end
    end
    # a coefficient that an equation or a formula uses and that nothing gives a value would be zero
    # (by the statements: in its reports a file may declare several under one keyword)
    declared = Set(target_of(statement) for statement in own if statement.keyword in ("coefficient", "mapping"))
    valued = Set{String}(read.name for read in program.reads if read.file_name in ("gtapdata", "gtapparm"))
    used = Dict{String,String}()
    note(names, where) = foreach(name -> get!(used, name, where), names)
    for formula in program.formulas
        name = formula.target.name
        # (the reader drops a formula for a name that is not declared)
        name in declared || refuse(own[formula.source_index], "no coefficient ", uppercase(name), " is declared.")
        formula.source_index in places || continue
        push!(valued, name)
        note(used_by(formula), "the formula of " * uppercase(name))
    end
    foreach(equation -> note(names_in(equation.expression), "equation " * equation.name), program.equations)
    for item in program.coefficients
        item.name in valued || !haskey(used, item.name) || error("$path: the coefficient ", uppercase(item.name), " is used in ",
            used[item.name], " and nothing gives it a value (a Read from GTAPDATA or GTAPPARM, or a Formula)")
    end
    return nothing
end

# A formula that is not (initial) is worked out again at every point of the path, from the values that the coefficients
# have by then.  That is what the file says only if a coefficient has all its values before a formula uses it.
function check_order(own, program, places, refuse)
    given = places_of_reads(own)                       # where each coefficient gets values
    for reads in values(given)
        length(reads) == 1 || refuse(own[reads[2]], uppercase(target_of(own[reads[2]])), " is read already, on line ",
            "$(own[reads[1]].line).")
    end
    declared = Set{String}(item.name for item in program.coefficients)
    for formula in program.formulas
        formula.source_index in places && push!(get!(() -> Int[], given, formula.target.name), formula.source_index)
    end
    for formula in program.formulas
        place = formula.source_index
        place in places || continue
        for name in sort!(collect(intersect(used_by(formula), declared)))
            later = findfirst(>(place), given[name])
            any(<(place), given[name]) || refuse(own[place], uppercase(name), " has no values yet where this formula uses it",
                later === nothing ? "." : ": it gets them on line $(own[given[name][later]].line).")
            later === nothing || refuse(own[place], uppercase(name), " gets other values further down, on line ",
                "$(own[given[name][later]].line), and a formula has to stand behind all values of what it uses.")
            name == formula.target.name && !is_initial(formula) && refuse(own[place], uppercase(name), " would be changed ",
                "again at every point of the path, from what it was at the point before: write Formula (initial), which is ",
                "worked out once.")
        end
    end
    return nothing
end

"The names an expression of the model file uses."
function names_in(expression, found=Set{String}())
    if expression isa TC.TabIdentifier
        push!(found, expression.name)
    elseif expression isa TC.TabCall
        push!(found, expression.name)
        foreach(argument -> names_in(argument, found), expression.arguments)
    elseif expression isa TC.TabUnary
        names_in(expression.operand, found)
    elseif expression isa TC.TabBinary
        names_in(expression.left, found)
        names_in(expression.right, found)
    elseif expression isa TC.TabSum
        names_in(expression.body, found)
    elseif expression isa TC.TabIf
        foreach(part -> names_in(part, found), (expression.condition, expression.when_true, expression.when_false))
    end
    return found
end

"""
    check_indices(path, program, sets)

Stops where a formula or an equation takes a coefficient or a variable at an element that its set does not have: `SHR(r,c)`
for `SHR(c,r)`.  `sets`: the elements by the name of the set.  A condition narrows an index: `IF[e in ENDWM, X(e)]`.
Stops too where an index is used as a number: it can be compared, with another index or with an element, and nothing else.
"""
function check_indices(path::AbstractString, program::TC.TabProgram, sets::AbstractDict)
    declared = Dict(item.name => [qualifier.set_name for qualifier in item.qualifiers]
        for items in (program.coefficients, program.variables) for item in items)
    elements(name) = get(sets, name, nothing)
    refuse(place, what, why...) =
        error("line $(model_statements(read(path, String))[place].line) of $path: in $what, ", why..., ".")
    "What each index can stand for where a condition holds."
    function narrowed(bound, condition)
        condition isa TC.TabBinary || return bound
        condition.operator == :and && return narrowed(narrowed(bound, condition.left), condition.right)
        index, set = condition.left, condition.right
        index isa TC.TabIdentifier && haskey(bound, index.name) || return bound
        kept = condition.operator == :eq && set isa TC.TabString ? [set.value] :
            condition.operator == :in && set isa TC.TabIdentifier ? elements(set.name) : nothing
        return kept === nothing ? bound : merge(bound, Dict(index.name => intersect(bound[index.name], kept)))
    end
    function walk(expression, bound, place, what)
        if expression isa TC.TabCall
            axes = get(declared, expression.name, nothing)
            axes === nothing && return foreach(argument -> walk(argument, bound, place, what), expression.arguments)
            length(axes) == length(expression.arguments) || refuse(place, what, uppercase(expression.name), " is declared over ",
                length(axes), length(axes) == 1 ? " set" : " sets", " and has ", length(expression.arguments), " here")
            for (number, argument) in enumerate(expression.arguments)
                possible = argument isa TC.TabIdentifier ? get(bound, argument.name, nothing) :
                    argument isa TC.TabString ? [argument.value] : nothing
                allowed = elements(axes[number])
                (possible === nothing || allowed === nothing) && continue
                outside = setdiff(possible, allowed)
                isempty(outside) || refuse(place, what, "place $number of ", uppercase(expression.name), " is for the set ",
                    uppercase(axes[number]), ", which does not have the element ", first(outside),
                    argument isa TC.TabIdentifier ? " that the index $(argument.name) takes" : "")
            end
        elseif expression isa TC.TabIdentifier
            haskey(bound, expression.name) && refuse(place, what, "the index ", expression.name, " is used as a number: an ",
                "index can be compared with another index or with an element, by = or ne, and stand in the brackets of a ",
                "coefficient or a variable")
        elseif expression isa TC.TabUnary
            walk(expression.operand, bound, place, what)
        elseif expression isa TC.TabBinary
            of_a_set(part) = part isa TC.TabString || part isa TC.TabIdentifier && haskey(bound, part.name)
            expression.operator in (:eq, :ne) && of_a_set(expression.left) && of_a_set(expression.right) && return nothing
            expression.operator == :in && of_a_set(expression.left) && return nothing
            walk(expression.left, bound, place, what)
            expression.operator == :in && return nothing
            walk(expression.right, expression.operator == :and ? narrowed(bound, expression.left) : bound, place, what)
        elseif expression isa TC.TabSum
            inner = something(elements(expression.set_name), String[])
            walk(expression.body, merge(bound, Dict(expression.index => inner)), place, what)
        elseif expression isa TC.TabIf
            walk(expression.condition, bound, place, what)
            walk(expression.when_true, narrowed(bound, expression.condition), place, what)
            walk(expression.when_false, bound, place, what)
        end
        return nothing
    end
    function ranges(qualifiers, place, what)
        bound = Dict{String,Vector{String}}(qualifier.index => something(elements(qualifier.set_name), String[])
            for qualifier in qualifiers)
        for qualifier in qualifiers
            qualifier.condition === nothing && continue
            walk(qualifier.condition, bound, place, what)
            bound = narrowed(bound, qualifier.condition)
        end
        return bound
    end
    for formula in program.formulas
        what = "the formula of $(uppercase(formula.target.name))"
        bound = ranges(formula.qualifiers, formula.source_index, what)
        walk(formula.target, bound, formula.source_index, what)
        walk(formula.expression, bound, formula.source_index, what)
    end
    for equation in program.equations
        what = "the equation $(uppercase(equation.name))"
        walk(equation.expression, ranges(equation.qualifiers, equation.source_index, what), equation.source_index, what)
    end
    return nothing
end

"""
    failed_assertions(path, context, valued) -> (failed, passed_over)

The Assertion statements of a model file that the data do not meet, each in words, and the lines of those that cannot be
looked at here.  `context`: the values of the coefficients; `valued`: those of them that have any.  GEMPACK stops on an
assertion that fails.
"""
function failed_assertions(path::AbstractString, context::TC.TabEvaluationContext, valued)
    failed, passed_over = String[], Int[]
    reports = false                                     # between postsim (begin) and postsim (end)
    for statement in model_statements(read(path, String))
        statement.keyword == "postsim" && (reports = occursin("begin", lowercase(statement.body)))
        statement.keyword == "assertion" && !reports || continue
        cells = String[]
        try
            qualifiers, _, rest = TC.consume_tab_prefix_groups(statement.body)
            condition = TC.parse_tab_expression(conditional_sums(rest))
            names = names_in(condition)
            foreach(qualifier -> qualifier.condition === nothing || names_in(qualifier.condition, names), qualifiers)
            all(name -> !haskey(context.values, name) || name in valued, names) || error("a coefficient without values")
            TC._tab_each_qualifier!(qualifiers, context) do
                TC._tab_bool(TC._tab_eval(condition, context, nothing)) ||
                    push!(cells, join((context.bindings[qualifier.index] for qualifier in qualifiers), ","))
            end
        catch problem
            problem isa InterruptException && rethrow()
            push!(passed_over, statement.line)
            continue
        end
        isempty(cells) && continue
        named = filter(!isempty, cells[1:min(3, end)])
        push!(failed, "line $(statement.line), `" * shown(statement) * "`" * (isempty(named) ? "" :
            ", for (" * join(named, "), (") * ")" * (length(cells) > 3 ? " and $(length(cells) - 3) more" : "")))
    end
    return failed, passed_over
end

# `sum{i,SET: condition, x}` in the words of the solver's parser, `sum{i,SET, if[condition, x]}`
function conditional_sums(text::AbstractString)
    found = match(r"\b(sum\s*[({]\s*\w+\s*,\s*\w+)\s*:"i, text)
    found === nothing && return String(text)
    start = found.offset + ncodeunits(found.match)
    depth, comma, stop = 0, 0, 0
    for (position, character) in pairs(text)
        position < start && continue
        if character in "({["
            depth += 1
        elseif character in ")}]"
            depth == 0 && (stop = position; break)
            depth -= 1
        elseif character == ',' && depth == 0 && comma == 0
            comma = position
        end
    end
    (comma == 0 || stop == 0) && return String(text)
    part(from, to) = String(SubString(text, from, to))
    return part(1, prevind(text, found.offset)) * found[1] * ", if[" * part(start, prevind(text, comma)) * ", " *
        conditional_sums(part(nextind(text, comma), prevind(text, stop))) * "]" * conditional_sums(part(stop, lastindex(text)))
end

"""
The equations of a model file, and the coefficients that formulas of it give values to, in which it is another than the
standard model (lower case): what was changed, added or taken out.  Empty for the standard model.
"""
function own_equations_and_formulas(path::AbstractString)
    is_standard(path) && return Set{String}()
    added, removed = differences(model_statements(read(path, String)), standard_statements())
    return Set{String}(target_of(statement) for statement in Iterators.flatten((added, removed))
        if statement.keyword in ("equation", "formula"))
end

# --- the welfare section ----------------------------------------------------------------------------------------

# The tables of --welfare on are written out by hand from the model file (gtap_welfare_decomposition.jl): they add up
# the contribution variables as the standard model does.  The section: from its first variable to the first coefficient
# of the volume module.
const WELFARE_SECTION_FIRST = "variable(all,r,reg)uelasev(r)"
const WELFARE_SECTION_AFTER = "coefficient(all,c,comm)(all,s,reg)(all,d,reg)dqxs(c,s,d)"

"""
Whether the tables of the welfare file hold for a model file: the welfare section has all its statements, and its
coefficients get their values from its own formulas.  An equation of it may be another one under the same name (the
contribution it defines is then the user's); statements of the user's own may stand among them.
"""
function welfare_section_kept(path::AbstractString)
    is_standard(path) && return true
    standard = standard_statements()
    start = findfirst(statement -> statement.text == WELFARE_SECTION_FIRST, standard)
    stop = findfirst(statement -> statement.text == WELFARE_SECTION_AFTER, standard)
    section = standard[start:stop-1]
    added, removed = differences(model_statements(read(path, String)), standard)
    equations = Set(target_of(statement) for statement in added if statement.keyword == "equation")
    texts = Set(statement.text for statement in section)
    for statement in removed
        statement.text in texts || continue
        statement.keyword == "equation" && target_of(statement) in equations || return false
    end
    declared = Set(target_of(statement) for statement in section if statement.keyword == "coefficient")
    return !any(added) do statement
        statement.keyword == "zerodivide" ||
            statement.keyword in ("formula", "read", "update") && target_of(statement) in declared
    end
end

"""
The equations of the welfare section, by name as the standard model writes them, that a model file has otherwise.  Empty
for the standard model.
"""
function own_welfare_equations(path::AbstractString)
    is_standard(path) && return String[]
    standard = standard_statements()
    start = findfirst(statement -> statement.text == WELFARE_SECTION_FIRST, standard)
    stop = findfirst(statement -> statement.text == WELFARE_SECTION_AFTER, standard)
    texts = Set(statement.text for statement in standard[start:stop-1])
    _, removed = differences(model_statements(read(path, String)), standard)
    return String[match(r"[A-Za-z][A-Za-z0-9_]*", last(qualifiers_of(statement))).match for statement in removed
        if statement.keyword == "equation" && statement.text in texts]
end

end
