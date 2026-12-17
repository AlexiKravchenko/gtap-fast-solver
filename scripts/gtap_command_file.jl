module GTAPCommandFile

# What the solver reads of a command file, read strictly.
#
# A scenario or scope file is written in GEMPACK's command-file language.  The solver acts on five kinds of
# statement:
#     Exogenous <variables> ;      Rest endogenous ;      Swap a(...) = b(...) ;
#     Shock v("x","y") = <number> ;      Subtotal <variables> = <description> ;
# A statement that began with Shock, Swap or Subtotal and was not of the form the solver reads used to be passed
# over without a word: "Shock tms = uniform -10 ;", a statement without its equals sign or its semicolon.  The run
# then went on without the shock.  Here every such statement is read or refused, with its line.  Refused too: a
# component shocked twice (the right-hand side of the linear system added the two shocks up, the update of the
# data took the second); a statement that stands inside another one, which has no semicolon before it (GEMPACK
# takes it for part of that one); GEMPACK's other statements that shock or that set the closure (ashock, tshock,
# final_level, change, percent_change, a closure file); and an Exogenous list that holds something other than names
# of variables.
#
# Nothing in a command file is passed over without being known.  A statement whose first word is none of GEMPACK's is
# refused ("Shok tms(...) = -10 ;" left the tariff where it was), and so is a shortened word for a statement that the
# solver acts on (GEMPACK takes "shoc" for "shock").  The rest of GEMPACK's statements, for its method, its files and
# its reports, say nothing of the closure or of the shocks and are left alone (OTHER_WORDS).
#
# No dependency: the launchers read scenario files with these functions before a solver process is started, and
# the solver reads them with the same functions.

export command_text, shock_statements, swap_statements, subtotal_statements, exogenous_names, own_closure

"The text of a command file without its comments (from an exclamation mark to the end of its line)."
command_text(path::AbstractString) = join((first(split(line, '!'; limit=2)) for line in eachline(path)), '\n')

"A statement on one line, as a message shows it."
shown(text) = (line = replace(strip(text), r"\s+" => " "); length(line) > 160 ? first(line, 160) * " ..." : line)

"""
    pieces(text) -> [(piece, line, ended)]

A command file cut at its semicolons: the text of each statement, the line on which the text begins and whether a
semicolon ended it.  Text after the last semicolon counts, so that a statement without its semicolon is seen.  The
verbal description is the one statement that can have semicolons in it: it ends with one that is the last thing on its
line (GEMPACK's rule).
"""
function pieces(text::AbstractString)
    found = Tuple{SubString{String},Int,Bool}[]
    whole = String(text)
    start, line = firstindex(whole), 1
    while start <= lastindex(whole)
        stop = findnext(';', whole, start)
        if stop !== nothing && occursin(r"^\s*verb[a-z]*\s+desc[a-z]*\s*="i, SubString(whole, start, stop))
            while stop !== nothing && !occursin(r"^;[ \t\r]*(?:\n|$)", SubString(whole, stop))
                stop = findnext(';', whole, nextind(whole, stop))
            end
        end
        piece = stop === nothing ? SubString(whole, start) : SubString(whole, start, prevind(whole, stop))
        push!(found, (piece, line, stop !== nothing))
        line += count(==('\n'), piece)
        stop === nothing && break
        start = nextind(whole, stop)
    end
    return found
end

"""
    statements_of(text, word) -> [(body, line, ended)]

The statements of `text` that begin with `word` (in any case): what stands between the word and the semicolon
that ends the statement, the line of the word, and whether a semicolon ended it.
"""
function statements_of(text::AbstractString, word::AbstractString)
    found = Tuple{String,Int,Bool}[]
    opening = Regex("^\\s*" * word * "\\b", "i")
    for (piece, line, ended) in pieces(text)
        matched = match(opening, piece)
        matched === nothing && continue
        body = SubString(piece, nextind(piece, lastindex(matched.match)))
        push!(found, (String(strip(body)), line + count(==('\n'), matched.match), ended))
    end
    return found
end

const NAME = raw"[A-Za-z][A-Za-z0-9_]*"

# A statement at the start of a line inside another statement.  The line has to have the form of the statement,
# so that a line of a description ("Shock to the tariffs of ...") is not taken for one.
const INSIDE = Dict(
    "Shock" => Regex(raw"^[ \t]*shock[ \t]+" * NAME * raw"\s*(?:\([^()]*\))?\s*=", "im"),
    "Swap" => Regex(raw"^[ \t]*swap[ \t]+" * NAME * raw"\s*(?:\([^()]*\))?\s*=", "im"),
    "Subtotal" => Regex(raw"^[ \t]*subtotal[ \t]+" * NAME * raw"[^\n]*=", "im"))

"Stops on a statement of the word that stands inside another statement, which no semicolon ends before it."
function refuse_inside(path, text, word)
    for (piece, line, _) in pieces(text)
        opening = match(r"\S[^\n]*", piece)
        opening === nothing && continue
        after = opening.offset + ncodeunits(opening.match)                # the end of the statement's first line
        found = after <= ncodeunits(piece) ? match(INSIDE[word], piece, after) : nothing
        found === nothing || error("line ", line + count(==('\n'), SubString(piece, 1, prevind(piece, found.offset))),
            " of $path: this $word statement stands inside the statement that begins on line ",
            line + count(==('\n'), SubString(piece, 1, prevind(piece, opening.offset))), " (`", shown(opening.match),
            "`), which no semicolon ends before it.  GEMPACK would read it as part of that statement: end the ",
            "statement before it with a semicolon")
    end
    return nothing
end

# GEMPACK's other statements that give a shock or take the closure from a file.  The solver acts on none of them.
const OTHER_SHOCKS = ["ashock", "tshock", "final_level", "tfinal_level", "change", "achange", "tchange", "percent_change",
    "apercent_change", "tpercent_change", raw"homogeneity\s+sim[a-z]*"]
const OTHER_CLOSURES = [raw"closure\s+file", raw"modify\s+closure", raw"take\s+closure", raw"use\s+env[a-z]*",
    raw"use\s+lu"]

# The words a statement can begin with: those of the statements above and of those the solver acts on, and the first words
# of all others that GEMPACK has (the table of them in GEMSIM, Release 12.2; GEMPACK Document 3, chapter 18).  The second
# list is about its method, its files, its checks and its reports.
const ACTING_WORDS = ["shock", "swap", "subtotal", "exogenous", "endogenous", "rest"]
const REFUSED_WORDS = ["ashock", "tshock", "final_level", "tfinal_level", "change", "achange", "tchange", "percent_change",
    "apercent_change", "tpercent_change", "homogeneity", "closure", "modify", "take"]
const OTHER_WORDS = Set(split("""
    accuracy adaptive arithmetic assertions auto_shocks automatic auxiliary avc base bcv check-on-read complementarity
    condensation cpu cumulatively-retained cvl d1c data debug display doi dpn duplicate dws eaa epsspecialtolerance
    epstolerance equations esh extrapolation file gempacklu gpluepscolfilter gpluharwellreuseu gplumaxcoldense
    gpluoptimize gplusearchdepth gplutreataszero harwell identifier individually-retained initialise initialize
    intermediate iz1 kz2 levels log lu m28 ma48 markowitz maxconsecutiveretries mc66-blocks method minimum model nas nds
    nel neq newton nir nrp nsc nse nud nwe nwr nwt pivots postsim randomize range report retryadjustmentfactor rk rqf
    save scale servants set share_memory simulation slc solution specialvars ssl start statements steps structurally
    subintervals submatrix sui sup svi tear-case threads tolerance twc udc updated use verbal version whs writehav2
    writehav3 xac-retained xdisplay xfile xpostsim xset xsubset xtransfer xwrite
    """))

"How many letters have to be changed, put in, left out or exchanged with the next to make one word of the other."
function letters_apart(a, b)
    a, b = collect(a), collect(b)
    table = [i == 0 ? j : j == 0 ? i : 0 for i in 0:length(a), j in 0:length(b)]
    for i in eachindex(a), j in eachindex(b)
        table[i+1, j+1] = min(table[i, j+1] + 1, table[i+1, j] + 1, table[i, j] + (a[i] != b[j]))
        i > 1 && j > 1 && a[i] == b[j-1] && a[i-1] == b[j] && (table[i+1, j+1] = min(table[i+1, j+1], table[i-1, j-1] + 1))
    end
    return table[end, end]
end

"""
Stops on a statement that begins with a word GEMPACK does not have, and on a shortened word for a statement the solver
acts on (GEMPACK takes a word that is shortened; the words of the other statements may be).  Passed over, the run would go
on without the shock or the swap, and nothing would say so.
"""
function refuse_unknown(path, text)
    for (piece, line, _) in pieces(text)
        opening = match(r"[^\s=]+", piece)
        opening === nothing && continue
        word = lowercase(match(r"^[^(\"']*", opening.match).match)
        (word in ACTING_WORDS || word in REFUSED_WORDS || word in OTHER_WORDS) && continue
        whole = length(word) < 2 ? String[] : filter(startswith(word), vcat(ACTING_WORDS, REFUSED_WORDS))
        isempty(whole) && length(word) >= 3 && any(startswith(word), OTHER_WORDS) && continue
        near = filter(full -> letters_apart(word, full) <= (length(full) > 5 ? 2 : 1), ACTING_WORDS)
        error("line ", line + count(==('\n'), SubString(piece, 1, prevind(piece, opening.offset))), " of $path: the ",
            "solver does not know this statement: `", shown(piece), "`.  ",
            !isempty(whole) ? "If `$(uppercasefirst(first(whole)))` is meant, write the word in full.  " :
            !isempty(near) ? "Is `$(uppercasefirst(first(near)))` meant?  " : "",
            "The call stops here, since a shock or a swap that is passed over would be missing from the results without ",
            "notice; text that is not a statement goes behind an exclamation mark")
    end
    return nothing
end

function refuse_others(path, text, words, instead)
    found = pieces(text)
    for word in words, opening in (Regex("^\\s*(" * word * ")\\b", "i"),), (piece, line, _) in found
        matched = match(opening, piece)
        matched === nothing && continue
        error("line ", line + count(==('\n'), SubString(piece, 1, prevind(piece, matched.offsets[1]))), " of $path: the ",
            "solver does not act on GEMPACK's `", replace(lowercase(matched[1]), r"\s+" => " "), "` statement (`",
            shown(piece), "`).  ", instead)
    end
    return nothing
end
const SIDE = "(" * NAME * raw")\s*(?:\(([^()]*)\))?"
const NUMBER = r"^[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?$"
const SHOCK_BODY = Regex("^" * SIDE * raw"\s*=\s*(.*)$", "s")
const SWAP_BODY = Regex("^" * SIDE * raw"\s*=\s*" * SIDE * raw"$", "s")
const ITEM = Regex(SIDE)

"""
    shock_statements(path; repeats=false) -> [(variable, labels, value, line, target)]

The Shock statements of a command file, in its order: the variable in lower case, the elements as written
(without their quotation marks), the shock, the line, and the left-hand side as written.  Stops on a Shock
statement that is not `Shock variable("element", ...) = number ;`, on a component shocked twice, and on any statement of
the file that the solver does not know (refuse_unknown: every command file is read for its shocks).
`repeats=true` is for a scope file, whose Shock statements only name the components a scenario may shock: a
component named twice there is taken once.
"""
function shock_statements(path::AbstractString; repeats::Bool=false)
    shocks = NamedTuple[]
    lines = Dict{Tuple{String,Vector{String}},Int}()
    text = command_text(path)
    refuse_inside(path, text, "Shock")
    refuse_unknown(path, text)
    refuse_others(path, text, OTHER_SHOCKS, "Give each shock as `Shock variable(\"element\", ...) = number ;`")
    for (body, line, ended) in statements_of(text, "Shock")
        refuse(why) = error("line $line of $path: the solver does not read this Shock statement, $why: ",
            "`Shock ", shown(body), "`.  It reads `Shock variable(\"element\", ...) = number ;`, one component a ",
            "statement")
        ended || refuse("which no semicolon ends")
        matched = match(SHOCK_BODY, body)
        matched === nothing && refuse("which is not a variable, an equals sign and a number")
        value = strip(matched.captures[3])
        occursin(NUMBER, value) || refuse(occursin(r"^(uniform|file|select|random)\b"i, value) ?
            "which gives its shocks by a rule of GEMPACK (" * lowercase(first(split(value))) * ") and not as a number" :
            "whose right-hand side is not a number")
        labels = String[]
        if matched.captures[2] !== nothing
            for raw_label in split(matched.captures[2], ',')
                label = strip(strip(raw_label), ['\'', '"'])
                isempty(label) && refuse("in which an element is missing between the brackets")
                push!(labels, label)
            end
        end
        variable = lowercase(matched.captures[1])
        key = (variable, lowercase.(labels))
        if haskey(lines, key)
            repeats && continue
            error("lines $(lines[key]) and $line of $path shock the same component, ", variable,
                isempty(labels) ? "" : "(" * join(labels, ",") * ")", ".  The solver takes one shock for a ",
                "component: leave the statement with the shock that is meant")
        end
        lines[key] = line
        target = matched.captures[2] === nothing ? String(matched.captures[1]) :
            string(matched.captures[1], "(", matched.captures[2], ")")
        push!(shocks, (variable=variable, labels=labels, value=parse(Float64, replace(value, 'd' => 'e', 'D' => 'E')),
            line=line, target=target))
    end
    return shocks
end

"""
    swap_statements(path) -> [(left, right, line)]

The Swap statements of a command file: each side with its variable in lower case and its arguments as written.
Stops on a Swap statement that is not `Swap a(...) = b(...) ;`.
"""
function swap_statements(path::AbstractString)
    swaps = NamedTuple[]
    text = command_text(path)
    refuse_inside(path, text, "Swap")
    for (body, line, ended) in statements_of(text, "Swap")
        matched = ended ? match(SWAP_BODY, body) : nothing
        matched === nothing && error("line $line of $path: the solver does not read this Swap statement",
            ended ? "" : ", which no semicolon ends", ": `Swap ", shown(body), "`.  It reads ",
            "`Swap variable(...) = variable(...) ;`")
        selectors(value) = value === nothing ? String[] : strip.(split(String(value), ','))
        push!(swaps, (
            left=(variable=lowercase(String(matched.captures[1])), selectors=selectors(matched.captures[2])),
            right=(variable=lowercase(String(matched.captures[3])), selectors=selectors(matched.captures[4])),
            line=line,
        ))
    end
    return swaps
end

"""
    subtotal_statements(path) -> [(description, items, line)]

The Subtotal statements of a command file, in its order.  An item is a variable with its selectors: none (every
component), an element in quotation marks, or the name of a set, as `tms(COMM,"SSA",REG)`.
"""
function subtotal_statements(path::AbstractString)
    statements = NamedTuple[]
    text = command_text(path)
    refuse_inside(path, text, "Subtotal")
    for (body, line, ended) in statements_of(text, "Subtotal")
        parts = split(body, '='; limit=2)
        (ended && length(parts) == 2) || error("line $line of $path: the solver does not read this Subtotal ",
            "statement", ended ? ", which has no equals sign" : ", which no semicolon ends", ": `Subtotal ",
            shown(body), "`.  It reads `Subtotal variable(...) variable(...) = description ;`")
        items = NamedTuple[]
        rest = replace(String(parts[1]), ITEM => function (found)
            item = match(ITEM, found)
            selectors = item.captures[2] === nothing ? String[] : String[strip(part) for part in split(item.captures[2], ',')]
            push!(items, (variable=lowercase(item.captures[1]), selectors=selectors))
            return ""
        end)
        isempty(items) && error("line $line of $path: this Subtotal statement names no variable before its equals sign")
        isempty(strip(rest)) || error("line $line of $path: the solver does not read `", shown(rest), "` among the ",
            "variables of this Subtotal statement")
        push!(statements, (description=String(strip(replace(String(parts[2]), r"\s+" => " "))), items=items, line=line))
    end
    return statements
end

const NOT_A_VARIABLE = ("rest", "endogenous", "exogenous", "shock", "swap", "subtotal")

"""
    exogenous_names(path) -> Set of names in lower case

The exogenous variables of a command file: those of its Exogenous lists, which GEMPACK takes together, followed
by the statement `Rest endogenous ;`.  Stops when there is no list; when a list holds something that is not the
name of a variable (a statement that has run into it for want of a semicolon; a part of a variable, which the
solver makes exogenous with a Swap); and on a closure written the other way round (an Endogenous list, `Rest
exogenous`) or taken from a file.
"""
function exogenous_names(path::AbstractString)
    text = command_text(path)
    found = statements_of(text, "Exogenous")
    isempty(found) && error("No Exogenous block found in $path")
    names = Set{String}()
    for (body, line, ended) in found
        ended || error("line $line of $path: no semicolon ends the Exogenous list")
        for name in split(replace(body, ',' => ' '))
            (occursin(Regex("^" * NAME * "\$"), name) && !(lowercase(name) in NOT_A_VARIABLE)) || error(
                "line $line of $path: the Exogenous list holds `$name`, which is not the name of a variable.  The ",
                "solver takes whole variables there (a part of a variable becomes exogenous by a Swap statement); ",
                "or a semicolon is missing after the list")
            push!(names, lowercase(name))
        end
    end
    refuse_closures(path, text)
    return names
end

"Stops on a closure given in a form the solver does not act on: an Endogenous list, `Rest exogenous`, a file."
function refuse_closures(path, text)
    for (body, line, _) in statements_of(text, "Rest")
        lowercase(strip(body)) == "endogenous" || error("line $line of $path: the solver reads `Rest endogenous ;` ",
            "after an Exogenous list, not `Rest ", shown(body), "`")
    end
    for (_, line, _) in statements_of(text, "Endogenous")
        error("line $line of $path: the solver takes a closure as Exogenous lists followed by `Rest endogenous ;`, ",
            "not as an Endogenous list")
    end
    refuse_others(path, text, OTHER_CLOSURES, "Write the closure as an Exogenous list followed by `Rest endogenous ;`")
    return nothing
end

"""
    own_closure(path) -> Set of names, or nothing

The Exogenous lists of a scenario file, when it has any; nothing otherwise.  A scenario run by the launcher
follows the base command file of the model, so a list of its own has to be the base closure's.  Stops on a
closure in another form (an Endogenous list, a closure file).
"""
function own_closure(path::AbstractString)
    text = command_text(path)
    refuse_closures(path, text)
    isempty(statements_of(text, "Exogenous")) && return nothing
    return exogenous_names(path)
end

end
