module GTAPShockRules

# Command files whose shocks are given by a rule, as RunGTAP writes them into an experiment (.exp):
#
#     Shock tms(COMM,REG,REG) = target% 0 from file tms.shk;      the ad valorem rate becomes 0 per cent
#     Shock tms(COMM,"USA",REG) = rate% -50 from file tms.shk;    the rate changes by -50 per cent of itself
#     Shock tms(COMM,"USA",REG) = select from file tms.shk;       the shocks are in the file
#     Shock aoall("Food",REG) = uniform 2;
#     Shock aoall("Food",REG) = 1 2 3;                            one for each element of the one set
#
# The solver reads one component a statement, with a number (gtap_command_file.jl).  Here each rule is written out so, for the
# sets and the data of the database, before anything else looks at the file; a file without rules is taken as it is.
#
# A .shk file of RunGTAP holds the change in the power of a tax (one plus the rate) that takes the rate to zero,
# s = 100 (1/(1+t) - 1), and is worked out from the database by RunGTAP's own program (shocks.tab).  So, as RunGTAP's help
# has it ("Shocks to tax rates"):
#     target% T    100 ((1 + T/100)(1 + s/100) - 1)
#     rate% N      -N/100 s
# The file belongs to the database and is often not handed on with the experiment.  When it is not there, what it would hold is
# worked out here in the same way: the two values of each tax are in POWERS.
#
# Needs GTAPCommandFile and GTAPTabCompiler loaded first.  Only the launchers load it.

using ..GTAPCommandFile
using ..GTAPTabCompiler
include(joinpath(@__DIR__, "gtap_har_io.jl"))
using .GTAPHarIO

const CF = GTAPCommandFile

# The power of each tax of the model: the value with it over the value without, as the Update statements of the model file and
# the price equations have them (E_pmds: pmds = pcif + tm + tms, VMSB moves with pmds and VCIF with pcif).
const POWERS = Dict("tms" => ("VMSB", "VCIF"), "txs" => ("VFOB", "VXSB"), "tfd" => ("VDFP", "VDFB"), "tfm" => ("VMFP", "VMFB"),
    "tfe" => ("EVFP", "EVFB"), "tpd" => ("VDPP", "VDPB"), "tpm" => ("VMPP", "VMPB"), "tpdall" => ("VDPP", "VDPB"),
    "tpmall" => ("VMPP", "VMPB"), "tgd" => ("VDGP", "VDGB"), "tgm" => ("VMGP", "VMGB"), "tid" => ("VDIP", "VDIB"),
    "tim" => ("VMIP", "VMIB"), "to" => ("MAKB", "MAKS"), "tinc" => ("EVFB", "EVOS"))

const A_NUMBER = raw"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?"
const FROM_FILE = raw"\s+from\s+file\s+\"?([^\"]+?)\"?(?:\s+header\s+\"([^\"]+)\")?\s*$"
const UNIFORM = Regex(raw"^uniform\s+(" * A_NUMBER * raw")\s*$", "i")
const RATE = Regex(raw"^(target|rate)\s*%\s*(" * A_NUMBER * ")" * FROM_FILE, "i")
const SELECT = Regex("^select" * FROM_FILE, "i")
const NUMBERS = Regex("^" * A_NUMBER * raw"(?:[\s,]+" * A_NUMBER * raw")+\s*$")
const PLAIN = Regex("^" * A_NUMBER * raw"\s*$")

number(text) = parse(Float64, replace(text, r"[dD]" => "e"))

"The database and the model as far as the rules need them; each file is read when it is first asked for."
mutable struct Source
    db::String
    tab::String
    own_sets::Dict{String,Vector{String}}       # xSet statements of the command file
    sets::Union{Nothing,Dict{String,Vector{String}}}
    data::Union{Nothing,Dict{String,HarArray}}
    variables::Union{Nothing,Dict{String,Vector{String}}}
end

function in_folder(folder, name)
    isdir(folder) || return nothing
    place = findfirst(file -> lowercase(file) == lowercase(name), readdir(folder))
    return place === nothing ? nothing : joinpath(folder, readdir(folder)[place])
end

arrays_of(source, file) = Dict(uppercase(strip(a.header)) => a for a in
    read_har(something(in_folder(source.db, file), joinpath(source.db, file))))

"The elements of a set by its name in the model, as sets.har writes them; nothing when the solver does not have the set here."
function elements(source, name)
    name = lowercase(name)
    haskey(source.own_sets, name) && return source.own_sets[name]
    if source.sets === nothing
        found = arrays_of(source, "sets.har")
        strings(header) = haskey(found, header) && found[header].kind == :strings ? String.(strip.(found[header].values)) : nothing
        sets = Dict{String,Vector{String}}()
        for (set, header) in ("reg" => "REG", "comm" => "COMM", "acts" => "ACTS", "marg" => "MARG", "endw" => "ENDW",
                "endwc" => "ENDC", "endwm" => "ENDM", "endws" => "ENDS", "endwf" => "ENDF")
            values = strings(header)
            values === nothing || (sets[set] = values)
        end
        all(set -> haskey(sets, set), ("comm", "marg")) &&
            (sets["nmrg"] = filter(name -> !(lowercase(name) in lowercase.(sets["marg"])), sets["comm"]))
        all(set -> haskey(sets, set), ("endwm", "endws", "endw")) && (sets["endwms"] =
            filter(name -> lowercase(name) in lowercase.(vcat(sets["endwm"], sets["endws"])), sets["endw"]))
        source.sets = sets
    end
    return get(source.sets, name, nothing)
end

"The sets that a variable of the model ranges over; nothing for a name that the model does not have."
function sets_of(source, variable)
    if source.variables === nothing
        program = GTAPTabCompiler.parse_tab_program_file(source.tab)
        source.variables = Dict(lowercase(item.name) => [qualifier.set_name for qualifier in item.qualifiers] for item in program.variables)
    end
    return get(source.variables, variable, nothing)
end

"The numbers of a text file of GEMPACK (`3 3 3 real row_order ;` and the values), in the order of the dimensions it gives."
function read_shk(path)
    text = join((first(split(line, '!'; limit=2)) for line in eachline(path)), '\n')
    head = match(r"^\s*((?:\d+\s+)+)(?:real\b)?\s*(row_order|col_order)?\s*;"i, text)
    head === nothing && error("$path does not begin with the size of its array, as `3 3 3 real row_order ;`")
    sizes = parse.(Int, split(head[1]))
    values = Float64[]
    for word in split(SubString(text, nextind(text, lastindex(head.match))), r"[\s,]+"; keepempty=false)
        repeated = match(r"^(\d+)\*(.+)$", word)
        one = tryparse(Float64, replace(repeated === nothing ? word : repeated[2], r"[dD]" => "e"))
        one === nothing && error("$path holds `$word` among its values, which is not a number")
        append!(values, fill(one, repeated === nothing ? 1 : parse(Int, repeated[1])))
    end
    length(values) == prod(sizes) || error("$path has $(length(values)) values, and its size is $(join(sizes, " x "))")
    by_column = head[2] !== nothing && lowercase(head[2]) == "col_order"
    (length(sizes) < 2 || by_column) && return reshape(values, Tuple(sizes))
    # one row after another, for each of the further dimensions
    turned = reshape(values, sizes[2], sizes[1], sizes[3:end]...)
    return permutedims(turned, (2, 1, 3:length(sizes)...))
end

"What RunGTAP's program writes into <tax>.shk: the change in the power that takes the rate to zero; 0 where there is no flow."
function removing(source, variable)
    source.data === nothing && (source.data = arrays_of(source, "basedata.har"))
    with, without = POWERS[variable]
    all(header -> haskey(source.data, header), (with, without)) || error("basedata.har of $(source.db) lacks $with or $without")
    return map((taxed, untaxed) -> taxed == 0 || untaxed == 0 ? 0.0 : 100 * (Float64(untaxed) / Float64(taxed) - 1),
        source.data[with].values, source.data[without].values)
end

"The array a rule reads from a file, and where it came from in words."
function array_of(source, folder, variable, name, header, sizes)
    name = String(strip(name))
    beside = isabspath(name) ? name : joinpath(folder, name)
    place = isfile(beside) ? beside : isabspath(name) ? nothing : in_folder(source.db, name)
    if place === nothing
        # the name under which RunGTAP has the file of this tax
        of_the_tax = lowercase(basename(replace(name, '\\' => '/'))) in (variable * ".shk", replace(variable, r"all$" => "") * ".shk")
        of_the_tax && header === nothing && haskey(POWERS, variable) || error("there is no file $name beside the command file or in the folder of the ",
            "database", haskey(POWERS, variable) ? "; without it the solver can work out only what RunGTAP has in $variable.shk" : "")
        with, without = POWERS[variable]
        values, from = removing(source, variable), "$name is not there: the rates are worked out from the database ($with over $without)"
    elseif header === nothing
        values, from = read_shk(place), "from $place"
    else
        found = [a for a in read_har(place) if uppercase(strip(a.header)) == uppercase(strip(header)) && a.kind == :real]
        isempty(found) && error("$place has no array of numbers under the header $header")
        values, from = Float64.(only(found).values), "from $place"
    end
    size(values) == Tuple(sizes) || error("the array is ", join(size(values), " x "), ", and $variable of this database ",
        join(sizes, " x "), " ($from)")
    return values, place, from
end

"The components that the left-hand side of a statement names: for each dimension the places in its set, and the elements."
function chosen(source, variable, arguments)
    sets = sets_of(source, variable)
    sets === nothing && error("the model has no variable $variable")
    whole = map(sets) do set
        names = elements(source, set)
        names === nothing && error("the solver does not know the elements of the set ", uppercase(set), ", over which ",
            "$variable ranges, at this point: give one component a statement")
        names
    end
    arguments === nothing && return whole, [collect(eachindex(names)) for names in whole]
    parts = strip.(split(arguments, ','))
    length(parts) == length(sets) || error("$variable has $(length(sets)) arguments, over ", join(uppercase.(sets), ", "))
    places = map(parts, sets, whole) do part, set, names
        quoted = match(r"^[\"'](.*)[\"']$", part)
        wanted = quoted === nothing ? elements(source, part) : [String(strip(quoted[1]))]
        wanted === nothing && error("$part is not a set that the solver knows here: it has ",
            join(sort!(uppercase.(collect(union(keys(source.sets), keys(source.own_sets))))), ", "), " and those of xSet statements")
        map(wanted) do element
            place = findfirst(name -> lowercase(name) == lowercase(element), names)
            place === nothing && error("$element is not an element of ", uppercase(set), " in this database")
            place
        end
    end
    return whole, places
end

"One statement written out: the shocks as (left-hand side, number), and a line on it."
function written_out(source, folder, variable, arguments, rule)
    whole, places = chosen(source, variable, arguments)
    sizes, from = length.(whole), ""
    uniform, rate, selected = match(UNIFORM, rule), match(RATE, rule), match(SELECT, rule)
    if uniform !== nothing
        value = number(uniform[1])
        values = _ -> value
    elseif rate !== nothing
        kind, amount = lowercase(rate[1]), number(rate[2])
        haskey(POWERS, variable) || error("$variable is not a power of a tax, and target% and rate% are for those")
        array, place, from = array_of(source, folder, variable, rate[3], rate[4], sizes)
        if place !== nothing
            gap = maximum(abs, array .- removing(source, variable); init=0.0)
            gap > 0.01 && (from *= "; NOTE: it is not of this database, whose rates give values that differ by up to " *
                "$(round(gap; sigdigits=3)): take the file away to have them from the database")
        end
        values = kind == "target" ? (place -> 100 * ((1 + amount / 100) * (1 + array[place] / 100) - 1)) :
            (place -> -amount / 100 * array[place])
    elseif selected !== nothing
        array, _, from = array_of(source, folder, variable, selected[1], selected[2], sizes)
        values = place -> array[place]
    else
        given = number.(split(strip(rule), r"[\s,]+"))
        several = findall(list -> length(list) > 1, places)
        length(several) == 1 || error("a list of numbers is read for one set at a time: give one component a statement")
        length(given) == length(places[only(several)]) || error("$(length(given)) numbers for $(length(places[only(several)])) components")
        order = Dict(zip(sort(places[only(several)]), given))          # in the order of the components of the variable
        values = place -> order[place[only(several)]]
    end
    shocks = Pair{String,Float64}[]
    total = 0
    for index in Iterators.product(places...)
        total += 1
        value = Float64(values(CartesianIndex(index)))
        iszero(value) && continue                     # no shock, and no column of the matrix for it
        label = isempty(index) ? "" : "(" * join(("\"$(whole[axis][place])\"" for (axis, place) in enumerate(index)), ",") * ")"
        push!(shocks, variable * label => value)
    end
    return shocks, "$(length(shocks)) of $total components, the others by zero" * (isempty(from) ? "" : "; " * from)
end

"Whether a command file has shocks given by a rule."
has_rules(path) = any(CF.statements_of(CF.command_text(path), "Shock")) do (body, _, ended)
    side = match(CF.SHOCK_BODY, body)
    ended && side !== nothing && any(form -> occursin(form, strip(side.captures[3])), (UNIFORM, RATE, SELECT, NUMBERS))
end

"""
    plain_command_file(path, db, tab; folder) -> path

The command file with every shock that is given by a rule written out, one component a statement, in `folder` under its own
name; `path` itself when it has none.  Every statement stays on its line, so that a message about the one gives the line of
the other.  What has been written out is said.
"""
function plain_command_file(path::AbstractString, db::AbstractString, tab::AbstractString; folder=mktempdir(), log=stdout)
    has_rules(path) || return path
    text = CF.command_text(path)
    # what the strict reader would stop on is stopped on here too, by the same words
    CF.refuse_inside(path, text, "Shock")
    CF.refuse_unknown(path, text)
    own = Dict{String,Vector{String}}()
    for (body, _, _) in CF.statements_of(text, "xset")
        listed = match(r"^([A-Za-z][A-Za-z0-9_]*)\s*(?:#[^#]*#)?\s*\(([^()]*)\)\s*$"s, body)
        listed === nothing || (own[lowercase(listed[1])] = String.(strip.(split(listed[2], ','), Ref([' ', '\n', '\t', '"']))))
    end
    source = Source(db, tab, own, nothing, nothing, nothing)
    out = IOBuffer()
    for (piece, line, ended) in CF.pieces(text)
        opening = match(r"^\s*shock\b"i, piece)
        side = opening === nothing ? nothing : match(CF.SHOCK_BODY, strip(SubString(piece, nextind(piece, lastindex(opening.match)))))
        rule = side === nothing ? "" : String(strip(side.captures[3]))
        if !ended || side === nothing || !any(form -> occursin(form, rule), (UNIFORM, RATE, SELECT, NUMBERS))
            print(out, piece, ended ? ";" : "")
            continue
        end
        before = match(r"^\s*", piece).match
        at = line + count(==('\n'), before)
        shocks, said = try
            written_out(source, dirname(abspath(path)), lowercase(side.captures[1]), side.captures[2], rule)
        catch problem
            problem isa ErrorException || rethrow()
            error("line $at of $path: `Shock ", CF.shown(side.match), "`: ", problem.msg)
        end
        println(log, basename(path), ", line $at: `Shock ", CF.shown(side.match), "`: ", said)
        print(out, before, join(("Shock $target = $(repr(value));" for (target, value) in shocks), " "),
            "\n"^(count(==('\n'), piece) - count(==('\n'), before)))
    end
    mkpath(folder)
    target = joinpath(folder, basename(path))
    write(target, take!(out))
    return target
end

export plain_command_file, has_rules

end
