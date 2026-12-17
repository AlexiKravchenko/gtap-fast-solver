module GTAPAggregate

# Aggregates a GTAP Data Base (basedata.har, sets.har, default.prm; GTAP model version 7 layout) to
# fewer regions, sectors and endowments, in Julia alone. The aggregation follows the rules of GTAP's
# own aggregation programs (GTAPAgg and FlexAgg, files aggdat.tab and aggpar.tab):
#
# - flows are summed; the share of the distribution parameters (DPSM) and the flexibility of the
#   expected rate of return (RFLX) are simple averages over the regions merged;
# - elasticities and the CDE parameters are averages weighted by the flows they apply to;
#   an elasticity that is the same in every region of the source database (as GTAP's are) is
#   averaged with world weights, as GTAPAgg does, and stays the same in every region; one that differs
#   between regions is averaged region by region.  Where all weights are zero (a commodity that a region does not
#   import, say) it is the simple average of what is merged: GTAPAgg writes 0 there, and the parameter is lost;
# - the mobility of an aggregated endowment is that of the largest of its parts (by world value),
#   and its transformation elasticity is the one the mapping file gives, for every region, or else the average of
#   its parts in each region, weighted by their supply.
#
# A mapping that keeps every element as it is leaves the flows and the parameters of the database as they are.
#
# The mapping is a GTAPAgg aggregation file (.agg): six sections, each opened and closed by a line
# that starts with "=", for new sectors, sector mapping, new regions, region mapping, new endowments
# and endowment mapping.  GTAPAgg's newer form of it, a header array file (.agr), is taken as it is too.

include(joinpath(@__DIR__, "gtap_har_io.jl"))
using .GTAPHarIO

export read_agg_file, aggregate_database, write_identity_agg, database_file, AggMapping

struct AggMapping
    sectors::Vector{String}
    sector_text::Vector{String}
    sector_map::Dict{String,String}      # source code (lowercase) => new sector
    regions::Vector{String}
    region_text::Vector{String}
    region_map::Dict{String,String}
    endowments::Vector{String}
    endowment_etrae::Dict{String,Float64} # new endowment => transformation elasticity, when given
    endowment_map::Dict{String,String}
end

# ---------------------------------------------------------------- the mapping file

function agg_sections(path)
    sections = Vector{Vector{String}}()
    current = nothing
    for raw in eachline(path)
        line = rstrip(replace(raw, '\t' => ' '))
        stripped = lstrip(line)
        startswith(stripped, "!") && continue
        if startswith(stripped, "=")
            if current === nothing
                current = String[]
            else
                push!(sections, current)
                current = nothing
            end
        elseif current !== nothing && !isempty(stripped)
            push!(current, stripped)
        end
    end
    current === nothing || error("$path: a section is not closed by a line starting with \"=\"")
    length(sections) == 6 || error("$path: expected 6 sections (sectors, sector mapping, regions, region mapping, endowments, endowment mapping), found $(length(sections))")
    return sections
end

valid_name(s) = occursin(r"^[A-Za-z][A-Za-z0-9_]{0,11}$", s)

function new_elements(lines, what, path)
    names = String[]
    texts = String[]
    for line in lines
        fields = strip.(split(line, '&'))
        name = String(fields[1])
        valid_name(name) || error("$path: $what name \"$name\" must start with a letter and have at most 12 letters, digits or underscores")
        lowercase(name) in lowercase.(names) && error("$path: $what \"$name\" is listed twice")
        push!(names, name)
        push!(texts, length(fields) >= 2 ? String(fields[2]) : name)
    end
    isempty(names) && error("$path: no new $what listed")
    return names, texts
end

function element_map(lines, targets, what, path)
    mapping = Dict{String,String}()
    lookup = Dict(lowercase(t) => t for t in targets)
    for line in lines
        fields = strip.(split(line, '&'))
        length(fields) >= 2 || error("$path: the $what mapping line \"$line\" has no \"&\"")
        code = lowercase(String(first(split(fields[1]))))
        target = String(strip(fields[end]))
        haskey(lookup, lowercase(target)) || error("$path: $what \"$code\" is mapped to \"$target\", which is not among the new $(what)s")
        haskey(mapping, code) && error("$path: $what \"$code\" is mapped twice")
        mapping[code] = lookup[lowercase(target)]
    end
    return mapping
end

"""
Text in lower case by the letters of ASCII alone.  The long name of Türkiye in the GTAP Data Base has a byte that is no
letter to Julia, and `lowercase` stops on it (InvalidCharError).
"""
lower(text) = String(UInt8[0x41 <= byte <= 0x5a ? byte + 0x20 : byte for byte in codeunits(String(text))])

"Whether a file is a header array file: it begins with a record of four bytes, the name of its first header."
is_header_array_file(path) = open(io -> read(io, 4), path) == reinterpret(UInt8, [Int32(4)])

"""
The mapping of a header array file of GTAPAgg (.agr).  For the commodities: COM the old ones, MCOM where each goes, ACOM the
new ones, ECOM their descriptions; so for the activities (ACT), the regions (REG) and the endowments (END), whose EEND has the
transformation elasticity, or the word mobile, as the fifth section of an .agg file.
"""
function read_agr_file(path::AbstractString)
    found = Dict(uppercase(strip(a.header)) => String.(strip.(a.values)) for a in read_har(path; strings_only=true))
    wanted = [start * set for set in ("COM", "ACT", "REG", "END") for start in ("", "M", "A", "E")]
    gone = filter(header -> !haskey(found, header), wanted)
    isempty(gone) || error("$path is a header array file and not an aggregation of GTAPAgg: it has no ", join(gone, ", "))
    for set in ("COM", "ACT", "REG", "END"), (one, other) in ((set, "M" * set), ("A" * set, "E" * set))
        length(found[one]) == length(found[other]) || error("$path: $one has $(length(found[one])) elements and $other $(length(found[other]))")
    end
    where_to(set) = Dict(zip(lower.(found[set]), lower.(found["M" * set])))
    where_to("ACT") == where_to("COM") || error("$path: the activities are not mapped as the commodities are, and the solver has ",
        "one list of sectors for both: map them alike in GTAPAgg")
    lines(names, others) = [name * " & " * other for (name, other) in zip(names, others)]
    return [found["ACOM"], lines(found["COM"], found["MCOM"]), found["AREG"], lines(found["REG"], found["MREG"]),
        lines(found["AEND"], (lower(value) == "mobile" || isempty(value) ? "& ---" : "& " * value for value in found["EEND"])),
        lines(found["END"], found["MEND"])], found["ECOM"], found["EREG"]
end

"""
    read_agg_file(path) -> AggMapping

Reads an aggregation file of GTAPAgg: the text form (.agg) or the header array file (.agr), told apart by what is in them.
"""
function read_agg_file(path::AbstractString)
    from_har = is_header_array_file(path)
    s, sector_names, region_names = from_har ? read_agr_file(path) : (agg_sections(path), nothing, nothing)
    sectors, sector_text = new_elements(s[1], "sector", path)
    regions, region_text = new_elements(s[3], "region", path)
    # (a description can have an "&" in it, which the text form cannot)
    from_har && ((sector_text, region_text) = (sector_names, region_names))
    endowment_names = String[]
    etrae = Dict{String,Float64}()
    for line in s[5]
        fields = strip.(split(line, '&'))
        name = String(fields[1])
        valid_name(name) || error("$path: endowment name \"$name\" must start with a letter and have at most 12 letters, digits or underscores")
        push!(endowment_names, name)
        # an elasticity, or nothing or dashes for the average of the database's: anything else is a slip of the pen,
        # and averaging it away would change the model without a word
        given = length(fields) >= 3 ? fields[3] : ""
        if any(!=('-'), given)
            value = tryparse(Float64, replace(given, r"[dD]" => "e"))
            value !== nothing && isfinite(value) || error("$path: the transformation elasticity of endowment \"$name\" is \"$given\", which is not a number (write --- to average those of the database)")
            etrae[name] = value
        end
    end
    isempty(endowment_names) && error("$path: no new endowments listed")
    return AggMapping(
        sectors, sector_text, element_map(s[2], sectors, "sector", path),
        regions, region_text, element_map(s[4], regions, "region", path),
        endowment_names, etrae, element_map(s[6], endowment_names, "endowment", path),
    )
end

# ---------------------------------------------------------------- helpers

# A file of the database, found whatever the case of its name (GTAP's packages have Basedata.har).
function database_file(folder, name)
    isdir(folder) || error("no folder $folder")
    for f in readdir(folder)
        lowercase(f) == lowercase(name) && return joinpath(folder, f)
    end
    error("$folder has no $name (a GTAP Data Base folder holds basedata.har, sets.har and default.prm)")
end

# the stamps of the program that wrote a file: not carried over, since this program writes the new files
const CREATION_STAMPS = ("XXCR", "XXCD", "XXCP")

byheader(arrays) = Dict(uppercase(a.header) => a for a in arrays)

function strings_of(sets, header)
    haskey(sets, header) || error("sets.har has no header $header")
    return sets[header].values
end

# index map from source elements to new elements, checked to cover every source element
function index_map(source, mapping, targets, what)
    lookup = Dict(lowercase(t) => k for (k, t) in enumerate(targets))
    result = Int[]
    for code in source
        target = get(mapping, lowercase(code), nothing)
        target === nothing && error("The mapping does not say where $what \"$code\" goes")
        push!(result, lookup[lowercase(target)])
    end
    extra = setdiff(keys(mapping), lowercase.(source))
    isempty(extra) || error("The mapping lists $(what)s that are not in the database: $(join(sort!(collect(extra)), ", "))")
    empty = [t for (k, t) in enumerate(targets) if !(k in result)]
    isempty(empty) || error("No $what of the database is mapped to: $(join(empty, ", "))")
    return result
end

# sums an array over the maps of its dimensions
function aggregate_sum(values::AbstractArray, maps::Vector{Vector{Int}}, sizes::Vector{Int})
    out = zeros(Float64, Tuple(sizes))
    for I in CartesianIndices(values)
        J = CartesianIndex(ntuple(d -> maps[d][I[d]], ndims(values)))
        out[J] += values[I]
    end
    return out
end

aggregate_sum(values::AbstractArray{<:Any,0}, maps, sizes) = fill(Float64(values[]), ())

# Weighted average of what is merged, with weights of the same shape: the simple average where all weights are zero, and
# the value itself, to the last digit, where nothing is merged.
function weighted(values, weights, maps, sizes)
    numerator = aggregate_sum(Float64.(values) .* Float64.(weights), maps, sizes)
    denominator = aggregate_sum(Float64.(weights), maps, sizes)
    total, members = aggregate_sum(Float64.(values), maps, sizes), aggregate_sum(ones(size(values)), maps, sizes)
    return [m == 1 ? t : d == 0 ? t / m : n / d for (n, d, t, m) in zip(numerator, denominator, total, members)]
end

# For a (sector, region) parameter: world weights when the parameter is the same in every region,
# region by region otherwise.
function weighted_sector_region(values, weights, sector_map, region_map, n_sectors, n_regions)
    region_generic = all(values[:, r] == values[:, 1] for r in axes(values, 2))
    if region_generic
        world = vec(sum(Float64.(weights); dims=2))
        per_sector = weighted(values[:, 1], world, [sector_map], [n_sectors])
        return repeat(reshape(per_sector, :, 1), 1, n_regions)
    end
    return weighted(values, weights, [sector_map, region_map], [n_sectors, n_regions])
end

sum_over(a, dims) = dropdims(sum(Float64.(a); dims=dims); dims=dims)

# ---------------------------------------------------------------- the aggregation

# The sets that the arrays of the standard model range over, in their order (tests\regression.jl holds this against the model
# file; ESDC and ESMC are read by GTAP's own files only).  The weights and the parameters are taken by place.
const DIMENSIONS = Dict{String,Vector{String}}(header => split(sets) for (sets, headers) in (
        "REG" => "DPSM SAVE VDEP VKB ESBG ESBI RFLX", "MARG" => "ESBS",
        "COMM REG" => "VDGP VDGB VDPP VDPB VDIP VDIB VMGP VMGB VMPP VMPB VMIP VMIB SUBP INCP ESBD ESBM ESBQ ESDC ESMC",
        "ACTS REG" => "ESBT ESBC ESBV ETRQ", "ENDW REG" => "ETRE", "MARG REG" => "VST", "ENDW ENDWT" => "EFLG",
        "ENDW ACTS REG" => "EVFP EVFB EVOS", "COMM ACTS REG" => "VDFP VDFB VMFP VMFB MAKS MAKB",
        "COMM REG REG" => "VMSB VCIF VFOB VXSB", "MARG COMM REG REG" => "VTWR") for header in split(headers))

"""
Stops when an array of the standard model has its dimensions in another order than the model, or other ones.  With `VDPP`
written by region and commodity, names and numbers together, the flow itself came out right and every parameter that it
weighs came out wrong, without a word.
"""
function refuse_other_dimensions(source, data_list, parm_list)
    for (file, arrays) in (("basedata.har", data_list), ("default.prm", parm_list)), a in arrays
        wanted = get(DIMENSIONS, uppercase(strip(a.header)), nothing)
        (wanted === nothing || a.kind == :strings) && continue
        found = uppercase.(strip.(a.sets))
        # activities and commodities are one list here, and some databases name both by one set; the types of mobility are
        # known by their names (refuse_other_mobility)
        one_list(set) = set == "ACTS" ? "COMM" : set
        same = length(found) == length(wanted) && (wanted[end] == "ENDWT" ? found[1] == "ENDW" :
            one_list.(found) == one_list.(wanted) && !(first(wanted, 2) == ["COMM", "ACTS"] && first(found, 2) == ["ACTS", "COMM"]))
        same || error("in $(database_file(source, file)) the array $(strip(a.header)) is over ",
            isempty(found) ? "no sets" : "(" * join(found, ",") * ")", ", and the model has it over (", join(wanted, ","),
            ").  It would be read wrongly: write it over those sets, in that order")
    end
    return nothing
end

"""
Stops unless every endowment has one type of mobility, 1 in one column of EFLG and 0 in the others, as the model asserts:
without any, an endowment was taken for a mobile one.
"""
function refuse_other_mobility(source, flags, endw)
    where = "in $(database_file(source, "default.prm")) the array EFLG "
    types = lowercase.(strip.(flags.labels[2]))
    sort(types) == ["fixed", "mobile", "sluggish"] || error(where, "has the types of mobility ", join(types, ", "),
        ", and the model has mobile, sluggish and fixed")
    size(flags.values, 1) == length(endw) || error(where, "has $(size(flags.values, 1)) endowments, and sets.har $(length(endw))")
    for (place, name) in enumerate(endw)
        row = flags.values[place, :]
        count(==(1), row) == 1 && count(iszero, row) == length(row) - 1 || error(where, "has ", join(row, ", "), " for the ",
            "endowment $name: one of its types (", join(types, ", "), ") has to be 1 and the others 0")
    end
    return nothing
end

"""
Stops when an array of the database has its elements in another order sets.har, or other ones: the numbers are taken by
their places, and would go to the wrong regions or sectors without a word (the solver stops on such a database too).  An
array without names, or with numbers for them, has nothing to compare.
"""
function refuse_other_labels(source, sets_list, data_list, parm_list)
    # the sets that the arrays range over, and no other texts of the file
    ranged = Set(uppercase(strip(set)) for arrays in (data_list, parm_list) for a in arrays if a.kind == :real for set in a.sets)
    elements = Dict(uppercase(strip(a.header)) => lower.(strip.(a.values)) for a in sets_list
        if a.kind == :strings && uppercase(strip(a.header)) in ranged)
    for (file, arrays) in (("basedata.har", data_list), ("default.prm", parm_list)), a in arrays
        a.kind == :real || continue
        for (set, names) in zip(a.sets, a.labels)
            wanted = get(elements, uppercase(strip(set)), nothing)
            found = lower.(strip.(names))
            (wanted === nothing || found == wanted || found == string.(eachindex(found))) && continue
            place = something(findfirst(k -> k > length(wanted) || found[k] != wanted[k], eachindex(found)), length(found) + 1)
            error("in $(database_file(source, file)) the array $(strip(a.header)) does not have the elements of the set ",
                "$(uppercase(strip(set))) as sets.har has them: place $place is ",
                place > length(found) ? "missing" : names[place],
                place > length(wanted) ? ", and the set has $(length(wanted))" : " and not $(wanted[place])",
                ".  Its numbers would go to the wrong elements: write the sets and the arrays of the database in one order")
        end
    end
    return nothing
end

"""
    aggregate_database(source_folder, mapping, out_folder; log=stdout)

Writes basedata.har, sets.har and default.prm of the aggregated database to `out_folder`.
"""
function aggregate_database(source::AbstractString, m::AggMapping, out::AbstractString; log=stdout)
    files = Dict(f => database_file(source, f) for f in ("basedata.har", "sets.har", "default.prm"))
    sets_list = read_har(files["sets.har"])
    data_list = read_har(files["basedata.har"])
    parm_list = read_har(files["default.prm"])
    sets = byheader(sets_list)
    data = byheader(data_list)
    parm = byheader(parm_list)

    reg = strings_of(sets, "REG")
    comm = strings_of(sets, "COMM")
    acts = strings_of(sets, "ACTS")
    endw = strings_of(sets, "ENDW")
    marg = strings_of(sets, "MARG")
    lowercase.(acts) == lowercase.(comm) || error("The activities of this database differ from its commodities; the mapping file maps one list of sectors to both")

    refuse_other_dimensions(source, data_list, parm_list)
    refuse_other_labels(source, sets_list, data_list, parm_list)
    haskey(parm, "EFLG") || error("default.prm has no header EFLG")
    refuse_other_mobility(source, parm["EFLG"], endw)

    rmap = index_map(reg, m.region_map, m.regions, "region")
    cmap = index_map(comm, m.sector_map, m.sectors, "sector")
    emap = index_map(endw, m.endowment_map, m.endowments, "endowment")
    nr, nc, ne = length(m.regions), length(m.sectors), length(m.endowments)

    # margin commodities: the new sectors that hold a margin commodity of the database
    marg_new = unique([cmap[findfirst(==(lowercase(x)), lowercase.(comm))] for x in marg])
    sort!(marg_new)
    new_marg = m.sectors[marg_new]
    mmap = [findfirst(==(cmap[findfirst(==(lowercase(x)), lowercase.(comm))]), marg_new) for x in marg]

    # capital: the model names it "capital"
    capital_source = haskey(sets, "ENDC") ? sets["ENDC"].values : ["Capital"]
    capital_new = unique(m.endowments[emap[findfirst(==(lowercase(c)), lowercase.(endw))]] for c in capital_source)
    length(capital_new) == 1 && lowercase(capital_new[1]) == "capital" ||
        error("The GTAP model needs one endowment named \"Capital\" that holds the capital of the database; this mapping puts it in $(join(capital_new, ", "))")
    capital_index = findfirst(==(lowercase(capital_new[1])), lowercase.(m.endowments))
    for (k, e) in enumerate(endw)
        if emap[k] == capital_index && !(lowercase(e) in lowercase.(capital_source))
            error("Endowment \"$e\" is mapped to Capital; the model's capital may hold only the capital of the database")
        end
    end

    targets = Dict("REG" => (rmap, m.regions), "COMM" => (cmap, m.sectors), "ACTS" => (cmap, m.sectors),
                   "ENDW" => (emap, m.endowments), "MARG" => (mmap, new_marg))

    function maps_for(a::HarArray)
        maps = Vector{Int}[]
        sizes = Int[]
        labels = Vector{String}[]
        for (d, s) in enumerate(a.sets)
            key = uppercase(s)
            if haskey(targets, key)
                map, names = targets[key]
                length(map) == size(a.values, d) || error("$(a.header): its set $s has $(size(a.values, d)) elements, sets.har has $(length(map))")
                push!(maps, map); push!(sizes, length(names)); push!(labels, names)
            else
                push!(maps, collect(1:size(a.values, d))); push!(sizes, size(a.values, d)); push!(labels, a.labels[d])
            end
        end
        return maps, sizes, labels
    end

    # ---- basedata
    new_data = HarArray[]
    for a in data_list
        h = uppercase(a.header)
        h in CREATION_STAMPS && continue
        if a.kind != :real || isempty(a.sets)
            push!(new_data, a)
        elseif h == "DPSM"
            maps, sizes, labels = maps_for(a)
            values = weighted(a.values, ones(size(a.values)), maps, sizes)
            push!(new_data, har_real(a.header, a.longname, a.coefficient, a.sets, labels, values))
        else
            maps, sizes, labels = maps_for(a)
            push!(new_data, har_real(a.header, a.longname, a.coefficient, a.sets, labels, aggregate_sum(a.values, maps, sizes)))
        end
    end

    # ---- weights from the database (as in GTAPAgg's aggpar.tab)
    V(h) = (haskey(data, h) || error("basedata.har has no header $h"); Float64.(data[h].values))
    VDFP, VMFP = V("VDFP"), V("VMFP")
    vpp = V("VDPP") .+ V("VMPP")                                       # household purchases
    var = sum_over(V("EVFP"), 1)                                       # value added (a, r)
    vfpcr = sum_over(VDFP .+ VMFP, 1)                                  # intermediate purchases (a, r)
    vmcr = sum_over(VMFP, 2) .+ V("VMPP") .+ V("VMGP") .+ V("VMIP")    # imports (c, r)
    vdcr = sum_over(VDFP, 2) .+ V("VDPP") .+ V("VDGP") .+ V("VDIP")    # domestic purchases (c, r)
    vinvest = vec(sum(V("VDIP") .+ V("VMIP"); dims=1))
    vgp = vec(sum(V("VDGP") .+ V("VMGP"); dims=1))
    endsup = sum_over(V("EVOS"), 2)                                    # endowment supply (e, r)
    makescom = sum_over(V("MAKS"), 1)                                  # output of activity (a, r)
    makebind = sum_over(V("MAKB"), 2)                                  # supply of commodity (c, r)
    facwld = vec(sum(endsup; dims=2))
    vst = haskey(data, "VST") ? vec(sum(V("VST"); dims=2)) : ones(length(marg))

    sr(h, w) = weighted_sector_region(parm[h].values, w, cmap, rmap, nc, nr)
    r1(h, w) = weighted(parm[h].values, w, [rmap], [nr])

    # endowment mobility: the type of the largest part, by world value; ties to the first type
    flag_source = parm["EFLG"]
    nt = size(flag_source.values, 2)
    share = weighted(flag_source.values, repeat(facwld, 1, nt), [emap, collect(1:nt)], [ne, nt])
    flags = zeros(Float64, ne, nt)
    for e in 1:ne
        flags[e, argmax(share[e, :])] = 1.0
    end
    types = lowercase.(strip.(flag_source.labels[2]))

    rule = Dict{String,Function}(
        "INCP" => () -> weighted(parm["INCP"].values, vpp, [cmap, rmap], [nc, nr]),
        "SUBP" => () -> weighted(parm["SUBP"].values, vpp, [cmap, rmap], [nc, nr]),
        "ESBV" => () -> sr("ESBV", var),
        "ESBC" => () -> sr("ESBC", vfpcr),
        "ESBT" => () -> weighted(parm["ESBT"].values, vfpcr .+ var, [cmap, rmap], [nc, nr]),
        "ESBM" => () -> sr("ESBM", vmcr),
        "ESMC" => () -> sr("ESMC", vmcr),
        "ESBD" => () -> sr("ESBD", vmcr .+ vdcr),
        "ESDC" => () -> sr("ESDC", vmcr .+ vdcr),
        "ETRQ" => () -> weighted(parm["ETRQ"].values, makescom, [cmap, rmap], [nc, nr]),
        "ESBQ" => () -> weighted(parm["ESBQ"].values, makebind, [cmap, rmap], [nc, nr]),
        "ESBI" => () -> r1("ESBI", vinvest),
        "ESBG" => () -> r1("ESBG", vgp),
        "RFLX" => () -> r1("RFLX", ones(length(reg))),
        "ESBS" => () -> weighted(parm["ESBS"].values, vst, [mmap], [length(new_marg)]),
        "ETRE" => () -> begin
            values = weighted(parm["ETRE"].values, endsup, [emap, rmap], [ne, nr])
            for (e, name) in enumerate(m.endowments)
                haskey(m.endowment_etrae, name) && (values[e, :] .= m.endowment_etrae[name])
            end
            values
        end,
        "EFLG" => () -> flags,
    )

    new_parm = HarArray[]
    for a in parm_list
        h = uppercase(a.header)
        h in CREATION_STAMPS && continue
        if haskey(rule, h)
            maps, sizes, labels = maps_for(a)
            push!(new_parm, har_real(a.header, a.longname, a.coefficient, a.sets, labels, rule[h]()))
        elseif h == "SLUG"
            # 1 for an endowment that is not mobile (sluggish or sector-specific), as in GTAP's files
            mobile_type = findfirst(==("mobile"), types)
            push!(new_parm, har_int(a.header, a.longname, reshape(Int32.(flags[:, mobile_type] .== 0), :, 1)))
        elseif a.kind != :real || isempty(a.sets) || all(!haskey(targets, uppercase(s)) for s in a.sets)
            push!(new_parm, a)
        else
            # no rule says how to merge it; one of which nothing is merged stays as it is, under the new names
            maps, sizes, labels = maps_for(a)
            if all(allunique, maps)
                push!(new_parm, har_real(a.header, a.longname, a.coefficient, a.sets, labels, aggregate_sum(a.values, maps, sizes)))
            else
                println(log, "  default.prm: header $(a.header) has no aggregation rule and is left out")
            end
        end
    end

    # ---- sets
    mobile = [m.endowments[e] for e in 1:ne if flags[e, findfirst(==("mobile"), types)] > 0]
    sluggish = [m.endowments[e] for e in 1:ne if flags[e, findfirst(==("sluggish"), types)] > 0]
    fixed = [m.endowments[e] for e in 1:ne if flags[e, findfirst(==("fixed"), types)] > 0]
    labour = [e for e in mobile if lowercase(e) != "capital"]
    etre = new_parm[findfirst(a -> uppercase(a.header) == "ETRE", new_parm)].values
    for e in 1:ne
        if m.endowments[e] in sluggish && any(etre[e, :] .>= 0)
            error("Endowment \"$(m.endowments[e])\" is sluggish, and the model needs its transformation elasticity below 0: give a negative value in section 5 of the mapping file")
        end
    end
    new_sets = HarArray[]
    for h in ("DREL", "DVER")
        haskey(sets, h) && push!(new_sets, sets[h])
    end
    push!(new_sets, har_string("REG", "Set REG  Regions", m.regions))
    push!(new_sets, har_string("COMM", "Set COMM  Commodities", m.sectors))
    push!(new_sets, har_string("MARG", "Set MARG  Margin commodities", new_marg))
    push!(new_sets, har_string("ACTS", "Set ACTS  Activities", m.sectors))
    push!(new_sets, har_string("ENDW", "Set ENDW  Endowments", m.endowments))
    push!(new_sets, har_string("ENDS", "Set ENDWS  Sluggish endowment(s)", sluggish))
    push!(new_sets, har_string("ENDM", "Set ENDWM  Mobile endowments", mobile))
    push!(new_sets, har_string("ENDF", "Set ENDWF  Sector-specific endowment(s)", fixed))
    push!(new_sets, har_string("ENDC", "Set ENDWC  Capital endowment", capital_new))
    push!(new_sets, har_string("ENDL", "Set ENDWL  Labor endowment(s)", labour))
    for h in ("ENDT", "TARS", "BOPF")
        haskey(sets, h) && push!(new_sets, sets[h])
    end
    push!(new_sets, har_string("LREG", "Set LREG Long names of the regions", m.region_text))
    push!(new_sets, har_string("LCOM", "Set LCOM Long names of the commodities", m.sector_text))
    push!(new_sets, har_string("LACT", "Set LACT Long names of the activities", m.sector_text))
    endowment_text = [haskey(sets, "LEND") && length(sets["LEND"].values) == length(endw) ?
        join(unique(sets["LEND"].values[emap .== e]), ", ") : m.endowments[e] for e in 1:ne]
    push!(new_sets, har_string("LEND", "Set LEND Long names of the endowments", [first(t, 70) for t in endowment_text]))
    push!(new_sets, har_string("DREG", "Set DREG regions of the source database", reg))
    push!(new_sets, har_string("DCOM", "Set DCOM commodities of the source database", comm))
    push!(new_sets, har_string("DEND", "Set DEND endowments of the source database", endw))
    push!(new_sets, har_string("MREG", "Mapping MREG from DREG to REG", m.regions[rmap]))
    push!(new_sets, har_string("MCOM", "Mapping MCOM from DCOM to COMM", m.sectors[cmap]))
    push!(new_sets, har_string("MEND", "Mapping MEND from DEND to ENDW", m.endowments[emap]))

    mkpath(out)
    write_har(joinpath(out, "sets.har"), new_sets)
    write_har(joinpath(out, "basedata.har"), new_data)
    write_har(joinpath(out, "default.prm"), new_parm)
    return (regions=nr, sectors=nc, endowments=ne, margins=new_marg,
            mobile=mobile, sluggish=sluggish, fixed=fixed)
end

# ---------------------------------------------------------------- a starting mapping

"""
    write_identity_agg(source_folder, path)

Writes an aggregation file that keeps every region, sector and endowment of the database as it is,
with their long names: a starting point to edit.
"""
function write_identity_agg(source::AbstractString, path::AbstractString)
    sets = byheader(read_har(database_file(source, "sets.har")))
    parm = byheader(read_har(database_file(source, "default.prm")))
    reg, comm, endw = sets["REG"].values, sets["COMM"].values, sets["ENDW"].values
    long(h, codes) = haskey(sets, h) && length(sets[h].values) == length(codes) ? sets[h].values : codes
    lreg, lcom, lend = long("LREG", reg), long("LCOM", comm), long("LEND", endw)
    flags = parm["EFLG"]
    refuse_other_dimensions(source, HarArray[], values(parm))
    refuse_other_mobility(source, flags, endw)
    types = lowercase.(strip.(flags.labels[2]))
    etre = parm["ETRE"].values
    w = 12
    open(path, "w") do io
        println(io, "! Aggregation file in the layout of GTAPAgg, written by the fast GTAP solver's aggregate.jl.")
        println(io, "! It keeps every element of the database as it is: edit the new names (sections 1, 3, 5)")
        println(io, "! and the name after \"&\" on each mapping line (sections 2, 4, 6).")
        println(io, "! Six sections, each opened and closed by a line that starts with \"=\". Lines with \"!\" are notes.")
        println(io, "! Names: a letter first, at most 12 letters, digits or underscores. Keep one endowment named Capital.")
        println(io, "!")
        println(io, "! Section 1: new sectors (name & description)")
        println(io, "= = = = = =")
        for (c, t) in zip(comm, lcom); println(io, rpad(c, w + 1), "& ", t); end
        println(io, "= = = = = =")
        println(io, "! Section 2: sector mapping (code  description  & new sector)")
        println(io, "= = = = = =")
        # (a code is read up to its first blank: one is kept after a name that fills its column)
        for (c, t) in zip(comm, lcom); println(io, rpad(c, max(8, length(c) + 1)), rpad(first(t, 45), 46), "&  ", c); end
        println(io, "= = = = = =")
        println(io, "! Section 3: new regions (name & description)")
        println(io, "= = = = = =")
        for (r, t) in zip(reg, lreg); println(io, rpad(r, w + 1), "& ", t); end
        println(io, "= = = = = =")
        println(io, "! Section 4: region mapping (code  description  & new region)")
        println(io, "= = = = = =")
        for (r, t) in zip(reg, lreg); println(io, rpad(r, max(5, length(r) + 1)), rpad(first(t, 45), 46), "&  ", r); end
        println(io, "= = = = = =")
        println(io, "! Section 5: new endowments (name & mobility & transformation elasticity, or --- to average the database's)")
        println(io, "! The mobility written here is for information: the aggregated endowment takes that of its largest part.")
        println(io, "! A number holds for every region; --- averages in each region what its parts have there.")
        println(io, "= = = = = =")
        for (k, e) in enumerate(endw)
            t = types[argmax(flags.values[k, :])]
            # the file has one number for an endowment: where its regions have different ones, none can stand for them
            own = etre[k, :]
            value = t == "mobile" || any(!=(own[1]), own) ? "     --- " : string(own[1])
            println(io, rpad(e, w + 3), "& ", lpad(t, 8), " & ", value, " & ")
        end
        println(io, "= = = = = =")
        println(io, "! Section 6: endowment mapping (code  description  & new endowment)")
        println(io, "= = = = = =")
        for (e, t) in zip(endw, lend); println(io, rpad(e, max(15, length(e) + 1)), rpad(first(t, 32), 33), "& ", e); end
        println(io, "= = = = = =")
    end
    return path
end

end
