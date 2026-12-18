module GTAPBehaviourCheck

"""
A check of a finished run that does not rest on the solver's own measures of accuracy (added in version 1.2.0).

The solver follows the linearised equations of the model along the path of the shock.  The model behind them is
written in levels: demands with a constant elasticity of substitution (CES).  At the true solution these levels
equations hold exactly, whatever the size of the shock; at a solution that is off, they do not.  This file takes
the end of a run - the database before, the updated database and the percentage changes of the prices and
quantities - and works out by how much the levels form of the demand equations of the standard GTAP model,
version 7, fails to hold:

    private, government, investment   the price of the composite of domestic and imported goods (ESUBD), and
                                      the share of the domestic good in spending
    firms                             the share of the domestic good in each activity's spending on a commodity
    imports by source                 the quantity bought from each source (ESUBM), and the price of the
                                      composite import
    value added                       the share of each endowment in an activity's value added (ESUBVA)

A gap is in per cent of the price or quantity, or in percentage points of the share.  Needs GTAPAXTReader,
GTAPHARState, GTAPTabCompiler and GTAPModelText loaded first.  It reads; it changes nothing of the run.  A model
that lacks one of the names of a group, or has an equation or an elasticity of its own in its place, or a scenario
that shocks a technical change the group leaves out, has that group left out, with the reason.
"""

using ..GTAPAXTReader
using ..GTAPHARState
using ..GTAPTabCompiler
using ..GTAPModelText

const AR = GTAPAXTReader
const HS = GTAPHARState
const TC = GTAPTabCompiler

"A gap above this (per cent, or percentage points of a share) is counted: the floor of the solver's yardstick."
const TOLERANCE = 0.01

# The data are stored in single precision, which holds a value to its seven digits only down to its smallest
# normal number, 1.2e-38.  Below that a stored value is a multiple of 1.4e-45, and a share of such flows is
# rounding: a database with purchases of 4e-45 in one region showed gaps of a percentage point in runs whose
# results agreed with a finer run in every digit compared.  A cell with such a flow is left out.
const SMALLEST = Float64(floatmin(Float32))

"Whether stored values carry their digits: each is zero or not below the smallest normal number."
stored_whole(values) = all(value -> value == 0.0 || value >= SMALLEST, values)

# What each group takes from the model file: the equations whose levels form it works out, and the elasticity.
const RESTS_ON = Dict(
    "private" => ["e_qpd", "e_qpm", "e_ppa", "e_ppd", "e_ppm", "esubd"],
    "government" => ["e_qgd", "e_qgm", "e_pga", "e_pgd", "e_pgm", "esubd"],
    "investment" => ["e_qid", "e_qim", "e_pia", "e_pid", "e_pim", "esubd"],
    "firms" => ["e_qfd", "e_qfm", "e_pfa", "e_pfd", "e_pfm", "esubd"],
    "imports" => ["e_qxs", "e_pms", "esubm"],
    "value added" => ["e_qfe", "e_pva", "e_pfe", "esubva"],
)

struct Group
    name::String
    unit::String
    cells::Int
    largest::Float64
    where::String
    above::Int
    note::String
end

skipped(name, note) = Group(name, "", 0, NaN, "", 0, note)

mutable struct Tally
    cells::Int
    largest::Float64
    where::String
    above::Int
end

Tally() = Tally(0, 0.0, "", 0)

function count!(tally::Tally, gap, label)
    isfinite(gap) || return tally
    tally.cells += 1
    abs(gap) > TOLERANCE && (tally.above += 1)
    if abs(gap) > abs(tally.largest)
        tally.largest = gap
        tally.where = label()
    end
    return tally
end

group(name, unit, tally::Tally) = Group(name, unit, tally.cells, tally.largest, tally.where, tally.above, "")

function string_sets(path, names)
    bytes = read(path)
    records = AR._records(bytes)
    positions, _ = AR._outer_fields(bytes, records)
    return Dict(lowercase(name) => lowercase.(AR._read_outer_1c(bytes, records, positions, uppercase(name)))
        for name in names)
end

"The variables the checks read from the results of a run: lines of any other variable are passed over."
const WANTED = Set(["pds", "pms", "ppa", "pga", "pia", "pid", "pim", "tpd", "tpm", "tgd", "tgm", "tid", "tim",
    "tfd", "tfm", "qms", "peb", "tfe"])

"Percentage changes of the run, by variable: labels joined with | => value.  With `wanted`, of those variables only."
function solution(path, wanted=nothing)
    found = Dict{String,Dict{String,Float64}}()
    open(path) do io
        header = split(readline(io), ',')
        value_column = findfirst(==("value"), header)
        first_label = findfirst(==("dim1"), header)
        count_column = findfirst(==("dim_count"), header)
        (value_column === nothing || first_label === nothing || count_column === nothing) &&
            error("$path does not have the columns of a solution")
        for line in eachline(io)
            isempty(line) && continue
            if wanted !== nothing
                cut = findfirst(',', line)
                cut === nothing && continue
                lowercase(SubString(line, 1, prevind(line, cut))) in wanted || continue
            end
            fields = split(line, ',')
            dimensions = parse(Int, fields[count_column])
            label = join((lowercase(fields[first_label + k - 1]) for k in 1:dimensions), '|')
            get!(() -> Dict{String,Float64}(), found, lowercase(fields[1]))[label] = parse(Float64, fields[value_column])
        end
    end
    return found
end

"""
One plus the percentage change over a hundred, for a variable of the run.  A variable that the condensation file
omits is zero throughout; one that is neither in the results nor omitted is not known (`nothing`).
"""
function ratio_of(results, omitted, name)
    values = get(results, name, nothing)
    if values === nothing
        name in omitted || return nothing
        return label -> 1.0
    end
    return label -> 1.0 + get(values, label, NaN) / 100.0
end

"The price of a CES composite relative to before: shares before, prices relative to before."
function ces_price(shares, ratios, sigma)
    if abs(1.0 - sigma) < 1e-9
        return exp(sum(share * log(ratio) for (share, ratio) in zip(shares, ratios) if share > 0.0))
    end
    return sum(share * ratio^(1.0 - sigma) for (share, ratio) in zip(shares, ratios) if share > 0.0)^(1.0 / (1.0 - sigma))
end

"""
The effective units per physical unit of an import.  The command file of the run includes the base closure
and any zero shocks added for the scope.  Use its statements, not the names in the manifest, for amounts.
Every supported path ends at the same ratio.  The requested shock cannot stand in for a partial run.
"""
function import_efficiency(comm, reg, shocked, run)
    if run === nothing
        return nothing, "ams" in shocked ? "the applied ams shocks are unavailable" : nothing
    end
    file, command = run.file, run.command
    if !("ams" in command.exogenous_names(file)) ||
            any(s -> s.left.variable == "ams" || s.right.variable == "ams", command.swap_statements(file))
        return nothing, "the closure does not fix all components of ams"
    end
    changes = [s for s in command.shock_statements(file) if s.variable == "ams" && !iszero(s.value)]
    if isempty(changes)
        return nothing, "ams" in shocked ? "the command file lacks the reported ams shocks" : nothing
    end
    info = run.summary()
    if get(info, "continuation_complete", "") != "true" ||
            !isapprox(something(tryparse(Float64, get(info, "final_lambda", "")), NaN), 1.0; atol=1e-12, rtol=0.0) ||
            !(get(info, "shock_path", "") in ("geometric", "level", "piecewise-geometric", "piecewise-smooth-geometric"))
        return nothing, "the run does not establish that the full ams shocks were applied"
    end
    commodities = Dict(c => i for (i, c) in pairs(comm))
    regions = Dict(r => i for (i, r) in pairs(reg))
    ratios = Dict{NTuple{3,Int},Float64}()
    for shock in changes
        length(shock.labels) == 3 || error("Expected a commodity, source and destination for ams")
        c, s, d = lowercase.(shock.labels)
        key = (commodities[c], regions[s], regions[d])
        ratio = 1.0 + shock.value / 100.0
        isfinite(ratio) && ratio > 0.0 || error("Invalid level ratio for ams($c,$s,$d)")
        ratios[key] = ratio
    end
    return ratios, nothing
end

"""
The checks of one run.  `results_dir` holds `julia_integrated_solution.csv` and `julia_gauss_updated.har`;
`db` holds the database of before; `shocked` names the variables the scenario shocks.
Returns the groups; writes nothing.
"""
function check(results_dir, db, tab_path, sti_path, shocked=Set{String}(); run=nothing)
    program = TC.parse_tab_program_file(tab_path)
    # the equations and formulas in which a model of the user's own is another than the standard model
    own_statements = GTAPModelText.own_equations_and_formulas(tab_path)
    "Why a group is left out for what the model file has of its own (nothing: it has nothing for it)."
    function own_for(group_name)
        changed = intersect(RESTS_ON[group_name], own_statements)
        return isempty(changed) ? nothing : "the model file has its own " * join(uppercase.(changed), ", ")
    end
    omitted = Set(TC.parse_tab_sti_file(sti_path).omitted)
    header_of = Dict(read.name => (read.file_name, read.header) for read in program.reads)
    declared = Dict(item.name => [qualifier.set_name for qualifier in item.qualifiers] for item in program.coefficients)
    sets = string_sets(joinpath(db, "sets.har"), ("REG", "COMM", "ACTS", "ENDW"))
    results = solution(joinpath(results_dir, "julia_integrated_solution.csv"), WANTED)

    data_names = ["vdpp", "vmpp", "vdgp", "vmgp", "vdip", "vmip", "vdfp", "vmfp", "vxsb", "vmsb", "evfp"]
    parameter_names = ["esubd", "esubm", "esubva"]
    known(name) = haskey(header_of, name)
    headers(names, file) = Set(header_of[name][2] for name in names if known(name) && header_of[name][1] == file)
    before = HS.load_har_template(joinpath(db, "basedata.har"), headers(data_names, "gtapdata");
        require_all=false, writable=false)
    after = HS.load_har_template(joinpath(results_dir, "julia_gauss_updated.har"), headers(data_names, "gtapdata");
        require_all=false, writable=false)
    parameters = HS.load_har_template(joinpath(db, "default.prm"), headers(parameter_names, "gtapparm");
        require_all=false, writable=false)

    "The array of a coefficient with the sizes of its sets, or nothing."
    function array(template, name, expected_sets)
        known(name) || return nothing
        get(declared, name, nothing) == expected_sets || return nothing
        field = get(template.fields, header_of[name][2], nothing)
        field === nothing && return nothing
        sizes = Tuple(length(sets[set_name]) for set_name in expected_sets)
        length(field.values) == prod(sizes) || return nothing
        return reshape(field.values, sizes)
    end
    reg, comm, acts, endw = sets["reg"], sets["comm"], sets["acts"], sets["endw"]
    groups = Group[]
    esubd = array(parameters, "esubd", ["comm", "reg"])
    pds, pms = ratio_of(results, omitted, "pds"), ratio_of(results, omitted, "pms")

    # --- the composite of the domestic and the imported good, by buyer ----------------------------------------------
    # prices the buyer pays: the market price times the power of the buyer's tax
    for (buyer, domestic, imported, composite, taxes, direct) in (
        ("private", "vdpp", "vmpp", "ppa", ("tpd", "tpm"), nothing),
        ("government", "vdgp", "vmgp", "pga", ("tgd", "tgm"), nothing),
        ("investment", "vdip", "vmip", "pia", ("tid", "tim"), ("pid", "pim")),
    )
        names = ("$buyer: price of the domestic-import composite", "$buyer: share of the domestic good")
        d0, m0 = array(before, domestic, ["comm", "reg"]), array(before, imported, ["comm", "reg"])
        d1, m1 = array(after, domestic, ["comm", "reg"]), array(after, imported, ["comm", "reg"])
        price = ratio_of(results, omitted, composite)
        own = direct === nothing ? (nothing, nothing) :
            (get(results, direct[1], nothing), get(results, direct[2], nothing))
        tax_d, tax_m = ratio_of(results, omitted, taxes[1]), ratio_of(results, omitted, taxes[2])
        have_prices = (own[1] !== nothing && own[2] !== nothing) ||
            (pds !== nothing && pms !== nothing && tax_d !== nothing && tax_m !== nothing)
        if own_for(buyer) !== nothing
            foreach(name -> push!(groups, skipped(name, own_for(buyer))), names)
            continue
        elseif any(isnothing, (d0, m0, d1, m1, esubd)) || !have_prices
            foreach(name -> push!(groups, skipped(name, "a coefficient or a price of this group is not in the model or the results")), names)
            continue
        end
        price_tally, share_tally = Tally(), Tally()
        for (r, region) in pairs(reg), (c, commodity) in pairs(comm)
            total0, total1 = d0[c, r] + m0[c, r], d1[c, r] + m1[c, r]
            (total0 > 0.0 && total1 > 0.0 && stored_whole((d0[c, r], m0[c, r], d1[c, r], m1[c, r]))) || continue
            label = commodity * "|" * region
            rd, rm = own[1] !== nothing ?
                (1.0 + get(own[1], label, NaN) / 100.0, 1.0 + get(own[2], label, NaN) / 100.0) :
                (pds(label) * tax_d(label), pms(label) * tax_m(label))
            shares = (d0[c, r] / total0, m0[c, r] / total0)
            composite_price = ces_price(shares, (rd, rm), esubd[c, r])
            price === nothing || count!(price_tally, 100.0 * (price(label) / composite_price - 1.0), () -> label)
            predicted = shares[1] * (rd / composite_price)^(1.0 - esubd[c, r])
            count!(share_tally, 100.0 * (d1[c, r] / total1 - predicted), () -> label)
        end
        push!(groups, price === nothing ? skipped(names[1], "$composite is not among the results") :
            group(names[1], "per cent", price_tally))
        push!(groups, group(names[2], "percentage points", share_tally))
    end

    # --- firms: the share of the domestic good in the spending of an activity on a commodity -----------------------
    let name = "firms: share of the domestic good"
        d0, m0 = array(before, "vdfp", ["comm", "acts", "reg"]), array(before, "vmfp", ["comm", "acts", "reg"])
        d1, m1 = array(after, "vdfp", ["comm", "acts", "reg"]), array(after, "vmfp", ["comm", "acts", "reg"])
        tax_d, tax_m = ratio_of(results, omitted, "tfd"), ratio_of(results, omitted, "tfm")
        if own_for("firms") !== nothing
            push!(groups, skipped(name, own_for("firms")))
        elseif any(isnothing, (d0, m0, d1, m1, esubd, pds, pms, tax_d, tax_m))
            push!(groups, skipped(name, "a coefficient or a price of this group is not in the model or the results"))
        else
            tally = Tally()
            for (r, region) in pairs(reg), (c, commodity) in pairs(comm)
                market = commodity * "|" * region
                market_d, market_m = pds(market), pms(market)
                for (a, activity) in pairs(acts)
                    total0, total1 = d0[c, a, r] + m0[c, a, r], d1[c, a, r] + m1[c, a, r]
                    (total0 > 0.0 && total1 > 0.0 &&
                        stored_whole((d0[c, a, r], m0[c, a, r], d1[c, a, r], m1[c, a, r]))) || continue
                    label = commodity * "|" * activity * "|" * region
                    rd, rm = market_d * tax_d(label), market_m * tax_m(label)
                    shares = (d0[c, a, r] / total0, m0[c, a, r] / total0)
                    composite_price = ces_price(shares, (rd, rm), esubd[c, r])
                    predicted = shares[1] * (rd / composite_price)^(1.0 - esubd[c, r])
                    count!(tally, 100.0 * (d1[c, a, r] / total1 - predicted), () -> label)
                end
            end
            push!(groups, group(name, "percentage points", tally))
        end
    end

    # --- imports by source --------------------------------------------------------------------------------------------
    # the quantity from a source: the value at the exporter's market price over that price; the price the importer
    # pays: the value at the importer's market price over the quantity
    let names = ("imports by source: quantity", "imports by source: price of the composite import")
        x0, x1 = array(before, "vxsb", ["comm", "reg", "reg"]), array(after, "vxsb", ["comm", "reg", "reg"])
        m0, m1 = array(before, "vmsb", ["comm", "reg", "reg"]), array(after, "vmsb", ["comm", "reg", "reg"])
        esubm = array(parameters, "esubm", ["comm", "reg"])
        qms = ratio_of(results, omitted, "qms")
        efficiency, reason = nothing, own_for("imports")
        if reason === nothing
            if any(isnothing, (x0, x1, m0, m1, esubm, pds, pms, qms))
                reason = "a coefficient or a variable of this group is not in the model or the results"
            else
                efficiency, reason = import_efficiency(comm, reg, shocked, run)
            end
        end
        if reason !== nothing
            foreach(name -> push!(groups, skipped(name, reason)), names)
        else
            quantity_tally, price_tally = Tally(), Tally()
            price_ratio = zeros(length(reg))
            for (d, destination) in pairs(reg), (c, commodity) in pairs(comm)
                market = commodity * "|" * destination
                total0 = sum(@view m0[c, :, d])
                total0 > 0.0 || continue
                fill!(price_ratio, NaN)
                for (s, source) in pairs(reg)
                    (x0[c, s, d] > 0.0 && x1[c, s, d] > 0.0 && m0[c, s, d] > 0.0 && m1[c, s, d] > 0.0 &&
                        stored_whole((x0[c, s, d], x1[c, s, d], m0[c, s, d], m1[c, s, d]))) || continue
                    quantity = (x1[c, s, d] / x0[c, s, d]) / pds(commodity * "|" * source)
                    # E_qxs and E_pms use effective quantity (ams times qxs) and unit price (pmds over ams).
                    # Expenditure is the same in either unit, so dividing it by this quantity gives that price.
                    efficiency === nothing || (quantity *= get(efficiency, (c, s, d), 1.0))
                    price_ratio[s] = (m1[c, s, d] / m0[c, s, d]) / quantity
                    predicted = qms(market) * (price_ratio[s] / pms(market))^(-esubm[c, d])
                    count!(quantity_tally, 100.0 * (quantity / predicted - 1.0),
                        () -> commodity * "|" * source * "|" * destination)
                end
                # the composite needs the price of every source that sells (one that sells less than single
                # precision can hold has no weight in it)
                sells(s) = m0[c, s, d] >= SMALLEST
                all(s -> !sells(s) || isfinite(price_ratio[s]), eachindex(reg)) || continue
                composite_price = ces_price([sells(s) ? m0[c, s, d] / total0 : 0.0 for s in eachindex(reg)],
                    price_ratio, esubm[c, d])
                count!(price_tally, 100.0 * (pms(market) / composite_price - 1.0), () -> market)
            end
            push!(groups, group(names[1], "per cent", quantity_tally))
            push!(groups, group(names[2], "per cent", price_tally))
        end
    end

    # --- value added: the share of an endowment in the value added of an activity -------------------------------------
    let name = "value added: share of each endowment"
        v0, v1 = array(before, "evfp", ["endw", "acts", "reg"]), array(after, "evfp", ["endw", "acts", "reg"])
        esubva = array(parameters, "esubva", ["acts", "reg"])
        peb, tax = ratio_of(results, omitted, "peb"), ratio_of(results, omitted, "tfe")
        technical = intersect(shocked, Set(["afe", "afecom", "afesec", "afereg", "afeall"]))
        if own_for("value added") !== nothing
            push!(groups, skipped(name, own_for("value added")))
        elseif any(isnothing, (v0, v1, esubva, peb, tax))
            push!(groups, skipped(name, "a coefficient or a price of this group is not in the model or the results"))
        elseif !isempty(technical)
            push!(groups, skipped(name, "the scenario shocks " * join(sort(collect(technical)), ", ") * ", which this check leaves out"))
        else
            tally = Tally()
            ratios = zeros(length(endw))
            for (r, region) in pairs(reg), (a, activity) in pairs(acts)
                total0, total1 = sum(@view v0[:, a, r]), sum(@view v1[:, a, r])
                (total0 > 0.0 && total1 > 0.0 && stored_whole(view(v0, :, a, r)) &&
                    stored_whole(view(v1, :, a, r))) || continue
                for (e, endowment) in pairs(endw)
                    label = endowment * "|" * activity * "|" * region
                    ratios[e] = v0[e, a, r] > 0.0 ? peb(label) * tax(label) : 1.0
                end
                all(isfinite, ratios) || continue
                shares = [v0[e, a, r] / total0 for e in eachindex(endw)]
                composite_price = ces_price(shares, ratios, esubva[a, r])
                for (e, endowment) in pairs(endw)
                    v0[e, a, r] > 0.0 || continue
                    predicted = shares[e] * (ratios[e] / composite_price)^(1.0 - esubva[a, r])
                    count!(tally, 100.0 * (v1[e, a, r] / total1 - predicted),
                        () -> endowment * "|" * activity * "|" * region)
                end
            end
            push!(groups, group(name, "percentage points", tally))
        end
    end
    return groups
end

"The groups as a table (CSV text)."
function table(groups)
    lines = ["check,unit,cells,largest_gap,largest_gap_cell,above_$(TOLERANCE),note"]
    for item in groups
        push!(lines, join(("\"" * item.name * "\"", item.unit, item.cells,
            isnan(item.largest) ? "" : string(item.largest), item.where, item.above, "\"" * item.note * "\""), ','))
    end
    return join(lines, '\n') * "\n"
end

"One line for the console and the largest gap of all groups with the number of gaps above the tolerance."
function summary(groups)
    done = [item for item in groups if item.cells > 0]
    isempty(done) && return "behaviour check: no group could be checked", NaN, 0
    worst = done[argmax([abs(item.largest) for item in done])]
    above = sum(item.above for item in done)
    left_out = length(groups) - length(done)
    line = "behaviour check: " * string(sum(item.cells for item in done)) * " values of the demand equations in levels, " *
        "largest gap " * string(round(worst.largest; sigdigits=2)) * " " * worst.unit * " (" * worst.name * ", " *
        worst.where * "), " * string(above) * " above " * string(TOLERANCE) *
        (left_out == 0 ? "" : "; " * string(left_out) * " groups left out")
    return line, abs(worst.largest), above
end

export check, table, summary, TOLERANCE

end
