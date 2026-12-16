module GTAPFailureDiagnosis

"""
What to do when a run stops or ends with "needs refinement" (run_fast.jl --diagnose, on by default; it
acts only after such a run).

A large shock can drive one small or odd cell of the database to a value the model cannot hold: an investment
that would have to fall below zero, a saving that is negative and several times the region's income.  The
solver then stops, or sweeps an interval without the stage residual coming down.  Its log names the cell where
the residual was largest (header and component).  This file reads that log and the database and writes, in
words:

    which cells                 header, labels and base value of every cell that carried the largest residual
    which regions               the regions those cells belong to, with four figures of the base data each:
                                investment, depreciation, saving, consumption
    what is known to cause it   two patterns of the standard GTAP model, version 7:
                                investment   gross investment below depreciation (net investment negative), or
                                             the largest residual in an investment header: the rule that
                                             shares out global investment asks for a change the region cannot
                                             make
                                saving       saving negative and large against consumption, or the largest
                                             residual in the header SAVE: the weight of saving in the region's
                                             utility is negative
    what to try                 the swap that takes the region out of that mechanism, as it has to be written
                                in the scenario file and the scope file, and the two commands that follow

Several scenarios can run in one process and write one log.  Each is looked at by itself, in the part of the log that
is its own (parts_of_log): what one run did says nothing of another, and the order in which they ran must not matter.

It suggests; it changes no file and starts no run.  A swap fixes the region's real investment or real saving:
the results of that region then rest on that assumption, which is for the user to accept.  A cell that fits
neither pattern is reported with its figures and without a swap.  Other regions of the database that show the
same figures are listed, because a second region often comes up once the first is fixed.

Before that it looks for the errors of set-up met so far, each with its cause and what to do (`known_errors`,
also used by prepare.jl): a prepared folder that does not belong to this model, database or Julia version; Swap
lines of the scenario that differ from those of the scope file (the differing lines are named); a variable of a
swap or shock that the condensed model does not keep; swaps the closure correction cannot carry; the memory
guard; a changed model whose statements stand in the wrong place.  A stop on a value that is not finite names a
header but no cell: then the regions of the database that show the pattern of that header are given as
candidates, most likely first.

Needs GTAPHARState loaded first.  Julia's standard library only.
"""

using ..GTAPHARState

const HS = GTAPHARState

"One line of the log: the cell with the largest scaled stage residual after a sweep of an interval."
const SWEEP = r"gauss interval=(\d+) iteration=(\d+) max_scaled_stage_residual=(\S+) max_scaled_stage_residual_header=(\S+) max_scaled_stage_residual_component_index=(\d+)"
const NON_FINITE = r"Non-finite (?:extrapolated data|state value|auxiliary welfare state|auxiliary EV saving)(?: in (\w+))?"
const FAILED = r"(GMRES failed at nonlinear pass \d+|Non-finite [^\r\n]*|stopped by the memory guard)"
"The lines of the log between which a scenario ran (run_gtap_gragg_condensed_batch.jl)."
const STARTED = r"^batch scenario=(\d+) label=.* started\r?$"m
const COMPLETED = r"^batch scenario=(\d+) label=.* completed "m
const SWAP = r"^\s*Swap\s+(\w+)\s*\(\s*\"?(\w+)\"?\s*\)\s*=\s*(\w+)\s*\("i

"Headers of the base data that hold investment: the largest residual there points to the investment pattern."
const INVESTMENT_HEADERS = ("vdip", "vmip", "vdib", "vmib", "vkb", "vdep")
"Saving negative and beyond this share of consumption counts as the saving pattern."
const SAVING_SHARE = 0.25

const SWAP_LINE = r"^\s*Swap\s+(.+?)\s*=\s*(.+?)\s*;"i
const SHOCK_LINE = r"^\s*Shock\s+\w+"i
"On the full database a shocked cell carries a dense column of about this many MB in the solve."
const MB_PER_SHOCK = 2.2

"""
    parts_of_log(text, runs) -> [(text, started, completed)]

The log of a process by scenario, in their order: for each of the `runs` what the log has of it, with what came before
the first scenario (the start of the process) in front, whether it was started and whether it came to its end.
"""
function parts_of_log(text, runs)
    starts = Dict(parse(Int, found[1]) => found.offset for found in eachmatch(STARTED, text))
    completed = Set(parse(Int, found[1]) for found in eachmatch(COMPLETED, text))
    offsets = sort!(collect(values(starts)))
    isempty(offsets) && return [(text=String(text), started=number == 1, completed=false) for number in 1:runs]
    before = SubString(text, 1, prevind(text, offsets[1]))
    return map(1:runs) do number
        haskey(starts, number) || return (text="", started=false, completed=false)
        after = findfirst(>(starts[number]), offsets)
        own = SubString(text, starts[number], after === nothing ? lastindex(text) : prevind(text, offsets[after]))
        (text=before * own, started=true, completed=number in completed)
    end
end

"Swap statements of a command file, written one way (lower case, no blanks, no quotes)."
function swap_lines(path)
    found = String[]
    (path === nothing || !isfile(path)) && return found
    for line in eachline(path)
        hit = match(SWAP_LINE, line)
        hit === nothing && continue
        tidy(part) = replace(lowercase(String(part)), r"[\s\"]" => "")
        push!(found, string("Swap ", tidy(hit[1]), " = ", tidy(hit[2]), ";"))
    end
    return found
end

shock_count(path) = isfile(path) ? count(line -> match(SHOCK_LINE, line) !== nothing, eachline(path)) : 0

"""
    known_errors(text; scenarios=String[], scope=nothing, closure=nothing, guard_stopped=false)

Errors of set-up met so far, found in the text of a log: for each, lines that say what it is, why, and what to
do.  Empty when the log shows none of them.
"""
function known_errors(text; scenarios=String[], scope=nothing, closure=nothing, guard_stopped=false)
    out = String[]
    if occursin(r"Native matrix cache (identity|row count|column count) differs", text)
        push!(out, "The prepared folder does not belong to this run (\"Native matrix cache ... differs\").",
            "  Why: it was prepared with another model, another database (sets.har), another scope file, under " *
            "another minor version of Julia (now $(VERSION.major).$(VERSION.minor)), or with another copy of the " *
            "solver whose code files differ, if only in their line ends (a ZIP download and a git clone can differ so).",
            "  Do:  prepare again into a new folder, with the copy of the solver that will run it: the standard " *
            "closure and every closure with swaps:",
            "           julia prepare.jl standard --scope SCOPE_FILE --out NEW_FOLDER",
            "           julia prepare.jl closure --scope SCOPE_FILE_WITH_SWAPS --out NEW_CLOSURE_FOLDER",
            "       then run with --standard NEW_FOLDER (and --closure NEW_CLOSURE_FOLDER).")
    end
    hit = match(r"The prepared folder (.+?) was made from another database: (?:(?:.+?) is not the (\S+) it was|(its matrix [^\r\n]*?|\d+ entries [^\r\n]*?)(?:\.|\r?\n|$))", text)
    if hit !== nothing
        push!(out, "The prepared folder belongs to another database (" * (hit[2] === nothing ? "known by its matrix: $(hit[3])" :
            "$(hit[2]) differs") * ").",
            "  Why: a prepared folder holds the matrix at the initial data, its factor and, for a database in " *
            "which a region does not export a commodity, the equations the solver holds back.  All three follow " *
            "the values of the database: with other values a run would start from the wrong matrix.",
            "  Do:  prepare this database into a new folder, the standard closure and every closure with swaps:",
            "           julia prepare.jl standard --scope SCOPE_FILE --out NEW_FOLDER",
            "       and run with --standard NEW_FOLDER; or point `database` (--db) at the database the folder " *
            "was prepared from.")
    end
    hit = match(r"(?:ERROR: )?(?:LoadError: )?([^\r\n]*?) is complete, but it could not be renamed to ([^\r\n]*?): another program", text)
    if hit !== nothing
        push!(out, "The factor is made and has passed its check, but its folder could not be given its name.",
            "  Why: another program (a virus scanner, a backup) has kept a file in it open.",
            "  Do:  close that program and rename the folder; the factor need not be made again:",
            "           Rename-Item \"$(hit[1])\" $(basename(hit[2]))")
    end
    if occursin("A percentage shock reaches or crosses zero", text)
        push!(out, "A percentage shock of -100 or below leaves nothing of a variable, and the model has no solution there.",
            "  Why: tms, txs, to and the other taxes of the model are powers, one plus the rate, and a shock is the change of " *
            "the power in per cent: -100 would not remove a tariff, it would leave nothing of the price.",
            "  Do:  to bring a rate t (in per cent) to a new rate n, shock the power by 100 x ((100 + n) / (100 + t) - 1): a " *
            "tariff of 13 per cent is removed by a shock of -11.5.")
    end
    # what the solver refuses in words that say why and what to do
    hit = match(r"ERROR: (?:LoadError: )?((?:The tables of the welfare file add up|The variable \w+ is exogenous in this closure|line \d+ of |The prepared folder .+? has files of another preparation|in .+? the array \w+ (?:does not have|gives) )[^\r\n]*)", text)
    hit === nothing || push!(out, "The solver refused this and says why:", "  " * hit[1])
    if occursin("the integrated reports hold the imports of the region usa", text)
        push!(out, "The run was asked for the integrated reports, and the database has no region named usa.",
            "  Do:  run without --integrated-reports on: no other result depends on it.")
    end
    if occursin("Native baseline endogenous closure differs from the prepared artifact", text)
        push!(out, "The swaps of the scenario are not those the closure was prepared with " *
            "(\"Native baseline endogenous closure differs from the prepared artifact\").")
        if closure === nothing && any(path -> !isempty(swap_lines(path)), scenarios)
            push!(out, "  Why: the scenario has Swap lines but the run was started without --closure, so the " *
                "standard closure was used.",
                "  Do:  put the same Swap lines into the scope file, prepare that closure " *
                "(julia prepare.jl closure --scope SCOPE_FILE --out CLOSURE_FOLDER) and run with --closure CLOSURE_FOLDER.")
        else
            wanted = Set(swap_lines(scope))
            named = false
            for path in scenarios
                own = Set(swap_lines(path))
                only_scenario, only_scope = sort!(collect(setdiff(own, wanted))), sort!(collect(setdiff(wanted, own)))
                (isempty(only_scenario) && isempty(only_scope)) && continue
                named = true
                push!(out, "  In $(basename(path)) against the scope file" * (scope === nothing ? "" : " $(basename(scope))") * ":")
                foreach(line -> push!(out, "      only in the scenario:   $line"), only_scenario)
                foreach(line -> push!(out, "      only in the scope file: $line"), only_scope)
            end
            push!(out, named ? "  Do:  make the Swap lines the same in the scope file and in every scenario file; if the " *
                "scope file changed, prepare the closure again into a new folder." :
                "  Why: the Swap lines of the scenario and of the scope file given here agree, so the folder of " *
                "--closure was prepared from another scope file.",
                named ? "       (A scenario without the swaps of its closure fails the same way.)" :
                "  Do:  prepare the closure from this scope file (julia prepare.jl closure --scope SCOPE_FILE --out NEW_FOLDER) " *
                "and run with --closure NEW_FOLDER.")
        end
    end
    hit = match(r"Cannot shock endogenous (?:or unavailable )?(?:component of|variable) (\w+) under this closure", text)
    if hit !== nothing
        push!(out, "The variable $(hit[1]) is shocked, and this closure leaves it to the model.",
            "  Why: only an exogenous variable can be shocked: one of the Exogenous statement of the base command file, or " *
            "one that a Swap line makes exogenous.  A new exogenous variable of your own model has to stand in the " *
            "Exogenous statement of a file standard.cmf in the model folder.",
            "  Do:  shock an exogenous variable that moves it; or swap it: put the Swap line into the scope file, prepare " *
            "that closure (julia prepare.jl closure --scope SCOPE_FILE --out CLOSURE_FOLDER), repeat the line in the " *
            "scenario and run with --closure CLOSURE_FOLDER.")
    end
    hit = match(r"Variable (\w+) (?:has no endogenous or exogenous mapping|is not present in the condensed EQ4 system)", text)
    if hit !== nothing
        push!(out, "The variable $(hit[1]) of a Swap or Shock line is not one the solver's model keeps.",
            "  Why: the condensation of the model (gtapv7.sti) substitutes it out or works it out afterwards, " *
            "or the name is misspelt. Such a variable can be neither swapped nor shocked.",
            "  Do:  use a variable the condensed model keeps (for the standard GTAP model: the variables of the " *
            "closure block of the base command file, and those the scope files of the examples swap), " *
            "or take the variable out of the Omit/Substitute/Backsolve lines of your own condensation file.")
    end
    hit = match(r"Closure low-rank validation residual (\S+) exceeds", text)
    if hit !== nothing
        push!(out, "The correction for the closure with swaps failed its check (residual $(hit[1])).",
            "  Why: the swaps do not make a closure the model can solve: a swapped pair is not linked " *
            "(the variable made endogenous cannot be worked out from the one made exogenous), the two sides " *
            "differ in size, or two swaps free the same thing twice.",
            "  Do:  check each Swap line pairs an exogenous variable with an endogenous one over the same " *
            "elements; add the swaps one at a time (prepare the closure for each) to find the one that breaks it.")
    end
    if occursin(r"the check solve (with the new factor did not converge|leaves a relative residual)", text)
        push!(out, "The factor of the matrix failed its check solve.",
            "  Why: the matrix of this closure is singular or close to it (a closure that leaves something " *
            "undetermined, most often in a changed model), or, rarely, the factor in single precision is too weak.",
            "  Do:  check the closure of the base command file against the model; for a large database also try the " *
            "factor in double precision, which a small one gets by itself: julia prepare.jl factor --scope SCOPE_FILE " *
            "--factor-precision double.")
    end
    hit = match(r"the coefficients of the model are not all finite for this database[^\r\n]*\r?\n((?:  [^\r\n]+\r?\n?)+)", text)
    if hit !== nothing
        cells = [String(strip(line)) for line in split(hit[1], '\n') if !isempty(strip(line))]
        push!(out, "The model's coefficients are not all finite for this database (a division by zero in a formula " *
            "of the model file):")
        append!(out, "  " .* cells)
        push!(out, "  Why: the model file divides by a value of the database that is zero here, in a formula with no " *
            "Zerodivide default; GEMPACK stops on the same data.  (A commodity that a region does not export, the " *
            "one such case of the standard model, the solver guards itself; this is another.)",
            "  Do:  aggregate so that the value named is not zero, or run a copy of the model in which that " *
            "formula has a Zerodivide default (model\\README.md, \"A changed model\"), then prepare again.")
    end
    hit = match(r"(Unresolved AXT layout \S+|Unknown compiled TAB (?:array|identifier|set) \w+|the condensation went wrong[^\r\n]*)", text)
    if hit !== nothing
        push!(out, "The changed model cannot be compiled as it stands ($(hit[1])).",
            "  Why: a new statement stands where the solver does not read it (after the comment that ends the " *
            "model's equations), uses a name that is not declared, or a form the solver's compiler does not know (of " *
            "functions it has LOGE alone).",
            "  Do:  put new sets, coefficients, formulas and equations before the last equation of the model; " *
            "model\\README.md lists the rules and the checks of a model folder.")
    end
    if guard_stopped || occursin("stopped by the memory guard", text) || occursin(r"is below \S+ GB: stopping Julia", text)
        shocks = isempty(scenarios) ? 0 : maximum(shock_count, scenarios)
        push!(out, "The run was stopped by the memory guard: free memory (commit charge) fell below --guard-gb.",
            "  Why: the solve holds the factor and one dense column for every shocked cell" *
            (shocks > 0 ? "; this scenario has $shocks Shock lines, about $(round(shocks * MB_PER_SHOCK / 1024; digits=1)) GB " *
            "of columns on the full database" : "") * ". Other programs take from the same memory.",
            "  Do:  close other programs and run one solve at a time; lower the heap hint (--heap-hint 10G); " *
            "where Windows can enlarge the pagefile, lower the guard (--guard-gb 1.5)" *
            (shocks > 1500 ? "; shock fewer cells (drop those with next to no trade or duty change): above about " *
            "1,500 cells the columns alone pass 3 GB" : "") * "; or aggregate the database (aggregate.jl). " *
            "README, \"The full database on 32 GB\", has the figures.")
    end
    return out
end

struct Cell
    header::String
    component::Int
    labels::Vector{String}
    regions::Vector{String}
    base::Union{Nothing,Float64}
    residual::Float64
    interval::Int
    sweep::Int
end

struct Region
    name::String
    investment::Float64
    depreciation::Float64
    saving::Float64
    consumption::Float64
end

struct Suggestion
    region::String
    pattern::String          # "investment" or "saving"
    swap::String
    reason::String
end

investment_pattern(r::Region) = r.investment < r.depreciation
saving_pattern(r::Region) = r.saving < 0.0 && -r.saving > SAVING_SHARE * r.consumption

"""
Cells of the log of one scenario that carried the largest residual in the intervals that did not settle: an interval
counts when its residual after the last sweep the log records is above `limit` (the first sweeps of every interval are
large; that is the method, not a problem).  All sweeps of such an interval are kept, the largest residual of each
cell.
"""
function cells_of_log(text, limit)
    sweeps = [(interval=parse(Int, hit[1]), sweep=parse(Int, hit[2]),
        residual=something(tryparse(Float64, hit[3]), NaN), key=(lowercase(String(hit[4])), parse(Int, hit[5])))
        for hit in eachmatch(SWEEP, text)]
    found = Dict{Tuple{String,Int},Tuple{Float64,Int,Int}}()
    order = Tuple{String,Int}[]
    for interval in unique(item.interval for item in sweeps)
        own = [item for item in sweeps if item.interval == interval]
        last = own[end].residual
        (isnan(last) || last > limit) || continue
        for item in own
            (isnan(item.residual) || item.residual > limit) || continue
            haskey(found, item.key) || push!(order, item.key)
            previous = get(found, item.key, (-Inf, 0, 0))
            (isnan(item.residual) || item.residual > previous[1]) &&
                (found[item.key] = (item.residual, item.interval, item.sweep))
        end
    end
    return [(key..., found[key]...) for key in order]
end

"Sum over all dimensions but the region's (the last one) of a header by commodity and region."
function by_region(field, regions)
    totals = zeros(length(regions))
    field === nothing && return totals
    field.dimensions[end] == length(regions) || return totals
    block = div(length(field.values), length(regions))
    for index in eachindex(regions)
        totals[index] = sum(@view field.values[((index - 1) * block + 1):(index * block)])
    end
    return totals
end

"The four figures of every region of the database."
function regions_of(db)
    wanted = ["save", "vdep", "vdip", "vmip", "vdpp", "vmpp", "vdgp", "vmgp"]
    data = HS.load_har_template(joinpath(db, "basedata.har"), wanted; require_all=false, writable=false)
    haskey(data.fields, "save") || return Region[], data
    names = lowercase.(strip.(data.fields["save"].labels[1]))
    part(header) = by_region(get(data.fields, header, nothing), names)
    investment = part("vdip") .+ part("vmip")
    consumption = part("vdpp") .+ part("vmpp") .+ part("vdgp") .+ part("vmgp")
    depreciation = haskey(data.fields, "vdep") ? data.fields["vdep"].values : zeros(length(names))
    saving = data.fields["save"].values
    return [Region(names[i], investment[i], depreciation[i], saving[i], consumption[i]) for i in eachindex(names)],
        data
end

"Labels of a component of a header (the first index runs fastest), and which of them are regions."
function labelled(db, header, component, region_names)
    data = HS.load_har_template(joinpath(db, "basedata.har"), [header]; require_all=false, writable=false)
    field = get(data.fields, header, nothing)
    (field === nothing || component < 1 || component > length(field.values)) &&
        return String[], String[], nothing
    labels, regions, rest = String[], String[], component - 1
    for (dimension, size) in enumerate(field.dimensions)
        index = rest % size + 1
        rest = div(rest, size)
        label = dimension <= length(field.labels) && index <= length(field.labels[dimension]) ?
            lowercase(strip(field.labels[dimension][index])) : string(index)
        push!(labels, label)
        dimension <= length(field.labels) && lowercase.(strip.(field.labels[dimension])) == region_names &&
            push!(regions, label)
    end
    return labels, regions, field.values[component]
end

"Regions a scenario file already takes out of a mechanism: (variable swapped out, region)."
function swaps_in(paths)
    present = Set{Tuple{String,String}}()
    for path in paths
        isfile(path) || continue
        for line in eachline(path)
            hit = match(SWAP, line)
            hit === nothing || push!(present, (lowercase(String(hit[1])), lowercase(String(hit[2]))))
        end
    end
    return present
end

money(value) = abs(value) >= 1000 ? string(round(value / 1000; digits=1), " bn") : string(round(value; digits=1), " m")

function suggestion_for(region::Region, pattern)
    if pattern == "investment"
        return Suggestion(region.name, pattern, "Swap cgdslack(\"$(region.name)\") = qinv(\"$(region.name)\");",
            "gross investment is US\$ $(money(region.investment)) against depreciation of US\$ " *
            "$(money(region.depreciation))" * (investment_pattern(region) ? ": net investment is negative, " *
            "so the rule that shares out global investment can ask for a fall the region cannot make" :
            "; the largest residual is in an investment cell of the region"))
    end
    return Suggestion(region.name, pattern, "Swap dpsave(\"$(region.name)\") = qsave(\"$(region.name)\");",
        "saving is US\$ $(money(region.saving)) against consumption of US\$ $(money(region.consumption))" *
        (region.saving < 0.0 ? ": the weight of saving in the region's utility is negative, so saving moves " *
        "the wrong way and without bound as income changes" : "; the largest residual is in the region's saving"))
end

"""
    diagnose(text, db, scenario; limit, tab=nothing, scope=nothing, closure=nothing)

Reads the log of one scenario (`text`, parts_of_log) and the database; returns `(report, suggestions, cells)`: the
report in words and the swaps it proposes (empty when no known pattern fits).
"""
function diagnose(text, db, scenario; limit=0.005, tab=nothing, scope=nothing, closure=nothing,
        guard_stopped=false)
    scenarios = [scenario]
    regions, _ = regions_of(db)
    names = [region.name for region in regions]
    region_of = Dict(region.name => region for region in regions)
    cells = Cell[]
    for (header, component, residual, interval, sweep) in cells_of_log(text, limit)
        labels, cell_regions, base = labelled(db, header, component, names)
        push!(cells, Cell(header, component, labels, cell_regions, base, residual, interval, sweep))
    end
    # a stop on a value that is not finite names its header only
    stop = match(FAILED, text)
    non_finite = match(NON_FINITE, text)

    present = swaps_in(scenarios)
    model_text = tab !== nothing && isfile(tab) ? lowercase(read(tab, String)) : nothing
    known(variable) = model_text === nothing || occursin(variable, model_text)

    suggestions, plain = Suggestion[], String[]
    seen = Set{Tuple{String,String}}()
    setup = known_errors(text; scenarios=scenarios, scope=scope, closure=closure, guard_stopped=guard_stopped)
    # a stop on a value that is not finite, with no cell named by a sweep: the regions that show the pattern of
    # that header are candidates, the most extreme first
    candidates = Suggestion[]
    if isempty(cells) && isempty(setup) && non_finite !== nothing
        header = non_finite[1] === nothing ? "" : lowercase(String(non_finite[1]))
        saving_stop = header == "save" || occursin("EV saving", non_finite.match)
        if header in INVESTMENT_HEADERS && known("cgdslack") && known("qinv")
            for region in sort([r for r in regions if investment_pattern(r) && !(("cgdslack", r.name) in present)];
                    by=r -> r.investment / max(r.depreciation, eps()))
                push!(candidates, suggestion_for(region, "investment"))
            end
        elseif saving_stop && known("dpsave") && known("qsave")
            for region in sort([r for r in regions if saving_pattern(r) && !(("dpsave", r.name) in present)];
                    by=r -> r.saving / max(r.consumption, eps()))
                push!(candidates, suggestion_for(region, "saving"))
            end
        end
    end
    for cell in cells, name in cell.regions
        region = region_of[name]
        # the header decides where it is an investment or a saving header; any other cell (a trade flow names
        # two regions) points to a region only through that region's own figures
        patterns = cell.header in INVESTMENT_HEADERS ? ["investment"] : cell.header == "save" ? ["saving"] :
            vcat(investment_pattern(region) ? ["investment"] : String[], saving_pattern(region) ? ["saving"] : String[])
        for pattern in patterns
            (name, pattern) in seen && continue
            push!(seen, (name, pattern))
            variable = pattern == "investment" ? "cgdslack" : "dpsave"
            if (variable, name) in present
                push!(plain, "$name: the scenario already has the $pattern swap for this region; the cell " *
                    "$(cell.header)($(join(cell.labels, ","))) still does not settle. No further swap is known here.")
            elseif !(known(variable) && known(pattern == "investment" ? "qinv" : "qsave"))
                push!(plain, "$name: fits the $pattern pattern, but this model has no variable $variable; " *
                    "no swap suggested.")
            else
                push!(suggestions, suggestion_for(region, pattern))
            end
        end
    end

    out = IOBuffer()
    println(out, "DIAGNOSIS OF THE RUN (switch off with --diagnose off)")
    println(out)
    stop === nothing || println(out, "The solver stopped: ", stop[1], ".")
    if isempty(setup) && isempty(cells) && non_finite === nothing
        # a linear solve that stalled above what rounding leaves, with no cell that fails to settle
        stalled = match(r"GMRES failed at nonlinear pass \d+: (\S+) \(tolerance (\S+); rounding alone leaves ([^)\s]+)\)", text)
        if stalled !== nothing
            println(out, "A linear solve stalled at a residual of $(stalled[1]), above its tolerance of $(stalled[2]) and ",
                "above what rounding alone leaves ($(stalled[3])); the log names no cell that fails to settle.")
            println(out, "  Why: the factor is too weak a preconditioner for the matrix at that point of the path (a ",
                "matrix that has moved far from the one that was factorised, or one close to singular).")
            println(out, "  Do:  make the factor in double precision (julia prepare.jl factor --scope SCOPE_FILE ",
                "--factor-precision double; then run_fast.jl --factor-precision double); if it still stops, report ",
                "it: julia report_issue.jl --run RUN_FOLDER.")
            return String(take!(out)), suggestions, cells
        end
        # nothing the diagnosis knows: say so, with the error as the log has it
        failure = match(r"ERROR: (?:LoadError: )?([^\r\n]+)", text)
        println(out, failure === nothing ? "The log shows no error line and no interval that failed to settle." :
            "The log ends with an error the diagnosis does not know: $(failure[1])")
        println(out, "No cause or fix can be given here. Please report it: julia report_issue.jl --run RUN_FOLDER ",
            "drafts the report with everything needed (read it before you open the link it prints: the link sends it ",
            "to GitHub).")
        return String(take!(out)), suggestions, cells
    end
    if !isempty(setup)
        foreach(line -> println(out, line), setup)
        return String(take!(out)), suggestions, cells
    end
    isempty(cells) && println(out, "The log names no cell with a stage residual above $limit",
        non_finite !== nothing && non_finite[1] !== nothing ? "; the value that was not finite is in header " *
        uppercase(non_finite[1]) * "." : ".")
    if !isempty(cells)
        println(out, "Cells that carried the largest stage residual after a sweep (limit $limit):")
        for cell in cells
            where_ = isempty(cell.labels) ? "component $(cell.component)" : join(cell.labels, ",")
            println(out, "  ", uppercase(cell.header), "(", where_, ")  residual ",
                isnan(cell.residual) ? "not finite" : string(round(cell.residual; sigdigits=3)),
                " (interval $(cell.interval), sweep $(cell.sweep))",
                cell.base === nothing ? "" : "; base value US\$ $(round(cell.base; sigdigits=4)) m")
        end
        println(out)
        involved = unique(name for cell in cells for name in cell.regions)
        if !isempty(involved)
            println(out, "Regions of these cells, base data in US\$ million:")
            println(out, "  region   investment   depreciation       saving   consumption")
            for name in involved
                r = region_of[name]
                println(out, "  ", rpad(name, 6), lpad(round(Int, r.investment), 13), lpad(round(Int, r.depreciation), 15),
                    lpad(round(Int, r.saving), 13), lpad(round(Int, r.consumption), 14))
            end
            println(out)
        end
    end
    if isempty(suggestions) && !isempty(candidates)
        println(out, "The log names the header but not the cell, so these are candidates, the most likely first: ",
            "regions of the database with the pattern of that header. Try the first; if the run stops again the ",
            "next diagnosis will say where.")
        for item in candidates[1:min(3, end)]
            println(out, "  ", item.region, " (", item.pattern, "): ", item.reason, ".")
            println(out, "      ", item.swap)
        end
        length(candidates) > 3 && println(out, "  further regions with the same pattern: ",
            join([item.region for item in candidates[4:end]], ", "))
        println(out)
        println(out, "Add the line to the scenario file and the scope file, prepare the closure ",
            "(julia prepare.jl closure --scope SCOPE_FILE --out CLOSURE_FOLDER) and run with --closure CLOSURE_FOLDER. ",
            "The swap holds the region's real ", candidates[1].pattern, " at its base level; whether that is ",
            "acceptable is for you to decide.")
        append!(suggestions, [Suggestion(item.region, item.pattern * " (candidate)", item.swap, item.reason)
            for item in candidates[1:min(3, end)]])
    elseif isempty(suggestions)
        println(out, "No swap is suggested: the cells fit neither of the two known patterns (investment below ",
            "depreciation; saving negative and above $(round(Int, 100 * SAVING_SHARE)) per cent of consumption).")
        println(out, "Try a finer setting (--setting reference) or a smaller shock to see where the run first strains.")
    else
        println(out, "What is known to cause this, and the swap to try:")
        for item in suggestions
            println(out, "  ", item.region, " (", item.pattern, "): ", item.reason, ".")
            println(out, "      ", item.swap)
        end
        println(out)
        println(out, "How to use it:")
        println(out, "  1. Add the line", length(suggestions) == 1 ? "" : "s", " above to the scenario file",
            scope === nothing ? " and to the scope file" : " and to the scope file ($scope)",
            ", after the closure and before the shocks:")
        for item in suggestions
            println(out, "         ", item.swap)
        end
        println(out, "  2. Prepare the closure with the swap", length(suggestions) == 1 ? "" : "s", " (once, a few minutes):")
        println(out, "         julia prepare.jl closure --scope SCOPE_FILE --out CLOSURE_FOLDER")
        println(out, "  3. Run again with it:")
        println(out, "         julia run_fast.jl --name NAME --scenario SCENARIO_FILE --scope SCOPE_FILE --closure CLOSURE_FOLDER")
        closure === nothing || println(out, "     This run already used a closure with swaps ($closure): keep its swap lines and add the new ones.")
        println(out)
        println(out, "What the swap does: ", join(unique(item.pattern == "investment" ?
            "cgdslack = qinv holds the region's real investment at its base level" :
            "dpsave = qsave holds the region's real saving at its base level" for item in suggestions), "; "),
            ". The rest of the model is as before. The region's own results then rest on that assumption; ",
            "whether it is acceptable is for you to decide. After the swap another region can come up: the next run will say so.")
    end
    foreach(line -> println(out, line), plain)
    # the same figures elsewhere in the database
    suggested = Set(item.region for item in suggestions)
    isempty(candidates) || return String(take!(out)), suggestions, cells
    others_investment = [r.name for r in regions if investment_pattern(r) && !(r.name in suggested) &&
        !(("cgdslack", r.name) in present)]
    others_saving = [r.name for r in regions if saving_pattern(r) && !(r.name in suggested) &&
        !(("dpsave", r.name) in present)]
    if !isempty(others_investment) || !isempty(others_saving)
        println(out)
        println(out, "Other regions of this database with the same figures and no such swap (not a problem in this run so far):")
        isempty(others_investment) || println(out, "  investment below depreciation: ", join(others_investment, ", "))
        isempty(others_saving) || println(out, "  saving negative and above $(round(Int, 100 * SAVING_SHARE)) per cent of consumption: ",
            join(others_saving, ", "))
    end
    return String(take!(out)), suggestions, cells
end

end
