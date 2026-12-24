# Both launchers include this after gtap_shock_rules.jl. Suggestions only.
# The caller decides whether to save the text as a GTAPAgg .agg file.

function advice_targets(source, paths, preserve_zero)
    regions, sectors = Set{String}(), Set{String}()
    # Resolve dimensions from the model. A region and a commodity can share a code.
    function reserve(variable, labels, selectors)
        axes = GTAPShockRules.sets_of(source, variable)
        axes === nothing && error("unknown variable $variable")
        length(labels) == length(axes) || error("check the selectors of $variable")
        for (axis, raw) in zip(axes, labels)
            names = GTAPShockRules.elements(source, axis)
            names === nothing && error("unrecognised set $axis")
            token = String(strip(raw))
            quoted = length(token) >= 2 && first(token) in ('\'', '"') && last(token) == first(token)
            subset = selectors && !quoted ? GTAPShockRules.elements(source, token) : nothing
            selected = subset === nothing ? [quoted ? chop(token; head=1, tail=1) : token] : subset
            for code in selected
                key = lowercase(code)
                any(name -> lowercase(name) == key, names) || error("check $code in $variable")
                axis == "reg" && push!(regions, key)
                axis in ("comm", "acts", "marg", "nmrg") && push!(sectors, key)
            end
        end
    end
    skipped = false
    for path in paths
        for shock in GTAPCommandFile.shock_statements(path; repeats=preserve_zero)
            isfinite(shock.value) || error("non-finite shock")
            if !preserve_zero && iszero(shock.value)
                skipped = true
            else
                reserve(shock.variable, shock.labels, false)
            end
        end
        for swap in GTAPCommandFile.swap_statements(path), side in (swap.left, swap.right)
            reserve(side.variable, side.selectors, true)
        end
        for group in GTAPCommandFile.subtotal_statements(path), item in group.items
            isempty(item.selectors) || reserve(item.variable, item.selectors, true)
        end
    end
    return (; regions, sectors, skipped)
end

# EVFP is the same measure of value added used by aggregate.jl. For a regional
# choice, rank links with the named economies in the named goods. For a sectoral
# choice, rank all goods traded by those economies. Use world trade if none
# are named. A flow linking two named regions is counted once in the sector score.
function advice_weights(db, reg, comm, endw, named)
    path = GTAPShockRules.in_folder(db, "basedata.har")
    path === nothing && error("missing basedata.har")
    data = GTAPHARState.load_har_template(path, ("evfp", "vfob"); writable=false).fields
    function checked(field, axes)
        a = data[field]
        a.labels == [lowercase.(x) for x in axes] || error("check labels in $field")
        all(isfinite, a.values) || error("check values in $field")
        return reshape(a.values, length.(axes))
    end
    value = checked("evfp", (endw, comm, reg))
    trade = checked("vfob", (comm, reg, reg))
    regional = vec(sum(value; dims=(1, 2)))
    sectoral = vec(sum(value; dims=(1, 3)))
    partner = zeros(length(reg))
    goods = zeros(length(comm))
    focus = [isempty(named.regions) || lowercase(x) in named.regions for x in reg]
    relevant = [isempty(named.sectors) || lowercase(x) in named.sectors for x in comm]
    for d in eachindex(reg), s in eachindex(reg)
        (s == d || !(focus[d] || focus[s])) && continue
        for c in eachindex(comm)
            flow = max(0.0, trade[c, s, d])
            goods[c] += flow
            relevant[c] || continue
            focus[s] && (partner[d] += flow)
            focus[d] && (partner[s] += flow)
        end
    end
    return (regional, partner), (sectoral, goods)
end

function advice_partition(codes, reserved, target, other, weights)
    available = findall(x -> !(lowercase(x) in reserved), codes)
    value, trade = weights
    # Give each criterion equal weight among the candidates for the remaining places.
    # If one total is zero, use the other. Source order breaks exact ties.
    function shares(values)
        positive = max.(0.0, values)
        total = sum(positive[available])
        return total > 0 ? positive ./ total : positive
    end
    score = shares(value) .+ shares(trade)
    sort!(available; by=i -> (-score[i], i))
    slots = target - (length(codes) - length(available)) - 1
    keep = target >= length(codes) || length(available) <= 1 ? length(available) : max(0, slots)
    pool = available[keep+1:end]
    output = copy(codes)
    if !isempty(pool)
        used = Set(lowercase.(codes))
        name = other
        for i in 1:length(codes)
            lowercase(name) in used || break
            name = other * string(i)
        end
        output[pool] .= name
    end
    return (targets=unique(output), mapping=output, ranked=codes[available[1:keep]], pooled=codes[pool])
end

function advice_map(source_db, reg, comm, endw, regions, sectors)
    io = IOBuffer()
    println(io, "! Suggested GTAPAgg mapping. Inspect the pooled groups before aggregating.")
    println(io, "! Additional places give equal weight to shares of value added and relevant trade.")
    println(io, "! Rebuild the scope and check the scenario files against the new database.")
    sets = GTAPShockRules.arrays_of(source_db, "sets.har")
    function sections(kind, source, targets, mapping, header)
        names = haskey(sets, header) ? sets[header].values : source
        title = Dict(zip(source, length(source) == length(names) ? names : source))
        println(io, "! New ", kind, "\n=")
        for code in targets
            text = get(title, code, "Other " * kind)
            # A long name may be in a local encoding. Preserve the code in that case.
            shown = isascii(text) ? replace(text, '&' => "and", r"[\r\n]" => " ") : code
            println(io, code, kind == "endowments" ? " & & ---" : " & " * shown)
        end
        println(io, "=\n! Mapping of ", kind, "\n=")
        for (code, group) in zip(source, mapping)
            println(io, code, " & ", group)
        end
        println(io, "=")
    end
    sections("sectors", comm, sectors.targets, sectors.mapping, "LCOM")
    sections("regions", reg, regions.targets, regions.mapping, "LREG")
    sections("endowments", endw, endw, endw, "LEND")
    return String(take!(io))
end

"""
Suggest a smaller database for the launcher's expanded scenarios. For a scope
use preserve_zero=true so every listed component survives. The two targets
include the residual groups and yield to the identities needed by the question.
No database, scenario, scope or mapping file is written. A safe suggestion keeps
the named components distinct. Its economic results can still differ.
"""
function aggregation_advice(db, scenarios; target_regions=nothing, target_sectors=nothing,
        preserve_zero=false, model_dir=nothing, budget_targets=nothing)
    nr = ns = 0
    decline(message) = (; safe=false, message, map="", regions=nr, sectors=ns)
    try
        model = something(model_dir, joinpath(@__DIR__, "model"))
        source = GTAPShockRules.Source(db, joinpath(model, "gtapv7.tab"),
            Dict{String,Vector{String}}(), nothing, nothing, nothing)
        reg, comm, endw, marg, acts = (GTAPShockRules.elements(source, key) for key in
            ("reg", "comm", "endw", "marg", "acts"))
        any(isnothing, (reg, comm, endw, marg, acts)) && return decline("Check the sets in sets.har.")
        nr, ns = length(reg), length(comm)
        for codes in (reg, comm, endw)
            allunique(lowercase.(codes)) && all(x -> occursin(r"^[A-Za-z][A-Za-z0-9_]{0,11}$", x), codes) ||
                return decline("Check the source codes before building a GTAPAgg mapping.")
        end
        lowercase.(comm) == lowercase.(acts) && issubset(lowercase.(marg), lowercase.(comm)) &&
            "capital" in lowercase.(endw) || return decline("Review the activity, margin and capital sets manually.")
        paths = scenarios isa AbstractString ? [scenarios] : something(scenarios, String[])
        named = advice_targets(source, paths, preserve_zero)
        protected = union(named.sectors, lowercase.(marg))
        # The default leaves room for up to four ranked choices even when most
        # of the budget is taken by the scenario. A requested size is tighter.
        function goal(requested, n, fixed)
            requested === nothing && return max(25, min(n - 1, length(fixed) + 5))
            requested isa Integer && requested >= 1 || throw(ArgumentError("Use a positive integer target"))
            return max(2, requested)
        end
        rgoal = goal(target_regions, nr, named.regions)
        sgoal = goal(target_sectors, ns, protected)
        if max(rgoal, length(named.regions) + 1) >= nr && max(sgoal, length(protected) + 1) >= ns
            return decline("No smaller mapping at these targets keeps the named components and margins separate.")
        end
        # Leave one place for any pooled elements. Only the remaining places can
        # be reclaimed for capacity. No file or shock is reread during that search.
        budget = nothing
        if budget_targets !== nothing
            rmin = min(nr, max(2, length(named.regions) + 1))
            smin = min(ns, max(2, length(protected) + 1))
            budget = budget_targets(rmin, smin, clamp(rgoal, rmin, nr), clamp(sgoal, smin, ns))
            rgoal, sgoal = budget.regions, budget.sectors
        end
        rw, sw = advice_weights(db, reg, comm, endw, named)
        r = advice_partition(reg, named.regions, rgoal, "OtherReg", rw)
        s = advice_partition(comm, protected, sgoal, "OtherCom", sw)
        label = preserve_zero ? "scope" : "scenario"
        count_text(n, word) = string(n, " ", word, n == 1 ? "" : "s")
        why = "Keep $(count_text(length(named.regions), "region")) and $(count_text(length(protected), "sector")) separate for the $label and margins."
        trade = isempty(named.regions) ? "world trade" : "trade with the named economies"
        leaders = join(vcat(first(r.ranked, 2), first(s.ranked, 2)), ", ")
        pooled = join(vcat(first(r.pooled, 2), first(s.pooled, 2)), ", ")
        ranking = isempty(leaders) ? " Leading pooled codes by value added and $trade include $pooled." :
            " Other places favour baseline value added and $trade (including $leaders)."
        zero = named.skipped ? " Remove zero padding before rebuilding the scope." : ""
        regions, sectors = length(r.targets), length(s.targets)
        budget === nothing || (regions, sectors) == (budget.regions, budget.sectors) ||
            error("the proposed dimensions changed after the capacity check")
        message = "Consider $regions regions x $sectors sectors. $why$ranking$zero Review the pooled groups before use."
        return (; safe=true, message, map=advice_map(source, reg, comm, endw, r, s), regions, sectors,
            kept_regions=r.targets, kept_sectors=s.targets, budget)
    catch problem
        problem isa ErrorException || problem isa SystemError || rethrow()
        return decline("No mapping suggested. Check the database and scenario selectors. " * sprint(showerror, problem))
    end
end
