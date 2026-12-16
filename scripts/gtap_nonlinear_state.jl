module GTAPNonlinearState

using LinearAlgebra

include(joinpath(@__DIR__, "gtap_har_state.jl"))
using .GTAPHARState

const DATA_HEADERS = Set([
    "vdfb", "vmfb", "vdfp", "vmfp",
    "evos", "evfb", "evfp",
    "maks", "makb",
    "vdgb", "vmgb", "vdgp", "vmgp",
    "vdpb", "vmpb", "vdpp", "vmpp",
    "vdib", "vmib", "vdip", "vmip",
    "save", "vdep",
    "vxsb", "vfob", "vcif", "vmsb",
    "vst", "dpsm", "vtwr", "vkb",
])

const PARAMETER_HEADERS = Set([
    "esbd", "esbm", "esbt", "esbc", "esbv", "etrq", "esbq",
    "incp", "subp",
])

const AUXILIARY_WELFARE_STATE_VERSION = 1
const AUX_UTILPRIV = "aux_utilpriv"
const AUX_UTILGOV = "aux_utilgov"
const AUX_UTILSAVE = "aux_utilsave"
const AUX_INCOMEEV = "aux_incomeev"
const AUX_UTILPRIVEV = "aux_utilprivev"
const AUX_UTILGOVEV = "aux_utilgovev"
const AUX_UTILSAVEEV = "aux_utilsaveev"
const AUX_VPPEV = "aux_vppev"
const AUX_PRIVEXPEV = "aux_privexpev"
const AUX_GOVEXPEV = "aux_govexpev"
const AUX_SAVEEV = "aux_saveev"
const AUX_UTILELASEV = "aux_utilelasev"
const AUXILIARY_WELFARE_KEYS = (
    AUX_UTILPRIV,
    AUX_UTILGOV,
    AUX_UTILSAVE,
    AUX_INCOMEEV,
    AUX_UTILPRIVEV,
    AUX_UTILGOVEV,
    AUX_UTILSAVEEV,
    AUX_VPPEV,
    AUX_PRIVEXPEV,
    AUX_GOVEXPEV,
    AUX_SAVEEV,
    AUX_UTILELASEV,
)

struct StateContext
    data_template::HarTemplate
    parameter_template::HarTemplate
    commodities::Vector{String}
    activities::Vector{String}
    regions::Vector{String}
    endowments::Vector{String}
    margins::Vector{String}
    margin_commodity_indices::Vector{Int}
    esubd::Matrix{Float64}
    esubm::Matrix{Float64}
    esubt::Matrix{Float64}
    esubc::Matrix{Float64}
    esubva::Matrix{Float64}
    etraq::Matrix{Float64}
    esubq::Matrix{Float64}
    incpar::Matrix{Float64}
    subpar::Matrix{Float64}
end

function require_labels(field, expected)
    length(field.labels) == length(expected) || error("Unexpected dimension count for $(field.header)")
    for index in eachindex(expected)
        field.labels[index] == expected[index] || error(
            "Label order mismatch for $(field.header) dimension $index",
        )
    end
end

function parameter_array(template, header, expected; default=nothing)
    field = get(template.fields, header, nothing)
    if field === nothing
        default === nothing && error("Missing parameter $header")
        return fill(Float64(default), length.(expected)...)
    end
    require_labels(field, expected)
    return Array(reshape_field(field))
end

function StateContext(basedata_path, parameter_path)
    data_template = load_har_template(basedata_path, DATA_HEADERS)
    parameters = load_har_template(parameter_path, PARAMETER_HEADERS; require_all=false)
    vdfb = data_template.fields["vdfb"]
    evos = data_template.fields["evos"]
    vtwr = data_template.fields["vtwr"]
    commodities, activities, regions = copy.(vdfb.labels)
    endowments = copy(evos.labels[1])
    margins = copy(vtwr.labels[1])

    require_labels(evos, [endowments, activities, regions])
    require_labels(vtwr, [margins, commodities, regions, regions])
    commodity_positions = Dict(label => index for (index, label) in enumerate(commodities))
    margin_commodity_indices = [get(commodity_positions, label, 0) for label in margins]
    all(>(0), margin_commodity_indices) || error("A margin commodity is absent from COMM")

    esubd = parameter_array(parameters, "esbd", [commodities, regions])
    esubm = parameter_array(parameters, "esbm", [commodities, regions])
    esubt = parameter_array(parameters, "esbt", [activities, regions])
    esubc = parameter_array(parameters, "esbc", [activities, regions])
    esubva = parameter_array(parameters, "esbv", [activities, regions])
    etraq = parameter_array(parameters, "etrq", [activities, regions])
    esubq = parameter_array(parameters, "esbq", [commodities, regions]; default=0.0)
    incpar = parameter_array(parameters, "incp", [commodities, regions])
    subpar = parameter_array(parameters, "subp", [commodities, regions])
    return StateContext(
        data_template,
        parameters,
        commodities,
        activities,
        regions,
        endowments,
        margins,
        margin_commodity_indices,
        esubd,
        esubm,
        esubt,
        esubc,
        esubva,
        etraq,
        esubq,
        incpar,
        subpar,
    )
end

function variable_by_name(system, name)
    normalized = lowercase(String(name))
    index = findfirst(variable -> variable.name == normalized, system.variables)
    index === nothing && error("Variable $name is absent from the condensed system")
    return system.variables[index]
end

function solution_array(system, solution, name)
    variable = variable_by_name(system, name)
    dimensions = [length(system.set_elements[number]) for number in variable.set_numbers]
    values = zeros(Float64, variable.component_count)
    for component in 1:variable.component_count
        global_column = variable.global_offset + component - 1
        endogenous_column = system.global_to_endogenous[global_column]
        endogenous_column > 0 || error("Variable $name is not endogenous")
        values[component] = solution[endogenous_column]
    end
    return reshape(values, Tuple(dimensions))
end

function optional_solution_array(system, solution, name, dimensions)
    index = findfirst(variable -> variable.name == lowercase(String(name)), system.variables)
    index === nothing && return zeros(Float64, dimensions...)
    variable = system.variables[index]
    for component in 1:variable.component_count
        global_column = variable.global_offset + component - 1
        system.global_to_endogenous[global_column] == 0 && return zeros(Float64, dimensions...)
    end
    result = solution_array(system, solution, name)
    size(result) == Tuple(dimensions) || error("Unexpected dimensions for $name")
    return result
end

function checked_solution_array(system, solution, name, dimensions)
    result = solution_array(system, solution, name)
    size(result) == Tuple(dimensions) || error("Unexpected dimensions for $name: $(size(result))")
    return result
end

function variable_rate_array(
    system,
    solution,
    exogenous_rate_by_global,
    name,
    dimensions,
)
    variable = variable_by_name(system, name)
    expected_count = prod(dimensions; init=1)
    variable.component_count == expected_count || error(
        "Unexpected component count for $name: $(variable.component_count), expected $expected_count",
    )
    values = Vector{Float64}(undef, variable.component_count)
    for component in 1:variable.component_count
        global_column = variable.global_offset + component - 1
        endogenous_column = system.global_to_endogenous[global_column]
        if endogenous_column > 0
            values[component] = solution[endogenous_column]
        else
            # A component that is not endogenous is exogenous under this closure, whether its variable is in
            # the Exogenous list or the component was swapped out (the closure mapping puts every column on
            # one side or the other).  Its rate is the shock applied to it, and zero when it is not shocked.
            values[component] = get(exogenous_rate_by_global, global_column, 0.0)
        end
    end
    return reshape(values, Tuple(dimensions))
end

function set_solution_rate_array!(system, solution, name, values)
    variable = variable_by_name(system, name)
    flat_values = values isa Number ? Float64[values] : vec(Float64.(values))
    length(flat_values) == variable.component_count || error(
        "Unexpected corrected component count for $name",
    )
    for component in 1:variable.component_count
        global_column = variable.global_offset + component - 1
        endogenous_column = system.global_to_endogenous[global_column]
        endogenous_column > 0 || error("The variable $name is exogenous in this closure.  The solver works the welfare " *
            "block of the standard model out after each linear solve and needs its variables endogenous: swap another one")
        solution[endogenous_column] = flat_values[component]
    end
    return solution
end

function regional_household_coefficients(context::StateContext, state)
    commodity_count = length(context.commodities)
    region_count = length(context.regions)
    cr = (commodity_count, region_count)
    vpp = reshape(state["vdpp"], cr) .+ reshape(state["vmpp"], cr)
    vgp = reshape(state["vdgp"], cr) .+ reshape(state["vmgp"], cr)
    privexp = vec(sum(vpp; dims=1))
    govexp = vec(sum(vgp; dims=1))
    save = state["save"]
    income = privexp .+ govexp .+ save
    all(>(0.0), privexp) || error("Non-positive private expenditure in welfare state")
    all(>(0.0), income) || error("Non-positive regional income in welfare state")

    conshr = similar(vpp)
    for region in 1:region_count
        @views conshr[:, region] .= vpp[:, region] ./ privexp[region]
    end
    uelaspriv = vec(sum(conshr .* context.incpar; dims=1))
    xshrpriv = privexp ./ income
    xshrgov = govexp ./ income
    xshrsave = save ./ income
    dparsum = state["dpsm"]
    all(!iszero, dparsum) || error("Zero distribution-parameter sum in welfare state")
    utilelas = (uelaspriv .* xshrpriv .+ xshrgov .+ xshrsave) ./ dparsum
    all(>(0.0), utilelas) || error("Non-positive utility elasticity in welfare state")
    dparpriv = uelaspriv .* xshrpriv ./ utilelas
    dpargov = xshrgov ./ utilelas
    dparsave = xshrsave ./ utilelas
    return (
        vpp=vpp,
        privexp=privexp,
        govexp=govexp,
        save=save,
        income=income,
        xshrpriv=xshrpriv,
        xshrgov=xshrgov,
        xshrsave=xshrsave,
        utilelas=utilelas,
        dparpriv=dparpriv,
        dpargov=dpargov,
        dparsave=dparsave,
        alpha=1.0 .- context.subpar,
    )
end

function initialize_auxiliary_welfare_state!(context::StateContext, state)
    region_count = length(context.regions)
    main = regional_household_coefficients(context, state)
    state[AUX_UTILPRIV] = ones(Float64, region_count)
    state[AUX_UTILGOV] = ones(Float64, region_count)
    state[AUX_UTILSAVE] = ones(Float64, region_count)
    state[AUX_INCOMEEV] = copy(main.income)
    state[AUX_UTILPRIVEV] = ones(Float64, region_count)
    state[AUX_UTILGOVEV] = ones(Float64, region_count)
    state[AUX_UTILSAVEEV] = ones(Float64, region_count)
    state[AUX_VPPEV] = vec(copy(main.vpp))
    state[AUX_PRIVEXPEV] = copy(main.privexp)
    state[AUX_GOVEXPEV] = copy(main.govexp)
    state[AUX_SAVEEV] = copy(main.save)
    state[AUX_UTILELASEV] = copy(main.utilelas)
    return state
end

function require_auxiliary_welfare_state(state)
    missing = filter(key -> !haskey(state, key), AUXILIARY_WELFARE_KEYS)
    isempty(missing) || error(
        "Integrated state lacks auxiliary GTAP welfare coefficients: $(join(missing, ','))",
    )
    for key in AUXILIARY_WELFARE_KEYS
        all(isfinite, state[key]) || error("Non-finite auxiliary welfare state in $key")
    end
    return nothing
end

function cnt_scaling_region_axis(system, variable)
    region_axes = findall(
        number -> lowercase(system.set_names[number]) == "reg",
        variable.set_numbers,
    )
    length(region_axes) == 1 && return only(region_axes)
    variable.name in ("cntqxs", "cnttech_ams") && length(region_axes) == 2 &&
        return first(region_axes)
    variable.name in ("cntqms", "cnttech_atmfsd") && length(region_axes) == 2 &&
        return last(region_axes)
    error("Cannot identify EVSCALFACT region for $(variable.name)")
end

function scale_cnt_rate!(system, solution, variable, evscalfact)
    dimensions = [length(system.set_elements[number]) for number in variable.set_numbers]
    values = solution_array(system, solution, variable.name)
    region_axis = cnt_scaling_region_axis(system, variable)
    shape = ones(Int, length(dimensions))
    shape[region_axis] = length(evscalfact)
    values .*= reshape(evscalfact, Tuple(shape))
    set_solution_rate_array!(system, solution, variable.name, values)
    return nothing
end

function correct_auxiliary_welfare_derivative!(
    context::StateContext,
    state,
    system,
    solution,
    applied_shocks,
    derivative,
)
    require_auxiliary_welfare_state(state)
    commodity_count = length(context.commodities)
    region_count = length(context.regions)
    cr = (commodity_count, region_count)
    rr = (region_count,)
    exogenous_rate_by_global = Dict(
        Int(shock.global_column) => Float64(shock.value) for shock in applied_shocks
    )
    rate(name) = variable_rate_array(
        system,
        solution,
        exogenous_rate_by_global,
        name,
        rr,
    )

    up = rate("up")
    ug = rate("ug")
    qsave = rate("qsave")
    pop = rate("pop")
    au = rate("au")
    dppriv = rate("dppriv")
    dpgov = rate("dpgov")
    dpsave = rate("dpsave")
    y = rate("y")
    p = rate("p")

    main = regional_household_coefficients(context, state)
    utilpriv = state[AUX_UTILPRIV]
    utilgov = state[AUX_UTILGOV]
    utilsave = state[AUX_UTILSAVE]
    incomeev = state[AUX_INCOMEEV]
    utilprivev = state[AUX_UTILPRIVEV]
    utilgovev = state[AUX_UTILGOVEV]
    utilsaveev = state[AUX_UTILSAVEEV]
    vppev = reshape(state[AUX_VPPEV], cr)
    privexpev = state[AUX_PRIVEXPEV]
    govexpev = state[AUX_GOVEXPEV]
    saveev = state[AUX_SAVEEV]
    utilelasev_level = state[AUX_UTILELASEV]
    for (name, values) in (
        (AUX_UTILPRIV, utilpriv),
        (AUX_UTILGOV, utilgov),
        (AUX_UTILSAVE, utilsave),
        (AUX_INCOMEEV, incomeev),
        (AUX_UTILPRIVEV, utilprivev),
        (AUX_UTILGOVEV, utilgovev),
        (AUX_UTILSAVEEV, utilsaveev),
        (AUX_PRIVEXPEV, privexpev),
        (AUX_GOVEXPEV, govexpev),
        (AUX_UTILELASEV, utilelasev_level),
    )
        all(>(0.0), values) || error("Non-positive auxiliary welfare coefficient $name")
    end
    all(>=(0.0), vppev) || error("Negative auxiliary EV private expenditure")
    all(isfinite, saveev) || error("Non-finite auxiliary EV saving")

    core_preference = main.dparpriv .* log.(utilpriv) .* dppriv .+
        main.dpargov .* log.(utilgov) .* dpgov .+
        main.dparsave .* log.(utilsave) .* dpsave
    u = au .+ core_preference .+ (y .- pop .- p) ./ main.utilelas

    vppregev = vec(sum(vppev; dims=1))
    all(>(0.0), vppregev) || error("Non-positive EV private expenditure")
    conshrev = similar(vppev)
    eyev = similar(vppev)
    uelasprivev = zeros(Float64, region_count)
    private_curvature = zeros(Float64, region_count)
    for region in 1:region_count
        @views conshrev[:, region] .= vppev[:, region] ./ vppregev[region]
        shares = @view conshrev[:, region]
        incpar = @view context.incpar[:, region]
        alpha = @view main.alpha[:, region]
        denominator = dot(shares, incpar)
        denominator > 0.0 || error("Non-positive EV private utility elasticity")
        weighted_inc_alpha = dot(shares, incpar .* alpha)
        weighted_alpha = dot(shares, alpha)
        @views eyev[:, region] .= (
            incpar .* (1.0 .- alpha) .+ weighted_inc_alpha
        ) ./ denominator .+ alpha .- weighted_alpha
        uelasprivev[region] = denominator
        xwconshr = shares .* incpar ./ denominator
        private_curvature[region] = dot(xwconshr, @view(eyev[:, region])) - 1.0
    end

    xshrprivev = privexpev ./ incomeev
    xshrgovev = govexpev ./ incomeev
    xshrsaveev = saveev ./ incomeev
    dpavev = xshrprivev .* dppriv .+ xshrgovev .* dpgov .+ xshrsaveev .* dpsave
    ev_preference = main.dparpriv .* log.(utilprivev) .* dppriv .+
        main.dpargov .* log.(utilgovev) .* dpgov .+
        main.dparsave .* log.(utilsaveev) .* dpsave
    yev = pop .+ utilelasev_level .* (u .- au .- ev_preference)
    private_gap = similar(yev)
    for region in 1:region_count
        denominator = 1.0 + (1.0 - main.xshrpriv[region]) * private_curvature[region]
        abs(denominator) > eps(Float64) || error("Singular EV private shadow system")
        private_gap[region] = (
            yev[region] - pop[region] - dpavev[region] + dppriv[region]
        ) / denominator
    end
    ueprivev = private_curvature .* private_gap
    uelasev = main.xshrpriv .* ueprivev .- dpavev
    ypev = pop .+ private_gap
    ygev = yev .+ uelasev .+ dpgov
    ysaveev = yev .+ uelasev .+ dpsave
    qsaveev = copy(ysaveev)
    upev = private_gap ./ uelasprivev
    ugev = ygev .- pop
    qpev = reshape(pop, 1, region_count) .+
        eyev .* reshape(private_gap, 1, region_count)

    derivative[AUX_UTILPRIV] = utilpriv .* up ./ 100.0
    derivative[AUX_UTILGOV] = utilgov .* ug ./ 100.0
    derivative[AUX_UTILSAVE] = utilsave .* (qsave .- pop) ./ 100.0
    derivative[AUX_INCOMEEV] = incomeev .* yev ./ 100.0
    derivative[AUX_UTILPRIVEV] = utilprivev .* upev ./ 100.0
    derivative[AUX_UTILGOVEV] = utilgovev .* ugev ./ 100.0
    derivative[AUX_UTILSAVEEV] = utilsaveev .* (qsaveev .- pop) ./ 100.0
    derivative[AUX_VPPEV] = vec(vppev .* qpev ./ 100.0)
    derivative[AUX_PRIVEXPEV] = privexpev .* ypev ./ 100.0
    derivative[AUX_GOVEXPEV] = govexpev .* ygev ./ 100.0
    derivative[AUX_SAVEEV] = saveev .* ysaveev ./ 100.0
    derivative[AUX_UTILELASEV] = utilelasev_level .* uelasev ./ 100.0

    reset_ev = copy(checked_solution_array(system, solution, "ev", rr))
    reset_ev_alt = copy(checked_solution_array(system, solution, "ev_alt", rr))
    reset_cntdpar = copy(checked_solution_array(system, solution, "cntdpar", rr))
    reset_cntpop = copy(checked_solution_array(system, solution, "cntpop", rr))

    for (name, values) in (
        ("u", u),
        ("dpavev", dpavev),
        ("ueprivev", ueprivev),
        ("uelasev", uelasev),
        ("ypev", ypev),
        ("ygev", ygev),
        ("ysaveev", ysaveev),
        ("qsaveev", qsaveev),
        ("upev", upev),
        ("ugev", ugev),
        ("yev", yev),
    )
        set_solution_rate_array!(system, solution, name, values)
    end

    ev = incomeev .* yev ./ 100.0
    set_solution_rate_array!(system, solution, "ev", ev)
    set_solution_rate_array!(system, solution, "wev", sum(ev))

    evscalfact = (utilelasev_level ./ main.utilelas) .* (incomeev ./ main.income)
    cntdpar = -0.01 .* utilelasev_level .* incomeev .* (
        main.dparpriv .* log.(utilprivev ./ utilpriv) .* dppriv .+
        main.dpargov .* log.(utilgovev ./ utilgov) .* dpgov .+
        main.dparsave .* log.(utilsaveev ./ utilsave) .* dpsave
    )
    cntpop = 0.01 .* incomeev .* pop
    for variable in system.endogenous_variables
        startswith(variable.name, "cnt") || continue
        variable.name in ("cntdpar", "cntpop") && continue
        scale_cnt_rate!(system, solution, variable, evscalfact)
    end
    set_solution_rate_array!(system, solution, "cntdpar", cntdpar)
    set_solution_rate_array!(system, solution, "cntpop", cntpop)
    ev_alt = evscalfact .* (reset_ev_alt .- reset_cntdpar .- reset_cntpop) .+
        cntdpar .+ cntpop
    set_solution_rate_array!(system, solution, "ev_alt", ev_alt)
    set_solution_rate_array!(system, solution, "wev_alt", sum(ev_alt))

    return (
        maximum_ev_rate_correction=maximum(abs.(ev .- reset_ev)),
        maximum_ev_alt_rate_correction=maximum(abs.(ev_alt .- reset_ev_alt)),
        minimum_evscalfact=minimum(evscalfact),
        maximum_evscalfact=maximum(evscalfact),
        # the factor itself, by region: the welfare decomposition scales its recovered contributions with it
        evscalfact=evscalfact,
    )
end

"""
    carry_auxiliary_welfare!(state, rates, derivative)

(own text, gtap_model_text.jl) The derivatives of the welfare block for a model of the user's own.  Its coefficients are in
the matrix as the run has carried them, so the solution has the rates of that block as the equations of the model make them
and nothing is corrected; they move as the Update statements of the model say.  `rates`: those of the variables, by name
(WELFARE_RATE_NAMES, gtap_native_condensed.jl).  Returns what correct_auxiliary_welfare_derivative! does, without a scaling
factor: the contributions are scaled already.
"""
function carry_auxiliary_welfare!(state, rates, derivative)
    require_auxiliary_welfare_state(state)
    rate(name) = vec(rates[name])
    for (key, name) in ((AUX_UTILPRIV, "up"), (AUX_UTILGOV, "ug"), (AUX_INCOMEEV, "yev"), (AUX_UTILPRIVEV, "upev"),
            (AUX_UTILGOVEV, "ugev"), (AUX_VPPEV, "qpev"), (AUX_PRIVEXPEV, "ypev"), (AUX_GOVEXPEV, "ygev"),
            (AUX_SAVEEV, "ysaveev"), (AUX_UTILELASEV, "uelasev"))
        derivative[key] = state[key] .* rate(name) ./ 100.0
    end
    derivative[AUX_UTILSAVE] = state[AUX_UTILSAVE] .* (rate("qsave") .- rate("pop")) ./ 100.0
    derivative[AUX_UTILSAVEEV] = state[AUX_UTILSAVEEV] .* (rate("qsaveev") .- rate("pop")) ./ 100.0
    return (maximum_ev_rate_correction=0.0, maximum_ev_alt_rate_correction=0.0, minimum_evscalfact=NaN,
        maximum_evscalfact=NaN, evscalfact=nothing)
end

function rate_derivative(levels, rates)
    flat_rates = vec(rates)
    length(levels) == length(flat_rates) || error("Rate derivative dimensions differ")
    output = similar(levels, Float64)
    if Threads.nthreads() > 1 && length(output) >= 100_000
        Threads.@threads :dynamic for index in eachindex(output)
            @inbounds output[index] = levels[index] * flat_rates[index] * 0.01
        end
    else
        @inbounds @simd for index in eachindex(output)
            output[index] = levels[index] * flat_rates[index] * 0.01
        end
    end
    return output
end

function state_derivative(context::StateContext, state, system, solution, tms_rate)
    commodity_count = length(context.commodities)
    activity_count = length(context.activities)
    region_count = length(context.regions)
    endowment_count = length(context.endowments)
    margin_count = length(context.margins)
    ca = (commodity_count, activity_count, region_count)
    cr = (commodity_count, region_count)
    ar = (activity_count, region_count)
    ear = (endowment_count, activity_count, region_count)
    crr = (commodity_count, region_count, region_count)

    pds = checked_solution_array(system, solution, "pds", cr)
    pms = checked_solution_array(system, solution, "pms", cr)
    qes = checked_solution_array(system, solution, "qes", ear)
    peb = checked_solution_array(system, solution, "peb", ear)
    qo = checked_solution_array(system, solution, "qo", ar)
    po = checked_solution_array(system, solution, "po", ar)
    qc = checked_solution_array(system, solution, "qc", cr)
    qga = checked_solution_array(system, solution, "qga", cr)
    pga = checked_solution_array(system, solution, "pga", cr)
    qpa = checked_solution_array(system, solution, "qpa", cr)
    ppa = checked_solution_array(system, solution, "ppa", cr)
    tpd = optional_solution_array(system, solution, "tpd", collect(cr))
    tpm = optional_solution_array(system, solution, "tpm", collect(cr))
    qinv = checked_solution_array(system, solution, "qinv", (region_count,))
    pid = optional_solution_array(system, solution, "pid", collect(cr))
    pim = optional_solution_array(system, solution, "pim", collect(cr))
    pia = optional_solution_array(system, solution, "pia", collect(cr))
    qms = checked_solution_array(system, solution, "qms", cr)
    pt = checked_solution_array(system, solution, "pt", (margin_count,))
    qst = checked_solution_array(system, solution, "qst", (margin_count, region_count))
    psave = checked_solution_array(system, solution, "psave", (region_count,))
    qsave = checked_solution_array(system, solution, "qsave", (region_count,))
    pinv = checked_solution_array(system, solution, "pinv", (region_count,))
    kb = checked_solution_array(system, solution, "kb", (region_count,))
    dpsum = checked_solution_array(system, solution, "dpsum", (region_count,))

    vdfp = reshape(state["vdfp"], ca)
    vmfp = reshape(state["vmfp"], ca)
    pfd = reshape(pds, commodity_count, 1, region_count)
    pfm = reshape(pms, commodity_count, 1, region_count)
    pfa = zeros(Float64, ca)
    pint = zeros(Float64, ar)
    Threads.@threads :dynamic for region in 1:region_count
        @inbounds for activity in 1:activity_count
            total_intermediates = 0.0
            for commodity in 1:commodity_count
                firm_total = vdfp[commodity, activity, region] + vmfp[commodity, activity, region]
                total_intermediates += firm_total
                import_share = firm_total == 0.0 ?
                    inv(region_count) : vmfp[commodity, activity, region] / firm_total
                pfa[commodity, activity, region] =
                    (1.0 - import_share) * pds[commodity, region] +
                    import_share * pms[commodity, region]
            end
            if total_intermediates > 0.0
                for commodity in 1:commodity_count
                    firm_total = vdfp[commodity, activity, region] +
                        vmfp[commodity, activity, region]
                    pint[activity, region] += firm_total /
                        total_intermediates * pfa[commodity, activity, region]
                end
            end
        end
    end
    qint = qo .- context.esubt .* (pint .- po)
    qfa = reshape(qint, 1, activity_count, region_count) .-
        reshape(context.esubc, 1, activity_count, region_count) .* (
            pfa .- reshape(pint, 1, activity_count, region_count)
        )
    qfd = qfa .- reshape(context.esubd, commodity_count, 1, region_count) .* (pfd .- pfa)
    qfm = qfa .- reshape(context.esubd, commodity_count, 1, region_count) .* (pfm .- pfa)

    pfe = peb
    pes = peb
    evfp = reshape(state["evfp"], ear)
    pva = zeros(Float64, ar)
    global_endowment_totals = vec(sum(evfp; dims=(2, 3)))
    global_value_added = sum(global_endowment_totals)
    default_va_shares = global_value_added > 0.0 ?
        global_endowment_totals ./ global_value_added : fill(inv(endowment_count), endowment_count)
    Threads.@threads :dynamic for region in 1:region_count
        @inbounds for activity in 1:activity_count
            local_value_added = 0.0
            for endowment in 1:endowment_count
                local_value_added += evfp[endowment, activity, region]
            end
            for endowment in 1:endowment_count
                share = local_value_added > 0.0 ?
                    evfp[endowment, activity, region] / local_value_added :
                    default_va_shares[endowment]
                pva[activity, region] += share * pfe[endowment, activity, region]
            end
        end
    end
    qva = qo .- context.esubt .* (pva .- po)
    qfe = reshape(qva, 1, activity_count, region_count) .-
        reshape(context.esubva, 1, activity_count, region_count) .* (
            pfe .- reshape(pva, 1, activity_count, region_count)
        )

    makes = reshape(state["maks"], ca)
    makeb = reshape(state["makb"], ca)
    qca = zeros(Float64, ca)
    pca = zeros(Float64, ca)
    ps = zeros(Float64, ca)
    Threads.@threads :dynamic for region in 1:region_count
        @inbounds for activity in 1:activity_count, commodity in 1:commodity_count
            if makes[commodity, activity, region] > 0.0
                transform = context.etraq[activity, region]
                substitution = context.esubq[commodity, region]
                denominator = 1.0 - transform * substitution
                abs(denominator) > eps(Float64) || error("Singular make backsolve")
                qca[commodity, activity, region] = (
                    qo[activity, region] - transform * (
                        pds[commodity, region] - po[activity, region] +
                        substitution * qc[commodity, region]
                    )
                ) / denominator
            end
            if makeb[commodity, activity, region] > 0.0
                pca[commodity, activity, region] = pds[commodity, region] -
                    context.esubq[commodity, region] * (
                        qca[commodity, activity, region] - qc[commodity, region]
                    )
                ps[commodity, activity, region] = pca[commodity, activity, region]
            end
        end
    end

    ppd = pds .+ tpd
    ppm = pms .+ tpm
    qpd = qpa .- context.esubd .* (ppd .- ppa)
    qpm = qpa .- context.esubd .* (ppm .- ppa)
    pgd = pds
    pgm = pms
    qgd = qga .- context.esubd .* (pgd .- pga)
    qgm = qga .- context.esubd .* (pgm .- pga)
    all(iszero, pid) && (pid = pds)
    all(iszero, pim) && (pim = pms)
    all(iszero, pia) && (pia = (pid .+ pim) ./ 2)
    qia = reshape(qinv, 1, region_count)
    qid = qia .- context.esubd .* (pid .- pia)
    qim = qia .- context.esubd .* (pim .- pia)

    vfob = reshape(state["vfob"], crr)
    vtwr = reshape(state["vtwr"], margin_count, commodity_count, region_count, region_count)
    pfob = zeros(Float64, crr)
    pcif = zeros(Float64, crr)
    pmds = zeros(Float64, crr)
    qxs = zeros(Float64, crr)
    margin_totals = vec(sum(vtwr; dims=(2, 3, 4)))
    all_margin_total = sum(margin_totals)
    fallback_transport_price = all_margin_total > 0.0 ?
        dot(margin_totals, pt) / all_margin_total : 0.0
    Threads.@threads :dynamic for destination in 1:region_count
        @inbounds for source in 1:region_count, commodity in 1:commodity_count
            freight = 0.0
            weighted_price = 0.0
            for margin in 1:margin_count
                value = vtwr[margin, commodity, source, destination]
                freight += value
                weighted_price += value * pt[margin]
            end
            transport_price = freight > 0.0 ?
                weighted_price / freight : fallback_transport_price
            fob_price = pds[commodity, source]
            pfob[commodity, source, destination] = fob_price
            cif_cost = vfob[commodity, source, destination] + freight
            fob_share = cif_cost == 0.0 ?
                inv(region_count) : vfob[commodity, source, destination] / cif_cost
            cif_price = fob_share * fob_price + (1.0 - fob_share) * transport_price
            pcif[commodity, source, destination] = cif_price
            import_price = cif_price + tms_rate[commodity, source, destination]
            pmds[commodity, source, destination] = import_price
            qxs[commodity, source, destination] = qms[commodity, destination] -
                context.esubm[commodity, destination] * (
                    import_price - pms[commodity, destination]
                )
        end
    end

    derivative = Dict{String,Vector{Float64}}()
    derivative["vdfb"] = rate_derivative(state["vdfb"], reshape(pds, commodity_count, 1, region_count) .+ qfd)
    derivative["vmfb"] = rate_derivative(state["vmfb"], reshape(pms, commodity_count, 1, region_count) .+ qfm)
    derivative["vdfp"] = rate_derivative(state["vdfp"], pfd .+ qfd)
    derivative["vmfp"] = rate_derivative(state["vmfp"], pfm .+ qfm)
    derivative["evos"] = rate_derivative(state["evos"], pes .+ qes)
    derivative["evfb"] = rate_derivative(state["evfb"], peb .+ qfe)
    derivative["evfp"] = rate_derivative(state["evfp"], pfe .+ qfe)
    derivative["maks"] = rate_derivative(state["maks"], ps .+ qca)
    derivative["makb"] = rate_derivative(state["makb"], pca .+ qca)
    derivative["vdgb"] = rate_derivative(state["vdgb"], pds .+ qgd)
    derivative["vmgb"] = rate_derivative(state["vmgb"], pms .+ qgm)
    derivative["vdgp"] = rate_derivative(state["vdgp"], pgd .+ qgd)
    derivative["vmgp"] = rate_derivative(state["vmgp"], pgm .+ qgm)
    derivative["vdpb"] = rate_derivative(state["vdpb"], pds .+ qpd)
    derivative["vmpb"] = rate_derivative(state["vmpb"], pms .+ qpm)
    derivative["vdpp"] = rate_derivative(state["vdpp"], ppd .+ qpd)
    derivative["vmpp"] = rate_derivative(state["vmpp"], ppm .+ qpm)
    derivative["vdib"] = rate_derivative(state["vdib"], pds .+ qid)
    derivative["vmib"] = rate_derivative(state["vmib"], pms .+ qim)
    derivative["vdip"] = rate_derivative(state["vdip"], pid .+ qid)
    derivative["vmip"] = rate_derivative(state["vmip"], pim .+ qim)
    derivative["save"] = rate_derivative(state["save"], psave .+ qsave)
    derivative["vdep"] = rate_derivative(state["vdep"], pinv .+ kb)
    derivative["vxsb"] = rate_derivative(state["vxsb"], reshape(pds, commodity_count, region_count, 1) .+ qxs)
    derivative["vfob"] = rate_derivative(state["vfob"], pfob .+ qxs)
    derivative["vcif"] = rate_derivative(state["vcif"], pcif .+ qxs)
    derivative["vmsb"] = rate_derivative(state["vmsb"], pmds .+ qxs)
    margin_pds = pds[context.margin_commodity_indices, :]
    derivative["vst"] = rate_derivative(state["vst"], margin_pds .+ qst)
    derivative["dpsm"] = rate_derivative(state["dpsm"], dpsum)
    derivative["vtwr"] = rate_derivative(
        state["vtwr"],
        reshape(pt, margin_count, 1, 1, 1) .+ reshape(qxs, 1, commodity_count, region_count, region_count),
    )
    derivative["vkb"] = rate_derivative(state["vkb"], pinv .+ kb)

    backsolved = (
        qfd=qfd, qfm=qfm, pfd=pfd, pfm=pfm,
        pes=pes, qfe=qfe, pfe=pfe,
        ps=ps, qca=qca, pca=pca,
        qgd=qgd, qgm=qgm, pgd=pgd, pgm=pgm,
        qpd=qpd, qpm=qpm, ppd=ppd, ppm=ppm,
        qid=qid, qim=qim,
        qxs=qxs, pfob=pfob, pcif=pcif, pmds=pmds,
        qtmfsd=qxs,
    )
    return derivative, backsolved
end

function exact_variable_rate(variable_rates, name, dimensions)
    normalized = lowercase(String(name))
    values = get(variable_rates, normalized, nothing)
    values === nothing && error("Missing exact nonlinear state rate $normalized")
    size(values) == Tuple(dimensions) || error(
        "Unexpected dimensions for exact nonlinear state rate $normalized: $(size(values))",
    )
    return values
end

function state_derivative(context::StateContext, state, variable_rates::AbstractDict)
    commodity_count = length(context.commodities)
    activity_count = length(context.activities)
    region_count = length(context.regions)
    endowment_count = length(context.endowments)
    margin_count = length(context.margins)
    ca = (commodity_count, activity_count, region_count)
    cr = (commodity_count, region_count)
    ar = (activity_count, region_count)
    ear = (endowment_count, activity_count, region_count)
    crr = (commodity_count, region_count, region_count)
    mcrr = (margin_count, commodity_count, region_count, region_count)
    rr = (region_count,)
    rate(name, dimensions) = exact_variable_rate(variable_rates, name, dimensions)

    pds = rate("pds", cr)
    pms = rate("pms", cr)
    qes = rate("qes", ear)
    peb = rate("peb", ear)
    qga = rate("qga", cr)
    pga = rate("pga", cr)
    qpa = rate("qpa", cr)
    ppa = rate("ppa", cr)
    pid = rate("pid", cr)
    pim = rate("pim", cr)
    psave = rate("psave", rr)
    qsave = rate("qsave", rr)
    pinv = rate("pinv", rr)
    kb = rate("kb", rr)
    dpsum = rate("dpsum", rr)
    pt = rate("pt", (margin_count,))
    qst = rate("qst", (margin_count, region_count))

    pfd = rate("pfd", ca)
    pfm = rate("pfm", ca)
    qfd = rate("qfd", ca)
    qfm = rate("qfm", ca)
    pfe = rate("pfe", ear)
    pes = rate("pes", ear)
    qfe = rate("qfe", ear)
    ps = rate("ps", ca)
    pca = rate("pca", ca)
    qca = rate("qca", ca)
    pgd = rate("pgd", cr)
    pgm = rate("pgm", cr)
    qgd = rate("qgd", cr)
    qgm = rate("qgm", cr)
    ppd = rate("ppd", cr)
    ppm = rate("ppm", cr)
    qpd = rate("qpd", cr)
    qpm = rate("qpm", cr)
    qid = rate("qid", cr)
    qim = rate("qim", cr)
    qxs = rate("qxs", crr)
    pfob = rate("pfob", crr)
    pcif = rate("pcif", crr)
    pmds = rate("pmds", crr)
    qtmfsd = rate("qtmfsd", mcrr)

    derivative = Dict{String,Vector{Float64}}()
    derivative["vdfb"] = rate_derivative(
        state["vdfb"],
        reshape(pds, commodity_count, 1, region_count) .+ qfd,
    )
    derivative["vmfb"] = rate_derivative(
        state["vmfb"],
        reshape(pms, commodity_count, 1, region_count) .+ qfm,
    )
    derivative["vdfp"] = rate_derivative(state["vdfp"], pfd .+ qfd)
    derivative["vmfp"] = rate_derivative(state["vmfp"], pfm .+ qfm)
    derivative["evos"] = rate_derivative(state["evos"], pes .+ qes)
    derivative["evfb"] = rate_derivative(state["evfb"], peb .+ qfe)
    derivative["evfp"] = rate_derivative(state["evfp"], pfe .+ qfe)
    derivative["maks"] = rate_derivative(state["maks"], ps .+ qca)
    derivative["makb"] = rate_derivative(state["makb"], pca .+ qca)
    derivative["vdgb"] = rate_derivative(state["vdgb"], pds .+ qgd)
    derivative["vmgb"] = rate_derivative(state["vmgb"], pms .+ qgm)
    derivative["vdgp"] = rate_derivative(state["vdgp"], pgd .+ qgd)
    derivative["vmgp"] = rate_derivative(state["vmgp"], pgm .+ qgm)
    derivative["vdpb"] = rate_derivative(state["vdpb"], pds .+ qpd)
    derivative["vmpb"] = rate_derivative(state["vmpb"], pms .+ qpm)
    derivative["vdpp"] = rate_derivative(state["vdpp"], ppd .+ qpd)
    derivative["vmpp"] = rate_derivative(state["vmpp"], ppm .+ qpm)
    derivative["vdib"] = rate_derivative(state["vdib"], pds .+ qid)
    derivative["vmib"] = rate_derivative(state["vmib"], pms .+ qim)
    derivative["vdip"] = rate_derivative(state["vdip"], pid .+ qid)
    derivative["vmip"] = rate_derivative(state["vmip"], pim .+ qim)
    derivative["save"] = rate_derivative(state["save"], psave .+ qsave)
    derivative["vdep"] = rate_derivative(state["vdep"], pinv .+ kb)
    derivative["vxsb"] = rate_derivative(
        state["vxsb"],
        reshape(pds, commodity_count, region_count, 1) .+ qxs,
    )
    derivative["vfob"] = rate_derivative(state["vfob"], pfob .+ qxs)
    derivative["vcif"] = rate_derivative(state["vcif"], pcif .+ qxs)
    derivative["vmsb"] = rate_derivative(state["vmsb"], pmds .+ qxs)
    margin_pds = pds[context.margin_commodity_indices, :]
    derivative["vst"] = rate_derivative(state["vst"], margin_pds .+ qst)
    derivative["dpsm"] = rate_derivative(state["dpsm"], dpsum)
    derivative["vtwr"] = rate_derivative(
        state["vtwr"],
        reshape(pt, margin_count, 1, 1, 1) .+ qtmfsd,
    )
    derivative["vkb"] = rate_derivative(state["vkb"], pinv .+ kb)

    backsolved = (
        qfd=qfd, qfm=qfm, pfd=pfd, pfm=pfm,
        pes=pes, qfe=qfe, pfe=pfe,
        ps=ps, qca=qca, pca=pca,
        qgd=qgd, qgm=qgm, pgd=pgd, pgm=pgm,
        qpd=qpd, qpm=qpm, ppd=ppd, ppm=ppm,
        qid=qid, qim=qim,
        qxs=qxs, pfob=pfob, pcif=pcif, pmds=pmds,
        qtmfsd=qtmfsd,
    )
    return derivative, backsolved
end

function add_scaled_state(base, derivative, scale)
    result = Dict{String,Vector{Float64}}()
    for header in keys(base)
        result[header] = base[header] .+ scale .* derivative[header]
    end
    return result
end

function state_difference(first, second)
    return Dict(header => first[header] .- second[header] for header in keys(first))
end

function state_axpy(first, second, scale)
    return Dict(header => first[header] .+ scale .* second[header] for header in keys(first))
end

export DATA_HEADERS, StateContext
export AUXILIARY_WELFARE_STATE_VERSION, AUXILIARY_WELFARE_KEYS
export add_scaled_state, state_axpy, state_derivative, state_difference
export correct_auxiliary_welfare_derivative!, carry_auxiliary_welfare!, initialize_auxiliary_welfare_state!
export require_auxiliary_welfare_state
export state_values, write_har_state

end
