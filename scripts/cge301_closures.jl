"""Apply the scalar US saving closure to a current standard-closure tangent system."""
function cge301_close_us_budget!(mode, standard_saving_change, context, state,
                                provider, system, base_solution, base_rhs, applied, factor,
                                workspace, previous_unit, directory, pass, lambda; preconditioner_callback=nothing)
    us = only(findall(==("usa"), lowercase.(context.regions)))
    modelrate(x, name) = begin
        var = variable_by_name(system, name)
        component = component_linear_index(system, var, [context.regions[us]])
        index = system.global_to_endogenous[var.global_offset + component - 1]
        index > 0 || error("US closure target $name is not endogenous")
        x[index]
    end
    function functional(x, shocks)
        mode == "fixed_trade" && return modelrate(x, "del_tbalry")
        rates = evaluate_native_variable_rates(provider, system, x, shocks)
        cr = (length(context.commodities), length(context.regions), length(context.regions))
        market = @view reshape(state["vmsb"], cr)[:, :, us]
        cif = @view reshape(state["vcif"], cr)[:, :, us]
        demand = @view rates["qxs"][:, :, us]
        basicprice = @view rates["pmds"][:, :, us]
        cifprice = @view rates["pcif"][:, :, us]
        d_revenue = sum(market .* (basicprice .+ demand) .- cif .* (cifprice .+ demand)) / 100
        d_saving = state["save"][us] * (rates["psave"][us] + rates["qsave"][us]) / 100
        return d_saving - d_revenue
    end
    # Solve two columns of the same current system A x = b + c k. The scalar
    # Schur complement determines k, the US dpsave tangent, under either closure.
    policy = copy(base_solution)
    unit_shock = [(variable="dpsave", labels=[context.regions[us]], value=1.0)]
    unit_rhs, unit_applied = shock_rhs(system, unit_shock)
    unit = gmres_right_pardiso(system.matrix, unit_rhs, factor; restart=32, maxiter=120,
        tolerance=3e-8, flexible=true, workspace=workspace, initial_guess=previous_unit[],
        preconditioner_callback=preconditioner_callback)
    if system.matrix isa SparseMatrixCSC
        rownorm=zeros(size(system.matrix,1));row=rowvals(system.matrix);val=nonzeros(system.matrix)
        @inbounds for i in eachindex(val);rownorm[row[i]]+=abs(val[i]);end
    else
        rownorm=vec(sum(abs,system.matrix;dims=2))
    end
    rownorm .= max.(rownorm,eps())
    unit_solution=copy(unit.solution)
    unit_error=unit_rhs-system.matrix*unit_solution
    unit_scale=max(norm(unit_rhs./rownorm),eps())
    for attempt in 1:2
        norm(unit_error./rownorm) <= 1e-8*unit_scale && break
        correction=gmres_right_pardiso(system.matrix,unit_error,factor; restart=32,maxiter=120,
            tolerance=1e-5,flexible=true,workspace=workspace,preconditioner_callback=preconditioner_callback)
        unit_solution .+= correction.solution
        unit_error=unit_rhs-system.matrix*unit_solution
    end
    scaled_unit_residual=norm(unit_error./rownorm)/unit_scale
    raw_unit_residual=norm(unit_error)/max(norm(unit_rhs),eps())
    raw_unit_residual <= 1e-6 && scaled_unit_residual <= 1e-8 ||
        error("US saving response residuals exceed tolerance: raw $raw_unit_residual, row scaled $scaled_unit_residual")
    previous_unit[] = copy(unit_solution)
    target = mode == "fixed_trade" ? 0.0 : standard_saving_change
    before = functional(policy, applied)
    slope = functional(unit_solution, unit_applied)
    abs(slope) > 1e-13 || error("US fiscal closure is singular")
    k = (target - before) / slope
    policy .+= k .* unit_solution
    actual = [x for x in applied if x.variable != "dpsave"]
    push!(actual, merge(only(unit_applied), (value=k,)))
    target_rhs = base_rhs .+ k .* unit_rhs
    residual = norm(system.matrix * policy - target_rhs) / max(norm(target_rhs), eps())
    residual < 1e-8 || error("US fiscal closure failed the combined equilibrium residual: $residual")
    achieved = functional(policy, actual)
    abs(achieved-target) <= 1e-7 * max(1.0, abs(target), abs(before)) ||
        error("US fiscal closure missed its derivative target")
    file = joinpath(directory,"closure_stages.csv")
    fresh = !isfile(file)
    open(file, "a") do f
        fresh && println(f,"pass,lambda,closure,unit_linear_residual,row_scaled_unit_residual,combined_linear_residual,unconstrained_target,current_unit_slope,required_target,achieved_target,us_dpsave_tangent")
        println(f,join((pass,lambda,mode,raw_unit_residual,scaled_unit_residual,residual,before,slope,target,achieved,k),','))
    end
    return policy, actual, k
end
