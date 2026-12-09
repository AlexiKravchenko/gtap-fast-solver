module GTAPAXSNative

using SparseArrays
using ..GTAPAXSReader
using ..GTAPAXTNative
using ..GTAPGeneratedCode: generated_function  # (change 10)
using ..GTAPGeneratedCode: block_parts, statements_in_use, in_order  # (change 11)

const XR = GTAPAXSReader
const AN = GTAPAXTNative

struct CompiledAXSStaticPass
    run!::Function
    row_count::Int64
    column_count::Int64
    retained_equation_numbers::Vector{Int32}
    retained_variable_numbers::Vector{Int32}
    equation_offsets::Vector{Int64}
    variable_offsets::Vector{Int64}
    block_count::Int64
end

mutable struct SelectedAXSAXTMatrixCache{Tv<:AbstractFloat}
    column_mapping::Vector{Int32}
    output_column_count::Int64
    raw_to_csc::Vector{Int32}
    raw_values::Vector{Tv}
    submatrix_value_buffers::Vector{Vector{Tv}}
    matrix::SparseMatrixCSC{Tv,Int32}
    has_duplicate_entries::Bool
end

struct _AXSIndexBinding
    expression::Any
    set_number::Int32
end

function _validate_factor_layout(factor, state)
    equation_layout = state.equation_layouts[factor.equation_number]
    variable_layout = state.variable_layouts[factor.variable_number]
    length(factor.free_index_sets) == length(equation_layout.set_numbers) || error(
        "AXS equation-index count differs from $(equation_layout.name)",
    )
    length(factor.variable_index_ids) == length(variable_layout.set_numbers) || error(
        "AXS variable-index count differs from $(variable_layout.name)",
    )
    coefficient_layout = factor.coefficient_number == 0 ? nothing :
        state.coefficient_layouts[factor.coefficient_number]
    coefficient_layout === nothing ||
        length(factor.coefficient_index_ids) == length(coefficient_layout.set_numbers) ||
        error("AXS coefficient-index count differs from $(coefficient_layout.name)")
    expected_rows = prod(
        (length(state.sets[number]) for number in factor.free_index_sets);
        init=Int64(1),
    )
    expected_rows == equation_layout.component_count || error(
        "AXS free-index dimensions differ from $(equation_layout.name)",
    )
    return nothing
end

function _is_subset(source_set, target_set, state)
    target_positions = state.set_positions[target_set]
    return all(element -> haskey(target_positions, element), state.sets[source_set])
end

function _resolve_local_positions(factor, state)
    local_sets = vcat(factor.free_index_sets, factor.sum_index_sets)
    candidates = Dict{Int32,Vector{Int32}}()
    variable_layout = state.variable_layouts[factor.variable_number]
    for (index_id, set_number) in zip(
        factor.variable_index_ids,
        variable_layout.set_numbers,
    )
        sets = get!(candidates, index_id, Int32[])
        set_number in sets || push!(sets, set_number)
    end
    if factor.coefficient_number != 0
        coefficient_layout = state.coefficient_layouts[factor.coefficient_number]
        for (index_id, set_number) in zip(
            factor.coefficient_index_ids,
            coefficient_layout.set_numbers,
        )
            sets = get!(candidates, index_id, Int32[])
            set_number in sets || push!(sets, set_number)
        end
    end
    index_ids = sort!(collect(keys(candidates)))
    length(index_ids) <= length(local_sets) || error("Too many AXS local-index identifiers")
    solutions = Vector{Dict{Int32,Int32}}()
    assignment = Dict{Int32,Int32}()
    function search(next_index, first_position)
        length(solutions) > 1 && return
        if next_index > length(index_ids)
            push!(solutions, copy(assignment))
            return
        end
        remaining = length(index_ids) - next_index
        index_id = index_ids[next_index]
        for position in first_position:(length(local_sets) - remaining)
            all(
                target_set -> _is_subset(local_sets[position], target_set, state),
                candidates[index_id],
            ) || continue
            assignment[index_id] = Int32(position)
            search(next_index + 1, position + 1)
            delete!(assignment, index_id)
        end
    end
    search(1, 1)
    isempty(solutions) && error("Cannot map AXS local-index identifiers to sets")
    length(solutions) == 1 || error("Ambiguous AXS local-index identifier mapping")
    return only(solutions)
end

function _linear_component(index_ids, layout, bindings, local_positions, state)
    length(index_ids) == length(layout.set_numbers) || error(
        "AXS reference $(layout.name) has the wrong argument count",
    )
    component = 1
    stride = 1
    for (index_id, target_set) in zip(index_ids, layout.set_numbers)
        index_position = get(local_positions, index_id, Int32(0))
        index_position > 0 || error("Unknown AXS local-index identifier $index_id")
        binding = bindings[index_position]
        position = AN._map_index_expression(
            binding.expression,
            binding.set_number,
            target_set,
            state.sets,
            state.set_positions,
        )
        component = :($component + ($position - 1) * $stride)
        stride *= length(state.sets[target_set])
    end
    return component
end

function _compile_static_factor(factor, state, coefficient_locals, row_offset, column_offset)
    _validate_factor_layout(factor, state)
    local_sets = vcat(factor.free_index_sets, factor.sum_index_sets)
    local_positions = _resolve_local_positions(factor, state)
    bindings = _AXSIndexBinding[]
    for (position, set_number) in pairs(local_sets)
        push!(bindings, _AXSIndexBinding(gensym(Symbol("i", position)), set_number))
    end

    variable_layout = state.variable_layouts[factor.variable_number]
    row_component = 1
    row_stride = 1
    for position in reverse(eachindex(factor.free_index_sets))
        row_component = :(
            $row_component + ($(bindings[position].expression) - 1) * $row_stride
        )
        row_stride *= length(state.sets[factor.free_index_sets[position]])
    end
    column_component = _linear_component(
        factor.variable_index_ids,
        variable_layout,
        bindings,
        local_positions,
        state,
    )
    row = :($row_offset + $row_component - 1)
    column = :($column_offset + $column_component - 1)

    value = if factor.coefficient_number == 0
        factor.sign * factor.real_value
    else
        coefficient_layout = state.coefficient_layouts[factor.coefficient_number]
        coefficient_component = _linear_component(
            factor.coefficient_index_ids,
            coefficient_layout,
            bindings,
            local_positions,
            state,
        )
        coefficient = coefficient_locals[factor.coefficient_number]
        factor.sign == 1 ? :($coefficient[$coefficient_component]) :
            :(-$coefficient[$coefficient_component])
    end
    local_value = gensym(:value)
    output_column = gensym(:output_column)
    statement = quote
        local $local_value = $value
        local $output_column = column_mapping[$column]
        if $output_column > 0
            AN._emit_native!(
                emitter,
                row_indices,
                column_indices,
                output_values,
                $row,
                $output_column,
                Tv($local_value),
            )
        end
    end
    for binding in reverse(bindings)
        count = length(state.sets[binding.set_number])
        statement = :(for $(binding.expression) in 1:$count
            $statement
        end)
    end
    return statement
end

function compile_axs_static_pass(state::AN.AXTNativeState, sti, axs_path)
    axs = XR.read_axs(axs_path, state.axt)
    retained_equations, retained_variables = AN._retained_layout_numbers(state, sti)
    equation_offsets, row_count = AN._layout_offsets(
        state.equation_layouts,
        retained_equations,
    )
    variable_offsets, column_count = AN._layout_offsets(
        state.variable_layouts,
        retained_variables,
    )
    coefficient_locals = [
        gensym(Symbol("c", index)) for index in eachindex(state.coefficient_layouts)
    ]
    setup = Expr[
        :(local $(coefficient_locals[index]) = coefficients[$index])
        for index in eachindex(coefficient_locals)
    ]
    blocks = Expr[]
    seen_pairs = Set{Tuple{Int32,Int32}}()
    for factor in axs.static_factors
        pair = (factor.equation_number, factor.variable_number)
        pair in seen_pairs && error("Duplicate AXS equation-variable static block $pair")
        push!(seen_pairs, pair)
        row_offset = equation_offsets[factor.equation_number]
        column_offset = variable_offsets[factor.variable_number]
        row_offset > 0 || error("AXS factor targets a removed equation")
        column_offset > 0 || error("AXS factor targets a removed variable")
        push!(blocks, _compile_static_factor(
            factor,
            state,
            coefficient_locals,
            row_offset,
            column_offset,
        ))
    end
    # One function of all the blocks takes Julia 1.13 a quarter of an hour to compile: the blocks are cut  # (change 11)
    # into parts, each part becomes a function with the names its blocks read, and the runner calls the  # (change 11)
    # parts in order (gtap_generated_code.jl).  Same statements, same order: the values and their  # (change 11)
    # sequence are those of the one function.  The lines between the marks are the one function's own.  # (change 11)
    all_setup, all_blocks, part_runs = setup, blocks, Function[]  # (change 11)
    for part in block_parts(length(all_blocks))  # (change 11)
    blocks = all_blocks[part]  # (change 11)
    setup = statements_in_use(all_setup, blocks)  # (change 11)
    body = quote
        $(setup...)
        local Tv = eltype(output_values)
        @inbounds begin
            $(blocks...)
        end
        nothing
    end
    runner = generated_function(
        @__MODULE__,
        :((coefficients, column_mapping, row_indices, column_indices, output_values, emitter) -> $body),
    )
    push!(part_runs, runner)  # (change 11)
    end  # (change 11)
    runner = in_order(part_runs)  # (change 11)
    return CompiledAXSStaticPass(
        runner,
        row_count,
        column_count,
        retained_equations,
        retained_variables,
        equation_offsets,
        variable_offsets,
        length(axs.static_factors),
    )
end

function _matrix_from_pass(
    pass::CompiledAXSStaticPass,
    state::AN.AXTNativeState,
    ::Type{Tv},
    expected_nnz,
) where {Tv<:AbstractFloat}
    row_indices = Int32[]
    column_indices = Int32[]
    values = Tv[]
    expected_nnz > 0 && foreach(array -> sizehint!(array, expected_nnz), (
        row_indices,
        column_indices,
        values,
    ))
    Base.invokelatest(
        pass.run!,
        state.coefficients,
        Int32.(1:pass.column_count),
        row_indices,
        column_indices,
        values,
        AN.NativeTripletEmitter(),
    )
    matrix = sparse(
        row_indices,
        column_indices,
        values,
        pass.row_count,
        pass.column_count,
        +,
    )
    dropzeros!(matrix)
    return matrix
end

function evaluate_axs_static_factors(
    pass::CompiledAXSStaticPass,
    state::AN.AXTNativeState;
    output_value_type::Type{Tv}=Float64,
    expected_nnz::Integer=0,
) where {Tv<:AbstractFloat}
    return _matrix_from_pass(pass, state, output_value_type, expected_nnz)
end

function evaluate_axs_axt_matrix(
    static_pass::CompiledAXSStaticPass,
    submatrix_pass::AN.CompiledAXTSubmatrixPass,
    state::AN.AXTNativeState;
    output_value_type::Type{Tv}=Float64,
    expected_nnz::Integer=0,
) where {Tv<:AbstractFloat}
    static_pass.row_count == submatrix_pass.row_count || error("AXS/AXT row mismatch")
    static_pass.column_count == submatrix_pass.column_count || error(
        "AXS/AXT column mismatch",
    )
    row_indices = Int32[]
    column_indices = Int32[]
    values = Tv[]
    expected_nnz > 0 && foreach(array -> sizehint!(array, expected_nnz), (
        row_indices,
        column_indices,
        values,
    ))
    Base.invokelatest(
        static_pass.run!,
        state.coefficients,
        Int32.(1:static_pass.column_count),
        row_indices,
        column_indices,
        values,
        AN.NativeTripletEmitter(),
    )
    Base.invokelatest(
        submatrix_pass.run!,
        state.coefficients,
        Int32.(1:submatrix_pass.column_count),
        row_indices,
        column_indices,
        values,
        AN.NativeTripletEmitter(),
    )
    matrix = sparse(
        row_indices,
        column_indices,
        values,
        static_pass.row_count,
        static_pass.column_count,
        +,
    )
    dropzeros!(matrix)
    return matrix
end

function evaluate_axs_axt_selected_matrix(
    static_pass::CompiledAXSStaticPass,
    submatrix_pass::AN.CompiledAXTSubmatrixPass,
    state::AN.AXTNativeState,
    column_mapping::AbstractVector{<:Integer},
    output_column_count::Integer;
    output_value_type::Type{Tv}=Float64,
    expected_nnz::Integer=0,
) where {Tv<:AbstractFloat}
    static_pass.row_count == submatrix_pass.row_count || error("AXS/AXT row mismatch")
    static_pass.column_count == submatrix_pass.column_count || error(
        "AXS/AXT column mismatch",
    )
    length(column_mapping) == static_pass.column_count || error(
        "Native selected-column mapping has the wrong length",
    )
    output_column_count >= 0 || error("Negative native selected-column count")
    maximum(column_mapping; init=0) <= output_column_count || error(
        "Native selected-column mapping exceeds its output dimensions",
    )
    compact_mapping = Int32.(column_mapping)
    row_indices = Int32[]
    column_indices = Int32[]
    values = Tv[]
    expected_nnz > 0 && foreach(array -> sizehint!(array, expected_nnz), (
        row_indices,
        column_indices,
        values,
    ))
    Base.invokelatest(
        static_pass.run!,
        state.coefficients,
        compact_mapping,
        row_indices,
        column_indices,
        values,
        AN.NativeTripletEmitter(),
    )
    Base.invokelatest(
        submatrix_pass.run!,
        state.coefficients,
        compact_mapping,
        row_indices,
        column_indices,
        values,
        AN.NativeTripletEmitter(),
    )
    matrix = sparse(
        row_indices,
        column_indices,
        values,
        static_pass.row_count,
        output_column_count,
        +,
    )
    dropzeros!(matrix)
    return matrix
end

@inline function _find_csc_position(matrix, row::Int32, column::Int32)
    low = Int(matrix.colptr[column])
    high = Int(matrix.colptr[column + 1]) - 1
    @inbounds while low <= high
        middle = (low + high) >>> 1
        candidate = matrix.rowval[middle]
        if candidate < row
            low = middle + 1
        elseif candidate > row
            high = middle - 1
        else
            return Int32(middle)
        end
    end
    error("Native triplet is absent from its cached CSC structure")
end

function _validate_selected_passes(
    static_pass,
    submatrix_pass,
    column_mapping,
    output_column_count,
)
    static_pass.row_count == submatrix_pass.row_count || error("AXS/AXT row mismatch")
    static_pass.column_count == submatrix_pass.column_count || error(
        "AXS/AXT column mismatch",
    )
    length(column_mapping) == static_pass.column_count || error(
        "Native selected-column mapping has the wrong length",
    )
    output_column_count >= 0 || error("Negative native selected-column count")
    maximum(column_mapping; init=0) <= output_column_count || error(
        "Native selected-column mapping exceeds its output dimensions",
    )
    return Int32.(column_mapping)
end

function build_axs_axt_selected_cache(
    static_pass::CompiledAXSStaticPass,
    submatrix_pass::AN.CompiledAXTSubmatrixPass,
    state::AN.AXTNativeState,
    column_mapping::AbstractVector{<:Integer},
    output_column_count::Integer;
    output_value_type::Type{Tv}=Float64,
    expected_nnz::Integer=0,
    timings=nothing,
) where {Tv<:AbstractFloat}
    started = time_ns()
    compact_mapping = _validate_selected_passes(
        static_pass,
        submatrix_pass,
        column_mapping,
        output_column_count,
    )
    row_indices = Int32[]
    column_indices = Int32[]
    values = Tv[]
    expected_nnz > 0 && foreach(array -> sizehint!(array, expected_nnz), (
        row_indices,
        column_indices,
        values,
    ))
    setup_done = time_ns()
    Base.invokelatest(
        static_pass.run!,
        state.coefficients,
        compact_mapping,
        row_indices,
        column_indices,
        values,
        AN.NativePatternEmitter(),
    )
    static_done = time_ns()
    Base.invokelatest(
        submatrix_pass.run!,
        state.coefficients,
        compact_mapping,
        row_indices,
        column_indices,
        values,
        AN.NativePatternEmitter(),
    )
    submatrix_done = time_ns()
    matrix = sparse(
        row_indices,
        column_indices,
        values,
        static_pass.row_count,
        output_column_count,
        +,
    )
    sparse_done = time_ns()
    raw_to_csc = Vector{Int32}(undef, length(values))
    @inbounds for index in eachindex(values)
        raw_to_csc[index] = _find_csc_position(
            matrix,
            row_indices[index],
            column_indices[index],
        )
    end
    mapping_done = time_ns()
    has_duplicates = length(values) != nnz(matrix)
    if timings !== nothing
        timings[:cache_setup] = (setup_done - started) / 1e9
        timings[:static_emission] = (static_done - setup_done) / 1e9
        timings[:submatrix_emission] = (submatrix_done - static_done) / 1e9
        timings[:sparse_build] = (sparse_done - submatrix_done) / 1e9
        timings[:triplet_mapping] = (mapping_done - sparse_done) / 1e9
        timings[:raw_entry_count] = Float64(length(values))
        timings[:csc_entry_count] = Float64(nnz(matrix))
    end
    return SelectedAXSAXTMatrixCache(
        compact_mapping,
        Int64(output_column_count),
        raw_to_csc,
        values,
        [Tv[] for _ in submatrix_pass.partition_runs],
        matrix,
        has_duplicates,
    )
end

function refresh_axs_axt_selected_cache!(
    cache::SelectedAXSAXTMatrixCache,
    static_pass::CompiledAXSStaticPass,
    submatrix_pass::AN.CompiledAXTSubmatrixPass,
    state::AN.AXTNativeState;
    timings=nothing,
)
    empty!(cache.raw_values)
    empty_indices = Int32[]
    started = time_ns()
    Base.invokelatest(
        static_pass.run!,
        state.coefficients,
        cache.column_mapping,
        empty_indices,
        empty_indices,
        cache.raw_values,
        AN.NativeValueEmitter(),
    )
    static_done = time_ns()
    if length(submatrix_pass.partition_runs) == 1
        Base.invokelatest(
            submatrix_pass.run!,
            state.coefficients,
            cache.column_mapping,
            empty_indices,
            empty_indices,
            cache.raw_values,
            AN.NativeValueEmitter(),
        )
    else
        Threads.@threads :dynamic for partition in eachindex(submatrix_pass.partition_runs)
            buffer = cache.submatrix_value_buffers[partition]
            empty!(buffer)
            Base.invokelatest(
                submatrix_pass.partition_runs[partition],
                state.coefficients,
                cache.column_mapping,
                empty_indices,
                empty_indices,
                buffer,
                AN.NativeValueEmitter(),
            )
        end
        for buffer in cache.submatrix_value_buffers
            append!(cache.raw_values, buffer)
        end
    end
    submatrix_done = time_ns()
    length(cache.raw_values) == length(cache.raw_to_csc) || error(
        "Native coefficient sparsity changed from $(length(cache.raw_to_csc)) to " *
        "$(length(cache.raw_values)) entries; rebuild the selected matrix cache",
    )
    if cache.has_duplicate_entries
        fill!(cache.matrix.nzval, zero(eltype(cache.matrix.nzval)))
        @inbounds for index in eachindex(cache.raw_values)
            cache.matrix.nzval[cache.raw_to_csc[index]] += cache.raw_values[index]
        end
    else
        @inbounds for index in eachindex(cache.raw_values)
            cache.matrix.nzval[cache.raw_to_csc[index]] = cache.raw_values[index]
        end
    end
    scatter_done = time_ns()
    if timings !== nothing
        timings[:static_emission] = (static_done - started) / 1e9
        timings[:submatrix_emission] = (submatrix_done - static_done) / 1e9
        timings[:value_scatter] = (scatter_done - submatrix_done) / 1e9
        timings[:raw_entry_count] = Float64(length(cache.raw_values))
        timings[:csc_entry_count] = Float64(nnz(cache.matrix))
    end
    return cache.matrix
end

export CompiledAXSStaticPass, compile_axs_static_pass
export SelectedAXSAXTMatrixCache, build_axs_axt_selected_cache
export refresh_axs_axt_selected_cache!
export evaluate_axs_axt_matrix, evaluate_axs_axt_selected_matrix
export evaluate_axs_static_factors

end
