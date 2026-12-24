module GTAPCondensedEQ4

using Dates
using LinearAlgebra
using Libdl
using Mmap
using Serialization
using SparseArrays
using UUIDs

const CONDENSED_ARTIFACT_VERSION = 1
const CONDENSED_ARTIFACT_COMPLETE = "artifact.complete"
const CONDENSED_ARTIFACT_METADATA = "metadata.jls"
const EXTRACTED_KLU_FACTOR_VERSION = 1

const BASIC_GTAP_CLOSURE = Set([
    "pop",
    "psaveslack", "pfactwld",
    "profitslack", "incomeslack", "endwslack",
    "cgdslack",
    "tradslack",
    "ams", "atm", "atf", "ats", "atd",
    "aosec", "aoreg", "avasec", "avareg",
    "aintsec", "aintreg", "aintall",
    "afcom", "afsec", "afreg", "afecom", "afesec", "afereg",
    "aoall", "afall", "afeall",
    "au", "dppriv", "dpgov", "dpsave",
    "to", "tinc",
    "tpreg", "tm", "tms", "tx", "txs",
    "qe",
    "qesf",
])

struct CondensedVariable
    name::String
    global_offset::Int
    component_count::Int
    set_numbers::Vector{Int}
end

struct CondensedEquationSystem{Tv<:AbstractFloat,Ti<:Integer,Tg<:Integer}
    matrix::SparseMatrixCSC{Tv,Ti}
    exogenous_matrix::SparseMatrixCSC{Float32,Int32}
    variables::Vector{CondensedVariable}
    endogenous_variables::Vector{CondensedVariable}
    global_to_endogenous::Vector{Tg}
    global_to_exogenous::Vector{Tg}
    set_names::Vector{String}
    set_elements::Vector{Vector{String}}
    exogenous_names::Set{String}
    source_path::String
end

struct CompactValueSelection
    source_first::Int
    source_last::Int
    destination_first::Int
    output::UInt8
end

struct CondensedRefreshTemplate{TSystem<:CondensedEquationSystem,Tg<:Integer}
    system::TSystem
    endogenous_global_columns::Vector{Int}
    exogenous_global_columns::Vector{Int}
    global_to_exogenous::Vector{Tg}
end

# A single layer of independent outputs from the immutable base matrix. Each
# factor owns its workspace. The normal vector solve or the broker serialises use.
struct SingletonReduction
    rows::Vector{Int32}
    cols::Vector{Int32}
    dependent::Vector{Int32}
    equations::Vector{Int32}
    diagonal::Vector{Float64}
    ptr::Vector{Int32}
    source::Vector{Int32}
    coeff::Vector{Float64}
    rhs::Vector{Float32}
    solution::Vector{Float32}
end

struct CondensedPardisoFactor{
    Tv<:AbstractFloat,
    Ti<:Integer,
    TSolver,
    TSystem<:CondensedEquationSystem,
}
    system::TSystem
    solver::TSolver
    pardiso_matrix::SparseMatrixCSC{Tv,Ti}
    analysis_seconds::Float64
    factor_seconds::Float64
    factor_nnz::Int
    threads::Int
    ooc_mode::Int
    analysis_peak_memory_kb::Int
    factor_memory_kb::Int
    ooc_minimum_memory_kb::Int
    reduction::Union{Nothing,SingletonReduction}
end

const PARDISO_MODULE = Ref{Union{Nothing,Module}}(nothing)

function set_pardiso_module!(pardiso::Module)
    PARDISO_MODULE[] = pardiso
    return nothing
end

function ensure_pardiso_loaded()
    pardiso = PARDISO_MODULE[]
    if pardiso === nothing
        for owner in (parentmodule(@__MODULE__), Main)
            if isdefined(owner, :Pardiso)
                candidate = getfield(owner, :Pardiso)
                if candidate isa Module
                    PARDISO_MODULE[] = candidate
                    return candidate
                end
            end
        end
        error("PARDISO is not loaded in this runner")
    end
    return pardiso
end

struct CondensedExtractedKLUFactor{Tv<:AbstractFloat,Ti<:Integer}
    Lp::Vector{Ti}
    Li::Vector{Ti}
    Lx::Vector{Tv}
    Up::Vector{Ti}
    Ui::Vector{Ti}
    Ux::Vector{Tv}
    Fp::Vector{Ti}
    Fi::Vector{Ti}
    Fx::Vector{Tv}
    P::Vector{Ti}
    Q::Vector{Ti}
    Rs::Vector{Tv}
    R::Vector{Ti}
    metadata::NamedTuple
end

struct Win32MemoryRangeEntry
    virtual_address::Ptr{Cvoid}
    number_of_bytes::Csize_t
end

function extracted_klu_arrays(factor::CondensedExtractedKLUFactor)
    return (
        factor.Lp, factor.Li, factor.Lx,
        factor.Up, factor.Ui, factor.Ux,
        factor.Fp, factor.Fi, factor.Fx,
        factor.P, factor.Q, factor.Rs, factor.R,
    )
end

function prefetch_extracted_klu_factor(factor::CondensedExtractedKLUFactor)
    Sys.iswindows() || return (
        supported=false,
        succeeded=false,
        error_code=UInt32(0),
        bytes=0,
        ranges=0,
    )
    arrays = extracted_klu_arrays(factor)
    entries = Win32MemoryRangeEntry[]
    total_bytes = 0
    for values in arrays
        isempty(values) && continue
        bytes = sizeof(eltype(values)) * length(values)
        push!(entries, Win32MemoryRangeEntry(pointer(values), Csize_t(bytes)))
        total_bytes += bytes
    end
    process = ccall((:GetCurrentProcess, "kernel32"), Ptr{Cvoid}, ())
    succeeded = GC.@preserve factor entries begin
        ccall(
            (:PrefetchVirtualMemory, "kernel32"),
            Int32,
            (Ptr{Cvoid}, Csize_t, Ptr{Win32MemoryRangeEntry}, UInt32),
            process,
            Csize_t(length(entries)),
            pointer(entries),
            UInt32(0),
        ) != 0
    end
    error_code = succeeded ? UInt32(0) : ccall((:GetLastError, "kernel32"), UInt32, ())
    return (
        supported=true,
        succeeded=succeeded,
        error_code=error_code,
        bytes=total_bytes,
        ranges=length(entries),
    )
end

function write_raw_vector(path::AbstractString, values::Vector{T}) where {T}
    open(path, "w") do io
        write(io, values)
    end
    return filesize(path)
end

function raw_integer_filename(stem::AbstractString, ::Type{T}) where {T<:Integer}
    T === Int32 && return "$stem.i32"
    T === Int64 && return "$stem.i64"
    error("Unsupported prepared integer type $T")
end

function raw_float_filename(stem::AbstractString, ::Type{T}) where {T<:AbstractFloat}
    T === Float32 && return "$stem.f32"
    T === Float64 && return "$stem.f64"
    error("Unsupported prepared floating-point type $T")
end

function prepared_integer_type(type_name::AbstractString)
    type_name == "Int32" && return Int32
    type_name == "Int64" && return Int64
    error("Unsupported prepared integer type $type_name")
end

function prepared_float_type(type_name::AbstractString)
    type_name == "Float32" && return Float32
    type_name == "Float64" && return Float64
    error("Unsupported prepared floating-point type $type_name")
end

function mmap_raw_vector(path::AbstractString, ::Type{T}, count::Integer) where {T}
    expected_bytes = count * sizeof(T)
    filesize(path) == expected_bytes || error(
        "Prepared array $path has $(filesize(path)) bytes; expected $expected_bytes",
    )
    # PARDISO may touch its sparse input pages during analysis. A private
    # copy-on-write map permits that without changing the prepared artifact.
    io = open(path, "r+")
    values = Mmap.mmap(io, Vector{T}, Int(count); grow=false, shared=false)
    close(io)
    return values
end

function mmap_readonly_raw_vector(path::AbstractString, ::Type{T}, count::Integer) where {T}
    expected_bytes = count * sizeof(T)
    actual_bytes = filesize(path)
    actual_bytes >= expected_bytes || error(
        "Prepared array $path has $actual_bytes bytes; expected at least $expected_bytes",
    )
    actual_bytes - expected_bytes < 65536 || error(
        "Prepared array $path has unexpected trailing data: " *
        "$actual_bytes bytes for a $expected_bytes-byte logical array",
    )
    io = open(path, "r")
    values = Mmap.mmap(io, Vector{T}, Int(count); grow=false, shared=true)
    close(io)
    return values
end

variable_metadata(variable::CondensedVariable) = (
    name=variable.name,
    global_offset=variable.global_offset,
    component_count=variable.component_count,
    set_numbers=copy(variable.set_numbers),
)

function variable_from_metadata(metadata)
    return CondensedVariable(
        String(metadata.name),
        Int(metadata.global_offset),
        Int(metadata.component_count),
        Int.(metadata.set_numbers),
    )
end

const EQ4_REQUIRED_HEADERS = Set([
    "STNM", "SSZ", "STEL", "ELAD",
    "VCNA", "VCAR", "VARS", "VNCP",
    "NROW", "NONZ", "RPOS", "CPTR",
])

function read_fortran_payload(io)
    byte_count = Int(read(io, Int32))
    byte_count >= 4 || error("Invalid HAR record size $byte_count")
    payload = read(io, byte_count)
    length(payload) == byte_count || error("Unexpected end of HAR record")
    trailer = Int(read(io, Int32))
    trailer == byte_count || error("HAR record length check failed")
    return payload
end

function skip_fortran_payload(io)
    byte_count = Int(read(io, Int32))
    byte_count >= 4 || error("Invalid HAR record size $byte_count")
    seek(io, position(io) + byte_count)
    trailer = Int(read(io, Int32))
    trailer == byte_count || error("HAR record length check failed")
    return byte_count
end

function compact_metadata(payload)
    length(payload) >= 84 || error("Invalid HAR metadata record")
    data = @view payload[5:end]
    datatype = uppercase(strip(String(copy(@view data[1:2]))))
    storage = uppercase(strip(String(copy(@view data[3:6]))))
    dimensions = collect(reinterpret(Int32, @view data[81:end]))
    return datatype, storage, dimensions
end

function compact_string_record(io, dimensions, keep)
    count = Int(dimensions[1])
    width = Int(dimensions[2])
    output = keep ? Vector{String}(undef, count) : String[]
    found = 0
    while found < count
        if keep
            payload = read_fortran_payload(io)
            length(payload) >= 16 || error("Invalid 1C data record")
            bytes = @view payload[17:end]
            entries = div(length(bytes), width)
            for entry in 1:min(entries, count - found)
                first_byte = (entry - 1) * width + 1
                raw = copy(@view bytes[first_byte:(first_byte + width - 1)])
                output[found + entry] = strip(String(raw))
            end
        else
            byte_count = skip_fortran_payload(io)
            byte_count >= 16 || error("Invalid 1C data record")
            entries = div(byte_count - 16, width)
        end
        found += entries
    end
    return output
end

function compact_numeric_record(io, datatype, dimensions, keep)
    count = prod(Int.(dimensions))
    output = if keep
        datatype == "2I" ? Vector{Int32}(undef, count) : Vector{Float32}(undef, count)
    else
        nothing
    end
    found = 0
    while found < count
        if keep
            payload = read_fortran_payload(io)
            length(payload) >= 32 || error("Invalid $datatype data record")
            bytes = @view payload[33:end]
            entries = div(length(bytes), 4)
            copied = min(entries, count - found)
            source = datatype == "2I" ? reinterpret(Int32, bytes) : reinterpret(Float32, bytes)
            copied > 0 && copyto!(output, found + 1, source, 1, copied)
        else
            byte_count = skip_fortran_payload(io)
            byte_count >= 32 || error("Invalid $datatype data record")
            entries = div(byte_count - 32, 4)
        end
        found += entries
    end
    return output
end

function read_compact_eq4(path::AbstractString; wanted=EQ4_REQUIRED_HEADERS)
    records = Dict{String,Any}()
    open(path, "r") do io
        while !eof(io)
            header_payload = read_fortran_payload(io)
            header = strip(String(copy(@view header_payload[1:4])))
            isempty(header) && error("Unexpected continuation record outside a HAR header")
            metadata_payload = read_fortran_payload(io)
            datatype, storage, dimensions = compact_metadata(metadata_payload)
            storage == "FULL" || error("Unsupported EQ4 storage type $storage at $header")
            keep = header in wanted
            if datatype == "1C"
                value = compact_string_record(io, dimensions, keep)
            elseif datatype in ("2I", "2R")
                value = compact_numeric_record(io, datatype, dimensions, keep)
            else
                error("Unsupported EQ4 datatype $datatype at $header")
            end
            keep && (records[header] = value)
        end
    end
    missing = setdiff(wanted, keys(records))
    isempty(missing) || error("Missing required EQ4 headers: $(join(sort!(collect(missing)), ", "))")
    return records
end

# (command files, read strictly) The readers of a command file hand over to gtap_command_file.jl, which reads a
# statement or refuses it, with its line.  Read by a pattern that was looked for in the text, a Shock statement
# of another form ("Shock tms = uniform -10 ;", one without its equals sign or its semicolon) was passed over
# without a word and the run went on without the shock; and a component shocked twice had its two shocks added
# up on the right-hand side of the linear system (shock_rhs) while the update of the data took the second.  Of
# several Exogenous lists, which GEMPACK takes together, only the first was read.
include(joinpath(@__DIR__, "gtap_command_file.jl"))

parse_cmf_exogenous(path::AbstractString) = GTAPCommandFile.exogenous_names(path)

parse_cmf_swaps(path::AbstractString) =
    NamedTuple[(left=swap.left, right=swap.right) for swap in GTAPCommandFile.swap_statements(path)]

# `repeats=true` for a scope file, whose Shock statements only name components: one named twice counts once
parse_cmf_shocks(path::AbstractString; repeats::Bool=false) =
    NamedTuple[(variable=shock.variable, labels=shock.labels, value=shock.value)
               for shock in GTAPCommandFile.shock_statements(path; repeats=repeats)]

function eq4_set_elements(records::AbstractDict)
    names = String.(records["STNM"])
    sizes = Int.(records["SSZ"])
    addresses = Int.(records["ELAD"])
    flattened = String.(records["STEL"])
    elements = Vector{Vector{String}}(undef, length(names))
    for i in eachindex(names)
        first_index = addresses[i]
        elements[i] = first_index > 0 ? flattened[first_index:(first_index + sizes[i] - 1)] : String[]
    end
    return names, elements
end

function eq4_variables(records::AbstractDict)
    names = lowercase.(String.(records["VARS"]))
    component_counts = Int.(records["VNCP"])
    argument_counts = Int.(records["VCNA"])
    flattened_arguments = Int.(records["VCAR"])
    variables = Vector{CondensedVariable}(undef, length(names))
    argument_offset = 1
    global_offset = 1
    for i in eachindex(names)
        argument_count = argument_counts[i]
        set_numbers = argument_count == 0 ? Int[] : flattened_arguments[argument_offset:(argument_offset + argument_count - 1)]
        variables[i] = CondensedVariable(names[i], global_offset, component_counts[i], set_numbers)
        argument_offset += argument_count
        global_offset += component_counts[i]
    end
    argument_offset == length(flattened_arguments) + 1 || error("EQ4 variable argument table is inconsistent")
    return variables
end

function component_linear_index(set_names, set_elements, variable::CondensedVariable, labels)
    length(labels) == length(variable.set_numbers) || error(
        "$(variable.name) expects $(length(variable.set_numbers)) labels, received $(length(labels))",
    )
    index = 1
    stride = 1
    for (label, set_number) in zip(labels, variable.set_numbers)
        elements = set_elements[set_number]
        normalized_label = lowercase(String(label))
        location = findfirst(element -> lowercase(element) == normalized_label, elements)
        location === nothing && error(
            "Unknown label $label for $(set_names[set_number]) in $(variable.name)",
        )
        index += (location - 1) * stride
        stride *= length(elements)
    end
    index <= variable.component_count || error("Calculated component is outside $(variable.name)")
    return index
end

function closure_side_global_columns(
    variables,
    set_names,
    set_elements,
    side,
)
    variable_positions = Dict(variable.name => variable for variable in variables)
    variable = get(variable_positions, lowercase(String(side.variable)), nothing)
    variable === nothing && error("Closure variable $(side.variable) is not present in the EQ4 system")
    selectors = String.(side.selectors)
    length(selectors) == length(variable.set_numbers) || error(
        "Closure selector for $(variable.name) expects $(length(variable.set_numbers)) arguments, " *
        "received $(length(selectors))",
    )
    isempty(selectors) && return collect(
        variable.global_offset:(variable.global_offset + variable.component_count - 1),
    )

    set_positions = Dict(lowercase(name) => index for (index, name) in enumerate(set_names))
    selected_elements = Vector{Vector{String}}(undef, length(selectors))
    for (dimension, (raw_selector, set_number)) in enumerate(zip(selectors, variable.set_numbers))
        token = strip(raw_selector)
        quoted = length(token) >= 2 && first(token) in ('\'', '"') && last(token) == first(token)
        normalized = quoted ? token[2:(end - 1)] : token
        target_elements = set_elements[set_number]
        subset_number = quoted ? nothing : get(set_positions, lowercase(normalized), nothing)
        candidates = if subset_number === nothing
            [normalized]
        else
            set_elements[subset_number]
        end
        target_positions = Dict(lowercase(label) => label for label in target_elements)
        resolved = String[]
        for candidate in candidates
            target = get(target_positions, lowercase(candidate), nothing)
            target === nothing && error(
                "Closure selector $raw_selector is not contained in $(set_names[set_number]) " *
                "for $(variable.name)",
            )
            push!(resolved, target)
        end
        selected_elements[dimension] = resolved
    end

    columns = Int[]
    for labels in Iterators.product(selected_elements...)
        component = component_linear_index(set_names, set_elements, variable, collect(labels))
        push!(columns, variable.global_offset + component - 1)
    end
    return columns
end

function resolve_component_closure(
    variables,
    set_names,
    set_elements,
    exogenous_names,
    swaps,
)
    ncolumns = sum(variable.component_count for variable in variables)
    exogenous = falses(ncolumns)
    for variable in variables
        variable.name in exogenous_names || continue
        exogenous[variable.global_offset:(variable.global_offset + variable.component_count - 1)] .= true
    end

    expanded_swaps = NamedTuple[]
    for swap in swaps
        left_columns = closure_side_global_columns(
            variables,
            set_names,
            set_elements,
            swap.left,
        )
        right_columns = closure_side_global_columns(
            variables,
            set_names,
            set_elements,
            swap.right,
        )
        length(left_columns) == length(right_columns) || error(
            "Closure swap $(swap.left.variable)=$(swap.right.variable) has unequal component counts",
        )
        all(exogenous[left_columns]) || error(
            "The left side of a closure swap must be exogenous before the swap",
        )
        all(.!exogenous[right_columns]) || error(
            "The right side of a closure swap must be endogenous before the swap",
        )
        exogenous[left_columns] .= false
        exogenous[right_columns] .= true
        append!(expanded_swaps, (
            left_global_column=left,
            right_global_column=right,
        ) for (left, right) in zip(left_columns, right_columns))
    end
    return exogenous, expanded_swaps
end

function required_shock_global_columns(
    variables,
    set_names,
    set_elements,
    exogenous_names,
    shocks,
    exogenous_components=nothing,
)
    variable_positions = Dict(variable.name => variable for variable in variables)
    required = Set{Int}()
    for shock in shocks
        variable = get(variable_positions, lowercase(String(shock.variable)), nothing)
        variable === nothing && error("Variable $(shock.variable) is not present in the condensed EQ4 system")
        component = component_linear_index(
            set_names,
            set_elements,
            variable,
            shock.labels,
        )
        global_column = variable.global_offset + component - 1
        if exogenous_components === nothing
            variable.name in exogenous_names || error(
                "Cannot shock endogenous variable $(variable.name) under this closure",
            )
        else
            exogenous_components[global_column] || error(
                "Cannot shock endogenous component of $(variable.name) under this closure",
            )
        end
        push!(required, global_column)
    end
    return required
end

function load_condensed_system(
    eq4_path::AbstractString;
    exogenous_names=BASIC_GTAP_CLOSURE,
    closure_swaps=NamedTuple[],
    required_exogenous_shocks=nothing,
    compact_matrix=false,
)
    records = read_compact_eq4(eq4_path)
    variables = eq4_variables(records)
    set_names, set_elements = eq4_set_elements(records)
    exogenous = Set(lowercase.(String.(collect(exogenous_names))))
    exogenous_components, _ = resolve_component_closure(
        variables,
        set_names,
        set_elements,
        exogenous,
        closure_swaps,
    )
    required_exogenous_columns = required_exogenous_shocks === nothing ? nothing :
        required_shock_global_columns(
            variables,
            set_names,
            set_elements,
            exogenous,
            required_exogenous_shocks,
            exogenous_components,
        )
    nrows = Int(only(records["NROW"]))
    values = records["NONZ"]::Vector{Float32}
    rows = records["RPOS"]::Vector{Int32}
    source_colptr = records["CPTR"]::Vector{Int32}
    ncolumns = sum(variable.component_count for variable in variables)
    length(source_colptr) == ncolumns || error("EQ4 column-pointer count does not match variable components")
    source_colptr[1] == 1 || error("EQ4 sparse columns must use one-based pointers")
    push!(source_colptr, Int32(length(values) + 1))

    MappingType = compact_matrix ? Int32 : Int
    global_to_endogenous = zeros(MappingType, ncolumns)
    global_to_exogenous = zeros(MappingType, ncolumns)
    endogenous_variables = CondensedVariable[]
    selected_global_columns = Int[]
    selected_exogenous_columns = Int[]
    endogenous_column = 1
    exogenous_column = 1
    for variable in variables
        variable_columns = variable.global_offset:(variable.global_offset + variable.component_count - 1)
        if any(global_column -> !exogenous_components[global_column], variable_columns)
            push!(endogenous_variables, variable)
        end
        for global_column in variable_columns
            if !exogenous_components[global_column]
                global_to_endogenous[global_column] = MappingType(endogenous_column)
                push!(selected_global_columns, global_column)
                endogenous_column += 1
            else
                if required_exogenous_columns !== nothing &&
                    !(global_column in required_exogenous_columns)
                    continue
                end
                global_to_exogenous[global_column] = MappingType(exogenous_column)
                push!(selected_exogenous_columns, global_column)
                exogenous_column += 1
            end
        end
    end
    length(selected_global_columns) == nrows || error(
        "Closure has $(length(selected_global_columns)) endogenous components for $nrows equations",
    )
    required_exogenous_columns === nothing ||
        length(selected_exogenous_columns) == length(required_exogenous_columns) || error(
            "Not all required shocked exogenous columns were selected",
        )

    function select_columns(selected_columns; compact=false)
        selected_nnz = sum(source_colptr[column + 1] - source_colptr[column] for column in selected_columns)
        IndexType = compact ? Int32 : Int
        ValueType = compact ? Float32 : Float64
        colptr = Vector{IndexType}(undef, length(selected_columns) + 1)
        rowval = Vector{IndexType}(undef, selected_nnz)
        nzval = Vector{ValueType}(undef, selected_nnz)
        destination = 1
        colptr[1] = 1
        for (output_column, source_column) in enumerate(selected_columns)
            source_range = Int(source_colptr[source_column]):(Int(source_colptr[source_column + 1]) - 1)
            count = length(source_range)
            if count > 0
                if compact
                    copyto!(rowval, destination, rows, first(source_range), count)
                    copyto!(nzval, destination, values, first(source_range), count)
                else
                    @inbounds for offset in 0:(count - 1)
                        rowval[destination + offset] = Int(rows[first(source_range) + offset])
                        nzval[destination + offset] = Float64(values[first(source_range) + offset])
                    end
                end
            end
            destination += count
            colptr[output_column + 1] = IndexType(destination)
        end
        return SparseMatrixCSC(nrows, length(selected_columns), colptr, rowval, nzval)
    end
    matrix = select_columns(selected_global_columns; compact=compact_matrix)
    exogenous_matrix = select_columns(selected_exogenous_columns; compact=true)
    empty!(records)
    return CondensedEquationSystem(
        matrix,
        exogenous_matrix,
        variables,
        endogenous_variables,
        global_to_endogenous,
        global_to_exogenous,
        set_names,
        set_elements,
        exogenous,
        abspath(eq4_path),
    )
end

function mapped_global_columns(mapping)
    count = maximum(mapping; init=0)
    columns = zeros(Int, count)
    for (global_column, output_column) in pairs(mapping)
        output_column == 0 && continue
        1 <= output_column <= count || error("Invalid condensed column mapping")
        columns[output_column] == 0 || error("Duplicate condensed column mapping")
        columns[output_column] = global_column
    end
    all(>(0), columns) || error("Condensed column mapping is not contiguous")
    return columns
end

function CondensedRefreshTemplate(
    system::CondensedEquationSystem;
    required_exogenous_shocks=nothing,
)
    exogenous_global_columns = if required_exogenous_shocks === nothing
        mapped_global_columns(system.global_to_exogenous)
    else
        sort!(collect(required_shock_global_columns(
            system.variables,
            system.set_names,
            system.set_elements,
            system.exogenous_names,
            required_exogenous_shocks,
            iszero.(system.global_to_endogenous),
        )))
    end
    global_to_exogenous = zeros(
        eltype(system.global_to_endogenous),
        length(system.global_to_exogenous),
    )
    for (output_column, global_column) in enumerate(exogenous_global_columns)
        global_to_exogenous[global_column] = output_column
    end
    return CondensedRefreshTemplate(
        system,
        mapped_global_columns(system.global_to_endogenous),
        exogenous_global_columns,
        global_to_exogenous,
    )
end

function read_compact_eq4_layout(path::AbstractString)
    source_colptr = nothing
    nrows = nothing
    source_nonzeros = nothing
    row_positions = nothing
    open(path, "r") do io
        while !eof(io)
            header_payload = read_fortran_payload(io)
            header = strip(String(copy(@view header_payload[1:4])))
            isempty(header) && error("Unexpected continuation record outside a HAR header")
            metadata_payload = read_fortran_payload(io)
            datatype, storage, dimensions = compact_metadata(metadata_payload)
            storage == "FULL" || error("Unsupported EQ4 storage type $storage at $header")
            if header == "CPTR"
                datatype == "2I" || error("EQ4 CPTR must contain Int32 values")
                source_colptr = compact_numeric_record(io, datatype, dimensions, true)
            elseif header == "NROW"
                datatype == "2I" || error("EQ4 NROW must contain Int32 values")
                values = compact_numeric_record(io, datatype, dimensions, true)
                nrows = Int(only(values))
            else
                header == "NONZ" && (source_nonzeros = prod(Int.(dimensions)))
                header == "RPOS" && (row_positions = prod(Int.(dimensions)))
                if datatype == "1C"
                    compact_string_record(io, dimensions, false)
                elseif datatype in ("2I", "2R")
                    compact_numeric_record(io, datatype, dimensions, false)
                else
                    error("Unsupported EQ4 datatype $datatype at $header")
                end
            end
        end
    end
    source_colptr === nothing && error("EQ4 CPTR is missing")
    nrows === nothing && error("EQ4 NROW is missing")
    source_nonzeros === nothing && error("EQ4 NONZ is missing")
    row_positions == source_nonzeros || error("EQ4 NONZ and RPOS lengths differ")
    return source_colptr, nrows, source_nonzeros
end

function selected_column_layout(
    source_colptr,
    source_nonzeros,
    selected_columns,
    output::UInt8,
    ::Type{IndexType},
) where {IndexType<:Integer}
    source_columns = length(source_colptr)
    colptr = Vector{IndexType}(undef, length(selected_columns) + 1)
    colptr[1] = one(IndexType)
    selections = CompactValueSelection[]
    destination = 1
    for (output_column, source_column) in enumerate(selected_columns)
        1 <= source_column <= source_columns || error(
            "Selected EQ4 column $source_column is outside the source system",
        )
        source_first = Int(source_colptr[source_column])
        source_after = source_column == source_columns ?
            source_nonzeros + 1 : Int(source_colptr[source_column + 1])
        1 <= source_first <= source_after <= source_nonzeros + 1 || error(
            "Invalid EQ4 source column pointers",
        )
        count = source_after - source_first
        if count > 0
            source_last = source_after - 1
            if !isempty(selections)
                previous = selections[end]
                previous.output == output &&
                    previous.source_last + 1 == source_first &&
                    previous.destination_first +
                        (previous.source_last - previous.source_first + 1) == destination ?
                    (selections[end] = CompactValueSelection(
                        previous.source_first,
                        source_last,
                        previous.destination_first,
                        output,
                    )) : push!(
                        selections,
                        CompactValueSelection(source_first, source_last, destination, output),
                    )
            else
                push!(
                    selections,
                    CompactValueSelection(source_first, source_last, destination, output),
                )
            end
            destination += count
        end
        colptr[output_column + 1] = IndexType(destination)
    end
    return colptr, selections, destination - 1
end

function read_selected_compact_numeric_record!(
    io,
    datatype,
    dimensions,
    selections,
    primary,
    secondary,
)
    datatype in ("2I", "2R") || error("Selected EQ4 record must be numeric")
    count = prod(Int.(dimensions))
    SourceType = datatype == "2I" ? Int32 : Float32
    buffer = SourceType[]
    selection_index = 1
    found = 0
    while found < count
        byte_count = Int(read(io, Int32))
        byte_count >= 32 || error("Invalid $datatype data record")
        payload_start = position(io)
        entries = div(byte_count - 32, 4)
        record_first = found + 1
        record_last = min(count, found + entries)
        while selection_index <= length(selections) &&
            selections[selection_index].source_first <= record_last
            selection = selections[selection_index]
            selection.source_last >= record_first || error(
                "Selected EQ4 source ranges overlap or are out of order",
            )
            intersection_first = max(selection.source_first, record_first)
            intersection_last = min(selection.source_last, record_last)
            selected_count = intersection_last - intersection_first + 1
            resize!(buffer, selected_count)
            seek(
                io,
                payload_start + 32 + 4 * (intersection_first - record_first),
            )
            read!(io, buffer)
            destination_first = selection.destination_first +
                (intersection_first - selection.source_first)
            destination = selection.output == 0x01 ? primary : secondary
            @inbounds for offset in 0:(selected_count - 1)
                destination[destination_first + offset] = buffer[offset + 1]
            end
            selection.source_last <= record_last ? (selection_index += 1) : break
        end
        seek(io, payload_start + byte_count)
        trailer = Int(read(io, Int32))
        trailer == byte_count || error("HAR record length check failed")
        found += entries
    end
    selection_index > length(selections) || error(
        "Selected EQ4 values extend beyond the source record",
    )
    return nothing
end

function read_selected_eq4_arrays(
    path,
    selections,
    matrix_nonzeros,
    exogenous_nonzeros,
    matrix_index_type,
    exogenous_index_type,
)
    matrix_rows = Vector{matrix_index_type}(undef, matrix_nonzeros)
    matrix_values = Vector{Float64}(undef, matrix_nonzeros)
    exogenous_rows = Vector{exogenous_index_type}(undef, exogenous_nonzeros)
    exogenous_values = Vector{Float32}(undef, exogenous_nonzeros)
    found_values = false
    found_rows = false
    open(path, "r") do io
        while !eof(io)
            header_payload = read_fortran_payload(io)
            header = strip(String(copy(@view header_payload[1:4])))
            isempty(header) && error("Unexpected continuation record outside a HAR header")
            metadata_payload = read_fortran_payload(io)
            datatype, storage, dimensions = compact_metadata(metadata_payload)
            storage == "FULL" || error("Unsupported EQ4 storage type $storage at $header")
            if header == "NONZ"
                datatype == "2R" || error("EQ4 NONZ must contain Float32 values")
                read_selected_compact_numeric_record!(
                    io,
                    datatype,
                    dimensions,
                    selections,
                    matrix_values,
                    exogenous_values,
                )
                found_values = true
            elseif header == "RPOS"
                datatype == "2I" || error("EQ4 RPOS must contain Int32 values")
                read_selected_compact_numeric_record!(
                    io,
                    datatype,
                    dimensions,
                    selections,
                    matrix_rows,
                    exogenous_rows,
                )
                found_rows = true
            elseif datatype == "1C"
                compact_string_record(io, dimensions, false)
            elseif datatype in ("2I", "2R")
                compact_numeric_record(io, datatype, dimensions, false)
            else
                error("Unsupported EQ4 datatype $datatype at $header")
            end
        end
    end
    found_values || error("EQ4 NONZ is missing")
    found_rows || error("EQ4 RPOS is missing")
    return matrix_rows, matrix_values, exogenous_rows, exogenous_values
end

function load_condensed_system_selected(
    eq4_path::AbstractString,
    template::CondensedRefreshTemplate,
)
    source_colptr, nrows, source_nonzeros = read_compact_eq4_layout(eq4_path)
    system = template.system
    nrows == size(system.matrix, 1) || error("EQ4 row count changed during refresh")
    length(source_colptr) == length(system.global_to_endogenous) || error(
        "EQ4 global column count changed during refresh",
    )
    MatrixIndex = eltype(system.matrix.colptr)
    ExogenousIndex = eltype(system.exogenous_matrix.colptr)
    matrix_colptr, matrix_selections, matrix_nonzeros = selected_column_layout(
        source_colptr,
        source_nonzeros,
        template.endogenous_global_columns,
        0x01,
        MatrixIndex,
    )
    exogenous_colptr, exogenous_selections, exogenous_nonzeros = selected_column_layout(
        source_colptr,
        source_nonzeros,
        template.exogenous_global_columns,
        0x02,
        ExogenousIndex,
    )
    selections = sort!(
        vcat(matrix_selections, exogenous_selections);
        by=selection -> selection.source_first,
    )
    for index in 2:length(selections)
        selections[index - 1].source_last < selections[index].source_first || error(
            "Selected EQ4 source ranges overlap",
        )
    end
    matrix_rows, matrix_values, exogenous_rows, exogenous_values =
        read_selected_eq4_arrays(
            eq4_path,
            selections,
            matrix_nonzeros,
            exogenous_nonzeros,
            MatrixIndex,
            ExogenousIndex,
        )
    matrix = SparseMatrixCSC(
        nrows,
        length(template.endogenous_global_columns),
        matrix_colptr,
        matrix_rows,
        matrix_values,
    )
    exogenous_matrix = SparseMatrixCSC(
        nrows,
        length(template.exogenous_global_columns),
        exogenous_colptr,
        exogenous_rows,
        exogenous_values,
    )
    return CondensedEquationSystem(
        matrix,
        exogenous_matrix,
        system.variables,
        system.endogenous_variables,
        system.global_to_endogenous,
        template.global_to_exogenous,
        system.set_names,
        system.set_elements,
        system.exogenous_names,
        abspath(eq4_path),
    )
end

function save_condensed_artifact(
    system::CondensedEquationSystem,
    artifact_dir::AbstractString;
    closure_path="",
    artifact_id=string(uuid4()),
    storage_id="",
    derived_from_artifact_id="",
    write_complete_marker=true,
)
    mkpath(artifact_dir)
    complete_path = joinpath(artifact_dir, CONDENSED_ARTIFACT_COMPLETE)
    isfile(complete_path) && error(
        "Prepared artifact already exists at $artifact_dir; choose a new directory",
    )

    arrays = (
        matrix_colptr=(raw_integer_filename("matrix_colptr", eltype(system.matrix.colptr)), system.matrix.colptr),
        matrix_rowval=(raw_integer_filename("matrix_rowval", eltype(system.matrix.rowval)), system.matrix.rowval),
        matrix_nzval=(raw_float_filename("matrix_nzval", eltype(system.matrix.nzval)), system.matrix.nzval),
        exogenous_colptr=("exogenous_colptr.i32", system.exogenous_matrix.colptr),
        exogenous_rowval=("exogenous_rowval.i32", system.exogenous_matrix.rowval),
        exogenous_nzval=("exogenous_nzval.f32", system.exogenous_matrix.nzval),
        global_to_endogenous=(raw_integer_filename("global_to_endogenous", eltype(system.global_to_endogenous)), system.global_to_endogenous),
        global_to_exogenous=(raw_integer_filename("global_to_exogenous", eltype(system.global_to_exogenous)), system.global_to_exogenous),
    )
    array_metadata = Dict{Symbol,NamedTuple}()
    for (name, (filename, values)) in pairs(arrays)
        bytes = write_raw_vector(joinpath(artifact_dir, filename), values)
        array_metadata[name] = (
            filename=filename,
            eltype=string(eltype(values)),
            count=length(values),
            bytes=bytes,
        )
    end

    source_stat = isfile(system.source_path) ? stat(system.source_path) : nothing
    closure_absolute = isempty(closure_path) ? "" : abspath(closure_path)
    closure_stat = isfile(closure_absolute) ? stat(closure_absolute) : nothing
    metadata = (
        format_version=CONDENSED_ARTIFACT_VERSION,
        artifact_id=String(artifact_id),
        storage_id=isempty(storage_id) ? String(artifact_id) : String(storage_id),
        derived_from_artifact_id=String(derived_from_artifact_id),
        julia_version=string(VERSION),
        word_size=Sys.WORD_SIZE,
        byte_order=Base.ENDIAN_BOM == 0x04030201 ? "little" : "big",
        created_utc=string(Dates.now(Dates.UTC)),
        source_eq4=system.source_path,
        source_eq4_bytes=source_stat === nothing ? -1 : source_stat.size,
        source_eq4_mtime=source_stat === nothing ? -1.0 : source_stat.mtime,
        closure_path=closure_absolute,
        closure_bytes=closure_stat === nothing ? -1 : closure_stat.size,
        closure_mtime=closure_stat === nothing ? -1.0 : closure_stat.mtime,
        matrix_rows=size(system.matrix, 1),
        matrix_columns=size(system.matrix, 2),
        exogenous_rows=size(system.exogenous_matrix, 1),
        exogenous_columns=size(system.exogenous_matrix, 2),
        variables=variable_metadata.(system.variables),
        endogenous_variable_names=[variable.name for variable in system.endogenous_variables],
        set_names=copy(system.set_names),
        set_elements=copy.(system.set_elements),
        exogenous_names=sort!(collect(system.exogenous_names)),
        arrays=array_metadata,
    )
    serialize(joinpath(artifact_dir, CONDENSED_ARTIFACT_METADATA), metadata)
    if write_complete_marker
        open(complete_path, "w") do io
            println(io, metadata.artifact_id)
            metadata.storage_id == metadata.artifact_id || println(io, metadata.storage_id)
        end
    end
    return metadata
end

function condensed_artifact_metadata(artifact_dir::AbstractString; require_complete=true)
    complete_path = joinpath(artifact_dir, CONDENSED_ARTIFACT_COMPLETE)
    !require_complete || isfile(complete_path) || error("Prepared artifact is incomplete: $artifact_dir")
    metadata = deserialize(joinpath(artifact_dir, CONDENSED_ARTIFACT_METADATA))
    metadata.format_version == CONDENSED_ARTIFACT_VERSION || error(
        "Unsupported prepared artifact version $(metadata.format_version)",
    )
    metadata.word_size == Sys.WORD_SIZE || error(
        "Prepared artifact word size $(metadata.word_size) does not match $(Sys.WORD_SIZE)",
    )
    local_byte_order = Base.ENDIAN_BOM == 0x04030201 ? "little" : "big"
    metadata.byte_order == local_byte_order || error(
        "Prepared artifact byte order $(metadata.byte_order) does not match $local_byte_order",
    )
    return metadata
end

function load_condensed_artifact(artifact_dir::AbstractString; require_complete=true)
    metadata = condensed_artifact_metadata(artifact_dir; require_complete=require_complete)
    array(name, type) = begin
        descriptor = metadata.arrays[name]
        descriptor.eltype == string(type) || error(
            "Prepared array $name has type $(descriptor.eltype), expected $type",
        )
        mmap_raw_vector(joinpath(artifact_dir, descriptor.filename), type, descriptor.count)
    end
    matrix_index_type = prepared_integer_type(metadata.arrays[:matrix_colptr].eltype)
    metadata.arrays[:matrix_rowval].eltype == string(matrix_index_type) || error(
        "Prepared matrix pointer and row-index types do not match",
    )
    global_index_type = prepared_integer_type(metadata.arrays[:global_to_endogenous].eltype)
    metadata.arrays[:global_to_exogenous].eltype == string(global_index_type) || error(
        "Prepared global-index mapping types do not match",
    )
    matrix_value_type = prepared_float_type(metadata.arrays[:matrix_nzval].eltype)
    matrix = SparseMatrixCSC(
        Int(metadata.matrix_rows),
        Int(metadata.matrix_columns),
        array(:matrix_colptr, matrix_index_type),
        array(:matrix_rowval, matrix_index_type),
        array(:matrix_nzval, matrix_value_type),
    )
    exogenous_matrix = SparseMatrixCSC(
        Int(metadata.exogenous_rows),
        Int(metadata.exogenous_columns),
        array(:exogenous_colptr, Int32),
        array(:exogenous_rowval, Int32),
        array(:exogenous_nzval, Float32),
    )
    variables = variable_from_metadata.(metadata.variables)
    endogenous_names = Set(String.(metadata.endogenous_variable_names))
    endogenous_variables = [variable for variable in variables if variable.name in endogenous_names]
    system = CondensedEquationSystem(
        matrix,
        exogenous_matrix,
        variables,
        endogenous_variables,
        array(:global_to_endogenous, global_index_type),
        array(:global_to_exogenous, global_index_type),
        String.(metadata.set_names),
        [String.(elements) for elements in metadata.set_elements],
        Set(String.(metadata.exogenous_names)),
        String(metadata.source_eq4),
    )
    return system, metadata
end

function extracted_klu_factor_metadata(factor_dir::AbstractString; require_complete=true)
    complete_path = joinpath(factor_dir, "factor.complete")
    !require_complete || isfile(complete_path) || error(
        "Extracted KLU factor is incomplete: $factor_dir",
    )
    metadata = deserialize(joinpath(factor_dir, "metadata.jls"))
    metadata.format_version == EXTRACTED_KLU_FACTOR_VERSION || error(
        "Unsupported extracted KLU factor version $(metadata.format_version)",
    )
    return metadata
end

function load_extracted_klu_factor(
    factor_dir::AbstractString;
    matrix_artifact_id="",
    rows=nothing,
    matrix_nonzeros=nothing,
    require_complete=true,
)
    metadata = extracted_klu_factor_metadata(factor_dir; require_complete=require_complete)
    if !isempty(matrix_artifact_id)
        String(matrix_artifact_id) == metadata.matrix_artifact_id || error(
            "Extracted KLU factor does not match the matrix artifact",
        )
    end
    rows === nothing || Int(rows) == metadata.rows || error(
        "Extracted KLU factor row count does not match the matrix",
    )
    matrix_nonzeros === nothing || Int(matrix_nonzeros) == metadata.matrix_nonzeros || error(
        "Extracted KLU factor input nonzeros do not match the matrix",
    )

    function array(name, type)
        descriptor = metadata.arrays[name]
        descriptor.eltype == string(type) || error(
            "Extracted KLU array $name has type $(descriptor.eltype), expected $type",
        )
        return mmap_readonly_raw_vector(
            joinpath(factor_dir, descriptor.filename),
            type,
            descriptor.count,
        )
    end

    value_type_name = metadata.arrays[:Lx].eltype
    ValueType = if value_type_name == "Float64"
        Float64
    elseif value_type_name == "Float32"
        Float32
    else
        error("Unsupported extracted KLU value type $value_type_name")
    end
    all(metadata.arrays[name].eltype == value_type_name for name in (:Lx, :Ux, :Fx, :Rs)) || error(
        "Extracted KLU numeric arrays must use one storage precision",
    )
    index_type_name = metadata.arrays[:Lp].eltype
    IndexType = if index_type_name == "Int32"
        Int32
    elseif index_type_name == "Int64"
        Int64
    else
        error("Unsupported extracted KLU index type $index_type_name")
    end
    all(
        metadata.arrays[name].eltype == index_type_name for
        name in (:Lp, :Li, :Up, :Ui, :Fp, :Fi, :P, :Q, :R)
    ) || error("Extracted KLU index arrays must use one storage precision")

    factor = CondensedExtractedKLUFactor(
        array(:Lp, IndexType), array(:Li, IndexType), array(:Lx, ValueType),
        array(:Up, IndexType), array(:Ui, IndexType), array(:Ux, ValueType),
        array(:Fp, IndexType), array(:Fi, IndexType), array(:Fx, ValueType),
        array(:P, IndexType), array(:Q, IndexType), array(:Rs, ValueType),
        array(:R, IndexType), metadata,
    )
    factor.Lp[1] == 0 && factor.Lp[end] == metadata.lower_nonzeros || error(
        "Invalid extracted KLU L column pointers",
    )
    factor.Up[1] == 0 && factor.Up[end] == metadata.upper_nonzeros || error(
        "Invalid extracted KLU U column pointers",
    )
    factor.Fp[1] == 0 && factor.Fp[end] == metadata.off_diagonal_nonzeros || error(
        "Invalid extracted KLU F column pointers",
    )
    factor.R[1] == 0 && factor.R[end] == metadata.rows || error(
        "Invalid extracted KLU block boundaries",
    )
    return factor, metadata
end

function variable_by_name(system::CondensedEquationSystem, name::AbstractString)
    normalized = lowercase(name)
    index = findfirst(variable -> variable.name == normalized, system.variables)
    index === nothing && error("Variable $name is not present in the condensed EQ4 system")
    return system.variables[index]
end

function component_linear_index(system::CondensedEquationSystem, variable::CondensedVariable, labels)
    return component_linear_index(
        system.set_names,
        system.set_elements,
        variable,
        labels,
    )
end

function shock_rhs(system::CondensedEquationSystem, shocks)
    rhs = zeros(Float64, size(system.matrix, 1))
    applied = NamedTuple[]
    for shock in shocks
        variable = variable_by_name(system, shock.variable)
        component = component_linear_index(system, variable, shock.labels)
        global_column = variable.global_offset + component - 1
        exogenous_column = system.global_to_exogenous[global_column]
        exogenous_column > 0 || error(
            "Cannot shock endogenous or unavailable component of $(variable.name) under this closure",
        )
        source_range = nzrange(system.exogenous_matrix, exogenous_column)
        rows = rowvals(system.exogenous_matrix)
        values = nonzeros(system.exogenous_matrix)
        @inbounds for pointer in source_range
            rhs[rows[pointer]] -= values[pointer] * shock.value
        end
        push!(applied, (
            variable=variable.name,
            labels=join(shock.labels, '|'),
            value=Float64(shock.value),
            global_column=global_column,
            exogenous_column=exogenous_column,
            equation_nonzeros=length(source_range),
        ))
    end
    return rhs, applied
end

function select_pardiso_storage(
    system::CondensedEquationSystem;
    requested="auto",
    factor_bytes_per_nonzero=480.0,
    in_core_ram_fraction=0.72,
    factor_precision=Float64,
    float32_factor_scale=0.75,
)
    normalized = lowercase(String(requested))
    normalized in ("auto", "0", "1", "2") || error("OOC mode must be auto, 0, 1, or 2")
    total_memory = Int(Sys.total_memory())
    matrix_bytes = Base.summarysize(system.matrix) + Base.summarysize(system.exogenous_matrix)
    factor_precision in (Float32, Float64) || error("Factor precision must be Float32 or Float64")
    precision_scale = factor_precision === Float32 ? float32_factor_scale : 1.0
    estimated_factor_bytes = ceil(Int, factor_bytes_per_nonzero * precision_scale * nnz(system.matrix))
    estimated_peak_bytes = matrix_bytes + estimated_factor_bytes
    limit_bytes = floor(Int, in_core_ram_fraction * total_memory)
    selected = normalized == "auto" ? (estimated_peak_bytes > limit_bytes ? 2 : 0) : parse(Int, normalized)
    reason = if normalized != "auto"
        "explicit override"
    elseif selected == 2
        "estimated matrix-plus-factor peak exceeds $(round(100 * in_core_ram_fraction; digits=1))% of physical RAM"
    else
        "estimated matrix-plus-factor peak fits the in-core RAM budget"
    end
    return (
        mode=selected,
        reason=reason,
        matrix_bytes=matrix_bytes,
        estimated_factor_bytes=estimated_factor_bytes,
        estimated_peak_bytes=estimated_peak_bytes,
        in_core_limit_bytes=limit_bytes,
        total_memory_bytes=total_memory,
        factor_bytes_per_nonzero=factor_bytes_per_nonzero,
        factor_precision=string(factor_precision),
    )
end

function pardiso_checkpoint_call(
    symbol::Symbol,
    solver,
    checkpoint_dir::AbstractString,
)
    mkpath(checkpoint_dir)
    pardiso = ensure_pardiso_loaded()
    library = Libdl.dlopen(pardiso.libmkl_rt)
    try
        function_pointer = Libdl.dlsym(library, symbol)
        error_code = Ref{Int32}(0)
        # (collector) Reading or writing a factor takes seconds; the call is marked as safe for Julia's garbage
        # collector, so that the other threads of the process are not held up by it (see the wrapper,
        # mkl_pardiso.jl, for what the marking is and how its two functions are called).
        handle, folder = solver.pt, Base.cconvert(Cstring, abspath(checkpoint_dir))
        GC.@preserve handle folder error_code begin
            p_handle = pointer(handle)
            p_folder = Base.unsafe_convert(Cstring, folder)
            p_error = Base.unsafe_convert(Ptr{Int32}, error_code)
            state = ccall(:jl_gc_safe_enter, Int8, ())
            ccall(function_pointer, Cvoid, (Ptr{Int64}, Cstring, Ptr{Int32}), p_handle, p_folder, p_error)
            ccall(:jl_gc_safe_leave, Cvoid, (Int8,), state)
        end
        error_code[] == 0 || error(
            "$symbol failed with Intel oneMKL error $(error_code[])",
        )
    finally
        Libdl.dlclose(library)
    end
    return nothing
end

function store_factor_checkpoint(
    factor::CondensedPardisoFactor,
    checkpoint_dir::AbstractString;
    artifact_id="",
)
    factor.reduction === nothing || error("Store the reduced core separately from the full system")
    pardiso = ensure_pardiso_loaded()
    complete_path = joinpath(checkpoint_dir, "checkpoint.complete")
    isfile(complete_path) && error(
        "PARDISO checkpoint already exists at $checkpoint_dir; choose a new directory",
    )
    isdir(checkpoint_dir) && !isempty(readdir(checkpoint_dir)) && error(
        "PARDISO checkpoint directory is nonempty but incomplete: $checkpoint_dir",
    )
    mkpath(checkpoint_dir)
    store_seconds = @elapsed pardiso_checkpoint_call(
        :pardiso_handle_store_64,
        factor.solver,
        checkpoint_dir,
    )
    handle_path = joinpath(checkpoint_dir, "handle.pds")
    isfile(handle_path) || error("Intel oneMKL did not create $handle_path")
    metadata = (
        format_version=1,
        artifact_id=String(artifact_id),
        rows=size(factor.system.matrix, 1),
        columns=size(factor.system.matrix, 2),
        matrix_nonzeros=nnz(factor.system.matrix),
        factor_nonzeros=factor.factor_nnz,
        factor_eltype=string(eltype(factor.pardiso_matrix)),
        threads=factor.threads,
        ooc_mode=factor.ooc_mode,
        analysis_seconds=factor.analysis_seconds,
        factor_seconds=factor.factor_seconds,
        analysis_peak_memory_kb=factor.analysis_peak_memory_kb,
        factor_memory_kb=factor.factor_memory_kb,
        ooc_minimum_memory_kb=factor.ooc_minimum_memory_kb,
        mtype=Int(factor.solver.mtype),
        iparm=copy(factor.solver.iparm),
        handle_bytes=filesize(handle_path),
        store_seconds=store_seconds,
        mkl_library=String(pardiso.libmkl_rt),
        julia_version=string(VERSION),
        created_utc=string(Dates.now(Dates.UTC)),
    )
    serialize(joinpath(checkpoint_dir, "checkpoint_metadata.jls"), metadata)
    open(complete_path, "w") do io
        println(io, isempty(metadata.artifact_id) ? "unbound" : metadata.artifact_id)
    end
    return metadata
end

function factor_checkpoint_metadata(checkpoint_dir::AbstractString)
    isfile(joinpath(checkpoint_dir, "checkpoint.complete")) || error(
        "PARDISO checkpoint is incomplete: $checkpoint_dir",
    )
    metadata = deserialize(joinpath(checkpoint_dir, "checkpoint_metadata.jls"))
    metadata.format_version == 1 || error(
        "Unsupported PARDISO checkpoint version $(metadata.format_version)",
    )
    return metadata
end

function restore_factor_checkpoint(
    system::CondensedEquationSystem,
    checkpoint_dir::AbstractString;
    artifact_id="",
    threads=nothing,
    ooc_max_core_mb=min(20480, floor(Int, Sys.total_memory() / 2^20 * 0.64)),
    reduced_dir=get(ENV, "GTAP_REDUCED_FACTOR", ""),
)
    pardiso = ensure_pardiso_loaded()
    metadata = factor_checkpoint_metadata(checkpoint_dir)
    size(system.matrix) == (metadata.rows, metadata.columns) || error(
        "Checkpoint dimensions do not match the prepared matrix",
    )
    nnz(system.matrix) == metadata.matrix_nonzeros || error(
        "Checkpoint nonzero count does not match the prepared matrix",
    )
    if !isempty(artifact_id) && !isempty(metadata.artifact_id)
        String(artifact_id) == metadata.artifact_id || error(
            "Checkpoint artifact ID does not match the prepared matrix",
        )
    end
    if !isempty(reduced_dir)
        return reduced_checkpoint(system, metadata, artifact_id, threads, reduced_dir)
    end
    FactorType = if metadata.factor_eltype == "Float64"
        Float64
    elseif metadata.factor_eltype == "Float32"
        Float32
    else
        error("Unsupported PARDISO checkpoint factor type $(metadata.factor_eltype)")
    end
    metadata.ooc_mode in (0, 1, 2) || error("Invalid checkpoint OOC mode")
    if metadata.ooc_mode > 0
        ENV["MKL_PARDISO_OOC_PATH"] = abspath(checkpoint_dir)
        ENV["MKL_PARDISO_OOC_MAX_CORE_SIZE"] = string(ooc_max_core_mb)
        ENV["MKL_PARDISO_OOC_MAX_SWAP_SIZE"] = "0"
        ENV["MKL_PARDISO_OOC_KEEP_FILE"] = "0"
    end

    solver = pardiso.MKLPardisoSolver()
    selected_threads = threads === nothing ? Int(metadata.threads) : Int(threads)
    pardiso.set_nprocs!(solver, selected_threads)
    pardiso.set_matrixtype!(solver, Int(metadata.mtype))
    pardiso.pardisoinit(solver)
    solver.iparm .= metadata.iparm
    pardiso.set_iparm!(solver, 8, 2)
    # (by rows) A factor made of the matrix handed over by rows carries iparm(12) = 0: PARDISO is then given the
    # arrays of the transpose, which it reads as the rows of the matrix (see factorize_condensed).
    source_matrix = pardiso.get_matrix(
        solver,
        Int(metadata.iparm[12]) == 0 ? sparse(transpose(system.matrix)) : system.matrix,
        :N,
    )
    # (index type) The matrix handed to PARDISO keeps its indices in the integer type of the library.  The wrapper
    # converts any other index type on every call: for GTAP 12b that copied 52 million row indices (0.4 GB) at each
    # application of the factor, a tenth of a second and as much garbage every time.
    IndexType = pardiso.MklInt
    matrix = convert(SparseMatrixCSC{FactorType,IndexType}, source_matrix)
    restore_seconds = @elapsed pardiso_checkpoint_call(
        :pardiso_handle_restore_64,
        solver,
        checkpoint_dir,
    )
    factor = CondensedPardisoFactor(
        system,
        solver,
        matrix,
        0.0,
        0.0,
        Int(metadata.factor_nonzeros),
        selected_threads,
        Int(metadata.ooc_mode),
        Int(metadata.analysis_peak_memory_kb),
        Int(metadata.factor_memory_kb),
        Int(metadata.ooc_minimum_memory_kb),
        nothing,
    )
    return factor, restore_seconds, metadata
end

function factorize_condensed(
    system::CondensedEquationSystem;
    threads=min(4, Sys.CPU_THREADS),
    ordering=3,
    pivot_perturbation_exp=8,
    ooc_mode=0,
    ooc_path="",
    ooc_max_core_mb=12000,
    factor_precision=Float64,
    progress_callback=(stage, seconds, note) -> nothing,
    by_rows=false,
)
    # (by rows) The solver keeps the matrix by columns and PARDISO reads rows.  Handed the column arrays as they
    # are, PARDISO factorizes the transpose and every application is its transposed solve (iparm(12) = 2), which
    # runs on one core whatever the threads.  With by_rows the arrays of the transpose are handed over, PARDISO
    # factorizes the matrix itself and applies the factor with its parallel solve (iparm(12) = 0).  The form is
    # stored with the factor (iparm of the checkpoint) and read back by restore_factor_checkpoint.
    pardiso = ensure_pardiso_loaded()
    threads >= 1 || error("PARDISO thread count must be positive")
    ooc_mode in (0, 1, 2) || error("PARDISO OOC mode must be 0, 1, or 2")
    factor_precision in (Float32, Float64) || error("Factor precision must be Float32 or Float64")
    if ooc_mode > 0
        isempty(ooc_path) && error("PARDISO OOC mode requires a writable OOC path")
        mkpath(ooc_path)
        ENV["MKL_PARDISO_OOC_PATH"] = abspath(ooc_path)
        ENV["MKL_PARDISO_OOC_MAX_CORE_SIZE"] = string(ooc_max_core_mb)
        ENV["MKL_PARDISO_OOC_MAX_SWAP_SIZE"] = "0"
        ENV["MKL_PARDISO_OOC_KEEP_FILE"] = "0"
    end
    solver = pardiso.MKLPardisoSolver()
    pardiso.set_nprocs!(solver, threads)
    pardiso.set_matrixtype!(solver, pardiso.REAL_NONSYM)
    pardiso.pardisoinit(solver)
    pardiso.fix_iparm!(solver, :N)
    by_rows && pardiso.set_iparm!(solver, 12, 0)
    pardiso.set_iparm!(solver, 2, ordering)
    pardiso.set_iparm!(solver, 10, pivot_perturbation_exp)
    pardiso.set_iparm!(solver, 60, ooc_mode)
    factor_precision === Float32 && pardiso.set_iparm!(solver, 28, 1)
    source_matrix = pardiso.get_matrix(solver, by_rows ? sparse(transpose(system.matrix)) : system.matrix, :N)
    IndexType = pardiso.MklInt          # (index type) see restore_factor_checkpoint
    matrix = convert(SparseMatrixCSC{factor_precision,IndexType}, source_matrix)
    scratch = zeros(factor_precision, size(matrix, 1))
    pardiso.set_phase!(solver, pardiso.ANALYSIS)
    analysis_seconds = @elapsed pardiso.pardiso(solver, matrix, scratch)
    analysis_peak_memory_kb = Int(pardiso.get_iparm(solver, 15))
    factor_memory_kb = Int(pardiso.get_iparm(solver, 16)) + Int(pardiso.get_iparm(solver, 17))
    ooc_minimum_memory_kb = Int(pardiso.get_iparm(solver, 63))
    progress_callback(
        "pardiso_analysis",
        analysis_seconds,
        "threads=$threads precision=$factor_precision ooc_mode=$ooc_mode analysis_peak_kb=$analysis_peak_memory_kb factor_memory_kb=$factor_memory_kb ooc_minimum_kb=$ooc_minimum_memory_kb",
    )
    pardiso.set_phase!(solver, pardiso.NUM_FACT)
    factor_seconds = @elapsed pardiso.pardiso(solver, matrix, scratch)
    factor_nnz = Int(pardiso.get_iparm(solver, 18))
    progress_callback(
        "pardiso_numeric_factor",
        factor_seconds,
        "factor_nnz=$factor_nnz ooc_mode=$ooc_mode",
    )
    return CondensedPardisoFactor(
        system,
        solver,
        matrix,
        analysis_seconds,
        factor_seconds,
        factor_nnz,
        threads,
        ooc_mode,
        analysis_peak_memory_kb,
        factor_memory_kb,
        ooc_minimum_memory_kb,
        nothing,
    )
end

include("gtap_reduced_factor.jl")

function solve_condensed(
    factor::CondensedPardisoFactor,
    rhs;
    refinement_steps=2,
    residual_tolerance=1.0e-8,
    max_mixed_precision_corrections=8,
    verify_residual=true,
)
    pardiso = ensure_pardiso_loaded()
    length(rhs) == size(factor.system.matrix, 1) || error("Right-hand side dimension mismatch")
    Tv = eltype(factor.pardiso_matrix)
    rhs_norm = max(norm(rhs), eps(Float64))
    pardiso.set_phase!(factor.solver, pardiso.SOLVE_ITERATIVE_REFINE)

    if Tv === Float64
        solution = similar(rhs, Float64)
        pardiso.set_iparm!(factor.solver, 8, refinement_steps)
        solve_seconds = @elapsed pardiso.pardiso(factor.solver, solution, factor.pardiso_matrix, rhs)
        relative_residual = if verify_residual
            norm(factor.system.matrix * solution - rhs) / rhs_norm
        else
            all(isfinite, solution) || error("PARDISO returned a non-finite solution")
            NaN
        end
        return solution, solve_seconds, relative_residual, 0
    end

    verify_residual || error(
        "Mixed-precision PARDISO requires full residual verification for iterative correction",
    )

    pardiso.set_iparm!(factor.solver, 8, 0)
    solution = zeros(Float64, length(rhs))
    best_solution = similar(solution)
    residual = Float64.(rhs)
    relative_residual = norm(residual) / rhs_norm
    best_relative_residual = Inf
    solve_seconds = 0.0
    corrections = 0
    previous_residual = Inf

    for iteration in 0:max_mixed_precision_corrections
        if factor.reduction === nothing
            factor_rhs = Float32.(residual)
            factor_solution = similar(factor_rhs)
            solve_seconds += @elapsed pardiso.pardiso(
                factor.solver, factor_solution, factor.pardiso_matrix, factor_rhs)
        else
            factor_solution = similar(residual)
            solve_seconds += @elapsed apply_reduced!(factor_solution, factor, residual)
        end
        solution .+= Float64.(factor_solution)
        residual .= rhs .- factor.system.matrix * solution
        relative_residual = norm(residual) / rhs_norm
        if relative_residual < best_relative_residual
            best_relative_residual = relative_residual
            copyto!(best_solution, solution)
        end
        relative_residual <= residual_tolerance && break
        isfinite(relative_residual) || break
        relative_residual >= previous_residual && iteration > 0 && break
        previous_residual = relative_residual
        corrections += 1
    end
    solution = best_solution
    relative_residual = best_relative_residual
    return solution, solve_seconds, relative_residual, corrections
end

@inline klu_accumulate(current, coefficient, value, ::Val{:exact}) = current - coefficient * value
@inline klu_accumulate(current, coefficient, value, ::Val{:fma}) = muladd(-coefficient, value, current)

function extracted_klu_substitute(
    factor::CondensedExtractedKLUFactor,
    rhs,
    arithmetic::Union{Val{:exact},Val{:fma}}=Val(:exact),
)
    n = length(rhs)
    n == factor.metadata.rows || error("Extracted KLU right-hand side size mismatch")
    # Float32 factor storage is a bandwidth optimization, not a request for
    # low-precision accumulation. Runtime RHS vectors are Float64, so retain
    # Float64 work arithmetic while converting each compact coefficient on load.
    WorkType = promote_type(eltype(factor.Lx), eltype(rhs))
    work = Vector{WorkType}(undef, n)
    @inbounds for index in 1:n
        work[index] = WorkType(rhs[Int(factor.P[index]) + 1] / factor.Rs[index])
    end

    for block in (length(factor.R) - 1):-1:1
        first_index = Int(factor.R[block]) + 1
        last_index = Int(factor.R[block + 1])

        # The artifact builder validates block boundaries and a full residual
        # before writing factor.complete. Keep diagonal checks here, but avoid
        # repeating boundary branches for every numeric factor entry.
        @inbounds for column in first_index:last_index
            first_pointer = Int(factor.Lp[column]) + 1
            last_pointer = Int(factor.Lp[column + 1])
            Int(factor.Li[first_pointer]) + 1 == column || error(
                "Unexpected extracted KLU L diagonal layout",
            )
            work[column] /= factor.Lx[first_pointer]
            value = work[column]
            for pointer in (first_pointer + 1):last_pointer
                row = Int(factor.Li[pointer]) + 1
                work[row] = klu_accumulate(work[row], factor.Lx[pointer], value, arithmetic)
            end
        end

        @inbounds for column in last_index:-1:first_index
            first_pointer = Int(factor.Up[column]) + 1
            diagonal_pointer = Int(factor.Up[column + 1])
            Int(factor.Ui[diagonal_pointer]) + 1 == column || error(
                "Unexpected extracted KLU U diagonal layout",
            )
            work[column] /= factor.Ux[diagonal_pointer]
            value = work[column]
            for pointer in first_pointer:(diagonal_pointer - 1)
                row = Int(factor.Ui[pointer]) + 1
                work[row] = klu_accumulate(work[row], factor.Ux[pointer], value, arithmetic)
            end
        end

        @inbounds for column in first_index:last_index
            value = work[column]
            first_pointer = Int(factor.Fp[column]) + 1
            last_pointer = Int(factor.Fp[column + 1])
            for pointer in first_pointer:last_pointer
                row = Int(factor.Fi[pointer]) + 1
                work[row] = klu_accumulate(work[row], factor.Fx[pointer], value, arithmetic)
            end
        end
    end

    solution = similar(work)
    @inbounds for index in 1:n
        solution[Int(factor.Q[index]) + 1] = work[index]
    end
    return solution
end

function solve_extracted_klu_with_arithmetic(
    factor::CondensedExtractedKLUFactor,
    matrix,
    rhs;
    residual_tolerance=1.0e-8,
    refinement_target=1.0e-13,
    maximum_refinements=3,
    verify_residual=true,
    arithmetic=Val(:exact),
)
    size(matrix) == (factor.metadata.rows, factor.metadata.rows) || error(
        "Extracted KLU factor does not match the coefficient matrix",
    )
    rhs_norm = max(norm(rhs), eps(Float64))
    solution = nothing
    initial_solve_seconds = @elapsed begin
        factor_solution = extracted_klu_substitute(factor, rhs, arithmetic)
        solution = eltype(factor_solution) === Float64 ? factor_solution : Float64.(factor_solution)
    end
    if !verify_residual
        all(isfinite, solution) || error("Extracted KLU returned a non-finite solution")
        return solution, initial_solve_seconds, 0.0, 0.0, NaN, 0
    end
    residual = similar(rhs, Float64)
    residual_seconds = @elapsed begin
        mul!(residual, matrix, solution)
        residual .-= rhs
    end
    relative_residual = norm(residual) / rhs_norm
    refinement_seconds = 0.0
    refinement_steps = 0

    while relative_residual > refinement_target && refinement_steps < maximum_refinements
        refinement_steps += 1
        correction_rhs = -residual
        correction = nothing
        refinement_seconds += @elapsed begin
            factor_correction = extracted_klu_substitute(factor, correction_rhs, arithmetic)
            correction = eltype(factor_correction) === Float64 ? factor_correction : Float64.(factor_correction)
        end
        solution .+= correction
        residual_seconds += @elapsed begin
            mul!(residual, matrix, solution)
            residual .-= rhs
        end
        relative_residual = norm(residual) / rhs_norm
    end
    relative_residual <= residual_tolerance || error(
        "Extracted KLU residual $relative_residual exceeds tolerance $residual_tolerance",
    )
    return (
        solution,
        initial_solve_seconds,
        refinement_seconds,
        residual_seconds,
        relative_residual,
        refinement_steps,
    )
end

function solve_extracted_klu(
    factor::CondensedExtractedKLUFactor,
    matrix,
    rhs;
    residual_tolerance=1.0e-8,
    refinement_target=1.0e-13,
    maximum_refinements=3,
    verify_residual=true,
    substitution_mode=:exact,
)
    mode = Symbol(lowercase(String(substitution_mode)))
    if mode === :exact
        return solve_extracted_klu_with_arithmetic(
            factor,
            matrix,
            rhs;
            residual_tolerance=residual_tolerance,
            refinement_target=refinement_target,
            maximum_refinements=maximum_refinements,
            verify_residual=verify_residual,
            arithmetic=Val(:exact),
        )
    elseif mode === :fma
        return solve_extracted_klu_with_arithmetic(
            factor,
            matrix,
            rhs;
            residual_tolerance=residual_tolerance,
            refinement_target=refinement_target,
            maximum_refinements=maximum_refinements,
            verify_residual=verify_residual,
            arithmetic=Val(:fma),
        )
    end
    error("KLU substitution mode must be exact or fma")
end

function component_labels(system::CondensedEquationSystem, variable::CondensedVariable, component::Int)
    1 <= component <= variable.component_count || error("Component outside variable")
    remainder = component - 1
    labels = String[]
    for set_number in variable.set_numbers
        elements = system.set_elements[set_number]
        push!(labels, elements[mod(remainder, length(elements)) + 1])
        remainder = div(remainder, length(elements))
    end
    return labels
end

function endogenous_rows(system::CondensedEquationSystem, solution)
    length(solution) == size(system.matrix, 2) || error("Solution dimension mismatch")
    rows = NamedTuple[]
    for variable in system.endogenous_variables
        for component in 1:variable.component_count
            global_column = variable.global_offset + component - 1
            endogenous_column = system.global_to_endogenous[global_column]
            iszero(endogenous_column) && continue
            labels = component_labels(system, variable, component)
            padded = vcat(labels, fill("", max(0, 4 - length(labels))))
            push!(rows, (
                variable=variable.name,
                dim_count=length(labels),
                dim1=padded[1],
                dim2=padded[2],
                dim3=padded[3],
                dim4=padded[4],
                value=solution[endogenous_column],
            ))
        end
    end
    return rows
end

function cold_parse_args(args)
    parsed = Dict{String,String}()
    i = 1
    while i <= length(args)
        startswith(args[i], "--") || error("Expected an option, got $(args[i])")
        i == length(args) && error("Missing value for $(args[i])")
        parsed[args[i][3:end]] = args[i + 1]
        i += 2
    end
    return parsed
end

function cold_csv_field(value)
    text = value === nothing ? "" : string(value)
    if occursin(',', text) || occursin('"', text) || occursin('\n', text) || occursin('\r', text)
        return '"' * replace(text, '"' => "\"\"") * '"'
    end
    return text
end

function cold_write_namedtuple_csv(path, rows)
    mkpath(dirname(path))
    open(path, "w") do io
        isempty(rows) && return
        headers = propertynames(first(rows))
        println(io, join(string.(headers), ','))
        for row in rows
            println(io, join((cold_csv_field(getproperty(row, header)) for header in headers), ','))
        end
    end
end

function cold_write_csv_field(io, value)
    if value isa AbstractString
        if occursin(',', value) || occursin('"', value) || occursin('\n', value) || occursin('\r', value)
            print(io, '"', replace(value, '"' => "\"\""), '"')
        else
            print(io, value)
        end
    else
        print(io, value)
    end
end

function cold_write_solution_csv(path, system, solution)
    open(path, "w") do io
        println(io, "variable,dim_count,dim1,dim2,dim3,dim4,value")
        for variable in system.endogenous_variables
            dim_count = length(variable.set_numbers)
            dim_count <= 4 || error("Cold CSV output supports at most four set dimensions")
            for component in 1:variable.component_count
                global_column = variable.global_offset + component - 1
                endogenous_column = system.global_to_endogenous[global_column]
                iszero(endogenous_column) && continue
                remainder = component - 1
                dim1 = ""
                dim2 = ""
                dim3 = ""
                dim4 = ""
                @inbounds for dimension in 1:dim_count
                    elements = system.set_elements[variable.set_numbers[dimension]]
                    label = elements[mod(remainder, length(elements)) + 1]
                    remainder = div(remainder, length(elements))
                    if dimension == 1
                        dim1 = label
                    elseif dimension == 2
                        dim2 = label
                    elseif dimension == 3
                        dim3 = label
                    else
                        dim4 = label
                    end
                end
                cold_write_csv_field(io, variable.name)
                print(io, ',', dim_count, ',')
                cold_write_csv_field(io, dim1)
                print(io, ',')
                cold_write_csv_field(io, dim2)
                print(io, ',')
                cold_write_csv_field(io, dim3)
                print(io, ',')
                cold_write_csv_field(io, dim4)
                print(io, ',')
                cold_write_csv_field(io, solution[endogenous_column])
                println(io)
            end
        end
    end
end

function run_cold_application(args; script_start_ns=time_ns())
    parsed = cold_parse_args(args)
    artifact_dir = parsed["artifact"]
    checkpoint_dir = parsed["checkpoint"]
    cmf_path = parsed["cmf"]
    out_dir = parsed["out-dir"]
    threads = parse(Int, get(parsed, "threads", string(min(4, Sys.CPU_THREADS))))
    repetitions = parse(Int, get(parsed, "repetitions", "1"))
    residual_tolerance = parse(Float64, get(parsed, "residual-tolerance", "1e-8"))
    pardiso_refinement_steps = parse(Int, get(parsed, "pardiso-refinement-steps", "2"))
    verification_mode = lowercase(get(parsed, "verification", "full"))
    verification_mode in ("full", "none") || error("Verification must be full or none")
    verify_residual = verification_mode == "full"
    default_ooc_core_mb = min(20480, floor(Int, Sys.total_memory() / 2^20 * 0.64))
    ooc_max_core_mb = parse(Int, get(parsed, "ooc-max-core-mb", string(default_ooc_core_mb)))
    write_solution = lowercase(get(parsed, "write-solution", "true")) == "true"
    repetitions >= 1 || error("Repetitions must be positive")
    pardiso_refinement_steps >= 0 || error("PARDISO refinement steps cannot be negative")
    mkpath(out_dir)

    timings = NamedTuple[]
    function record!(stage, repetition, seconds, note)
        push!(timings, (
            stage=stage,
            repetition=repetition,
            seconds=seconds,
            note=note,
        ))
        cold_write_namedtuple_csv(joinpath(out_dir, "timings.csv"), timings)
    end

    system = nothing
    artifact_metadata = nothing
    load_seconds = @elapsed system, artifact_metadata = load_condensed_artifact(artifact_dir)
    record!(
        "mmap_condensed_artifact",
        0,
        load_seconds,
        "$(size(system.matrix, 1)) rows; $(nnz(system.matrix)) nonzeros",
    )

    shocks = nothing
    rhs = nothing
    applied = nothing
    request_seconds = @elapsed begin
        shocks = parse_cmf_shocks(cmf_path)
        isempty(shocks) && error("No inline shocks found in $cmf_path")
        rhs, applied = shock_rhs(system, shocks)
    end
    record!("parse_shocks_and_build_rhs", 0, request_seconds, "$(length(applied)) shocks")
    cold_write_namedtuple_csv(joinpath(out_dir, "applied_shocks.csv"), applied)

    factor = nothing
    restore_call_seconds = 0.0
    checkpoint_metadata = nothing
    restore_seconds = @elapsed factor, restore_call_seconds, checkpoint_metadata = (
        restore_factor_checkpoint(
            system,
            checkpoint_dir;
            artifact_id=artifact_metadata.artifact_id,
            threads=threads,
            ooc_max_core_mb=ooc_max_core_mb,
        )
    )
    record!(
        "restore_factor_checkpoint",
        0,
        restore_seconds,
        "Intel restore call=$restore_call_seconds seconds; $(checkpoint_metadata.handle_bytes) bytes",
    )

    runs = NamedTuple[]
    final_solution = nothing
    for repetition in 1:repetitions
        solution = nothing
        pardiso_solve_seconds = 0.0
        relative_residual = Inf
        correction_count = 0
        solve_seconds = @elapsed solution, pardiso_solve_seconds, relative_residual, correction_count = (
            solve_condensed(
                factor,
                rhs;
                residual_tolerance=residual_tolerance,
                refinement_steps=pardiso_refinement_steps,
                verify_residual=verify_residual,
            )
        )
        push!(runs, (
            repetition=repetition,
            solve_and_full_residual_seconds=solve_seconds,
            pardiso_solve_seconds=pardiso_solve_seconds,
            external_residual_seconds=max(0.0, solve_seconds - pardiso_solve_seconds),
            verification_mode=verification_mode,
            relative_residual=relative_residual,
            mixed_precision_corrections=correction_count,
        ))
        cold_write_namedtuple_csv(joinpath(out_dir, "solve_runs.csv"), runs)
        record!(
            verify_residual ? "solve_and_full_residual" : "solve_without_external_residual",
            repetition,
            solve_seconds,
            "verification=$verification_mode relative_residual=$relative_residual",
        )
        if verify_residual
            relative_residual <= residual_tolerance || error(
                "Solve residual $relative_residual exceeds required tolerance $residual_tolerance",
            )
        end
        final_solution = solution
    end

    if write_solution
        output_seconds = @elapsed cold_write_solution_csv(
            joinpath(out_dir, "julia_condensed_solution.csv"),
            system,
            final_solution,
        )
        record!("write_condensed_solution", repetitions, output_seconds, "$(length(final_solution)) values")
    end

    internal_seconds = (time_ns() - script_start_ns) / 1.0e9
    summary = [(
        artifact_dir=abspath(artifact_dir),
        artifact_id=artifact_metadata.artifact_id,
        checkpoint_dir=abspath(checkpoint_dir),
        source_eq4=system.source_path,
        closure_cmf=abspath(cmf_path),
        rows=size(system.matrix, 1),
        matrix_nonzeros=nnz(system.matrix),
        factor_nonzeros=checkpoint_metadata.factor_nonzeros,
        factor_handle_bytes=checkpoint_metadata.handle_bytes,
        factor_ooc_mode=checkpoint_metadata.ooc_mode,
        pardiso_threads=threads,
        pardiso_ooc_max_core_mb=ooc_max_core_mb,
        pardiso_refinement_steps=pardiso_refinement_steps,
        shock_count=length(applied),
        repetitions=repetitions,
        verification_mode=verification_mode,
        wrote_solution=write_solution,
        internal_application_seconds=internal_seconds,
    )]
    cold_write_namedtuple_csv(joinpath(out_dir, "run_summary.csv"), summary)
    record!("internal_application_total", repetitions, internal_seconds, "script entry through checked output")
    return 0
end

function run_cold_klu_application(args; script_start_ns=time_ns())
    parsed = cold_parse_args(args)
    artifact_dir = parsed["artifact"]
    factor_dir = parsed["factor"]
    cmf_path = parsed["cmf"]
    out_dir = parsed["out-dir"]
    repetitions = parse(Int, get(parsed, "repetitions", "1"))
    residual_tolerance = parse(Float64, get(parsed, "residual-tolerance", "1e-8"))
    refinement_target = parse(Float64, get(parsed, "refinement-target", "1e-13"))
    maximum_refinements = parse(Int, get(parsed, "maximum-refinements", "3"))
    substitution_mode = lowercase(get(parsed, "substitution-mode", "exact"))
    substitution_mode in ("exact", "fma") || error("Substitution mode must be exact or fma")
    prefetch_mode = lowercase(get(parsed, "prefetch-factor", "auto"))
    prefetch_mode in ("auto", "true", "false") || error(
        "Prefetch factor must be auto, true, or false",
    )
    verification_mode = lowercase(get(parsed, "verification", "full"))
    verification_mode in ("full", "none") || error("Verification must be full or none")
    verify_residual = verification_mode == "full"
    write_solution = lowercase(get(parsed, "write-solution", "true")) == "true"
    repetitions >= 1 || error("Repetitions must be positive")
    maximum_refinements >= 0 || error("Maximum refinements cannot be negative")
    mkpath(out_dir)

    timings = NamedTuple[]
    function record!(stage, repetition, seconds, note)
        push!(timings, (
            stage=stage,
            repetition=repetition,
            seconds=seconds,
            note=note,
        ))
        cold_write_namedtuple_csv(joinpath(out_dir, "timings.csv"), timings)
    end

    system = nothing
    artifact_metadata = nothing
    load_seconds = @elapsed system, artifact_metadata = load_condensed_artifact(artifact_dir)
    record!(
        "mmap_condensed_artifact",
        0,
        load_seconds,
        "$(size(system.matrix, 1)) rows; $(nnz(system.matrix)) nonzeros",
    )

    shocks = nothing
    rhs = nothing
    applied = nothing
    request_seconds = @elapsed begin
        shocks = parse_cmf_shocks(cmf_path)
        isempty(shocks) && error("No inline shocks found in $cmf_path")
        rhs, applied = shock_rhs(system, shocks)
    end
    record!("parse_shocks_and_build_rhs", 0, request_seconds, "$(length(applied)) shocks")
    cold_write_namedtuple_csv(joinpath(out_dir, "applied_shocks.csv"), applied)

    factor = nothing
    factor_metadata = nothing
    factor_load_seconds = @elapsed factor, factor_metadata = load_extracted_klu_factor(
        factor_dir;
        matrix_artifact_id=artifact_metadata.artifact_id,
        rows=size(system.matrix, 1),
        matrix_nonzeros=nnz(system.matrix),
    )
    factor_bytes = sum(descriptor.bytes for descriptor in Base.values(factor_metadata.arrays))
    record!(
        "mmap_extracted_klu_factor",
        0,
        factor_load_seconds,
        "$(factor_metadata.factor_nonzeros) factor nonzeros; $factor_bytes bytes",
    )

    available_memory = Int128(Sys.free_memory())
    safety_memory = max(Int128(4) * 2^30, Int128(floor(Sys.total_memory() * 0.2)))
    automatic_prefetch = (
        Sys.iswindows() &&
        factor_bytes >= 256 * 2^20 &&
        Int128(factor_bytes) + safety_memory <= available_memory
    )
    should_prefetch = prefetch_mode == "true" || (prefetch_mode == "auto" && automatic_prefetch)
    if should_prefetch
        prefetch_result = nothing
        prefetch_seconds = @elapsed prefetch_result = prefetch_extracted_klu_factor(factor)
        record!(
            "prefetch_extracted_klu_factor",
            0,
            prefetch_seconds,
            "mode=$prefetch_mode success=$(prefetch_result.succeeded) bytes=$(prefetch_result.bytes) ranges=$(prefetch_result.ranges) error=$(prefetch_result.error_code)",
        )
    else
        record!(
            "prefetch_extracted_klu_factor",
            0,
            0.0,
            "mode=$prefetch_mode skipped available_bytes=$available_memory safety_bytes=$safety_memory",
        )
    end

    runs = NamedTuple[]
    final_solution = nothing
    for repetition in 1:repetitions
        solution = nothing
        initial_solve_seconds = 0.0
        refinement_seconds = 0.0
        residual_seconds = 0.0
        relative_residual = Inf
        refinement_steps = 0
        solve_wall_seconds = @elapsed begin
            solution,
            initial_solve_seconds,
            refinement_seconds,
            residual_seconds,
            relative_residual,
            refinement_steps = solve_extracted_klu(
                factor,
                system.matrix,
                rhs;
                residual_tolerance=residual_tolerance,
                refinement_target=refinement_target,
                maximum_refinements=maximum_refinements,
                verify_residual=verify_residual,
                substitution_mode=substitution_mode,
            )
        end
        push!(runs, (
            repetition=repetition,
            solve_and_full_residual_seconds=solve_wall_seconds,
            initial_substitution_seconds=initial_solve_seconds,
            refinement_substitution_seconds=refinement_seconds,
            full_residual_seconds=residual_seconds,
            refinement_steps=refinement_steps,
            verification_mode=verification_mode,
            relative_residual=relative_residual,
        ))
        cold_write_namedtuple_csv(joinpath(out_dir, "solve_runs.csv"), runs)
        record!(
            verify_residual ? "solve_and_full_residual" : "solve_without_external_residual",
            repetition,
            solve_wall_seconds,
            "verification=$verification_mode substitution=$substitution_mode relative_residual=$relative_residual refinement_steps=$refinement_steps",
        )
        final_solution = solution
    end

    if write_solution
        output_seconds = @elapsed cold_write_solution_csv(
            joinpath(out_dir, "julia_condensed_solution.csv"),
            system,
            final_solution,
        )
        record!("write_condensed_solution", repetitions, output_seconds, "$(length(final_solution)) values")
    end

    internal_seconds = (time_ns() - script_start_ns) / 1.0e9
    summary = [(
        engine="extracted_klu_btf",
        artifact_dir=abspath(artifact_dir),
        artifact_id=artifact_metadata.artifact_id,
        factor_dir=abspath(factor_dir),
        factor_id=factor_metadata.factor_id,
        source_eq4=system.source_path,
        closure_cmf=abspath(cmf_path),
        rows=size(system.matrix, 1),
        matrix_nonzeros=nnz(system.matrix),
        factor_nonzeros=factor_metadata.factor_nonzeros,
        factor_bytes=factor_bytes,
        block_count=factor_metadata.block_count,
        maximum_block=factor_metadata.maximum_block,
        shock_count=length(applied),
        repetitions=repetitions,
        substitution_mode=substitution_mode,
        prefetch_mode=prefetch_mode,
        verification_mode=verification_mode,
        wrote_solution=write_solution,
        internal_application_seconds=internal_seconds,
    )]
    cold_write_namedtuple_csv(joinpath(out_dir, "run_summary.csv"), summary)
    record!("internal_application_total", repetitions, internal_seconds, "script entry through checked output")
    return 0
end

export BASIC_GTAP_CLOSURE
export CondensedEquationSystem, CondensedExtractedKLUFactor, CondensedPardisoFactor, CondensedRefreshTemplate, CondensedVariable
export CONDENSED_ARTIFACT_VERSION, EXTRACTED_KLU_FACTOR_VERSION
export component_labels, component_linear_index, endogenous_rows
export condensed_artifact_metadata, factor_checkpoint_metadata
export extracted_klu_factor_metadata, factorize_condensed
export load_condensed_artifact, load_condensed_system, load_condensed_system_selected, load_extracted_klu_factor
export select_pardiso_storage, shock_rhs, solve_condensed, solve_extracted_klu, variable_by_name
export closure_side_global_columns, parse_cmf_exogenous, parse_cmf_shocks, parse_cmf_swaps
export resolve_component_closure
export restore_factor_checkpoint, save_condensed_artifact, store_factor_checkpoint
export run_cold_application, run_cold_klu_application
export set_pardiso_module!

end
