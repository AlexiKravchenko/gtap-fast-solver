module GTAPAXSReader

using ..GTAPAXTReader

const AR = GTAPAXTReader

"""One static condensed equation-variable block stored in an AXS/GSS file."""
struct AXSStaticFactor
    equation_number::Int32
    variable_number::Int32
    sign::Int8
    real_value::Float64
    coefficient_number::Int32
    free_index_sets::Vector{Int32}
    sum_index_sets::Vector{Int32}
    variable_index_ids::Vector{Int32}
    coefficient_index_ids::Vector{Int32}
    equation_occurrence::Int32
    variable_occurrence::Int32
end

struct AXSProgram
    static_factors::Vector{AXSStaticFactor}
end

function _i32_values(raw, first_byte)
    first_byte > length(raw) && return Int32[]
    remaining = length(raw) - first_byte + 1
    remaining % 4 == 0 || error("Invalid AXS integer payload length")
    return copy(reinterpret(Int32, @view raw[first_byte:end]))
end

function _parse_real_literal(raw)
    literal_length = Int(AR._read_i32(raw, 8))
    0 <= literal_length <= 20 || error("Invalid AXS real literal length")
    literal_length == 0 && error("Empty AXS real literal")
    text = strip(String(copy(@view raw[12:(11 + literal_length)])))
    text = replace(replace(text, 'D' => 'E'), 'd' => 'e')
    return parse(Float64, text)
end

function _parse_static_factor(bytes, records, record_index, axt::AXTProgram)
    record_index + 2 <= length(records) || error("Truncated AXS static factor")
    metadata = AR._record_bytes(bytes, records[record_index + 1])
    data = AR._record_bytes(bytes, records[record_index + 2])
    length(metadata) == 18 || error("Invalid AXS static-factor metadata")
    length(data) >= 32 || error("Invalid AXS static-factor data")
    @view(metadata[1:4]) == codeunits("    ") || error("Invalid AXS metadata prefix")
    @view(data[1:4]) == codeunits("    ") || error("Invalid AXS data prefix")

    equation_number = Int32(AR._read_i32(metadata, 5))
    variable_number = Int32(AR._read_i32(metadata, 9))
    factor_type = strip(String(copy(@view metadata[13:14])))
    coefficient_number = Int32(AR._read_i32(metadata, 15))
    1 <= equation_number <= length(axt.equations) || error("Invalid AXS equation number")
    1 <= variable_number <= length(axt.variables) || error("Invalid AXS variable number")
    factor_type in ("rc", "cf") || error("Unsupported AXS factor type $factor_type")

    sign_character = Char(data[5])
    sign_character in ('+', '-') || error("Invalid AXS factor sign")
    sign = Int8(sign_character == '+' ? 1 : -1)
    String(copy(@view data[6:7])) == factor_type || error(
        "AXS factor type differs between metadata and data",
    )

    values = _i32_values(data, 32)
    length(values) >= 8 || error("Incomplete AXS static-factor index data")
    cursor = 1
    data_equation_number = values[cursor]; cursor += 1
    free_count = Int(values[cursor]); cursor += 1
    sum_count = Int(values[cursor]); cursor += 1
    total_count = Int(values[cursor]); cursor += 1
    data_equation_number == equation_number || error("AXS equation number mismatch")
    free_count >= 0 && sum_count >= 0 || error("Negative AXS index count")
    total_count == free_count + sum_count || error("Inconsistent AXS index counts")
    cursor + total_count - 1 <= length(values) || error("Truncated AXS index list")
    local_index_sets = copy(values[cursor:(cursor + total_count - 1)])
    all(number -> 1 <= number <= length(axt.set_names), local_index_sets) || error(
        "Invalid AXS local-index set number",
    )
    cursor += total_count

    data_variable_number = values[cursor]; cursor += 1
    data_variable_number == variable_number || error("AXS variable number mismatch")
    variable_argument_count = length(axt.variables[variable_number].set_numbers)
    cursor + variable_argument_count - 1 <= length(values) || error(
        "Truncated AXS variable-index map",
    )
    variable_index_ids = variable_argument_count == 0 ? Int32[] :
        copy(values[cursor:(cursor + variable_argument_count - 1)])
    all(>(0), variable_index_ids) || error(
        "Invalid AXS variable-index identifier",
    )
    cursor += variable_argument_count

    cursor + 2 <= length(values) || error("Truncated AXS factor trailer")
    data_coefficient_number = values[cursor]; cursor += 1
    equation_occurrence = values[cursor]; cursor += 1
    variable_occurrence = values[cursor]; cursor += 1
    cursor == length(values) + 1 || error("Unused AXS static-factor data")
    data_coefficient_number == coefficient_number || error(
        "AXS coefficient number mismatch",
    )

    coefficient_index_ids = Int32[]
    real_value = 0.0
    if factor_type == "rc"
        coefficient_number == 0 || error("Real AXS factor has a coefficient number")
        real_value = _parse_real_literal(data)
    else
        1 <= coefficient_number <= length(axt.coefficients) || error(
            "Invalid AXS coefficient number",
        )
        record_index + 3 <= length(records) || error("Missing AXS coefficient-index map")
        mapping = AR._record_bytes(bytes, records[record_index + 3])
        @view(mapping[1:4]) == codeunits("    ") || error(
            "Invalid AXS coefficient-index map prefix",
        )
        coefficient_argument_count = length(
            axt.coefficients[coefficient_number].set_numbers,
        )
        length(mapping) == 4 + 4 * coefficient_argument_count || error(
            "Invalid AXS coefficient-index map length",
        )
        coefficient_index_ids = _i32_values(mapping, 5)
        all(>(0), coefficient_index_ids) || error(
            "Invalid AXS coefficient-index identifier",
        )
    end

    return AXSStaticFactor(
        equation_number,
        variable_number,
        sign,
        real_value,
        coefficient_number,
        copy(local_index_sets[1:free_count]),
        copy(local_index_sets[(free_count + 1):end]),
        variable_index_ids,
        coefficient_index_ids,
        equation_occurrence,
        variable_occurrence,
    )
end

"""Read the static condensed factors from a GEMPACK AXS or GEMSIM GSS file."""
function read_axs(path::AbstractString, axt::AXTProgram)
    bytes = read(path)
    records = AR._records(bytes)
    factors = AXSStaticFactor[]
    for record_index in eachindex(records)
        AR._is_exact_record(bytes, records[record_index], "    sf") || continue
        push!(factors, _parse_static_factor(bytes, records, record_index, axt))
    end
    isempty(factors) && error("No static factors found in AXS file $path")
    return AXSProgram(factors)
end

export AXSProgram, AXSStaticFactor, read_axs

end
