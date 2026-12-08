module GTAPAXTReader

"""
Read the compiled algebra stored in a GEMPACK TABLO AXT file.

The reader is intentionally narrow: it supports the compact `1C` and `2I`
fields used by GTAP7 metadata plus the embedded `ctFULL` formula, submatrix,
and backsolve tables. It does not execute any GEMPACK code.
"""

struct AXTRecord
    payload_start::Int64
    payload_length::Int64
end

struct AXTLayout
    name::String
    set_numbers::Vector{Int32}
    component_count::Int64
end

struct AXTRecipe
    name::String
    tokens::Vector{String}
end

struct AXTProgram
    version::Int64
    set_names::Vector{String}
    set_elements::Vector{Vector{String}}
    coefficients::Vector{AXTLayout}
    variables::Vector{AXTLayout}
    equations::Vector{AXTLayout}
    formulas::Vector{AXTRecipe}
    submatrices::Vector{AXTRecipe}
    backsolves::Vector{AXTRecipe}
    formula_initial::BitVector
    outer_headers::Vector{String}
end

_read_i32(bytes, position) =
    Int64(only(reinterpret(Int32, @view bytes[position:(position + 3)])))

function _records(bytes)
    records = AXTRecord[]
    position = 1
    while position <= length(bytes)
        position + 7 <= length(bytes) || error("Truncated AXT record at byte $position")
        payload_length = _read_i32(bytes, position)
        payload_length >= 0 || error("Negative AXT record length at byte $position")
        payload_start = position + 4
        trailer = payload_start + payload_length
        trailer + 3 <= length(bytes) || error("Truncated AXT payload at byte $position")
        _read_i32(bytes, trailer) == payload_length ||
            error("AXT record length check failed at byte $position")
        push!(records, AXTRecord(payload_start, payload_length))
        position = trailer + 4
    end
    return records
end

function _record_bytes(bytes, record)
    return @view bytes[record.payload_start:(record.payload_start + record.payload_length - 1)]
end

_record_string(bytes, record) = String(copy(_record_bytes(bytes, record)))

function _outer_metadata(bytes, record)
    record.payload_length >= 92 || return nothing
    raw = _record_bytes(bytes, record)
    @view(raw[1:4]) == codeunits("    ") || return nothing
    datatype = uppercase(strip(String(copy(@view raw[5:6]))))
    storage = uppercase(strip(String(copy(@view raw[7:10]))))
    datatype in ("1C", "2I") || return nothing
    storage == "FULL" || return nothing
    dimensions = Int64.(reinterpret(Int32, @view raw[85:end]))
    return (datatype=datatype, storage=storage, dimensions=dimensions)
end

function _outer_fields(bytes, records)
    positions = Dict{String,Int64}()
    headers = String[]
    for index in 1:(length(records) - 1)
        header_record = records[index]
        header_record.payload_length == 4 || continue
        raw_header = _record_bytes(bytes, header_record)
        all(byte -> 0x20 <= byte <= 0x7e, raw_header) || continue
        metadata = _outer_metadata(bytes, records[index + 1])
        metadata === nothing && continue
        header = strip(String(copy(raw_header)))
        isempty(header) && continue
        haskey(positions, header) && error("Duplicate outer AXT header $header")
        positions[header] = index
        push!(headers, header)
    end
    return positions, headers
end

function _read_outer_1c(bytes, records, field_positions, header)
    position = get(field_positions, header, 0)
    position > 0 || error("Missing AXT field $header")
    metadata = _outer_metadata(bytes, records[position + 1])
    metadata.datatype == "1C" || error("AXT field $header is not 1C")
    count = Int(metadata.dimensions[1])
    width = Int(metadata.dimensions[2])
    count == 0 && return String[]
    width > 0 || error("Invalid string width in AXT field $header")
    output = Vector{String}(undef, count)
    found = 0
    record_index = position + 2
    while found < count
        record_index <= length(records) || error("Incomplete AXT field $header")
        raw = _record_bytes(bytes, records[record_index])
        length(raw) >= 16 || error("Invalid 1C payload in AXT field $header")
        entries = div(length(raw) - 16, width)
        entries > 0 || error("Empty 1C payload in AXT field $header")
        copied = min(entries, count - found)
        @inbounds for entry in 1:copied
            first_byte = 17 + (entry - 1) * width
            value = String(copy(@view raw[first_byte:(first_byte + width - 1)]))
            output[found + entry] = strip(replace(value, '\0' => ' '))
        end
        found += entries
        record_index += 1
    end
    return output
end

function _read_outer_2i(bytes, records, field_positions, header)
    position = get(field_positions, header, 0)
    position > 0 || error("Missing AXT field $header")
    metadata = _outer_metadata(bytes, records[position + 1])
    metadata.datatype == "2I" || error("AXT field $header is not 2I")
    count = prod(Int.(metadata.dimensions))
    count == 0 && return Int32[]
    output = Vector{Int32}(undef, count)
    found = 0
    record_index = position + 2
    while found < count
        record_index <= length(records) || error("Incomplete AXT field $header")
        raw = _record_bytes(bytes, records[record_index])
        length(raw) >= 32 || error("Invalid 2I payload in AXT field $header")
        entries = div(length(raw) - 32, 4)
        entries > 0 || error("Empty 2I payload in AXT field $header")
        copied = min(entries, count - found)
        source = reinterpret(Int32, @view raw[33:(32 + 4 * entries)])
        copyto!(output, found + 1, source, 1, copied)
        found += entries
        record_index += 1
    end
    return output
end

function _ct_items(bytes, record)
    raw = _record_bytes(bytes, record)
    length(raw) >= 32 || error("Invalid ctFULL payload")
    count = Int(_read_i32(raw, 17))
    output = String[]
    sizehint!(output, count)
    position = 33
    for _ in 1:count
        position + 3 <= length(raw) || error("Truncated ctFULL item length")
        item_length = Int(_read_i32(raw, position))
        position += 4
        item_length >= 0 || error("Negative ctFULL item length")
        position + item_length - 1 <= length(raw) || error("Truncated ctFULL item")
        value = item_length == 0 ? "" :
            String(copy(@view raw[position:(position + item_length - 1)]))
        push!(output, strip(replace(value, '\0' => ' ')))
        position += item_length
    end
    return output
end

function _is_exact_record(bytes, record, value)
    record.payload_length == ncodeunits(value) || return false
    return _record_bytes(bytes, record) == codeunits(value)
end

function _embedded_recipes(bytes, records)
    recipes = AXTRecipe[]
    index = 1
    while index <= length(records)
        _is_exact_record(bytes, records[index], "    HNAM") || (index += 1; continue)
        index + 3 <= length(records) || error("Truncated embedded AXT HNAM table")
        names = _ct_items(bytes, records[index + 3])
        length(names) == 1 || error("Embedded AXT table has invalid HNAM")
        name = only(names)
        data_index = index + 4
        while data_index <= length(records) &&
            !_is_exact_record(bytes, records[data_index], "    DATA")
            _is_exact_record(bytes, records[data_index], "    END ") &&
                error("Embedded AXT table $name has no DATA field")
            data_index += 1
        end
        data_index <= length(records) || error("Embedded AXT table $name has no DATA field")
        data_index + 3 <= length(records) || error("Truncated embedded AXT DATA table")
        tokens = String[]
        cursor = data_index + 3
        while cursor <= length(records) &&
            !_is_exact_record(bytes, records[cursor], "    END ")
            append!(tokens, _ct_items(bytes, records[cursor]))
            cursor += 1
        end
        cursor <= length(records) || error("Embedded AXT table $name has no END marker")
        filter!(!isempty, tokens)
        push!(recipes, AXTRecipe(name, tokens))
        index = cursor + 1
    end
    return recipes
end

function _set_metadata(bytes, records, positions)
    names = _read_outer_1c(bytes, records, positions, "STNM")
    sizes = Int.(_read_outer_2i(bytes, records, positions, "SSZ"))
    addresses = Int.(_read_outer_2i(bytes, records, positions, "ELAD"))
    flattened = _read_outer_1c(bytes, records, positions, "STEL")
    length(names) == length(sizes) == length(addresses) ||
        error("Inconsistent AXT set metadata")
    elements = Vector{Vector{String}}(undef, length(names))
    for index in eachindex(names)
        first_element = addresses[index]
        count = sizes[index]
        elements[index] = first_element <= 0 || count == 0 ? String[] :
            flattened[first_element:(first_element + count - 1)]
    end
    return names, elements
end

function _layouts(bytes, records, positions, names_header, count_header, sets_header, set_elements)
    names = _read_outer_1c(bytes, records, positions, names_header)
    argument_counts = Int.(_read_outer_2i(bytes, records, positions, count_header))
    flattened_sets = _read_outer_2i(bytes, records, positions, sets_header)
    length(names) == length(argument_counts) || error(
        "Inconsistent AXT layout metadata for $names_header",
    )
    layouts = Vector{AXTLayout}(undef, length(names))
    offset = 1
    for index in eachindex(names)
        count = argument_counts[index]
        count >= 0 || error("Negative AXT argument count for $(names[index])")
        set_numbers = count == 0 ? Int32[] :
            copy(flattened_sets[offset:(offset + count - 1)])
        all(number -> 1 <= number <= length(set_elements), set_numbers) ||
            error("Invalid AXT set number for $(names[index])")
        component_count = prod(
            (length(set_elements[number]) for number in set_numbers);
            init=Int64(1),
        )
        layouts[index] = AXTLayout(names[index], set_numbers, component_count)
        offset += count
    end
    offset == length(flattened_sets) + 1 || error(
        "Unused AXT set metadata for $names_header",
    )
    return layouts
end

function _recipe_number(recipe, prefix)
    matched = match(Regex("^" * prefix * raw"(\d+)$"), recipe.name)
    matched === nothing && error("Invalid AXT recipe name $(recipe.name)")
    return parse(Int, matched.captures[1])
end

function read_axt(path::AbstractString)
    bytes = read(path)
    records = _records(bytes)
    positions, outer_headers = _outer_fields(bytes, records)
    set_names, set_elements = _set_metadata(bytes, records, positions)
    coefficients = _layouts(
        bytes, records, positions, "CSNM", "CNIN", "CSTN", set_elements,
    )
    variables = _layouts(
        bytes, records, positions, "VCNM", "VNIN", "VSTN", set_elements,
    )
    equations = _layouts(
        bytes, records, positions, "EQNM", "ENIN", "ESTN", set_elements,
    )

    formulas = AXTRecipe[]
    for number in 1:99
        header = "FM$number"
        haskey(positions, header) || continue
        push!(formulas, AXTRecipe(
            header,
            filter(!isempty, _read_outer_1c(bytes, records, positions, header)),
        ))
    end
    embedded = _embedded_recipes(bytes, records)
    append!(formulas, filter(recipe -> occursin(r"^FM\d+$", recipe.name), embedded))
    submatrices = filter(recipe -> startswith(recipe.name, "SME"), embedded)
    backsolves = filter(recipe -> startswith(recipe.name, "BSE"), embedded)
    sort!(formulas; by=recipe -> _recipe_number(recipe, "FM"))

    formula_initial_raw = _read_outer_1c(bytes, records, positions, "FMIN")
    formula_initial = BitVector(lowercase(value) == "y" for value in formula_initial_raw)
    length(formulas) == length(formula_initial) || error(
        "AXT formula recipe count $(length(formulas)) does not match FMIN count " *
        "$(length(formula_initial))",
    )
    version_values = _read_outer_2i(bytes, records, positions, "XXVN")
    version = isempty(version_values) ? 0 : Int64(first(version_values))
    return AXTProgram(
        version,
        set_names,
        set_elements,
        coefficients,
        variables,
        equations,
        formulas,
        submatrices,
        backsolves,
        formula_initial,
        outer_headers,
    )
end

export AXTLayout, AXTProgram, AXTRecipe, read_axt

end
