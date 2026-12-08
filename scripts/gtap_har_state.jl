module GTAPHARState

struct HarRecord
    payload_start::Int
    payload_length::Int
end

struct HarField
    header::String
    values::Vector{Float64}
    dimensions::Vector{Int}
    labels::Vector{Vector{String}}
    byte_slots::Vector{Int}
end

struct HarTemplate
    bytes::Vector{UInt8}
    fields::Dict{String,HarField}
end

read_i32(bytes, position) = Int(only(reinterpret(Int32, @view bytes[position:(position + 3)])))

function har_records(bytes)
    records = HarRecord[]
    position = 1
    while position <= length(bytes)
        position + 7 <= length(bytes) || error("Truncated HAR record at byte $position")
        payload_length = read_i32(bytes, position)
        payload_length >= 0 || error("Negative HAR record length at byte $position")
        payload_start = position + 4
        trailer = payload_start + payload_length
        trailer + 3 <= length(bytes) || error("Truncated HAR payload at byte $position")
        read_i32(bytes, trailer) == payload_length || error("HAR record length check failed at byte $position")
        push!(records, HarRecord(payload_start, payload_length))
        position = trailer + 4
    end
    return records
end

function record_string(bytes, record, first_byte, last_byte)
    return String(copy(@view bytes[
        (record.payload_start + first_byte - 1):(record.payload_start + last_byte - 1)
    ]))
end

function grouped_records(bytes)
    grouped = Dict{String,Vector{HarRecord}}()
    current_header = ""
    for record in har_records(bytes)
        if record.payload_length == 4
            current_header = lowercase(strip(record_string(bytes, record, 1, 4)))
            get!(grouped, current_header, HarRecord[])
        elseif !isempty(current_header)
            push!(grouped[current_header], record)
        end
    end
    return grouped
end

function real_field(bytes, header, records; writable=true)
    length(records) >= 2 || error("Incomplete HAR field $header")
    metadata = records[1]
    datatype = uppercase(strip(record_string(bytes, metadata, 5, 6)))
    if datatype in ("2I", "2R")
        storage = uppercase(strip(record_string(bytes, metadata, 7, 10)))
        storage == "FULL" || error("Unsupported HAR storage $storage for $header")
        dimension_count = read_i32(bytes, metadata.payload_start + 80)
        dimensions = [
            read_i32(bytes, metadata.payload_start + 84 + 4 * (index - 1))
            for index in 1:dimension_count
        ]
        labels = [string.(1:dimension) for dimension in dimensions]
        total = prod(dimensions)
        values = zeros(Float64, total)
        byte_slots = zeros(Int, total)
        found = 0
        for payload in @view records[2:end]
            available = div(payload.payload_length - 32, 4)
            copied = min(available, total - found)
            first_value = payload.payload_start + 32
            for index in 1:copied
                byte_position = first_value + 4 * (index - 1)
                values[found + index] = if datatype == "2I"
                    Float64(read_i32(bytes, byte_position))
                else
                    Float64(only(reinterpret(
                        Float32,
                        @view(bytes[byte_position:(byte_position + 3)]),
                    )))
                end
                datatype == "2R" && writable && (byte_slots[found + index] = byte_position)
            end
            found += available
            found >= total && break
        end
        found >= total || error("Incomplete compact HAR field $header")
        return HarField(header, values, dimensions, labels, byte_slots)
    end
    datatype in ("RE", "RL") || error("HAR field $header is not real-valued")
    storage = uppercase(strip(record_string(bytes, metadata, 7, 10)))
    dimension_count = read_i32(bytes, metadata.payload_start + 80)
    metadata_dimensions = [
        read_i32(bytes, metadata.payload_start + 84 + 4 * (index - 1))
        for index in 1:dimension_count
    ]

    axis_metadata = records[2]
    used_dimensions = read_i32(bytes, axis_metadata.payload_start + 12)
    column_names = used_dimensions == 0 ? String[] : [
        lowercase(strip(record_string(bytes, axis_metadata, 33 + 12 * (index - 1), 44 + 12 * (index - 1))))
        for index in 1:used_dimensions
    ]
    unique_names = unique(column_names)
    label_by_name = Dict{String,Vector{String}}()
    for (offset, name) in enumerate(unique_names)
        record = records[2 + offset]
        count = read_i32(bytes, record.payload_start + 12)
        label_by_name[name] = [
            lowercase(strip(record_string(bytes, record, 17 + 12 * (index - 1), 28 + 12 * (index - 1))))
            for index in 1:count
        ]
    end
    labels = used_dimensions == 0 ?
        [string.(1:dimension) for dimension in metadata_dimensions] :
        [label_by_name[name] for name in column_names]
    dimensions = length.(labels)
    total = prod(dimensions)
    values = zeros(Float64, total)
    byte_slots = zeros(Int, total)
    data_start = 3 + length(unique_names)

    if storage == "FULL"
        frame_header = records[data_start]
        frame_count = read_i32(bytes, frame_header.payload_start + 4)
        data_frame_count = div(frame_count - 1, 2)
        found = 0
        for frame in 1:data_frame_count
            payload = records[data_start + 2 * frame]
            available = div(payload.payload_length - 8, 4)
            copied = min(available, total - found)
            first_value = payload.payload_start + 8
            if copied > 0
                source = reinterpret(
                    Float32,
                    @view(bytes[first_value:(first_value + 4 * copied - 1)]),
                )
                copyto!(values, found + 1, source, 1, copied)
            end
            if writable
                @inbounds for index in 1:copied
                    byte_slots[found + index] = first_value + 4 * (index - 1)
                end
            end
            found += available
        end
        found >= total || error("Incomplete dense HAR field $header")
    elseif storage == "SPSE"
        sparse_header = records[data_start]
        stored = read_i32(bytes, sparse_header.payload_start + 4)
        found = 0
        for payload in @view records[(data_start + 1):end]
            found >= stored && break
            entries = div(payload.payload_length - 16, 8)
            indices_start = payload.payload_start + 16
            values_start = indices_start + 4 * entries
            for index in 1:entries
                dense_index = read_i32(bytes, indices_start + 4 * (index - 1))
                byte_position = values_start + 4 * (index - 1)
                values[dense_index] = Float64(only(reinterpret(Float32, @view bytes[byte_position:(byte_position + 3)])))
                byte_slots[dense_index] = byte_position
            end
            found += entries
        end
        found == stored || error("Incomplete sparse HAR field $header")
    else
        error("Unsupported HAR storage $storage for $header")
    end
    return HarField(header, values, dimensions, labels, byte_slots)
end

function load_har_template(path, wanted; require_all=true, writable=true)
    bytes = read(path)
    grouped = grouped_records(bytes)
    normalized = Set(lowercase.(String.(collect(wanted))))
    fields = Dict{String,HarField}()
    for header in normalized
        records = get(grouped, header, nothing)
        records === nothing && continue
        fields[header] = real_field(bytes, header, records; writable=writable)
    end
    missing = setdiff(normalized, keys(fields))
    require_all && !isempty(missing) && error("Missing HAR fields: $(join(sort!(collect(missing)), ','))")
    return HarTemplate(bytes, fields)
end

function state_values(template::HarTemplate)
    return Dict(header => copy(field.values) for (header, field) in template.fields)
end

function write_har_state(template::HarTemplate, state, path)
    bytes = copy(template.bytes)
    GC.@preserve bytes begin
        for (header, field) in template.fields
            values = state[header]
            length(values) == length(field.values) || error("State size changed for $header")
            for index in eachindex(values)
                slot = field.byte_slots[index]
                slot == 0 && continue
                value = values[index]
                isfinite(value) || error("Non-finite state value in $header at component $index")
                converted = Float32(value)
                isfinite(converted) || error("State value exceeds Float32 range in $header at component $index")
                unsafe_store!(Ptr{Float32}(pointer(bytes, slot)), converted)
            end
        end
    end
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        write(io, bytes)
    end
    return path
end

function reshape_field(field::HarField)
    return reshape(field.values, Tuple(field.dimensions))
end

export HarField, HarTemplate
export load_har_template, reshape_field, state_values, write_har_state

end
