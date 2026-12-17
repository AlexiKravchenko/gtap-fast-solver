module GTAPHarIO

# Reads and writes header array files (.har), the file format of the GTAP Data Base, in Julia alone.
# Reading covers what GTAP's files hold: strings (1C), integer and real arrays without set labels
# (2I, 2R) and real arrays with set labels (RE), stored in full or sparse. Writing produces strings,
# integer arrays and real arrays with set labels, stored in full, in the layout other programs that
# read header array files expect.

export HarArray, read_har, write_har, har_string, har_real, har_int

mutable struct HarArray
    header::String                  # up to 4 characters
    longname::String                # up to 70 characters
    kind::Symbol                    # :strings, :int, :real
    coefficient::String             # name of the coefficient (RE arrays), up to 12 characters
    sets::Vector{String}            # set name per dimension (RE arrays)
    labels::Vector{Vector{String}}  # element names per dimension (RE arrays)
    values::Any                     # Vector{String} for strings, Array{Int32} or Array{Float32} otherwise
end

har_string(header, longname, values::AbstractVector{<:AbstractString}) =
    HarArray(header, longname, :strings, "", String[], Vector{String}[], String.(values))
har_int(header, longname, values::AbstractArray{<:Integer}) =
    HarArray(header, longname, :int, "", String[], Vector{String}[], Int32.(values))
function har_real(header, longname, coefficient, sets, labels, values::AbstractArray{<:Real})
    length(sets) == length(labels) == ndims(values) || error("$header: sets, labels and array dimensions differ")
    Tuple(length.(labels)) == size(values) || error("$header: labels do not match the array size")
    return HarArray(header, longname, :real, coefficient, String.(sets), [String.(l) for l in labels], Float32.(values))
end

# ---------------------------------------------------------------- reading

function fortran_records(bytes::Vector{UInt8})
    records = Vector{Vector{UInt8}}()
    position = 1
    while position <= length(bytes)
        position + 3 <= length(bytes) || error("Truncated record at byte $position")
        n = Int(reinterpret(Int32, bytes[position:(position + 3)])[1])
        last_byte = position + 3 + n
        last_byte + 4 <= length(bytes) || error("Truncated record at byte $position")
        Int(reinterpret(Int32, bytes[(last_byte + 1):(last_byte + 4)])[1]) == n ||
            error("Record length check failed at byte $position")
        push!(records, bytes[(position + 4):last_byte])
        position = last_byte + 5
    end
    return records
end

i32(record, byte) = Int(reinterpret(Int32, record[byte:(byte + 3)])[1])
text(record, first_byte, last_byte) = String(record[first_byte:min(last_byte, length(record))])

function read_strings(records, count, width)
    values = String[]
    for record in records
        entries = div(length(record) - 16, width)
        for entry in 1:entries
            length(values) < count || break
            first_byte = 17 + (entry - 1) * width
            push!(values, strip(text(record, first_byte, first_byte + width - 1)))
        end
    end
    length(values) == count || error("Expected $count strings, found $(length(values))")
    return values
end

function read_compact_numbers(records, kind, dims)
    total = prod(dims)
    values = kind == "2I" ? Vector{Int32}(undef, total) : Vector{Float32}(undef, total)
    found = 0
    for record in records
        available = div(length(record) - 32, 4)
        copied = min(available, total - found)
        copied <= 0 && continue
        source = reinterpret(kind == "2I" ? Int32 : Float32, record[33:(32 + 4 * copied)])
        copyto!(values, found + 1, source, 1, copied)
        found += copied
    end
    found == total || error("Expected $total numbers, found $found")
    return reshape(values, Tuple(dims))
end

function read_labelled_reals(records, storage, meta_dims)
    info = records[1]
    unique_count = i32(info, 5)
    dimension_count = i32(info, 13)
    coefficient = strip(text(info, 17, 28))
    sets = [strip(text(info, 33 + 12 * (d - 1), 44 + 12 * (d - 1))) for d in 1:dimension_count]
    label_by_set = Dict{String,Vector{String}}()
    order = unique(sets)
    length(order) == unique_count || error("Set information of $coefficient is inconsistent")
    for (offset, name) in enumerate(order)
        record = records[1 + offset]
        count = i32(record, 13)
        label_by_set[name] = read_strings([record], count, 12)
    end
    labels = [label_by_set[name] for name in sets]
    dims = dimension_count == 0 ? Int[] : length.(labels)
    total = dimension_count == 0 ? 1 : prod(dims)
    values = zeros(Float32, total)
    data = records[(2 + unique_count):end]
    if storage == "FULL"
        found = 0
        frame_count = i32(data[1], 5)
        for frame in 1:div(frame_count - 1, 2)
            record = data[1 + 2 * frame]
            available = div(length(record) - 8, 4)
            copied = min(available, total - found)
            copied > 0 && copyto!(values, found + 1, reinterpret(Float32, record[9:(8 + 4 * copied)]), 1, copied)
            found += copied
        end
        found == total || error("Incomplete array $coefficient")
    elseif storage == "SPSE"
        stored = i32(data[1], 5)
        found = 0
        for record in data[2:end]
            found >= stored && break
            entries = div(length(record) - 16, 8)
            index = reinterpret(Int32, record[17:(16 + 4 * entries)])
            value = reinterpret(Float32, record[(17 + 4 * entries):(16 + 8 * entries)])
            for k in 1:entries
                values[index[k]] = value[k]
            end
            found += entries
        end
        found == stored || error("Incomplete sparse array $coefficient")
    else
        error("Storage $storage of $coefficient is not supported")
    end
    shaped = dimension_count == 0 ? reshape(values, ()) : reshape(values, Tuple(dims))
    return coefficient, String.(sets), labels, shaped
end

"""
    read_har(path; strings_only=false) -> Vector{HarArray}

Every array of a header array file, in the order of the file; with `strings_only` those of texts alone.
"""
function read_har(path::AbstractString; strings_only::Bool=false)
    records = fortran_records(read(path))
    arrays = HarArray[]
    k = 1
    while k <= length(records)
        length(records[k]) == 4 || error("$path: expected a header name at record $k")
        header = strip(String(records[k]))
        meta = records[k + 1]
        kind = text(meta, 5, 6)
        storage = text(meta, 7, 10)
        longname = strip(text(meta, 11, 80))
        dims = [i32(meta, 85 + 4 * (d - 1)) for d in 1:i32(meta, 81)]
        j = k + 2
        while j <= length(records) && length(records[j]) != 4
            j += 1
        end
        body = records[(k + 2):(j - 1)]
        if strings_only && kind != "1C"
            # passed over
        elseif kind == "1C"
            push!(arrays, har_string(header, longname, read_strings(body, dims[1], dims[2])))
        elseif kind in ("2I", "2R")
            values = read_compact_numbers(body, kind, dims)
            push!(arrays, HarArray(header, longname, kind == "2I" ? :int : :real, "", String[], Vector{String}[], values))
        elseif kind in ("RE", "RL")
            coefficient, sets, labels, values = read_labelled_reals(body, storage, dims)
            push!(arrays, HarArray(header, longname, :real, coefficient, sets, labels, values))
        else
            error("$path: header $header has type $kind, which is not supported")
        end
        k = j
    end
    return arrays
end

# ---------------------------------------------------------------- writing

pad(s, width) = (b = Vector{UInt8}(codeunits(String(s))); length(b) > width && error("\"$s\" is longer than $width characters"); vcat(b, fill(UInt8(' '), width - length(b))))
bytes_of(x::Integer) = collect(reinterpret(UInt8, [Int32(x)]))
bytes_of(x::AbstractVector{<:Integer}) = collect(reinterpret(UInt8, Int32.(x)))
bytes_of(x::AbstractVector{Float32}) = collect(reinterpret(UInt8, x))
const BLANK = pad("", 4)

function put!(io, payload::Vector{UInt8})
    write(io, Int32(length(payload)))
    write(io, payload)
    write(io, Int32(length(payload)))
end

const VALUES_PER_RECORD = 7_500   # about 30 kB a record, as GEMPACK's own files
const STRINGS_PER_RECORD = 117

function write_strings(io, a::HarArray)
    width = max(12, maximum(length, a.values; init=0))
    width = width <= 12 ? 12 : 70
    count = length(a.values)
    put!(io, vcat(BLANK, pad("1C", 2), pad("FULL", 4), pad(a.longname, 70), bytes_of(2), bytes_of([count, width])))
    chunks = collect(Iterators.partition(1:max(count, 1), STRINGS_PER_RECORD))
    for (c, chunk) in enumerate(chunks)
        names = count == 0 ? UInt8[] : reduce(vcat, [pad(a.values[i], width) for i in chunk])
        put!(io, vcat(BLANK, bytes_of(length(chunks) - c + 1), bytes_of(count), bytes_of(count == 0 ? 0 : last(chunk)), names))
    end
end

function write_int(io, a::HarArray)
    v = a.values
    dims = ndims(v) == 1 ? [length(v), 1] : collect(size(v))
    length(dims) == 2 || error("$(a.header): integer arrays are written with two dimensions at most")
    put!(io, vcat(BLANK, pad("2I", 2), pad("FULL", 4), pad(a.longname, 70), bytes_of(2), bytes_of(dims)))
    put!(io, vcat(BLANK, bytes_of(1), bytes_of(dims), bytes_of([1, dims[1], 1, dims[2]]), bytes_of(vec(Int32.(v)))))
end

# The array is written in pieces of whole runs along one dimension, the way GEMPACK does: each piece
# is a record of index ranges followed by a record of values in column order.
function pieces(dims)
    n = length(dims)
    n == 0 && return [Int[]=>Int[]]
    d = n
    while d > 1 && prod(dims[1:(d - 1)]) > VALUES_PER_RECORD
        d -= 1
    end
    inner = prod(dims[1:(d - 1)]; init=1)
    run = max(1, div(VALUES_PER_RECORD, inner))
    outer = CartesianIndices(Tuple(dims[(d + 1):end]))
    result = Pair{Vector{Int},Vector{Int}}[]
    for o in outer, start in 1:run:dims[d]
        lo = vcat(ones(Int, d - 1), start, collect(Tuple(o)))
        hi = vcat(dims[1:(d - 1)], min(start + run - 1, dims[d]), collect(Tuple(o)))
        push!(result, lo => hi)
    end
    return result
end

function write_real(io, a::HarArray)
    v = Float32.(a.values)
    n = ndims(v)
    n <= 7 || error("$(a.header): more than seven dimensions")
    dims = collect(size(v))
    dims7 = vcat(dims, ones(Int, 7 - n))
    put!(io, vcat(BLANK, pad("RE", 2), pad("FULL", 4), pad(a.longname, 70), bytes_of(7), bytes_of(dims7)))
    order = unique(a.sets)
    info = vcat(BLANK, bytes_of(length(order)), bytes_of(1), bytes_of(n), pad(a.coefficient, 12), bytes_of(1))
    for s in a.sets
        info = vcat(info, pad(s, 12))
    end
    info = vcat(info, fill(UInt8('k'), n), bytes_of(zeros(Int, n + 1)))
    put!(io, info)
    for s in order
        labels = a.labels[findfirst(==(s), a.sets)]
        put!(io, vcat(BLANK, bytes_of(1), bytes_of(length(labels)), bytes_of(length(labels)), reduce(vcat, [pad(l, 12) for l in labels])))
    end
    parts = pieces(dims)
    put!(io, vcat(BLANK, bytes_of(2 * length(parts) + 1), bytes_of(7), bytes_of(dims7)))
    for (p, (lo, hi)) in enumerate(parts)
        ranges = Int[]
        for d in 1:7
            push!(ranges, d <= n ? lo[d] : 1, d <= n ? hi[d] : 1)
        end
        put!(io, vcat(BLANK, bytes_of(2 * (length(parts) - p + 1)), bytes_of(ranges)))
        block = n == 0 ? [v[]] : vec(v[(lo[d]:hi[d] for d in 1:n)...])
        put!(io, vcat(BLANK, bytes_of(2 * (length(parts) - p) + 1), bytes_of(block)))
    end
end

"""
    write_har(path, arrays)

Writes the arrays to a header array file, in the order given.
"""
function write_har(path::AbstractString, arrays::AbstractVector{HarArray})
    seen = Set{String}()
    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        for a in arrays
            h = uppercase(a.header)
            h in seen && error("Header $h appears twice")
            push!(seen, h)
            put!(io, pad(a.header, 4))
            if a.kind == :strings
                write_strings(io, a)
            elseif a.kind == :int
                write_int(io, a)
            elseif a.kind == :real && !isempty(a.sets) || (a.kind == :real && ndims(a.values) == 0)
                write_real(io, a)
            else
                error("$(a.header): a real array is written with its sets")
            end
        end
    end
    return path
end

end
