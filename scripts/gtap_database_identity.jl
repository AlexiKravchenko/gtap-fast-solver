module GTAPDatabaseIdentity

# A prepared folder belongs to the database it was made from.  Its matrix, its factor and its guard (the equations held
# back for a commodity that a region does not export) follow the values of basedata.har and default.prm, its structure the
# elements of sets.har.  With other files a run would start from the wrong matrix and, worst, keep the guard of the old
# data.
#
# So the identifier of a prepared matrix is made of the digests of its three files.  It is in the description of the matrix
# (matrix\metadata.jls), in plain text in its mark of completion (matrix\artifact.complete) and in the description of the
# factor, which is refused when it has another one.  There is no record of the database beside these that could be missing,
# cut short or exchanged.  The launcher compares the identifier with the files of a run before it touches anything, and the
# solver does so again when it has loaded the matrix.
#
# The identifier says of which database a folder was made, not that its files are those that were made.  So the solver
# also compares the matrix itself, entry by entry, with the one that it works out from the files of the run
# (refuse_another_matrix, gtap_native_condensed.jl), and the guard in structure.jls with that matrix
# (refuse_another_guard).  That finds a file of another folder among them, and stands in for the digests that the
# identifier of a folder prepared before version 2.0.0 lacks (it has that of basedata.har alone).
#
# Julia's standard library only: the launchers load this file too.

using SHA

export database_identifier, refuse_another_database, prepared_identifier

const FILES = ("basedata.har", "default.prm", "sets.har")
const DIGESTS = Dict{Tuple{String,Float64,Int},String}()
const DIGESTS_LOCK = ReentrantLock()

"The SHA-256 of a file, worked out once in a process for a file as it stands."
function digest_of(path::AbstractString)
    key = (abspath(path), mtime(path), Int(filesize(path)))
    return lock(DIGESTS_LOCK) do
        get!(() -> open(io -> bytes2hex(sha256(io)), path, "r"), DIGESTS, key)
    end
end

"The identifier of a matrix that is made from these three files."
database_identifier(basedata, parameters, sets) =
    join((name * "=" * digest_of(path) for (name, path) in zip(FILES, (basedata, parameters, sets))), ";")

"The digests that an identifier has, by the name of the file: all three, that of basedata.har (an older folder), or none."
function digests_in(identifier::AbstractString)
    occursin(r"^[0-9a-f]{64}$", identifier) && return Dict("basedata.har" => String(identifier))
    found = Dict{String,String}()
    for part in eachsplit(identifier, ';')
        entry = match(r"^([a-z.]+)=([0-9a-f]{64})$", part)
        entry !== nothing && entry[1] in FILES && !haskey(found, entry[1]) || return Dict{String,String}()
        found[entry[1]] = entry[2]
    end
    return length(found) == length(FILES) ? found : Dict{String,String}()
end

"""
The identifier of a prepared matrix as its mark of completion has it, the first line of artifact.complete in the folder of
the matrix.  It has to be the one in the description of the matrix, which the solver reads (`described`): stops when the
two differ, since one of the files is then not of this folder.
"""
function prepared_identifier(matrix_folder::AbstractString, described=nothing)
    mark = joinpath(matrix_folder, "artifact.complete")
    identifier = String(strip(readline(mark)))
    described === nothing || identifier == described || error("The prepared folder $(dirname(matrix_folder)) has files of ",
        "another preparation in it: $mark is not the one that its matrix was written with.  Prepare the database into a new ",
        "folder (prepare.jl) and name that folder")
    return identifier
end

"""
    refuse_another_database(folder, identifier, basedata, parameters, sets) -> Bool

Stops when the folder was prepared from other files than these three, by the identifier of its matrix.  Returns whether the
identifier covers all three.
"""
function refuse_another_database(folder, identifier, basedata, parameters, sets)
    digests = digests_in(String(identifier))
    for (name, path) in zip(FILES, (basedata, parameters, sets))
        haskey(digests, name) || continue
        digest_of(path) == digests[name] || error("The prepared folder $folder was made from another database: $path is not ",
            "the $name it was prepared with.  Prepare this database into a new folder (prepare.jl) and name that folder, or ",
            "name the database the folder belongs to")
    end
    return length(digests) == length(FILES)
end

end
