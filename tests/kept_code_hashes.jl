# Code as written keeps its hashes: every piece of model code that earlier runs of a large database kept is hashed again
# with the code of now.  A piece with another hash is compiled again by every user of the full database.
#
#   julia --project=package tests\kept_code_hashes.jl <folder of kept code> [<another> ...]
#
# Pieces kept by a version before 1.0.1 do differ: the form of the code changed then.  Exit code 0: none differs.
using GTAPFastSolver, Serialization

function hashes(folders)
    pieces = differing = 0
    for folder in folders, package in filter(startswith("GTAPKept_"), readdir(folder))
        source = joinpath(folder, package, "src")
        for file in filter(endswith(".jls"), readdir(source))
            kept = deserialize(joinpath(source, file))
            form = hasproperty(kept, :form) ? kept.form : ""
            pieces += 1
            if GTAPFastSolver.GTAPGeneratedCode.hash_of(kept.origin, kept.code, form) != first(splitext(file))
                differing += 1
                println(joinpath(package, "src", file), ": another hash")
            end
        end
    end
    println(pieces, " pieces of kept code, ", differing, " with another hash")
    return pieces > 0 && differing == 0 ? 0 : 1
end
exit(hashes(ARGS))
