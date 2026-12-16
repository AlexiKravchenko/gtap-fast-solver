# The variables of the linear solver that Julia keeps in a box: assigned more than once and read by an inner function.  A
# loop over an array taken from such a variable runs a hundred times slower than it should, and nothing says so
# (docs\agents\ARCHITECTURE.md, "A variable assigned twice and read by an inner function").
#
#   julia --project=package tests\boxed_variables.jl
#
# Exit code 0: only the two that are known and harmless.
using GTAPFastSolver

function boxed_variables(from, part)
    found = Set{Symbol}()
    for name in names(from; all=true)
        occursin(part, String(name)) || continue
        value = getfield(from, name)
        value isa Function || continue
        for method in methods(value)
            code = Base.uncompressed_ir(method)
            for statement in code.code
                boxed = statement isa Expr && statement.head == :(=) && statement.args[2] isa Expr &&
                    statement.args[2].head == :call && statement.args[2].args[1] == GlobalRef(Core, :Box)
                boxed && push!(found, code.slotnames[statement.args[1].id])
            end
        end
    end
    return found
end
found = boxed_variables(GTAPFastSolver.GTAPPardisoGMRES, "gmres_right_pardiso")
println("variables in a box: ", isempty(found) ? "none" : join(sort!(collect(found)), ", "))
exit(issubset(found, [:extraction_vectors, :extraction_best_inner]) ? 0 : 1)
