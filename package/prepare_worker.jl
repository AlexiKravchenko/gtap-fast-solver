# The work behind ..\prepare.jl for a large database: the matrix of a closure assembled from the model and the
# database, and the factor of the matrix of the standard closure.  Two steps in two processes, so that the model
# compiler and the factor are never in memory together.  ..\prepare.jl starts them; by hand:
#
#   julia --threads=4 --project=<this folder> prepare_worker.jl assemble <model folder> <database folder> <scope file> <out folder>
#   julia --threads=4 --project=<this folder> prepare_worker.jl factor <scope file> <out folder> [single|double] [rows|columns] [folder of the factor]
#
# The steps themselves are in ..\scripts\gtap_prepare_steps.jl, which the solver package loads too: a small
# database is prepared through the package (prepare_run.jl), where the code of the model is compiled already.
#
# The solver's scripts are loaded as files here, not as the package: the stored pattern of the matrix
# (structure.jls) then names the solver's types in the way that both ways of starting a run can read.
using LinearAlgebra, SparseArrays, Serialization, SHA
using MKL, Pardiso

for name in ("gtap_condensed_eq4", "gtap_axt_reader", "gtap_axt_compiler", "gtap_har_state", "gtap_tab_compiler",
    "gtap_model_text", "gtap_tab_formula_codegen", "gtap_axt_native", "gtap_axs_reader", "gtap_axs_native", "gtap_native_condensed",
    "gtap_database_identity", "gtap_nonlinear_state", "gtap_pardiso_gmres", "gtap_model_folder")
    include(joinpath(@__DIR__, "..", "scripts", name * ".jl"))
end
using .GTAPNativeCondensed, .GTAPCondensedEQ4, .GTAPDatabaseIdentity, .GTAPNonlinearState, .GTAPPardisoGMRES
GTAPCondensedEQ4.set_pardiso_module!(Pardiso)

include(joinpath(@__DIR__, "..", "scripts", "gtap_prepare_steps.jl"))

if ARGS[1] == "assemble"
    exit(prepare_assemble(abspath.(ARGS[2:5])...))
elseif ARGS[1] == "factor"
    prepare_factor(abspath.(ARGS[2:3])..., ARGS[4:end]...)
    exit(0)
else
    error("use: assemble <model folder> <database folder> <scope file> <out folder>, or " *
          "factor <scope file> <out folder> [single|double] [rows|columns] [folder of the factor]")
end
