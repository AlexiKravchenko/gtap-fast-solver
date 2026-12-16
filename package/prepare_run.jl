# The preparation of a small database through the package: the steps of prepare_worker.jl, with the same
# arguments, in a process that has the solver and the code of the standard model compiled.
#
#   julia --project=<this folder> prepare_run.jl small <model folder> <database folder> <scope file> <out folder> [single|double] [best|rows|columns] [folder of the factor]
#   julia --project=<this folder> prepare_run.jl assemble <model folder> <database folder> <scope file> <out folder>
#
# ..\prepare.jl starts it for a small database, with GTAP_GENERATED_CODE_GENERIC=1 in the environment.
using GTAPFastSolver
exit(GTAPFastSolver.prepare(ARGS))
