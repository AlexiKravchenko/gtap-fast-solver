# A run through the package: the same batch runner as scripts\run_gtap_gragg_condensed_batch.jl, same options.
#
#   julia --project=<this folder> run.jl --batch-manifest cases.csv [--option value ...]
using GTAPFastSolver
exit(GTAPFastSolver.run_batch(ARGS))
