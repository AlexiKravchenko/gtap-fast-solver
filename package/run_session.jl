# The solver process of a session (..\session.jl): run.jl for one call after another.  It reads the arguments of a call
# from its standard input, one call a line, and ends when that is closed.
#
#   julia --project=<this folder> run_session.jl
using GTAPFastSolver
exit(GTAPFastSolver.run_session())
