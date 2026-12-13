const MKL_DOMAIN_PARDISO = Int32(4)

mutable struct MKLPardisoSolver <: AbstractPardisoSolver
    pt::Vector{Int}
    iparm::Vector{MklInt}
    mtype::MatrixType
    solver::Solver
    phase::Phase
    msglvl::MessageLevel
    maxfct::MklInt
    mnum::MklInt
    perm::Vector{MklInt}
end

function MKLPardisoSolver()
    if !(mkl_is_available())
        error("MKL is not available")
    end
    pt = zeros(Int, 64)
    iparm = zeros(MklInt, 64)
    mtype = REAL_NONSYM
    solver = DIRECT_SOLVER
    phase = ANALYSIS_NUM_FACT_SOLVE_REFINE
    msglvl = MESSAGE_LEVEL_OFF
    mnum = MklInt(1)
    maxfct = MklInt(1)
    perm = MklInt[]

    ps = MKLPardisoSolver(pt, iparm, mtype, solver,
                      phase, msglvl, maxfct, mnum, perm)
    return ps
end


show(io::IO, ps::MKLPardisoSolver) = print(io, string("$MKLPardisoSolver:\n",
                                  "\tMatrix type: $(MATRIX_STRING[get_matrixtype(ps)])\n",
                                  "\tPhase: $(PHASE_STRING[get_phase(ps)])"))

set_nprocs!(ps::MKLPardisoSolver, n::Integer) = set_nprocs_mkl!(n)
set_nprocs_mkl!(n::Integer) =
    ccall((:mkl_domain_set_num_threads, libmkl_rt), Cvoid, (Ptr{Int32}, Ptr{Int32}), Ref((Int32(n))), Ref(MKL_DOMAIN_PARDISO))
get_nprocs(ps::MKLPardisoSolver) = get_nprocs_mkl()
get_nprocs_mkl() =
    ccall((:mkl_domain_get_max_threads, libmkl_rt), Int32, (Ptr{Int32},), Ref(MKL_DOMAIN_PARDISO))

valid_phases(ps::MKLPardisoSolver) = keys(MKL_PHASES)
phases(ps::MKLPardisoSolver) = MKL_PHASES

function ccall_pardisoinit(ps::MKLPardisoSolver)
    if MklInt === Int64
        # mkl_rt exposes pardisoinit with the LP64 ABI even when the actual
        # solve uses pardiso_64. Initialize defaults in LP64, then widen them.
        iparm32 = zeros(Int32, 64)
        ccall((:pardisoinit, libmkl_rt), Cvoid,
              (Ptr{Int}, Ptr{Int32}, Ptr{Int32}),
              ps.pt, Ref(Int32(ps.mtype)), iparm32)
        ps.iparm .= Int64.(iparm32)
    else
        ccall((:pardisoinit, libmkl_rt), Cvoid,
              (Ptr{Int}, Ptr{MklInt}, Ptr{MklInt}),
              ps.pt, Ref(MklInt(ps.mtype)), ps.iparm)
    end
end

# (collector) While a thread is inside PARDISO, Julia's garbage collector cannot stop it, and it waits for the call
# to return: every other thread that needs memory collected stands still for as long, up to the time of one
# application of a factor (a third of a second for GTAP 12b; 3 seconds of a run in all).  With
# COLLECTOR_SAFE[] = true the call is marked as safe for the collector, which then goes ahead beside it: PARDISO
# touches no Julia object but the arrays it is handed, which Julia keeps alive and never moves.
# It is OFF.  Marked solves ran clean in a dozen full-database runs, and crashed a run three times out of three
# (an access violation in Julia's own tables) when they came together with two other things: products on several
# threads and a task taking directions into the store during the solves.  Each two of the three ran clean.  The
# cause was not found, so the marking of solves is not used; the reading of a stored factor, which happens once,
# before any solve, is still marked (gtap_condensed_eq4.jl).
const COLLECTOR_SAFE = Ref(false)
const PARDISO_POINTER = Ref{Ptr{Cvoid}}(C_NULL)

"The address of PARDISO in the library, looked up once in a process (not inside a marked call)."
function pardiso_pointer()
    PARDISO_POINTER[] == C_NULL && (PARDISO_POINTER[] = Libdl.dlsym(Libdl.dlopen(libmkl_rt), PARDISO_FUNC))
    return PARDISO_POINTER[]
end

function ccall_pardiso(ps::MKLPardisoSolver, N, nzval::Vector{Tv}, colptr, rowval,
                       NRHS, B::StridedVecOrMat{Tv}, X::StridedVecOrMat{Tv}) where {Tv}
    N = MklInt(N)
    colptr = convert(Vector{MklInt}, colptr)
    rowval = convert(Vector{MklInt}, rowval)
    resize!(ps.perm, size(B, 1))
    NRHS = MklInt(NRHS)

    ERR = Ref{MklInt}(0)
    if COLLECTOR_SAFE[]
        # everything the call is handed is made and turned into a pointer before the thread is marked, and kept
        # alive until it is unmarked: between the two marks no Julia object is made or looked up
        maxfct, mnum, mtype, phase = Ref(ps.maxfct), Ref(ps.mnum), Ref(MklInt(ps.mtype)), Ref(MklInt(ps.phase))
        rows, count, msglvl = Ref(N), Ref(NRHS), Ref(MklInt(ps.msglvl))
        pt, perm, iparm = ps.pt, ps.perm, ps.iparm
        right, left = Base.cconvert(Ptr{Tv}, B), Base.cconvert(Ptr{Tv}, X)
        entry = pardiso_pointer()
        GC.@preserve pt perm iparm maxfct mnum mtype phase rows count msglvl nzval colptr rowval right left ERR begin
            p_pt, p_perm, p_iparm = pointer(pt), pointer(perm), pointer(iparm)
            p_maxfct = Base.unsafe_convert(Ptr{MklInt}, maxfct)
            p_mnum = Base.unsafe_convert(Ptr{MklInt}, mnum)
            p_mtype = Base.unsafe_convert(Ptr{MklInt}, mtype)
            p_phase = Base.unsafe_convert(Ptr{MklInt}, phase)
            p_rows = Base.unsafe_convert(Ptr{MklInt}, rows)
            p_count = Base.unsafe_convert(Ptr{MklInt}, count)
            p_msglvl = Base.unsafe_convert(Ptr{MklInt}, msglvl)
            p_nzval, p_colptr, p_rowval = pointer(nzval), pointer(colptr), pointer(rowval)
            p_right, p_left = Base.unsafe_convert(Ptr{Tv}, right), Base.unsafe_convert(Ptr{Tv}, left)
            p_error = Base.unsafe_convert(Ptr{MklInt}, ERR)
            ptls = Core.getptls()
            state = ccall(:jl_gc_safe_enter, Int8, (Ptr{Cvoid},), ptls)
            ccall(entry, Cvoid,
                  (Ptr{Int}, Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt},
                   Ptr{MklInt}, Ptr{Tv}, Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt},
                   Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt}, Ptr{Tv}, Ptr{Tv},
                   Ptr{MklInt}),
                  p_pt, p_maxfct, p_mnum, p_mtype, p_phase,
                  p_rows, p_nzval, p_colptr, p_rowval, p_perm,
                  p_count, p_iparm, p_msglvl, p_right, p_left,
                  p_error)
            ccall(:jl_gc_safe_leave, Cvoid, (Ptr{Cvoid}, Int8), ptls, state)
        end
    else
        ccall((PARDISO_FUNC, libmkl_rt), Cvoid,
              (Ptr{Int}, Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt},
               Ptr{MklInt}, Ptr{Tv}, Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt},
               Ptr{MklInt}, Ptr{MklInt}, Ptr{MklInt}, Ptr{Tv}, Ptr{Tv},
               Ptr{MklInt}),
              ps.pt, Ref(ps.maxfct), Ref(ps.mnum), Ref(MklInt(ps.mtype)), Ref(MklInt(ps.phase)),
              Ref(N), nzval, colptr, rowval, ps.perm,
              Ref(NRHS), ps.iparm, Ref(MklInt(ps.msglvl)), B, X,
              ERR)
    end
    check_error(ps, ERR[])
end


function check_error(ps::MKLPardisoSolver, err::Integer)
    err != -1  || throw(PardisoException("Input inconsistent."))
    err != -2  || throw(PardisoException("Not enough memory."))
    err != -3  || throw(PardisoException("Reordering problem."))
    err != -4  || throw(PardisoPosDefException("Zero pivot, numerical fact. or iterative refinement problem."))
    err != -5  || throw(PardisoException("Unclassified (internal) error."))
    err != -6  || throw(PardisoException("Preordering failed (matrix types 11, 13 only)."))
    err != -7  || throw(PardisoException("Diagonal matrix is singular"))
    err != -8  || throw(PardisoException("32-bit integer overflow problem."))
    err != -9  || throw(PardisoException("Not enough memory for OOC."))
    err != -10 || throw(PardisoException("Error opening OOC files."))
    err != -11 || throw(PardisoException("Read/write error with OOC files."))
    err != -12 || throw(PardisoException("pardiso_64 called from 32-bit library"))
    return
end
