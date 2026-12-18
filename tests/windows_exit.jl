# julia tests/windows_exit.jl
# A Windows worker that exited with -1 used to give the launcher an InexactError at exit.
using Test

const ROOT = normpath(joinpath(@__DIR__, ".."))
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())

@testset "worker exit codes" begin
    for mode in ("plain", "compiled")
        code = raw"""
            if ARGS[1] == "compiled"
                pushfirst!(LOAD_PATH, joinpath(ARGS[2], "launcher"))
                using GTAPLauncher
                launch = GTAPLauncher.with_plain_errors
            else
                include(joinpath(ARGS[2], "launcher_common.jl"))
                launch = with_plain_errors
            end
            for status in (0, 1, 2, -1, typemax(Cint), typemin(Cint))
                @assert launch(() -> status, "test") == status
            end
            if Sys.iswindows()
                @assert launch(() -> 0xc0000005, "test") == -1073741819
            end
            exit(launch("test") do
                worker = run(ignorestatus(Cmd([ARGS[3], "--startup-file=no", "-e", "exit(-1)"])))
                println("worker exit ", worker.exitcode)
                worker.exitcode
            end)
        """
        out = IOBuffer()
        cmd = Cmd([JULIA, "--startup-file=no", "-e", code, mode, ROOT, JULIA])
        process = run(pipeline(ignorestatus(cmd); stdout=out, stderr=out))
        output = String(take!(out))
        expected = Sys.iswindows() ? 4294967295 : 255
        @test occursin("worker exit $expected", output)
        @test !occursin("InexactError", output)
        @test process.exitcode == expected
    end
end
