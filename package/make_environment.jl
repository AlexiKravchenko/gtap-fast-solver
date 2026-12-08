# Writes Manifest.toml for the package in this folder: the package versions of the study's own Julia project,
# so that the solver runs on exactly the libraries it ran on before.  Nothing is downloaded (the versions are
# already installed, because the study's project uses them) and nothing in the study's folder is written.
#
#   julia --startup-file=no make_environment.jl <study's Julia project folder>
#
# run_fast.py calls this by itself when Manifest.toml is missing.
using Pkg, TOML

study = abspath(ARGS[1])
here = @__DIR__
manifest = TOML.parsefile(joinpath(study, "Manifest.toml"))
for entries in values(manifest["deps"]), entry in entries
    # A library kept beside the study's project (its PARDISO wrapper) is named there by a path relative to that
    # project.  The solver has its own copy of the wrapper (..\packages), and names it by a path relative to this
    # folder, so that the solver's folder can be moved or cloned; only if that copy is missing is the study's
    # wrapper named, by its full path.
    haskey(entry, "path") || continue
    own = joinpath(here, "..", "packages", basename(entry["path"]))
    entry["path"] = isdir(own) ? "../packages/" * basename(entry["path"]) : normpath(joinpath(study, entry["path"]))
end
open(joinpath(here, "Manifest.toml"), "w") do io
    TOML.print(io, manifest)
end
Pkg.offline(true)
Pkg.activate(here; io=devnull)
Pkg.resolve(; io=devnull)
wanted = TOML.parsefile(joinpath(study, "Manifest.toml"))["deps"]
written = TOML.parsefile(joinpath(here, "Manifest.toml"))["deps"]
for (name, entries) in written
    haskey(wanted, name) || continue
    ours, theirs = get(entries[1], "version", ""), get(wanted[name][1], "version", "")
    ours == theirs || error("$name would be version $ours here and is $theirs in the study's project")
end
println("environment written: ", length(written), " packages, versions as in ", study)
