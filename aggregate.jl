# Aggregates a GTAP Data Base to fewer regions, sectors and endowments.  Julia only.
#
#   julia aggregate.jl --source C:\gtap\gtap12b --mapping my_10x10.agg --out C:\gtap\gtap12b_10x10
#       reads basedata.har, sets.har and default.prm of the source folder and writes the three files of the
#       aggregated database to the out folder, with a record of what was done (aggregation.json)
#   julia aggregate.jl --source C:\gtap\gtap12b --write-mapping my_10x10.agg
#       writes a mapping file that keeps every region, sector and endowment as it is: edit it, then aggregate
#
# Why: the full GTAP Data Base (about 160 regions x 65 sectors) needs a machine with 64 GB of memory and about
# 30 GB of disk for the prepared closure.  An aggregation to the regions and sectors a question needs prepares in
# a minute or two and runs in seconds on an ordinary laptop (aggregations\README.md has the measured sizes).
#
# The mapping file is one of GTAPAgg, as it is: the text form (.agg) or the header array file that GTAPAgg saves now
# (.agr); the GTAP Data Base comes with default.agg and default.agr.  The rules of the aggregation are those of GTAP's own
# aggregation programs; scripts\gtap_aggregate.jl lists them.

include(joinpath(@__DIR__, "launcher_common.jl"))
include(joinpath(@__DIR__, "scripts", "gtap_aggregate.jl"))
using .GTAPAggregate
using .GTAPAggregate.GTAPHarIO

const HERE = @__DIR__
const OPTIONS = ["source", "mapping", "out", "write-mapping", "version", "help"]

const HELP = """
julia aggregate.jl --source FOLDER --mapping FILE --out FOLDER     aggregate a GTAP Data Base
julia aggregate.jl --source FOLDER --write-mapping FILE            write a mapping file to start from

  --source FOLDER       the database to aggregate: basedata.har, sets.har, default.prm (GTAP model version 7)
  --mapping FILE        the aggregation: a file of GTAPAgg, .agr or .agg (layout: aggregations\\README.md)
  --out FOLDER          where to write the aggregated database (a new or empty folder)
  --write-mapping FILE  write a mapping file that keeps every element as it is, with its long name
  --version             print the version of the solver

Then prepare and run on the aggregated database as on any other (README, "Your own aggregation"):
  julia prepare.jl standard --scope FILE --db OUT_FOLDER --out WORK\\prepared\\NAME
"""

world_total(a) = sum(Float64, a.values)

function main(arguments)
    positional, options = read_options(arguments; flags=["help", "version"], known=OPTIONS)
    if haskey(options, "version")
        println("gtap-fast-solver ", solver_version(HERE))
        return 0
    end
    if haskey(options, "help") || isempty(arguments)
        print(HELP)
        return 0
    end
    isempty(positional) || error("unexpected argument $(positional[1]) (julia aggregate.jl --help)")
    source = one_path(options, "source", nothing)
    source === nothing && error("--source is required: the folder of the database to aggregate")
    isdir(source) || error("no folder $source")

    if haskey(options, "write-mapping")
        target = one_path(options, "write-mapping", nothing)
        isfile(target) && error("$target exists already (nothing is overwritten)")
        write_identity_agg(source, target)
        println("Wrote $target: every region, sector and endowment of $source kept as it is.")
        println("Edit the new names and the mapping lines, then: julia aggregate.jl --source $source --mapping $target --out FOLDER")
        return 0
    end

    mapping_file = one_path(options, "mapping", nothing)
    mapping_file === nothing && error("--mapping is required (or --write-mapping to make one)")
    isfile(mapping_file) || error("no mapping file at $mapping_file")
    out = one_path(options, "out", nothing)
    out === nothing && error("--out is required: the folder for the aggregated database")
    isdir(out) && !isempty(readdir(out)) && error("$out is not empty (nothing is overwritten)")

    started = time()
    mapping = read_agg_file(mapping_file)
    result = aggregate_database(source, mapping, out)
    kept = "aggregation" * (GTAPAggregate.is_header_array_file(mapping_file) ? ".agr" : ".agg")
    cp(mapping_file, joinpath(out, kept))

    # the flows of the database are summed, so their world totals must not change
    before = Dict(a.header => world_total(a) for a in read_har(database_file(source, "basedata.har")) if a.kind == :real && !isempty(a.sets))
    after = Dict(a.header => world_total(a) for a in read_har(joinpath(out, "basedata.har")) if a.kind == :real && !isempty(a.sets))
    worst = 0.0
    for (h, b) in before
        uppercase(h) == "DPSM" && continue
        worst = max(worst, abs(after[h] - b) / max(abs(b), 1.0))
    end
    worst < 1e-5 || error("world totals changed in the aggregation (largest relative change $worst)")

    seconds = seconds_since(started)
    record = JsonObject([
        "source" => source, "mapping" => mapping_file, "out" => out,
        "regions" => result.regions, "sectors" => result.sectors, "endowments" => result.endowments,
        "margin_commodities" => result.margins, "mobile" => result.mobile, "sluggish" => result.sluggish,
        "sector_specific" => result.fixed, "world_totals_largest_relative_change" => worst,
        "seconds" => seconds, "solver_version" => solver_version(HERE)])
    write_ascii(joinpath(out, "aggregation.json"), json(record; indent=2) * "\n")
    println("Aggregated $source to $(result.regions) regions x $(result.sectors) sectors x $(result.endowments) endowments in $seconds s.")
    println("  margin commodities: ", join(result.margins, ", "))
    println("  mobile: ", join(result.mobile, ", "), "; sluggish: ", join(result.sluggish, ", "),
        "; sector-specific: ", isempty(result.fixed) ? "none" : join(result.fixed, ", "))
    println("  world totals of every flow unchanged (largest relative change $(round(worst; sigdigits=2)))")
    println("Written to $out (basedata.har, sets.har, default.prm, aggregation.json, $kept).")
    return 0
end

if started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "aggregate.jl"))
end
