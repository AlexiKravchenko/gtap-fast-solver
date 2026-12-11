module GTAPModelFolder

"""
What a model folder holds: which pair of compiled files, and whether they were compiled from the model file and
the condensation file beside them.  Used by the launchers (prepare.jl, run_fast.jl) and by package\\prepare_worker.jl.
Needs GTAPAXTReader (gtap_axt_reader.jl) loaded first.  Kept apart from the reader so that the identity of
prepared folders, which includes the reader's code, stays what it was (11 December 2026).
"""

using ..GTAPAXTReader
const AR = GTAPAXTReader

"""
The two compiled files of a model folder, as `(table=..., statements=...)`, or `nothing` if the folder holds
neither pair.  TABLO writes `gtapv7.axt` and `gtapv7.axs` when it writes a program (option `wfp` of the
condensation file; needs a source-code licence of GEMPACK), and `gtapv7.gst` and `gtapv7.gss` when it prepares
the model for GEMSIM (option `pgs`; any licence, the free limited one included).  The solver reads the same model
from either pair: for the standard model the two pairs give it the same sets, layouts, formulas, blocks of the
matrix, backsolves and constant factors (checked 11 December 2026).  A folder with both pairs is refused, since
only one of them can come from the last compilation.
"""
function compiled_model_files(model_dir::AbstractString)
    pairs = (("gtapv7.axt", "gtapv7.axs"), ("gtapv7.gst", "gtapv7.gss"))
    found = [pair for pair in pairs if isfile(joinpath(model_dir, pair[1])) && isfile(joinpath(model_dir, pair[2]))]
    isempty(found) && return nothing
    length(found) == 1 || error("the model folder $model_dir holds both gtapv7.axt/gtapv7.axs and ",
        "gtapv7.gst/gtapv7.gss; keep the pair of the last compilation of the model and remove the other")
    table, statements = only(found)
    return (table=joinpath(model_dir, table), statements=joinpath(model_dir, statements))
end

"""
The model file and the condensation file from which TABLO compiled a table file (`.axt` or `.gst`), as TABLO
stored them in it (headers `TBFL` and `STFL`): `(tab=lines, sti=lines)`, or `nothing` if the file does not hold
them.
"""
function compiled_sources(path::AbstractString)
    bytes = read(path)
    records = AR._records(bytes)
    positions, _ = AR._outer_fields(bytes, records)
    haskey(positions, "TBFL") && haskey(positions, "STFL") || return nothing
    return (tab=AR._read_outer_1c(bytes, records, positions, "TBFL"),
        sti=AR._read_outer_1c(bytes, records, positions, "STFL"))
end

"A line as TABLO reads it: runs of spaces and tabs count as one space, those at the two ends not at all."
same_text(line) = strip(replace(line, '\0' => ' ', r"\s+" => " "))

"""
Stops with an error if the compiled files of a model folder were not compiled from its `gtapv7.tab` and
`gtapv7.sti` (TABLO keeps a copy of both in the table file; lines are compared without regard to spacing).
Returns `false`, with a note, if the table file holds no copy to compare with; `true` otherwise.
"""
function check_compiled_sources(model_dir::AbstractString, compiled)
    stored = compiled_sources(compiled.table)
    if stored === nothing
        println("note: ", basename(compiled.table), " holds no copy of the files it was compiled from; whether ",
            "it belongs to gtapv7.tab and gtapv7.sti of $model_dir cannot be checked")
        return false
    end
    for (name, lines) in (("gtapv7.tab", stored.tab), ("gtapv7.sti", stored.sti))
        on_disk = same_text.(readlines(joinpath(model_dir, name)))
        kept = same_text.(lines)
        while !isempty(on_disk) && isempty(on_disk[end]); pop!(on_disk); end
        while !isempty(kept) && isempty(kept[end]); pop!(kept); end
        on_disk == kept && continue
        line = something(findfirst(k -> k > length(kept) || k > length(on_disk) || kept[k] != on_disk[k],
            1:max(length(kept), length(on_disk))), 0)
        error(basename(compiled.table), " and ", basename(compiled.statements), " in $model_dir were not ",
            "compiled from the $name beside them (first difference at line $line).  Compile the model again ",
            "with TABLO after every change of gtapv7.tab or gtapv7.sti (model\\README.md).")
    end
    return true
end

export compiled_model_files, compiled_sources, check_compiled_sources

end
