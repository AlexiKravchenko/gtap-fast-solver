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
    if isempty(found)
        # no file of TABLO: the pair the solver made itself from the model file and the condensation file
        own = own_condensed_files(model_dir)
        return isfile(own.table) && isfile(own.statements) ? own : nothing
    end
    length(found) == 1 || error("the model folder $model_dir holds both gtapv7.axt/gtapv7.axs and ",
        "gtapv7.gst/gtapv7.gss; keep the pair of the last compilation of the model and remove the other")
    table, statements = only(found)
    return (table=joinpath(model_dir, table), statements=joinpath(model_dir, statements))
end

"""
The pair of files the solver writes when it condenses a model itself, from `gtapv7.tab` and `gtapv7.sti`, without
TABLO (gtap_tab_condenser.jl): `gtapv7.jct` in the place of TABLO's table file and `gtapv7.jcs` in the place of
its statements file, in the same layout.  They are used when the folder holds no pair of TABLO.
"""
own_condensed_files(model_dir::AbstractString) =
    (table=joinpath(model_dir, "gtapv7.jct"), statements=joinpath(model_dir, "gtapv7.jcs"))

"Was this pair made by the solver itself?"
is_own_condensation(compiled) = endswith(lowercase(compiled.table), ".jct")

"""
Is the pair the solver made itself still that of the model file and the condensation file beside it, and made by
the condensation of this version (`version`, a number the condensation stores in the table file under `JCVN`)?
"""
function own_condensation_current(model_dir::AbstractString, version::Integer)
    own = own_condensed_files(model_dir)
    isfile(own.table) && isfile(own.statements) || return false
    bytes = read(own.table)
    records = AR._records(bytes)
    positions, _ = AR._outer_fields(bytes, records)
    all(header -> haskey(positions, header), ("JCVN", "TBFL", "STFL")) || return false
    AR._read_outer_2i(bytes, records, positions, "JCVN") == Int32[version] || return false
    for (name, header) in (("gtapv7.tab", "TBFL"), ("gtapv7.sti", "STFL"))
        same_lines(readlines(joinpath(model_dir, name)), AR._read_outer_1c(bytes, records, positions, header)) ||
            return false
    end
    return true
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
Are two lists of lines the same text, as TABLO reads it?  Lines that already agree once the blanks at their right
end are cut are not looked at further (nearly all of them, and the comparison of 20,000 lines otherwise takes the
launcher most of a second); empty lines at the end do not count.
"""
function same_lines(first_lines, second_lines)
    one, two = collect(String, first_lines), collect(String, second_lines)
    blank = line -> all(character -> character == ' ' || character == '\t' || character == '\0', line)
    while !isempty(one) && blank(one[end]); pop!(one); end
    while !isempty(two) && blank(two[end]); pop!(two); end
    length(one) == length(two) || return false
    for index in eachindex(one)
        rstrip(one[index]) == rstrip(two[index]) && continue
        same_text(one[index]) == same_text(two[index]) || return false
    end
    return true
end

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

"""
    rename_folder(from, to; patience=120)

Gives a folder that was just written its name.  (It is here because both who need it load this file: prepare.jl and the steps
of the preparation, gtap_prepare_steps.jl.)  Windows renames no folder of which a program has a file open, and a virus
scanner or a backup reads new files for a while.  Julia's `mv` then copies the folder, 15 GB for the factor of GTAP 12b, and
stops at the removal of the first one.  Here the name is asked for again, for `patience` seconds; after that the folder
stays as it is, and the error says where.
"""
function rename_folder(from::AbstractString, to::AbstractString; patience=120.0)
    isdir(from) || error("no folder $from to rename")
    started = time()
    # the call behind Base.rename, which Julia 1.11 does not have in this form
    while ccall(:jl_fs_rename, Int32, (Cstring, Cstring), from, to) < 0
        ispath(to) && error("$to is there already: $from keeps its name")
        time() - started < patience || error("$from is complete, but it could not be renamed to $to: another program (a ",
            "virus scanner, a backup) has a file in it open.  Close that program and rename the folder")
        sleep(1.0)
    end
    return nothing
end

"Removes a folder with all that is in it, with the patience of rename_folder; stops when a file of it stays open."
function remove_folder(folder::AbstractString; patience=120.0)
    started = time()
    while ispath(folder)
        try
            rm(folder; recursive=true, force=true)
        catch problem
            problem isa Base.IOError || rethrow()
            time() - started < patience || error("$folder is not needed and could not be removed: another program (a virus ",
                "scanner, a backup) has a file in it open.  Close that program and delete the folder")
            sleep(1.0)
        end
    end
    return nothing
end

export compiled_model_files, compiled_sources, check_compiled_sources
export own_condensed_files, is_own_condensation, own_condensation_current

end
