# Drafts a problem report for the GitHub issues of the solver, with the details needed to act on it.  Julia only.
#
#   julia report_issue.jl --command "julia run_fast.jl --name x ..." --error-file error.txt --run D:\gtap_work\runs\x
#   julia report_issue.jl --help
#
# Writes issue_report.md (or --out FILE) and prints a link that opens a new issue on GitHub with the report filled
# in.  Nothing is sent: the user reads the report, then submits it.  The report holds the versions, the machine,
# the command, the error, and the logs and settings of the run or prepared folder named; it never holds data of
# the database (only the number of regions, sectors and endowments), and the user's home folder and name are
# replaced by ~ and <user>.

include(joinpath(@__DIR__, "launcher_common.jl"))
include(joinpath(@__DIR__, "scripts", "gtap_har_io.jl"))
using .GTAPHarIO

const HERE = @__DIR__
const REPOSITORY = "https://github.com/AlexiKravchenko/gtap-fast-solver"
const OPTIONS = ["command", "error-file", "error", "run", "prepared", "paths", "title", "out", "version", "help"]
const URL_LIMIT = 7500               # characters of a link; GitHub refuses much longer ones

"Text of a file as PowerShell or a console may have written it: UTF-8 with or without a mark, or UTF-16."
function read_any_text(path)
    bytes = read(path)
    if length(bytes) >= 2 && bytes[1] == 0xff && bytes[2] == 0xfe            # UTF-16, little-endian (PowerShell 5)
        text = transcode(String, reinterpret(UInt16, bytes[3:(end - isodd(length(bytes) - 2))]))
    elseif length(bytes) >= 2 && bytes[1] == 0xfe && bytes[2] == 0xff        # UTF-16, big-endian
        text = transcode(String, ntoh.(reinterpret(UInt16, bytes[3:(end - isodd(length(bytes) - 2))])))
    else
        text = String(bytes)
        startswith(text, "\ufeff") && (text = text[nextind(text, 1):end])
    end
    return replace(text, "\r\n" => "\n", "\r" => "\n")
end

const HELP = """
julia report_issue.jl [--command TEXT] [--error-file FILE | --error TEXT] [--run FOLDER] [--prepared FOLDER]
                      [--paths FILE] [--title TEXT] [--out FILE]

  --command TEXT      the command that failed, as typed (in quotes)
  --error-file FILE   a file with the error output (or --error TEXT for a short message)
  --run FOLDER        the run folder, <work>\\runs\\<name>: its configuration, the end of its log, its accuracy
  --prepared FOLDER   a prepared folder, <work>\\prepared\\<name>: the end of its logs, its factor check
  --paths FILE        the settings file used (default paths.toml beside this file, if there is one)
  --title TEXT        the title of the issue (default: the first line of the error)
  --out FILE          where to write the report (default issue_report.md beside this file)

Writes the report and prints a link to a new GitHub issue with it filled in.  Nothing is sent.  Read the report
before submitting it; it holds no data of the database.
"""

function redact(text::AbstractString)
    out = String(text)
    home = homedir()
    for variant in unique([home, replace(home, '\\' => '/'), replace(home, '\\' => "\\\\")])
        isempty(variant) || (out = replace(out, variant => "~"))
    end
    user = get(ENV, "USERNAME", get(ENV, "USER", ""))
    length(user) >= 3 && (out = replace(out, Regex("\\b" * user * "\\b", "i") => "<user>"))
    return out
end

function tail(path, lines)
    isfile(path) || return "(no file $(basename(path)))"
    all_lines = split(read_lines_text(path), '\n')
    kept = all_lines[max(1, end - lines + 1):end]
    prefix = length(all_lines) > lines ? "... ($(length(all_lines) - lines) earlier lines left out)\n" : ""
    return prefix * join(kept, '\n')
end

block(text, kind="text") = "```$kind\n" * rstrip(text) * "\n```\n"

function git_state()
    try
        commit = strip(read(Cmd(`git rev-parse --short HEAD`; dir=HERE), String))
        changed = strip(read(Cmd(`git status --short`; dir=HERE), String))
        return isempty(changed) ? commit : "$commit, with local changes:\n" * changed
    catch
        return "(not a git checkout, or git not found)"
    end
end

function database_shape(folder)
    sets = joinpath(folder, "sets.har")
    isfile(sets) || return "(no sets.har in the database folder)"
    try
        arrays = Dict(a.header => a for a in read_har(sets))
        count(h) = haskey(arrays, h) ? string(length(arrays[h].values)) : "?"
        return "$(count("REG")) regions × $(count("COMM")) commodities × $(count("ENDW")) endowments"
    catch problem
        return "(sets.har could not be read: $(sprint(showerror, problem)))"
    end
end

function main(arguments)
    positional, options = read_options(arguments; flags=["help", "version"], known=OPTIONS)
    if haskey(options, "version")
        println("gtap-fast-solver ", solver_version(HERE))
        return 0
    end
    haskey(options, "help") && (print(HELP); return 0)
    isempty(positional) || error("unexpected argument $(positional[1]) (julia report_issue.jl --help)")

    error_text = if haskey(options, "error-file")
        path = one_path(options, "error-file", nothing)
        isfile(path) || error("no error file at $path")
        read_any_text(path)
    else
        one(options, "error", "")
    end
    command = one(options, "command", "")
    run = one_path(options, "run", nothing)
    prepared = one_path(options, "prepared", nothing)
    settings = one_path(options, "paths", isfile(joinpath(HERE, "paths.toml")) ? joinpath(HERE, "paths.toml") : nothing)
    first_line = replace(strip(first(split(strip(error_text) * "\n", '\n'))), r"^julia\s*:\s*" => "")
    title = one(options, "title", isempty(first_line) ? "Problem report" : first(first_line, 150))
    out = one_path(options, "out", joinpath(HERE, "issue_report.md"))

    io = IOBuffer()
    println(io, "## What happened\n\n<!-- In a sentence or two: what you ran, what you expected, what happened instead. -->\n")
    println(io, "## Command\n")
    print(io, block(isempty(command) ? "(not given)" : command, "powershell"))
    println(io, "\n## Error\n")
    print(io, block(isempty(error_text) ? "(not given)" : tail_text(error_text, 80)))
    println(io, "\n## Versions and machine\n")
    free = free_commit_gb()
    println(io, "- Solver: ", solver_version(HERE), " (git ", git_state(), ")")
    println(io, "- Julia: ", VERSION, "; threads ", Threads.nthreads(), "; CPU ", strip(Sys.cpu_info()[1].model),
        ", ", Sys.CPU_THREADS, " logical cores")
    println(io, "- System: ", Sys.KERNEL, " ", Sys.MACHINE, "; memory ", round(Sys.total_memory() / 2^30; digits=1),
        " GB", isfinite(free) ? ", free commit now $(round(free; digits=1)) GB" : "")
    if settings !== nothing && isfile(settings)
        println(io, "\n## Settings file ($(basename(settings)))\n")
        print(io, block(read_lines_text(settings), "toml"))
        try
            places = installation(HERE, settings)
            println(io, "\n- Database: ", database_shape(places.db))
            println(io, "- Model: ", model_label(places.model_dir, HERE))
        catch problem
            println(io, "\n- The settings file could not be read: ", sprint(showerror, problem))
        end
    end
    if run !== nothing
        println(io, "\n## Run folder\n")
        isdir(run) || println(io, "(no folder at $run)")
        config = joinpath(run, "configuration.json")
        isfile(config) && (println(io, "configuration.json:\n"); print(io, block(read_lines_text(config), "json")))
        println(io, "\nEnd of solve.log:\n")
        print(io, block(tail(joinpath(run, "solve.log"), 60)))
        accuracy = joinpath(run, "results", "collocation_accuracy.csv")
        isfile(accuracy) && (println(io, "\nresults\\collocation_accuracy.csv:\n"); print(io, block(read_lines_text(accuracy), "csv")))
    end
    if prepared !== nothing
        println(io, "\n## Prepared folder\n")
        isdir(prepared) || println(io, "(no folder at $prepared)")
        for name in ("factor_check.toml", "assemble.log", "factor.log")
            path = joinpath(prepared, name)
            isfile(path) || continue
            println(io, "\n$name (end):\n")
            print(io, block(tail(path, 40)))
        end
    end
    println(io, "\n---\n*Drafted by `report_issue.jl`. It holds no data of the GTAP Data Base; home folder and user",
        " name replaced. Please do not attach `basedata.har`, `sets.har` or `default.prm` of a licensed database.*")
    report = redact(String(take!(io)))
    # the part of the report that a link can carry: up to the settings, without the logs
    cut = something(findfirst("\n## Run folder", report), findfirst("\n## Prepared folder", report),
        (lastindex(report) + 1):lastindex(report))
    short = report[1:prevind(report, first(cut))]
    title = redact(title)
    write(out, report)

    query(text) = join(string(c) in ("-", "_", ".", "~") || isletter(c) && isascii(c) || isdigit(c) ? string(c) :
        join("%" .* string.(codeunits(string(c)); base=16, pad=2) .|> uppercase) for c in text)
    make_link(body) = "$REPOSITORY/issues/new?title=$(query(title))&labels=bug&body=$(query(body))"
    note = "\n## Logs\n\n<!-- The logs did not fit in the link: paste the rest of issue_report.md here, or " *
        "drag the file into this box to attach it. -->\n"
    whole = length(make_link(report)) <= URL_LIMIT
    link = whole ? make_link(report) : make_link(short * note)
    keep = length(short)
    while length(link) > URL_LIMIT && keep > 200          # cut the short part further until the link fits
        keep = div(keep * 3, 4)
        link = make_link(first(short, keep) * "\n...\n" * note)
    end
    println("Wrote the report to $out ($(length(report)) characters). Read it before submitting.")
    whole || println("The link carries the report without its logs: add them from the file (paste, or drag the file in).")
    println("To submit it, open this link in a browser (signed in to GitHub):")
    println(link)
    println("Or, with the GitHub CLI: gh issue create --repo AlexiKravchenko/gtap-fast-solver --title \"$title\" --body-file \"$out\"")
    return 0
end

tail_text(text, lines) = (all = split(text, '\n'); length(all) <= lines ? text :
    "... ($(length(all) - lines) earlier lines left out)\n" * join(all[(end - lines + 1):end], '\n'))

if started_as_script(@__FILE__)
    exit(with_plain_errors(() -> main(ARGS), "report_issue.jl"))
end
