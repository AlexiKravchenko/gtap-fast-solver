# Regression tests of gtap-fast-solver: faults that a review or a user found, each as a test that fails if the
# fault comes back.  Julia only and no licensed data: everything runs on the 3 x 3 example of the repository.
#
#   julia tests\regression.jl             all of them, about 40 minutes (the solver package must be built: any
#                                         call of a launcher builds it; several of the minutes compile the code
#                                         of changed models)
#   julia tests\regression.jl compare     only the tests whose name holds one of the words given
#
# Three test files stand beside this one and are run by it, each as it is run alone: stage_accuracy.jl,
# ams_behaviour.jl and windows_exit.jl.
#
# Exit code 0: every test passed.  The tests write into .work\regression inside the repository, which git
# ignores, and empty it first.  They are not the check of accuracy: that is the smoke test and the comparison
# with the reference setting (AGENTS.md).
#
# What is tested
#   comparison      compare_runs.jl does not pass a result that is not a number, an exact comparison in which the
#                   reference and its second run agree nowhere, a run compared with itself, or the parts of groups
#                   that both runs were asked for and that could not be compared; nor does it set differences aside
#                   because --settled names one of the two runs, or a run without the groups.  A run that lacks a file
#                   of results, or has one that is not complete or has a result twice, or a summary.csv that no run
#                   wrote, does not pass, nor do two
#                   runs of one model and one closure of which one has results that the other lacks; a variable is
#                   judged in its unit, which its name does not give away, and not at all when the two runs have it in
#                   different units; the files of the welfare decomposition are compared too, what is in per cent
#                   there as such; its tables are not written over the files that it compares
#   command files   a Shock, Swap or Subtotal statement the solver does not act on is refused with its line; so
#                   are a statement it does not know, one swallowed by another without its semicolon, a component
#                   shocked twice and a closure of its own in a scenario; every command file of the repository is
#                   read
#                   the shocks that an experiment of RunGTAP gives by a rule (target%, rate%, select, uniform) are written
#                   out for the database, with and without the file they name
#   path            a scenario has its own path of the shocks: one with groups does not move those run beside it
#   accuracy        an interval is swept on to a limit for refinement that is below the tolerance at which the solver
#                   takes an interval for settled; the summary of a run says of its intervals what the launcher says,
#                   without extra sweeps too; a program that starts the solver itself can have a run stopped at an
#                   interval above a limit, before anything of it is written, and a resumed run is held to the limit
#   welfare         a run says by how much the contributions in the welfare file miss EV, and why, when the model
#                   file is the reason
#   own model       a changed model is solved as its text says: the units its variables are declared in, its initial
#                   formulas, a formula behind the last equation, a Read behind the formula that gives the default, an
#                   equation that reads the equivalent variation; two indices over different sets are compared by
#                   their elements; what the solver cannot follow is refused with its
#                   line, a change of what it has of the standard model in its own code first of all; statements added
#                   as the guide says leave the welfare section as it is
#   groups          the parts of groups of shocks add up to the results, and are those of the reference setting,
#                   when a trade flow nearly vanishes; they are right when a price falls and recovers; the
#                   comparison of two runs takes in their parts, and knows a group by the shocks it takes
#   run folder      a run under an earlier run's name leaves nothing of the earlier run and takes nothing that is
#                   not the solver's; one that fails leaves the results of the earlier run where they can be found; a
#                   dry run removes nothing, whatever it finds, and makes nothing of a model; a
#                   folder that the solver did not write is left alone; what stops a call is found before any file
#                   is touched; an option that the database does not allow is refused in words; a run that ended
#                   waits beside the one in replaced_run until the next run of the name has its results
#   preparation     it touches nothing that the solver did not write, under whatever name of its own, and nothing that
#                   comes into its folder meanwhile; a factor that fails its check is not there for a
#                   run to take; one that passes takes its name though another program still reads a file of it, and
#                   is kept when it cannot; without a settings file it says what is missing; an error that the
#                   diagnosis does not know is given as it is; capital that the database makes neither mobile nor
#                   sluggish is refused in words
#   database        a prepared folder is refused for another basedata.har or default.prm than its own, one of an older
#                   version too, before anything of an earlier run is touched, and so is a folder with a file of another
#                   one in it; ESBQ of the database is used; arrays with
#                   their elements in another order than the sets are refused, and what the model file asserts is
#                   looked at
#   aggregation     a mapping that keeps every element leaves the flows and the parameters as they are, those of a
#                   commodity that is not traded too; a slip in an elasticity is refused, and so are arrays with their
#                   elements in another order than the sets
#   diagnosis       the runs of one call are looked at one by one, whatever their order, and so is a process that ends
#                   badly after its last run; a shock of -100 per cent is explained, a refusal in words passed on
#   behaviour check flows smaller than single precision holds are not taken for a gap; under a shock to the
#                   efficiency of imports (ams) the imports are checked in effective units, and a wrong shock shows;
#                   with ams made endogenous by a swap they are left out, and no gap is reported
#   launcher        the exit code of a solver process that ended with -1 is passed on; an ordinary call compiles
#                   little in the launcher process and writes nothing to the error stream; the launcher package
#                   builds without a word; the allowance for a first build of the solver package does not make
#                   a job a long one
#   session         a run in a session has the results that it has alone, whatever ran before it; a command that is refused
#                   and a run that stops do not end the session; a system that is not small gets a process of its own;
#                   another database, and a folder prepared again while the session is open, are read afresh; a
#                   command that follows the death of the solver process at once is run by another process; model
#                   code that a session is the first to compile is kept with its compiled methods
#   issue report    report_issue.jl withholds the base-year values that a diagnosis quotes

const REPO = normpath(joinpath(@__DIR__, ".."))
const WORK = joinpath(REPO, ".work", "regression")
const JULIA = joinpath(Sys.BINDIR, Base.julia_exename())
const EXAMPLE = joinpath(REPO, "example_3x3")
const SCOPE = joinpath(EXAMPLE, "scope_3x3.cmf")
const TMSFSE = joinpath(EXAMPLE, "tmsfse.cmf")
const UNIEUSSA = joinpath(EXAMPLE, "unieussa.cmf")
const PATHS = joinpath(WORK, "paths.toml")
const RUNS = joinpath(WORK, "work", "runs")

using Serialization, SHA
for name in ("gtap_command_file", "gtap_har_io", "gtap_har_state", "gtap_failure_diagnosis", "gtap_tab_compiler", "gtap_model_text",
        "gtap_axt_reader", "gtap_model_folder", "gtap_shock_rules")
    include(joinpath(REPO, "scripts", name * ".jl"))
end

struct Failed <: Exception
    message::String
end
expect(condition, message) = condition || throw(Failed(message))
const OUTCOMES = Tuple{String,String}[]

"One test: `body` returns, or throws with what went wrong."
function test(body, name)
    isempty(ARGS) || any(word -> occursin(lowercase(word), lowercase(name)), ARGS) || return nothing
    message = try
        body()
        ""
    catch problem
        problem isa Failed ? problem.message : first(sprint(showerror, problem), 600)
    end
    push!(OUTCOMES, (name, message))
    println(isempty(message) ? "  ok      " : "  FAILED  ", name, isempty(message) ? "" : "\n            " * message)
    flush(stdout)
    return nothing
end

"A launcher of the repository as a user calls it: (exit code, everything it printed)."
function call(script, arguments...)
    out = joinpath(WORK, "call_output.txt")
    command = Cmd(String[JULIA, "--startup-file=no", joinpath(REPO, script), string.(arguments)...])
    process = open(out, "w") do stream
        run(pipeline(ignorestatus(command); stdout=stream, stderr=stream))
    end
    return process.exitcode, read(out, String)
end

"The closing line of a launcher: its record."
closing(output) = something(findlast(startswith("{"), split(output, '\n')) === nothing ? nothing :
    split(output, '\n')[findlast(startswith("{"), split(output, '\n'))], "")

run_fast(name, scenario, extra...) = call("run_fast.jl", "--name", name, "--scenario", scenario, "--scope", SCOPE,
    "--paths", PATHS, extra...)

"The fields of a line of a CSV file.  One in quotation marks may hold commas; it keeps its marks."
function fields_of(line)
    found, field, quoted = String[], IOBuffer(), false
    for character in line
        character == '"' && (quoted = !quoted)
        character == ',' && !quoted ? push!(found, String(take!(field))) : print(field, character)
    end
    return push!(found, String(take!(field)))
end

"What the summary of a run says in the column of this name."
function summary_of(run_name, column)
    header, values = readlines(joinpath(RUNS, run_name, "results", "summary.csv"))
    return fields_of(values)[findfirst(==(column), fields_of(header))]
end

"A test file that stands beside this one, run as it is run alone: (exit code, everything it printed)."
function test_file(name; package=false)
    out = joinpath(WORK, "test_file_output.txt")
    command = Cmd(String[JULIA, "--startup-file=no", (package ? ["--project=" * joinpath(REPO, "package")] : String[])...,
        joinpath(REPO, "tests", name)])
    process = open(out, "w") do stream
        run(pipeline(ignorestatus(command); stdout=stream, stderr=stream))
    end
    return process.exitcode, read(out, String)
end

"The path of the shocks of each scenario in the case file of a call (its first name has the file)."
function paths_of(first_name)
    lines = split(read(joinpath(RUNS, first_name, "cases.csv"), String), r"\r?\n"; keepempty=false)
    return [String(match(r"shock-path=(\w+)", line).captures[1]) for line in lines[2:end]]
end

# the prepared folder of the example, made once for the tests that run the solver
const PREPARED = Ref(false)
"The text of a file of the solver between two of its passages, worked out in a module of its own: `get` of it is returned."
function from_source(file, first_words, words_after, get)
    source = read(joinpath(REPO, file), String)
    start = first(findfirst(first_words, source))
    return Core.eval(Module(), Meta.parse("begin\n" * source[start:(first(findnext(words_after, source, start)) - 1)] * "\n$get\nend"))
end

function prepared()
    PREPARED[] && return nothing
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS)
    expect(code == 0, "the preparation of the example failed:\n" * last(output, 1500))
    PREPARED[] = true
    return nothing
end

"A copy of the example database in `folder`, with one array of the file named scaled by 1.01."
function database_copy(folder; change=nothing)
    mkpath(folder)
    foreach(name -> cp(joinpath(EXAMPLE, name), joinpath(folder, name); force=true), ("basedata.har", "default.prm", "sets.har"))
    change === nothing && return folder
    arrays = GTAPHarIO.read_har(joinpath(folder, change))
    target = arrays[findfirst(array -> array.kind == :real && length(array.values) > 1 && any(!iszero, array.values), arrays)]
    target.values .*= 1.01
    GTAPHarIO.write_har(joinpath(folder, change), arrays)
    return folder
end

rm(WORK; recursive=true, force=true)
mkpath(WORK)
write(PATHS, "database = '$EXAMPLE'\nwork = '$(joinpath(WORK, "work"))'\n")
println("gtap-fast-solver, regression tests (", strip(read(joinpath(REPO, "VERSION"), String)), "; Julia ", VERSION, ")")

# ---------------------------------------------------------------------------------------------------- comparison

const HEADER = "variable,dim_count,dim1,dim2,dim3,dim4,value,integrated_log_percent,level_percent_change\n"
"A solution file with the values given for qo(food,ssa), qo(food,eu) and ev(ssa)."
function solution(name, qo_ssa, qo_eu, ev_ssa)
    path = joinpath(WORK, name * ".csv")
    write(path, HEADER * "qo,2,food,ssa,,,$qo_ssa,0,0\nqo,2,food,eu,,,$qo_eu,0,0\nev,1,ssa,,,,$ev_ssa,0,0\n")
    return path
end
compare(arguments...) = call("compare_runs.jl", arguments...)

test("comparison: two equal solutions pass") do
    code, output = compare(solution("a", 1.0, 2.0, 100.0), solution("b", 1.0, 2.0, 100.0))
    expect(code == 0 && occursin("no result outside the yardstick (3 compared)", output), "exit $code:\n$output")
    code, output = compare(solution("a", 1.0, 2.0, 100.0), solution("b", 1.0, 2.0, 100.0), "--tolerance", "exact")
    expect(code == 0, "exact, exit $code:\n$output")
end

test("comparison: a result that is not a number fails, by both measures and on either side") do
    good, finer = solution("good", 1.0, 2.0, 100.0), solution("finer", 1.0, 2.0, 100.0)
    for (label, bad, twin) in (("NaN", solution("bad", "NaN", 2.0, 100.0), solution("twin", "NaN", 2.0, 100.0)),
            ("Inf", solution("bad2", "Inf", 2.0, 100.0), solution("twin2", "Inf", 2.0, 100.0)),
            ("-Inf", solution("bad3", 1.0, 2.0, "-Inf"), solution("twin3", 1.0, 2.0, "-Inf")))
        for arguments in ((bad, good), (good, bad), (bad, good, "--tolerance", "exact"), (good, bad, "--tolerance", "exact"),
                (bad, good, "--tolerance", "exact", "--settled", finer), (bad, twin))
            code, output = compare(arguments...)
            expect(code == 1, "$label passed with exit $code for $(join(basename.(arguments), ' ')):\n$output")
            expect(occursin("not numbers", output), "$label: the output does not say that a result is not a number:\n$output")
        end
    end
end

test("comparison: an exact comparison in which the reference is settled nowhere fails") do
    run_values = solution("run", 1.0, 2.0, 100.0)
    reference = solution("reference", 1.0, 2.0, 100.0)
    moved = solution("moved", 1.5, 2.5, 150.0)
    code, output = compare(run_values, reference, "--tolerance", "exact", "--settled", moved)
    expect(code == 1 && occursin("agree in no result", output), "exit $code:\n$output")
    code, output = compare(run_values, reference, "--tolerance", "exact", "--settled", solution("finer", 1.0, 2.0, 100.0))
    expect(code == 0, "a settled reference that the run meets must pass; exit $code:\n$output")
    # a result the second run of the reference does not have is not settled
    write(joinpath(WORK, "short.csv"), HEADER * "qo,2,food,ssa,,,1.0,0,0\n")
    code, output = compare(solution("off", 1.0, 2.2, 100.0), reference, "--tolerance", "exact", "--settled",
        joinpath(WORK, "short.csv"))
    expect(code == 0 && occursin("in 2 results (2 of them the second run does not have)", output),
        "a result missing in the second run of the reference must count as not settled, and be said to be missing; " *
        "exit $code:\n$output")
end

# With one of the two as the second run of the reference, every difference counts as the reference's own.
test("comparison: the second run of the reference is not one of the two") do
    off, reference = solution("off", 1.0, 2.5, 100.0), solution("reference", 1.0, 2.0, 100.0)
    code, output = compare(off, reference, "--tolerance", "exact", "--settled", solution("finer", 1.0, 2.0, 100.0))
    expect(code == 1 && occursin("where they agree: 1 of 3", output), "exit $code:\n$output")
    for third in (off, reference)
        code, output = compare(off, reference, "--tolerance", "exact", "--settled", third)
        expect(code != 0 && occursin("names one of the two runs", output), "$(basename(third)) passed, exit $code:\n$output")
    end
end

test("comparison: outside the tolerances fails, and two files with nothing in common fail") do
    reference = solution("reference", 1.0, 2.0, 100.0)
    code, _ = compare(solution("far", 1.0, 2.5, 100.0), reference)
    expect(code == 1, "a gap of 0.5 in a percentage change passed the yardstick")
    code, _ = compare(solution("near", 1.0, 2.001, 100.0), reference)
    expect(code == 0, "a gap of 0.001 failed the yardstick")
    code, _ = compare(solution("near", 1.0, 2.001, 100.0), reference, "--tolerance", "exact")
    expect(code == 1, "a gap of 0.001 on 2 passed the exact tolerance")
    write(joinpath(WORK, "other.csv"), HEADER * "pm,2,food,ssa,,,1.0,0,0\n")
    code, output = compare(joinpath(WORK, "other.csv"), reference)
    expect(code == 1 && occursin("nothing compared", output), "exit $code:\n$output")
    code, output = compare(reference, reference)
    expect(code == 1 && occursin("one and the same run", output), "a run compared with itself passed, exit $code:\n$output")
end

# A solution file says by its columns whether a variable is a change or in per cent; the names of the standard model say
# what kind of change.  Another change has a unit that only the author of the model knows: a floor from its own size.
test("comparison: a variable of a model of one's own is judged in its unit") do
    "A solution file with one variable over two regions: the result, the sum of the rates, the percentage change."
    function one_variable(file, name, unit, values)
        rows = [unit == "change" ? (value, value, 100 * expm1(value / 100)) : (value, 100 * log1p(value / 100), value)
            for value in values]
        path = joinpath(WORK, file * ".csv")
        write(path, HEADER * join("$name,1,$region,,,,$(row[1]),$(row[2]),$(row[3])\n" for (region, row) in zip(("ssa", "eu"), rows)))
        return path
    end
    for (name, unit, first_values, second_values, passes, why) in (
            ("balancecopy", "change", (900.0, 1.0), (900.0, 1.05), true, "0.05 beside 900"),
            ("balancecopy", "change", (900.0, 1.0), (900.0, 1.5), false, "0.5 beside 900: a floor of 0.09"),
            ("myratio", "change", (0.02, 0.001), (0.02, 0.0011), false, "0.0001 beside 0.02: a floor of 0.000002"),
            ("del_taxcopy", "change", (900.0, 1.0), (900.0, 1.05), true, "a name that begins like a ratio of the standard model"),
            ("cntincome", "per cent", (50.0, 1.0), (50.0, 1.5), false, "half a point, under a name that begins like a contribution"),
            ("cntshare", "change", (0.02, 0.001), (0.02, 0.0011), false, "as myratio, under a name that begins like a contribution"),
            ("cnttotr", "change", (900.0, 1.0), (900.0, 1.5), true, "USD 0.5 million of a contribution of the standard model"),
            ("del_tbalry", "change", (0.02, 0.001), (0.02, 0.0011), false, "a ratio of the standard model"),
            ("del_tbal", "change", (900.0, 1.0), (900.0, 1.5), true, "USD 0.5 million of the standard model"))
        code, output = compare(one_variable("unit_1", name, unit, first_values), one_variable("unit_2", name, unit, second_values))
        expect(code == (passes ? 0 : 1), "$name, $why: exit $code:\n$output")
    end
end

# The unit of the run that was named first was taken, so that the verdict changed with the order of the two.
test("comparison: a variable that has another unit in each run is not compared, whichever is named first") do
    function one_variable(file, unit, values)
        rows = [unit == "change" ? (value, value, 100 * expm1(value / 100)) : (value, 100 * log1p(value / 100), value) for value in values]
        path = joinpath(WORK, file * ".csv")
        write(path, HEADER * "qo,2,food,ssa,,,1.0,0,0\n" *
            join("mine,1,$region,,,,$(join(row, ','))\n" for (region, row) in zip(("ssa", "eu"), rows)))
        return path
    end
    change, percent = one_variable("as_change", "change", (900.0, 1.0)), one_variable("as_percent", "per cent", (900.0, 1.05))
    for pair in ((change, percent), (percent, change))
        code, output = compare(pair...)
        expect(code == 1 && occursin("mine: a change in one of the two, in per cent in the other", output), "exit $code:\n$output")
        expect(occursin("(1 compared)", output), "the variable was compared all the same:\n$output")
    end
    mixed = joinpath(WORK, "mixed_units.csv")
    write(mixed, HEADER * "mine,1,ssa,,,,2.0,2.0,2.02\nmine,1,eu,,,,3.0,2.96,3.0\n")
    code, output = compare(mixed, change)
    expect(code == 2 && occursin("is not as the run wrote it", output), "rows of one variable in two units, exit $code:\n$output")
    write(mixed, HEADER * "mine,1,ssa,,,,2.5,2.0,2.02\n")
    code, output = compare(mixed, change)
    expect(code == 2 && occursin("neither the change nor the percentage change", output), "a result that is neither, exit $code:\n$output")
end

test("comparison: the lists of the standard model's changes are those of its file") do
    ratios, money, contributions = from_source("compare_runs.jl", "const RATIOS", "const EXACT_ABSOLUTE", "(RATIOS, MONEY, CONTRIBUTIONS)")
    changes = GTAPModelText.change_variables(GTAPTabCompiler.parse_tab_program_file(joinpath(REPO, "model", "gtapv7.tab")))
    expect(union(ratios, money, contributions) == changes, "in one only: " * join(symdiff(union(ratios, money, contributions), changes), ", "))
    expect(contributions == Set(filter(startswith("cnt"), changes)), "the contributions")
end

test("comparison: its tables are not written over a file that is compared") do
    first_file, second_file = solution("table_1", 1.0, 2.0, 100.0), solution("table_2", 1.0, 2.0, 100.0)
    for option in ("--out", "--cells")
        before = read(first_file, String)
        code, output = compare(first_file, second_file, option, first_file)
        expect(code == 2 && occursin("among the files that are compared", output) && read(first_file, String) == before,
            "$option, exit $code:\n$output")
    end
    configuration = joinpath(WORK, "configuration.json")
    write(configuration, "{}\n")
    for option in ("--out", "--cells")
        code, output = compare(first_file, second_file, option, configuration)
        expect(code == 2 && occursin("is not a table that this program wrote", output) && read(configuration, String) == "{}\n",
            "$option on another file, exit $code:\n$output")
    end
    table = joinpath(WORK, "table.csv")
    for _ in 1:2                                     # a table of before makes way
        code, output = compare(first_file, second_file, "--out", table)
        expect(code == 0 && isfile(table), "a table beside them, exit $code:\n$output")
    end
end

# ------------------------------------------------------------------------------------------------- command files

"What the strict reader says of a command file with this text: \"read\", or its message."
function reading(text)
    path = joinpath(WORK, "case.cmf")
    write(path, text)
    try
        GTAPCommandFile.shock_statements(path)
        GTAPCommandFile.swap_statements(path)
        GTAPCommandFile.subtotal_statements(path)
        occursin(r"exogenous"i, text) && GTAPCommandFile.exogenous_names(path)
        return "read"
    catch problem
        return sprint(showerror, problem)
    end
end

test("command files: statements of the form the solver reads are read") do
    for (label, text) in (
            "a plain shock" => "Shock tms(\"Food\",\"SSA\",\"EU\") = -10;\n",
            "a shock over three lines, in lower case" => "shock tms(\"Food\",\n   \"SSA\",\"EU\")\n = 1.5e-1 ;\n",
            "a shock of a variable without elements" => "Shock pfactwld = 2;\n",
            "a statement in a comment" => "! Shock tms(\"Food\",\"SSA\",\"EU\") = uniform 3;\nShock a(\"x\") = 1; ! Shock a(\"x\") = 2;\n",
            "swaps" => "Swap qe(\"land\",REG) = pefactreal(\"land\",REG);\nSwap cgdslack(\"lbn\") = qinv(\"lbn\");\n",
            "a subtotal" => "Shock tms(\"a\",\"b\",\"c\") = 1;\nSubtotal tms(COMM,\"b\",REG) txs = what the EU does ;\n",
            "an exogenous list" => "Exogenous pop\n  psaveslack pfactwld\n  tms ;\nRest endogenous ;\n",
            "a closure in two exogenous lists" => "Exogenous pop tms ;\nExogenous qe ;\nRest endogenous ;\n",
            "a description whose second line begins with the word Shock" =>
                "Verbal Description =\n  Shock to the tariffs of SSA (all goods) ;\nShock a(\"x\") = 1;\n",
            "a description with a semicolon inside a line" =>
                "Verbal Description =\n  Tariffs; what they bring.\n  Shock of the EU ;\nShock a(\"x\") = 1;\n",
            "a command file of GEMPACK, some of its words shortened" =>
                "Auxiliary files = gtapv7;\nfile GTAPDATA = basedata.har;\nMethod = Gragg; steps = 2 4 6;\nsol file = a;\n" *
                "XAC-retained %all;\ncheck-on-read elements = no;\nShock a(\"x\") = 1;\n")
        expect(reading(text) == "read", "$label was refused: " * reading(text))
    end
    shocks = GTAPCommandFile.shock_statements(UNIEUSSA)
    expect(length(shocks) == 6 && shocks[1].variable == "tms" && shocks[1].labels == ["Food", "SSA", "EU"] &&
        shocks[1].value == -11.537479, "the shocks of unieussa.cmf are not read as they stand")
end

test("command files: a statement the solver does not act on is refused, with its line") do
    for (label, text, wanted) in (
            ("uniform", "Shock tms = uniform -10;\n", "by a rule of GEMPACK (uniform)"),
            ("a shock file", "Shock pop = file pop.shk;\n", "by a rule of GEMPACK (file)"),
            ("no equals sign", "Shock tms(\"Food\",\"SSA\",\"EU\") -10;\n", "not a variable, an equals sign and a number"),
            ("no semicolon at the end of the file", "Shock tms(\"Food\",\"SSA\",\"EU\") = -10\n", "which no semicolon ends"),
            ("no semicolon between two shocks", "Shock a(\"x\") = 1\nShock b(\"y\") = 2;\n", "line 2 of"),
            ("a shock after a description without its semicolon", "Verbal Description = EU-Thailand\nShock a(\"x\") = 1;\n",
                "stands inside the statement that begins on line 1 (`Verbal Description = EU-Thailand`)"),
            ("a shock after a subtotal without its semicolon", "Subtotal tms = tariffs\nShock a(\"x\") = 1;\n", "stands inside"),
            ("a swap after a subtotal without its semicolon", "Subtotal tms = tariffs\nSwap cgdslack(\"lbn\") = qinv(\"lbn\");\n", "stands inside"),
            ("GEMPACK's additional shock", "ashock a(\"x\") = 1;\n", "GEMPACK's `ashock` statement"),
            ("GEMPACK's final level", "Final_level pcgds(\"eu\") = 1;\n", "GEMPACK's `final_level` statement"),
            ("GEMPACK's shock to a level", "percent_change a(\"x\") = 1;\n", "GEMPACK's `percent_change` statement"),
            ("a word misspelt", "Shok tms(\"Food\",\"SSA\",\"EU\") = -10;\n", "Is `Shock` meant?"),
            ("another, after a statement that is right", "Shock a(\"x\") = 1;\n\nSawp b(\"x\") = c(\"x\");\n", "line 3 of"),
            ("a word shortened", "Shoc tms(\"Food\",\"SSA\",\"EU\") = -10;\n", "write the word in full"),
            ("a closure with its word shortened", "Exog pop tms ;\nShock a(\"x\") = 1;\n", "write the word in full"),
            ("a shock without its word", "Shock a(\"x\") = 1;\n  b(\"x\") = 2;\n", "does not know this statement: `b(\"x\") = 2`"),
            ("text that is no statement", "Tariffs of the EU ;\nShock a(\"x\") = 1;\n", "does not know this statement"),
            ("a bracket that is not closed", "Shock tms(\"Food\",\"SSA\",\"EU\" = -10;\n", "line 1"),
            ("an element missing", "Shock tms(\"Food\",,\"EU\") = -10;\n", "an element is missing"),
            ("a value that is not a number", "Shock tms(\"Food\",\"SSA\",\"EU\") = ten;\n", "right-hand side is not a number"),
            ("the line of the statement", "! one\n\nShock a(\"x\") = 1;\nShock b(\"x\") = uniform 2;\n", "line 4"),
            ("a swap without its second side", "Swap qe(\"land\",REG) = ;\n", "does not read this Swap statement"),
            ("a swap without a semicolon", "Swap cgdslack(\"lbn\") = qinv(\"lbn\")\n", "which no semicolon ends"),
            ("a subtotal without an equals sign", "Subtotal tms the tariffs ;\n", "has no equals sign"),
            ("a list that runs into the next statement", "Exogenous pop tms\nRest endogenous ;\n", "`Rest`, which is not the name of a variable"),
            ("a part of a variable in the exogenous list", "Exogenous pop qo(\"food\",REG) ;\nRest endogenous ;\n", "not the name of a variable"),
            ("a closure from a file", "Exogenous pop ;\nRest endogenous ;\nModify closure from closure file a.cls ;\n", "GEMPACK's `modify closure` statement"),
            ("a closure the other way round", "Exogenous pop ;\nRest exogenous ;\n", "reads `Rest endogenous ;`"),
            ("an endogenous list", "Exogenous pop ;\nEndogenous qo ;\nRest endogenous ;\n", "not as an Endogenous list"))
        said = reading(text)
        expect(occursin(wanted, said), "$label: expected a message with \"$wanted\", got: $said")
    end
end

test("command files: a component shocked twice is refused, in a scenario; a scope file may name it twice") do
    twice = "Shock tms(\"Food\",\"SSA\",\"EU\") = 1;\nShock tms(\"food\",\"ssa\",\"eu\") = 2;\n"
    expect(occursin("lines 1 and 2", reading(twice)), "two shocks of one component were read: " * reading(twice))
    expect(occursin("lines 1 and 3", reading("Shock a(\"x\") = 5;\nShock b(\"y\") = 1;\nShock a(\"x\") = 0;\n")),
        "a second shock of zero was read")
    path = joinpath(WORK, "case.cmf")
    write(path, twice)
    expect(length(GTAPCommandFile.shock_statements(path; repeats=true)) == 1, "a scope file with a component twice")
    prepared()
    scope = joinpath(WORK, "scope_twice.cmf")
    write(scope, read(SCOPE, String) * "\nShock tms(\"Food\",\"SSA\",\"EU\") = 1;\n")
    code, output = call("prepare.jl", "standard", "--scope", scope, "--paths", PATHS, "--out",
        joinpath(WORK, "work", "prepared", "standard_twice"))
    expect(code == 0, "a scope file that names a component twice was not prepared, exit $code:\n" * last(output, 800))
end

test("command files: every command file of the repository is read") do
    count = 0
    for folder in ("example_3x3", "scenarios", "aggregations", "replication", "model"), (root, _, names) in walkdir(joinpath(REPO, folder))
        for name in names
            endswith(lowercase(name), ".cmf") || continue
            path = joinpath(root, name)
            GTAPCommandFile.shock_statements(path; repeats=true)
            GTAPCommandFile.swap_statements(path)
            GTAPCommandFile.subtotal_statements(path)
            count += 1
        end
    end
    expect(count >= 10, "only $count command files found")
end

test("command files: the launcher stops on a scenario with a component shocked twice, before any process") do
    prepared()
    scenario = joinpath(WORK, "twice.cmf")
    write(scenario, "Shock tms(\"Food\",\"SSA\",\"EU\") = 1;\nShock tms(\"Food\",\"SSA\",\"EU\") = 2;\n")
    code, output = run_fast("twice", scenario)
    expect(code != 0 && occursin("shock the same component", output), "exit $code:\n" * last(output, 800))
    expect(!isdir(joinpath(RUNS, "twice", "results")), "a run was started")
    write(scenario, "Shock tms(\"Food\",\"SSA\",\"EU\") = random 10;\n")
    code, output = run_fast("random", scenario)
    expect(code != 0 && occursin("does not read this Shock statement", output), "exit $code:\n" * last(output, 800))
    write(scenario, "Shok tms(\"Food\",\"SSA\",\"EU\") = -10;\n")
    code, output = run_fast("misspelt", scenario)
    expect(code != 0 && occursin("Is `Shock` meant?", output), "exit $code:\n" * last(output, 800))
    # a whole command file with a closure of its own, which the run would not have followed
    write(scenario, "Exogenous pop psaveslack pfactwld ;\nRest endogenous ;\nShock tms(\"Food\",\"SSA\",\"EU\") = -10;\n")
    code, output = run_fast("closure_of_its_own", scenario)
    expect(code != 0 && occursin("is not the closure of", output), "exit $code:\n" * last(output, 800))
    expect(!isdir(joinpath(RUNS, "closure_of_its_own", "results")), "a run was started")
end

# ------------------------------------------------------------------------------------------- the path of a scenario

# An experiment of RunGTAP as it is: its shocks by sets, of the file that RunGTAP works out from the database.
test("command files: an experiment of RunGTAP is taken as it is") do
    prepared()
    arrays = Dict(strip(array.header) => array for array in GTAPHarIO.read_har(joinpath(EXAMPLE, "basedata.har")))
    regions, goods = ["SSA", "EU", "ROW"], ["Food", "Mnfcs", "Svces"]
    power(c, s, d) = Float64(arrays["VMSB"].values[c, s, d]) / Float64(arrays["VCIF"].values[c, s, d])
    experiment(name, shocks) = (path = joinpath(mkpath(joinpath(WORK, "exp_" * name)), name * ".exp"); write(path, replace("""
        file gtapPARM = default.prm;
        Verbal Description =
        A test; of rules;
        Method = Gragg;
        Steps = 2 4 6;
        """ * read(SCOPE, String)[1:last(findfirst(r"Rest endogenous;"i, read(SCOPE, String)))] * "\n" * shocks, "\n" => "\r\n")); path)
    out(path) = (said = IOBuffer(); (GTAPCommandFile.shock_statements(GTAPShockRules.plain_command_file(path, EXAMPLE,
        joinpath(REPO, "model", "gtapv7.tab"); log=said)), String(take!(said))))
    place(list, name) = findfirst(==(lowercase(name)), lowercase.(list))
    at(shock) = (place(goods, shock.labels[1]), place(regions, shock.labels[2]), place(regions, shock.labels[3]))
    near(a, b) = abs(a - b) < 1e-9
    # the rate to a value, and by a proportion, without the file
    target = experiment("target", "Shock tms(COMM,REG,REG) = target% 0 from file tms.shk;\n")
    shocks, said = out(target)
    expect(!isempty(shocks) && all(shock -> near(shock.value, 100 * (1 / power(at(shock)...) - 1)), shocks), "target% 0")
    expect(length(shocks) == count(index -> power(Tuple(index)...) != 1, CartesianIndices((3, 3, 3))) &&
        occursin("tms.shk is not there", said), "target% 0: $(length(shocks)) shocks; $said")
    shocks, _ = out(experiment("ten", "Shock tms(NMRG,\"ssa\",\"EU\") = target% 10 from file tms.shk;\n"))
    expect(length(shocks) == 2 && all(shock -> near(power(at(shock)...) * (1 + shock.value / 100), 1.1), shocks), "target% 10: $shocks")
    shocks, _ = out(experiment("half", "Shock tms(COMM,\"SSA\",\"EU\") = rate% -50 from file tms.shk;\n"))
    expect(all(shock -> near(power(at(shock)...) * (1 + shock.value / 100) - 1, (power(at(shock)...) - 1) / 2), shocks), "rate% -50")
    # with the file, in the order of GEMPACK's text files: the rows of a matrix, then the next matrix
    values = [100.0 * c + 10 * s + d for c in 1:3, s in 1:3, d in 1:3]
    for order in ("row_order", "col_order", "")
        path = experiment("select" * order, "Shock tms(\"Mnfcs\",REG,\"EU\") = select from file own.shk;\n")
        listed = order == "col_order" ? vec(values) : [values[c, s, d] for d in 1:3 for c in 1:3 for s in 1:3]
        write(joinpath(dirname(path), "own.shk"), "! a comment\n 3 3 3 real $order ;\n" * join(listed, "\n") * " ! the last\n")
        shocks, _ = out(path)
        expect(length(shocks) == 3 && all(shock -> shock.value == values[at(shock)...], shocks), "select, $order: $shocks")
    end
    shocks, _ = out(experiment("others", "xSet MINE # two regions # (EU,ROW);\nShock aoall(\"Food\",MINE) = uniform 2;\n" *
        "Shock aoall(\"Mnfcs\",REG) = 1 0 3;\nShock pop(\"EU\") = 4;\n"))
    expect([(shock.labels, shock.value, shock.line) for shock in shocks] == [(["Food", "EU"], 2.0, shocks[1].line), (["Food", "ROW"], 2.0, shocks[1].line),
        (["Mnfcs", "SSA"], 1.0, shocks[1].line + 1), (["Mnfcs", "ROW"], 3.0, shocks[1].line + 1), (["EU"], 4.0, shocks[1].line + 2)], "the other forms: $shocks")
    for (name, statement, wanted) in (("set", "Shock tms(FOOD_COMM,REG,REG) = target% 0 from file tms.shk;", "FOOD_COMM is not a set"),
            ("file", "Shock tms(COMM,REG,REG) = select from file mine.shk;", "there is no file mine.shk"),
            ("element", "Shock tms(\"Cars\",REG,REG) = uniform 1;", "Cars is not an element of COMM"),
            ("tax", "Shock pop(REG) = target% 0 from file pop.shk;", "is not a power of a tax"),
            ("twice", "Shock pop(REG) = uniform 1;\nShock pop(\"EU\") = 2;", "shock the same component"),
            ("random", "Shock pop(REG) = random 1;", "does not read this Shock statement"))
        found = try out(experiment("bad_" * name, statement * "\n")); "taken" catch problem; sprint(showerror, problem) end
        expect(occursin(wanted, found) && occursin(r"lines? \d+ ", found), "$name: expected \"$wanted\", got: $found")
    end
    # and through the launchers, as scope and scenario: the results are those of the shocks written one by one
    folder = joinpath(WORK, "work", "prepared", "experiment")
    code, output = call("prepare.jl", "standard", "--scope", target, "--paths", PATHS, "--out", folder)
    expect(code == 0, "the preparation, exit $code:\n" * last(output, 1200))
    one_by_one = joinpath(WORK, "one_by_one.cmf")
    write(one_by_one, join("Shock $(shock.target) = $(shock.value);\n" for shock in first(out(target))))
    for (name, scenario) in ("experiment" => target, "one_by_one" => one_by_one)
        code, output = call("run_fast.jl", "--name", name, "--scenario", scenario, "--scope", target, "--paths", PATHS, "--standard", folder)
        expect(code == 0, "$name, exit $code:\n" * last(output, 1200))
    end
    files = [read(joinpath(RUNS, name, "results", "julia_integrated_solution.csv"), String) for name in ("experiment", "one_by_one")]
    expect(files[1] == files[2], "the experiment has other results than its shocks written one by one")
    expect(occursin("target.exp", read(joinpath(RUNS, "experiment", "configuration.json"), String)), "the configuration does not name the experiment")
end

test("path: a scenario with groups takes the level path, and does not move a scenario run beside it") do
    prepared()
    code, output = run_fast("p_alone", TMSFSE, "--dry-run")
    expect(code == 0, "dry run, exit $code:\n" * last(output, 800))
    expect(paths_of("p_alone") == ["geometric"], "TMSFSE alone: " * string(paths_of("p_alone")))
    code, output = call("run_fast.jl", "--name", "p_first", "p_second", "--scenario", TMSFSE, UNIEUSSA, "--scope", SCOPE,
        "--paths", PATHS, "--dry-run")
    expect(code == 0, "dry run of two, exit $code:\n" * last(output, 800))
    expect(paths_of("p_first") == ["geometric", "level"], "TMSFSE beside UniEUSSA: " * string(paths_of("p_first")))
    for (extra, wanted) in ((("--shock-path", "level"), ["level", "level"]), (("--welfare", "on"), ["level", "level"]),
            (("--shock-path", "geometric"), ["geometric", "geometric"]), (("--subtotals", "off"), ["geometric", "geometric"]))
        name = "p_" * replace(join(extra, "_"), "-" => "")
        code, output = call("run_fast.jl", "--name", name, name * "_2", "--scenario", TMSFSE, UNIEUSSA, "--scope", SCOPE,
            "--paths", PATHS, "--dry-run", extra...)
        expect(code == 0 && paths_of(name) == wanted, "with $(join(extra, ' ')): exit $code, " *
            (code == 0 ? string(paths_of(name)) : last(output, 600)))
    end
end

test("path: the results of a scenario are those it has alone, whatever runs beside it") do
    prepared()
    code, output = run_fast("alone", TMSFSE)
    expect(code == 0 && occursin("\"shock_path\": \"geometric\"", closing(output)), "alone, exit $code:\n" * last(output, 800))
    code, output = call("run_fast.jl", "--name", "beside", "groups", "--scenario", TMSFSE, UNIEUSSA, "--scope", SCOPE,
        "--paths", PATHS)
    record = closing(output)
    expect(code == 0, "two in one call, exit $code:\n" * last(output, 800))
    expect(occursin(r"\"name\": \"beside\", \"shock_path\": \"geometric\"", record) &&
        occursin(r"\"name\": \"groups\", \"shock_path\": \"level\"", record), "the record does not give each run its path:\n$record")
    code, output = compare(joinpath(RUNS, "beside"), joinpath(RUNS, "alone"), "--tolerance", "exact")
    expect(code == 0, "TMSFSE beside UniEUSSA differs from TMSFSE alone:\n" * last(output, 600))
    expect(isfile(joinpath(RUNS, "groups", "results", "subtotals.csv")) &&
        !isfile(joinpath(RUNS, "beside", "results", "subtotals.csv")), "the parts of groups are not with the run that has groups")
end

test("path: a comparison of runs on different paths of the shocks says so") do
    prepared()
    for (name, shock_path) in (("geometric", "geometric"), ("level", "level"))
        code, output = run_fast("path_" * name, TMSFSE, "--shock-path", shock_path)
        expect(code == 0, "exit $code:\n" * last(output, 800))
    end
    _, output = compare(joinpath(RUNS, "path_geometric"), joinpath(RUNS, "path_level"))
    expect(occursin("take different paths (geometric, level)", output), "no word of the two paths:\n" * output)
    cp(joinpath(RUNS, "path_level"), joinpath(RUNS, "path_level_twin"); force=true)
    code, output = compare(joinpath(RUNS, "path_level"), joinpath(RUNS, "path_level_twin", "results"))
    expect(code == 0 && !occursin("different paths", output), "two runs on one path are said to differ in it:\n" * output)
    expect(occursin("in the same 4 intervals", output), "no word that the intervals are the same:\n" * output)
    # a run that never settled confirms nothing, and the comparison says so
    expect(!occursin("needs refinement", output), "a settled run is said to need refinement:\n" * output)
    accuracy = joinpath(RUNS, "path_level_twin", "results", "collocation_accuracy.csv")
    lines = readlines(accuracy)
    column = findfirst(==("maximum_scaled_stage_residual"), split(lines[1], ','))
    fields = split(lines[end], ',')
    fields[column] = "0.2"
    write(accuracy, join(vcat(lines[1:end-1], join(fields, ',')), '\n') * '\n')
    _, output = compare(joinpath(RUNS, "path_level"), joinpath(RUNS, "path_level_twin"))
    expect(occursin("the second run needs refinement", output), "no word of the run that did not settle:\n" * output)
end

# ----------------------------------------------------------------------------------------------------- the groups

"A scenario file with tariffs of the EU on food and manufactures from SSA, each a group."
function two_tariffs(name, food, manufactures)
    path = joinpath(WORK, name * ".cmf")
    write(path, """
        Shock tms("Food","SSA","EU") = $food;
        Shock tms("Mnfcs","SSA","EU") = $manufactures;
        Subtotal tms("Food","SSA","EU") = the tariff on food ;
        Subtotal tms("Mnfcs","SSA","EU") = the tariff on manufactures ;
        """)
    return path
end

"The total and the parts of one row of subtotals.csv (`qxs,3,food,ssa,eu,`), and the largest gap of all rows in per cent."
function parts_of_run(name, row)
    wanted, largest, at = Float64[], 0.0, ""
    for line in Iterators.drop(eachline(joinpath(RUNS, name, "results", "subtotals.csv")), 1)
        fields = split(line, ',')
        values = parse.(Float64, fields[7:end])
        startswith(line, row) && (wanted = values)
        (startswith(line, "del_") || startswith(line, "cnt") || fields[1] in ("ev", "wev", "ev_alt", "wev_alt")) && continue
        gap = abs(values[1] - sum(values[2:end]))
        gap > largest && ((largest, at) = (gap, line))
    end
    return wanted, largest, at
end

# With tariffs of 900 and 300 per cent the food trade nearly vanishes (-99.996 per cent).  GEMPACK's parts of it, with
# 40, 60 and 80 steps in each of 40 subintervals: -107.0908 and 7.0944.  Parts weighted at the stages of the path
# alone were -101.7 and 6.5, 4.7 points short of the result.
test("groups: the parts add up when a trade flow nearly vanishes, and are GEMPACK's") do
    prepared()
    scenario = two_tariffs("vanishing", 900, 300)
    for (name, setting) in (("vanishing", "accurate"), ("vanishing_ref", "reference"))
        code, output = run_fast(name, scenario, "--welfare", "on", "--setting", setting)
        expect(code == 0, "$setting, exit $code:\n" * last(output, 800))
        said = parse(Float64, match(r"\"adding_up_gap_percent\": ([-0-9.eE]+)", closing(output)).captures[1])
        flow, largest, at = parts_of_run(name, "qxs,3,food,ssa,eu,")
        expect(largest < 1e-5, "$setting: the parts miss the result by $largest points in $at")
        expect(isapprox(said, largest; rtol=1e-6, atol=1e-12), "$setting: the run says $said, its file has $largest")
        setting == "reference" && expect(abs(flow[2] + 107.0908) < 0.02 && abs(flow[3] - 7.0944) < 0.02,
            "the parts of the food trade are $(flow[2]) and $(flow[3]); GEMPACK has -107.0908 and 7.0944")
    end
end

test("groups: the parts of a run are those of the reference setting") do
    prepared()
    scenario = two_tariffs("double", 200, 100)
    for (name, setting) in (("double", "accurate"), ("double_ref", "reference"))
        code, output = run_fast(name, scenario, "--welfare", "on", "--setting", setting)
        expect(code == 0, "$setting, exit $code:\n" * last(output, 800))
    end
    code, output = compare(joinpath(RUNS, "double"), joinpath(RUNS, "double_ref"))
    expect(occursin("part of a group of shocks", output), "the comparison leaves the parts out:\n" * output)
    expect(code == 0, "the run and its parts against the reference setting:\n" * output)
    expect(!occursin("the same 4 intervals", output), "4 and 8 intervals are said to be the same:\n" * output)
end

# An import subsidy of 95 per cent: in the last interval the linear system of a group needs more iterations than a solve
# is given.  It stopped the run, which goes through without groups.
test("groups: a group that is hard to solve for does not stop the run") do
    prepared()
    scenario = two_tariffs("subsidy", -95, -60)
    code, output = run_fast("subsidy", scenario, "--setting", "reference")
    expect(code == 0 && occursin("results by group of shocks", output), "exit $code:\n" * last(output, 1200))
    code, output = run_fast("subsidy_alone", scenario, "--setting", "reference", "--shock-path", "level", "--subtotals", "off")
    expect(code == 0, "without groups, exit $code:\n" * last(output, 800))
    code, output = compare(joinpath(RUNS, "subsidy"), joinpath(RUNS, "subsidy_alone"), "--tolerance", "exact")
    expect(code == 0 && occursin("only the first run has groups", output), "the results of the run are others with groups:\n" * output)
end

test("groups: the comparison of two runs takes in their parts, and does not pass when it cannot") do
    prepared()
    for name in ("parts_a", "parts_b")
        code, output = run_fast(name, UNIEUSSA)
        expect(code == 0, "exit $code:\n" * last(output, 800))
    end
    parts_a, parts_b = joinpath(RUNS, "parts_a"), joinpath(RUNS, "parts_b")
    code, output = compare(parts_a, parts_b)
    expect(code == 0 && occursin("(2148 compared)", output), "716 results and 2 x 716 parts, exit $code:\n$output")
    # one part moved by a point
    file = joinpath(parts_b, "results", "subtotals.csv")
    made = read(file)
    lines = readlines(file)
    place = findfirst(startswith("qo,2,food,ssa,"), lines)
    fields = split(lines[place], ',')
    fields[8] = string(parse(Float64, fields[8]) + 1.0)
    lines[place] = join(fields, ',')
    write(file, join(lines, '\n') * '\n')
    code, output = compare(parts_a, parts_b)
    expect(code == 1 && occursin("1 results outside the yardstick", output) && occursin("qo (group 1)", output),
        "a part that differs by a point passed, exit $code:\n$output")
    # nor does it when the second run of the reference has no groups: all parts would count as not settled
    code, output = run_fast("parts_none", UNIEUSSA, "--subtotals", "off", "--shock-path", "level")
    expect(code == 0, "without groups, exit $code:\n" * last(output, 800))
    code, output = compare(parts_a, parts_b, "--tolerance", "exact", "--settled", joinpath(RUNS, "parts_none"))
    expect(code == 1 && occursin("where they agree: 0 of 716", output) && occursin("group of shocks): 1 of 1432 outside", output),
        "a part that differs by a point passed beside a reference without groups, or counts as one that it agrees in, " *
        "exit $code:\n$output")
    write(file, made)
    # the same shocks under other words are the same groups
    groups = joinpath(parts_b, "results", "subtotal_groups.csv")
    write(groups, replace(read(groups, String), "tariffs" => "duties"))
    code, output = compare(parts_a, parts_b)
    expect(code == 0 && occursin("(2148 compared)", output), "groups with another description, exit $code:\n$output")
    # a run without groups: its results are compared, and the parts are said to be left out
    code, output = compare(parts_a, joinpath(RUNS, "parts_none"))
    expect(code == 0 && occursin("only the first run has groups", output) && occursin("(716 compared)", output),
        "one run without groups, exit $code:\n$output")
    # runs that were asked for parts and could not make them: both, or one
    for name in ("parts_failed_a", "parts_failed_b")
        cp(parts_a, joinpath(RUNS, name); force=true)
        foreach(file -> rm(joinpath(RUNS, name, "results", file)), ("subtotals.csv", "subtotal_groups.csv"))
        write(joinpath(RUNS, name, "results", "subtotals_summary.txt"), "results by group of shocks: not made; ...\n2")
    end
    for (first_run, second_run, wanted) in (("parts_failed_a", "parts_failed_b", "the first run could not make them"),
            ("parts_a", "parts_failed_b", "the second run could not make them"),
            ("parts_failed_a", "parts_a", "the first run could not make them"))
        code, output = compare(joinpath(RUNS, first_run), joinpath(RUNS, second_run))
        expect(code == 1 && occursin(wanted, output) && occursin("does not pass", output),
            "$first_run against $second_run passed or does not say why, exit $code:\n$output")
    end
end

# A file can be short because a run was stopped, a disk was full or a copy broke off.  The results that are left agree.
test("comparison: a run with a file that is not complete does not pass, and the file is named") do
    prepared()
    for name in ("whole", "short")
        code, output = run_fast(name, UNIEUSSA, "--welfare", "on")
        expect(code == 0, "exit $code:\n" * last(output, 800))
    end
    whole, short, also_short = joinpath(RUNS, "whole"), joinpath(RUNS, "short"), joinpath(RUNS, "also_short")
    code, output = compare(whole, short)
    expect(code == 0 && occursin("welfare and volume files, USD million", output), "two whole runs, exit $code:\n$output")
    results = joinpath(short, "results")
    lines_of(file) = readlines(joinpath(results, file))
    # the two files of the integrated reports, which need a region `usa`: made here from the run's own results, and the
    # option noted in its configuration
    for folder in (whole, short)
        rows = [split(line, ',') for line in lines_of("julia_integrated_solution.csv")]
        labels(variable, places) = [join(row[3:2+places], ',') for row in rows if row[1] == variable]
        write(joinpath(folder, "results", "qfe.csv"),
            "factor,activity,region,value\n" * join(label * ",1.5\n" for label in labels("qes", 3)))
        write(joinpath(folder, "results", "qxs.csv"),
            "commodity,source,pct\n" * join(label * ",2.5\n" for label in labels("qxw", 2)))
        configuration = joinpath(folder, "configuration.json")
        write(configuration, replace(read(configuration, String),
            "\"cge301-integrate-reports\": \"false\"" => "\"cge301-integrate-reports\": \"true\""))
    end
    code, output = compare(whole, short)
    expect(code == 0 && occursin("no result outside", output), "two whole runs with integrated reports, exit $code:\n$output")
    # every file that a run writes: either its absence stops the comparison, or it is one of those that hold no results
    without_results = ["behaviour_check.csv", "behaviour_check_summary.txt", "collocation_accuracy.csv",
        "collocation_convergence.csv", "integrated_solution_limitations.txt", "julia_gauss_updated.har",
        "nonlinear_passes.csv", "setup_timings.csv", "subtotals_summary.txt", "welfare_by_region.csv", "welfare_checks.csv",
        "welfare_summary.txt"]
    written = filter(!=("desktop.ini"), readdir(results))
    expect(issubset(without_results, written), "not written: $(join(setdiff(without_results, written), ", "))")
    for file in written
        path = joinpath(results, file)
        made = read(path)
        rm(path)
        code, output = compare(whole, short)
        passed = file in without_results
        expect(passed ? code == 0 : code != 0 && occursin(file, output),
            "$file taken away: exit $code, where the comparison was to $(passed ? "pass" : "fail and name it"):\n$output")
        write(path, made)
    end
    text(lines) = join(lines, '\n') * '\n'
    solution_file, parts_file = "julia_integrated_solution.csv", "subtotals.csv"
    rows = length(lines_of(solution_file)) - 1
    without_last_group = [join(split(line, ',')[1:end-1], ',') for line in lines_of(parts_file)]
    other_result = lines_of(parts_file)
    fields = split(other_result[20], ',')
    other_result[20] = join(vcat(fields[1:6], "12.5", fields[8:end]), ',')
    # The summary of a run that stopped before the end of the path.  The field is found by its name and not by the column
    # beside it: a quoted field holds commas, and a version of the solver may put a column between two others.
    complete = findfirst(==("continuation_complete"), fields_of(lines_of("summary.csv")[1]))
    unfinished = text([lines_of("summary.csv")[1], join([number == complete ? "false" : field
        for (number, field) in enumerate(fields_of(lines_of("summary.csv")[2]))], ',')])
    expect(complete !== nothing && unfinished != text(lines_of("summary.csv")),
        "the summary of a run has no continuation_complete that could be set to false")
    place = findfirst(==("welfare_decomposition"), split(lines_of("summary.csv")[1], ','))
    without_decomposition = text([lines_of("summary.csv")[1], join([number == place ? "false" : field
        for (number, field) in enumerate(split(lines_of("summary.csv")[2], ','))], ',')])
    welfare = GTAPHarIO.read_har(joinpath(results, "welfare.har"))
    har(arrays) = (path = joinpath(WORK, "arrays.har"); GTAPHarIO.write_har(path, arrays); read(path))
    for (file, left, wanted) in (
            (parts_file, text(lines_of(parts_file)[1:1]), "$rows of its $rows results have no row"),
            (parts_file, text(lines_of(parts_file)[1:301]), "$(rows - 300) of its $rows results have no row"),
            (parts_file, chop(text(lines_of(parts_file)); tail=4), "its last row is cut"),
            (parts_file, text(vcat(lines_of(parts_file)[1:40], "qo,2,food", lines_of(parts_file)[42:end])), "row 40 is cut"),
            (parts_file, text(without_last_group), "its columns are not those of 2 groups"),
            (parts_file, text(other_result), "is not of its solution file"),
            ("subtotal_groups.csv", text(lines_of("subtotal_groups.csv")[1:2]), "not complete: 1 of its 2 groups"),
            (solution_file, text(lines_of(solution_file)[1:201]), "it has 200 rows, and the run wrote $rows"),
            (solution_file, chop(text(lines_of(solution_file)); tail=4), "its last row is cut"),
            (solution_file, text(vcat(lines_of(solution_file)[1:40], "qo,2,food", lines_of(solution_file)[42:end])), "row 40 of"),
            ("summary.csv", unfinished, "stopped before the end of the path"),
            ("summary.csv", "name,value\nalpha,1\n", "is not as a run writes it: it does not say integrator"),
            ("summary.csv", replace(text(lines_of("summary.csv")), "welfare_decomposition" => "welfare_decompositoin"),
                "does not say welfare_decomposition"),
            ("summary.csv", without_decomposition, "made with --welfare on, and its summary.csv says"),
            ("welfare.har", read(joinpath(results, "welfare.har"))[1:5000], "cannot be read"),
            ("welfare.har", har(welfare[1:29]), "it has 29 of 30 arrays"),
            ("qfe.csv", text(lines_of("qfe.csv")[1:1]), "it has 0 of 45 rows"),
            ("qxs.csv", text(lines_of("qxs.csv")[1:end-1]), "it has 8 of 9 rows"))
        path = joinpath(results, file)
        made = read(path)
        left === nothing ? rm(path) : write(path, left)
        code, output = compare(whole, short)
        expect(code != 0 && occursin(wanted, output), "$file, '$wanted': exit $code:\n$output")
        # two runs that are short in the same way: nothing differs between them
        cp(short, also_short; force=true)
        code, output = compare(short, also_short)
        expect(code != 0 && occursin(wanted, output), "$file short in both runs, '$wanted': exit $code:\n$output")
        write(path, made)
    end
end

# The results that are left agree here too: a row of one region under the name of another was passed over, with every other
# result of its variable.
test("comparison: a file of a run that has a result twice, or a result that the other run lacks, does not pass") do
    prepared()
    for name in ("once", "twice")
        code, output = run_fast(name, UNIEUSSA)
        expect(code == 0, "exit $code:\n" * last(output, 800))
    end
    once, twice = joinpath(RUNS, "once"), joinpath(RUNS, "twice")
    code, output = compare(once, twice)
    expect(code == 0, "two runs of one scenario, exit $code:\n$output")
    solution_file, parts_file =
        (joinpath(twice, "results", name) for name in ("julia_integrated_solution.csv", "subtotals.csv"))
    made = Dict(file => read(file, String) for file in (solution_file, parts_file))
    doubled(text) = replace(text, "\nev,1,eu," => "\nev,1,ssa,")
    for (files, change, wanted, wanted_code) in (
            ((solution_file,), doubled, "has ev(ssa) twice", 2),
            ((parts_file,), doubled, "has ev(ssa) twice", 1),
            # a label that no region has, in both files of the run
            ((solution_file, parts_file), text -> replace(text, "\nev,1,eu," => "\nev,1,xx,"),
                "one has results that the other lacks (ev(", 1),
            # a whole variable under another name
            ((solution_file, parts_file), text -> replace(text, "\nev," => "\nve,"), "one has results that the other lacks", 1))
        foreach(file -> write(file, change(made[file])), files)
        for pair in ((once, twice), (twice, once))
            code, output = compare(pair...)
            expect(code == wanted_code && occursin(wanted, output), "'$wanted': exit $code:\n$output")
        end
        foreach(file -> write(file, made[file]), files)
    end
    # the solution file named by itself
    by_itself = joinpath(WORK, "doubled.csv")
    write(by_itself, doubled(made[solution_file]))
    code, output = compare(by_itself, once)
    expect(code == 2 && occursin("twice", output), "a solution file by itself, exit $code:\n$output")
    # under another closure a run has other results: said, and no reason to fail
    foreach(file -> write(file, replace(made[file], "\nev,1,eu," => "\nev,1,xx,")), (solution_file, parts_file))
    configuration = joinpath(twice, "configuration.json")
    write(configuration, replace(read(configuration, String),
        r"\"closure_sha256\": \"[0-9a-f]+\"" => "\"closure_sha256\": \"another\""))
    code, output = compare(once, twice)
    expect(code == 0 && occursin("found in one only", output), "runs of two closures, exit $code:\n$output")
end

test("comparison: runs with the welfare decomposition are compared in its files, those of the groups among them") do
    prepared()
    for name in ("decomposed", "decomposed_too")
        code, output = run_fast(name, UNIEUSSA, "--welfare", "on")
        expect(code == 0, "exit $code:\n" * last(output, 800))
    end
    decomposed, other = joinpath(RUNS, "decomposed"), joinpath(RUNS, "decomposed_too")
    code, output = compare(decomposed, other)
    expect(code == 0 && occursin("welfare and volume files, USD million", output), "exit $code:\n$output")
    # a value that the solution file does not have, in the welfare file of the second group
    path = joinpath(other, "results", "welfare_subtotal_2.har")
    made = read(path)
    arrays = GTAPHarIO.read_har(path)
    arrays[findfirst(array -> strip(array.header) == "A231", arrays)].values[1, 1, 2, 1, 1] += 50.0f0
    GTAPHarIO.write_har(path, arrays)
    code, output = compare(decomposed, other)
    expect(code == 1 && occursin("1 results outside the yardstick", output) && occursin("welfare_subtotal_2.har a231", output),
        "a value of a welfare file that differs by 50 passed, exit $code:\n$output")
    # what is in per cent has the floor of a percentage: each of these cells moved by half a point, or by US\$ 0.5 million
    path = joinpath(other, "results", "welfare.har")
    whole = read(path)
    for (header, element, outside) in (("A231", "taxrateb", true), ("A22P", "taxrateu", true), ("E1", "percent", true),
            ("F1", "p_save", true), ("A", "alloc_A1", false), ("F1", "ISbal", false))
        arrays = GTAPHarIO.read_har(path)
        table = arrays[findfirst(array -> strip(array.header) == header, arrays)]
        axis = findfirst(names -> element in strip.(names), table.labels)
        place = [dimension == axis ? findfirst(==(element), strip.(table.labels[axis])) : 1 for dimension in 1:ndims(table.values)]
        table.values[place...] += 0.5f0
        GTAPHarIO.write_har(path, arrays)
        write(joinpath(other, "results", "welfare_subtotal_2.har"), made)
        code, output = compare(decomposed, other)
        expect(code == (outside ? 1 : 0), "$element of $header moved by 0.5: exit $code:\n$output")
        write(path, whole)
    end
    path = joinpath(other, "results", "welfare_subtotal_2.har")
    arrays = GTAPHarIO.read_har(path)
    arrays[findfirst(array -> strip(array.header) == "A231", arrays)].values[1, 1, 2, 1, 1] += 50.0f0
    GTAPHarIO.write_har(path, arrays)
    # a run without the decomposition: said, and as the second run of the reference it judges nothing of these files
    code, output = run_fast("not_decomposed", UNIEUSSA, "--shock-path", "level")
    expect(code == 0, "without the decomposition, exit $code:\n" * last(output, 800))
    plain = joinpath(RUNS, "not_decomposed")
    code, output = compare(decomposed, plain)
    expect(code == 0 && occursin("only the first run has them", output), "one run without the decomposition, exit $code:\n$output")
    code, output = compare(decomposed, other, "--tolerance", "exact", "--settled", plain)
    expect(code == 1 && occursin(r"judged without the second run .*welfare files, per cent\): 1 of \d+ outside", output),
        "a reference without these files set a difference in them aside, exit $code:\n$output")
    write(path, made)
end

test("groups: a group is known by the shocks it takes, not by what it is called") do
    prepared()
    straight = two_tariffs("straight", 200, 100)
    # the same words and numbers of shocks, the two goods exchanged
    crossed = joinpath(WORK, "crossed.cmf")
    write(crossed, replace(read(straight, String), "Subtotal tms(\"Food\"" => "Subtotal tms(\"OTHER\"",
        "Subtotal tms(\"Mnfcs\"" => "Subtotal tms(\"Food\"") |> text -> replace(text, "OTHER" => "Mnfcs"))
    # the same shocks, named by a set
    by_set = joinpath(WORK, "by_set.cmf")
    write(by_set, replace(read(straight, String), "Subtotal tms(\"Food\",\"SSA\",\"EU\")" => "Subtotal tms(\"Food\",REG,\"EU\")"))
    for (name, scenario) in (("straight", straight), ("crossed", crossed), ("by_set", by_set))
        code, output = run_fast(name, scenario)
        expect(code == 0, "$name, exit $code:\n" * last(output, 800))
    end
    words(name) = [split(line, ',')[1:5] for line in readlines(joinpath(RUNS, name, "results", "subtotal_groups.csv"))]
    expect(words("straight") == words("crossed"), "the two scenarios were to differ in the shocks alone")
    code, output = compare(joinpath(RUNS, "straight"), joinpath(RUNS, "crossed"))
    expect(code == 1 && occursin("do not take the same shocks", output), "groups of other shocks passed for the same, exit $code:\n$output")
    code, output = compare(joinpath(RUNS, "straight"), joinpath(RUNS, "by_set"))
    expect(code == 0 && occursin("part of a group of shocks", output), "the same shocks named by a set, exit $code:\n$output")
end

# A price that falls within an interval and is back at its end: the whole change is zero however coarse the integration,
# and the parts of the fall and of the recovery are 3 per cent off when it stops at that.
test("groups: the parts are right when a price falls and recovers within an interval") do
    code = raw"""
        using GTAPFastSolver
        const S = GTAPFastSolver.GTAPSubtotals
        tableau = GTAPFastSolver.gauss_legendre_tableau(3)
        # the polynomial through the rates of the stages and its integral, by Newton's formula: nothing of the solver's
        c = tableau.c
        rate(k, s) = k[1] + (s - c[1]) * ((k[2] - k[1]) / (c[2] - c[1]) + (s - c[2]) *
            (((k[3] - k[2]) / (c[3] - c[2]) - (k[2] - k[1]) / (c[2] - c[1])) / (c[3] - c[1])))
        function by_hand(k, group, start, interval; steps=400_000)          # the middle of 400,000 steps
            log_percent, part, step = start, 0.0, 1.0 / steps
            for n in 1:steps
                s = (n - 0.5) * step
                move = interval * rate(k, s) * step
                part += exp((log_percent + move / 2) / 100) * interval * rate(group, s) * step
                log_percent += move
            end
            return part
        end
        worst = 0.0
        for (a, middle, start) in ((8000.0, 0.0, 0.0), (4000.0, 0.0, -150.0), (2000.0, 300.0, 40.0), (12000.0, -500.0, 0.0), (400.0, 0.0, 0.0))
            k, interval = [-a, middle, a], 0.25
            weights = zeros(1, 3)
            left = S.path_weights!(weights, [start], [[x] for x in k], interval, tableau.b, S.stage_polynomials(c), trues(1))
            left == 0 || error("not settled: $k")
            for group in ([-a, 0.0, 0.0], [0.0, middle, a], k)
                found, wanted = sum(weights[1, j] * group[j] for j in 1:3), by_hand(k, group, start, interval)
                global worst = max(worst, abs(found - wanted) / (1.0 + abs(wanted)))
            end
        end
        println("largest difference: ", worst)
        """
    output = read(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "--project=" * joinpath(REPO, "package"), "-e", code])), String)
    found = match(r"largest difference: ([-0-9.eE]+)", output)
    expect(found !== nothing && parse(Float64, found.captures[1]) < 1e-7, "the parts differ from those added up by hand: " * last(output, 600))
end

# ----------------------------------------------------------------------------------------------------------- welfare

"The sum of the seven contributions in the welfare file of a run, by region, and the regions in the order of the file."
function contributions_of(name)
    arrays = GTAPHarIO.read_har(joinpath(RUNS, name, "results", "welfare.har"))
    summary = arrays[findfirst(array -> strip(array.header) == "A", arrays)]
    return vec(sum(Float64.(summary.values); dims=2)), lowercase.(strip.(summary.labels[1]))
end

# The run gave the gap between EV and EV_ALT for the gap between EV and its parts: US$ 0.05 million where the seven
# contributions missed EV by 3,976 of 88,061.  The model file scales the contribution of ams by the exporter's factor;
# GEMPACK's welfare file has the same gap.
test("welfare: a run says by how much the contributions of the welfare file miss EV, and why") do
    scope = joinpath(WORK, "scope_ams.cmf")
    write(scope, read(SCOPE, String) * "\nShock ams(\"Mnfcs\",\"ROW\",\"EU\") = 1;\n")
    folder = joinpath(WORK, "work", "prepared", "standard_ams")
    code, output = call("prepare.jl", "standard", "--scope", scope, "--paths", PATHS, "--out", folder)
    expect(code == 0, "the preparation failed:\n" * last(output, 800))
    technology = joinpath(WORK, "technology.cmf")
    write(technology, read(TMSFSE, String) * "\nShock ams(\"Mnfcs\",\"ROW\",\"EU\") = 20;\n")
    for (name, scenario, explained) in (("tariff", TMSFSE, false), ("technology", technology, true))
        code, output = call("run_fast.jl", "--name", name, "--scenario", scenario, "--scope", scope, "--paths", PATHS,
            "--standard", folder, "--welfare", "on")
        expect(code == 0, "$name, exit $code:\n" * last(output, 800))
        said = parse(Float64, match(r"\"ev_against_contributions\": ([-0-9.eE]+)", closing(output)).captures[1])
        together, regions = contributions_of(name)
        rows = [split(line, ',') for line in readlines(joinpath(RUNS, name, "results", "welfare_by_region.csv"))]
        column(title) = [parse(Float64, row[findfirst(==(title), rows[1])]) for row in rows[2:end]]
        expect(lowercase.(first.(rows[2:end])) == regions, "the regions of welfare_by_region.csv")
        # (the welfare file is in single precision: a hundredth of a million on 100,000)
        gap = maximum(abs, column("ev") .- together)
        expect(abs(said - gap) < 0.05 && maximum(abs, column("ev_less_sum") .- (column("ev") .- together)) < 0.05,
            "$name: the run says $said; EV less the contributions of its welfare file is $gap")
        expect(occursin("import-augmenting technical change (ams)", output) == explained, "$name: the run is to " *
            (explained ? "say" : "leave out") * " that the model file scales ams by another factor:\n" * last(output, 1500))
        explained && expect(abs(gap - 3976) < 5, "the gap is $gap; in GEMPACK's welfare file it is 3976")
        # the last column of the solution file is a percentage: a change has none, and what stood there could be infinite
        lines = [split(line, ',') for line in readlines(joinpath(RUNS, name, "results", "julia_integrated_solution.csv"))[2:end]]
        expect(all(fields -> (fields[9] == "NaN") == startswith(fields[1], r"ev|wev|del_|cnt") &&
            (fields[9] == "NaN" || isfinite(parse(Float64, fields[9]))), lines), "$name: the column level_percent_change")
    end
end

# ------------------------------------------------------------------------------------------------------ own models

"A model folder: the standard model with `addition` above the comment that ends its equations; `change`: text replaced."
function model_folder(name, addition=""; change=nothing)
    tab = replace(read(joinpath(REPO, "model", "gtapv7.tab"), String), "\r\n" => "\n")
    if change !== nothing
        expect(count(first(change), tab) == 1, "the model file does not have the statement the test changes: $(first(change))")
        tab = replace(tab, change)
    end
    lines = split(tab, '\n')
    place = findfirst(line -> occursin("END OF GTAP model equations", line), lines) - 2
    folder = joinpath(WORK, "model_" * name)
    mkpath(folder)
    write(joinpath(folder, "gtapv7.tab"), join(vcat(lines[1:place-1], split(addition, '\n'), lines[place:end]), '\n'))
    cp(joinpath(REPO, "model", "gtapv7.sti"), joinpath(folder, "gtapv7.sti"); force=true)
    return folder
end

const ETAK = read(joinpath(EXAMPLE, "changed_model", "elastic_capital.tab"), String)

# The place for new statements in a model file lies inside the stretch of it that holds the welfare section: a model made
# as the guide says was taken for one that changes the section, and the welfare decomposition was refused.
test("own model: statements added as the guide says leave the welfare section the standard one") do
    scaling = "CNTtech_ams(c,s,d) = [0.01 * EVSCALFACT(s)]"
    for (name, wanted, folder) in (
            ("the standard model", true, model_folder("same")),
            ("the example of the guide", true, model_folder("guide", ETAK)),
            ("a coefficient of its own, made from one of the section", true, model_folder("own",
                "Coefficient (all,r,REG) MINE(r);\nFormula (all,r,REG) MINE(r) = 2 * EVSCALFACT(r);")),
            ("another equation for a contribution", true,
                model_folder("scaling"; change=scaling => replace(scaling, "(s)]" => "(d)]"))),
            ("an equation of the section taken away", false, model_folder("less";
                change=r"Equation E_CNTpop\b[^;]*;" => "")),
            ("another formula for a coefficient of the section", false, model_folder("factor",
                "Formula (all,r,REG) EVSCALFACT(r) = 1.0;")),
            ("another default for divisions by zero", false, model_folder("default", "Zerodivide default 1;")))
        expect(GTAPModelText.welfare_section_kept(joinpath(folder, "gtapv7.tab")) == wanted, "judged wrongly: $name")
    end
end

test("own model: what the solver cannot follow is refused, with its line") do
    expect(GTAPModelText.is_standard(joinpath(REPO, "model", "gtapv7.tab")) &&
        GTAPModelText.is_standard(joinpath(model_folder("comment", "! a comment !"), "gtapv7.tab")),
        "the standard model is not known as such")
    said(folder) = try
        GTAPModelText.check_model(joinpath(folder, "gtapv7.tab"))
        "taken"
    catch problem
        sprint(showerror, problem)
    end
    expect(said(model_folder("guide", ETAK)) == "taken", "the example of the guide: " * said(model_folder("guide", ETAK)))
    changed(name, change) = model_folder("changed_" * name; change=change)
    at_the_end(name, addition) = begin
        folder = model_folder(name)
        open(io -> write(io, "\n", addition, "\n"), joinpath(folder, "gtapv7.tab"), "a")
        folder
    end
    coefficient = "Coefficient (all,r,REG) X(r);\n"
    mine = "\nVariable (all,r,REG) mine(r);\nEquation E_mine (all,r,REG) mine(r) = y(r);\n"
    for (what, wanted, expression) in (("two indices compared", "equation E_mine: two indices are compared", "sum{s,REG, IF[s ne r, y(s)]}"),
            ("two conditions in one", "equation E_mine: \"in\" is provided for only as the whole condition",
                "sum{c,COMM, IF[c in MARG and VPP(c,r) > 0, qpa(c,r)]}"),
            ("an element that the model file does not list", "IF[r = \"ssa\", 1.0]", "sum{c,COMM, qpa(c,\"ssa\")}"),
            ("two variables multiplied", "equation E_mine: two variables are multiplied", "y(r) * p(r)"))
        code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--out", joinpath(WORK, "work", "prepared", "odd"),
            "--model-dir", model_folder("odd", "Variable (all,r,REG) mine(r);\nEquation E_mine (all,r,REG) mine(r) = $expression;"))
        expect(code != 0 && occursin(wanted, output), "$what, exit $code:\n" * last(output, 800))
    end
    # behind the last equation a file makes its reports, in which the solver has no part
    reports = "File NOTES # a file of my own #;\nCoefficient (all,r,REG) SHARE(r); (all,r,REG) TWICE(r);\n" *
        "Read SHARE from file NOTES header \"SHAR\";\nDisplay SHARE;\nFormula (all,r,REG) TWICE(r) = 2 * SHARE(r);\n" *
        "Write SHARE to file GTAPSUM header \"SHR1\"; TWICE to file GTAPSUM header \"SHR2\";\n"
    expect(said(model_folder("reports", mine * reports)) == "taken", "reports: " * said(model_folder("reports", mine * reports)))
    for (name, wanted, folder) in (
            ("a coefficient with an Update statement of its own", "X would keep its first value", model_folder("update",
                coefficient * "Formula (initial)(all,r,REG) X(r) = 1.0;\nUpdate (all,r,REG) X(r) = y(r);")),
            ("another Update statement for saving", "SAVE forward by the Update statement of the standard model",
                model_folder("save"; change=r"SAVE\(r\) = psave\(r\) \* qsave\(r\);" => "SAVE(r) = qsave(r);")),
            ("a levels variable", "linear variables and equations",
                model_folder("levels", "Variable (levels)(all,r,REG) X(r);" * mine)),
            ("a levels equation", "linear variables and equations",
                model_folder("levels_equation", "Equation (levels) E_X (all,r,REG) y(r) = y(r);")),
            ("a qualifier for all that follow", "qualifier (default=change)",
                model_folder("default_unit", "Variable (default=change);" * mine)),
            ("a formula and an equation in one", "each by itself",
                model_folder("both", "Formula & Equation E_X (all,r,REG) X(r) = y(r);")),
            ("two variables under one keyword", "begin with its keyword",
                model_folder("two", "Variable (all,r,REG) one(r); (all,r,REG) two(r);" * mine)),
            ("a complementarity", "no complementarities",
                model_folder("quota", "Complementarity (Variable = X, Lower_Bound = 0) COMP_X (all,r,REG) y(r);")),
            ("a misspelt equation", "is its keyword misspelt", model_folder("misspelt", replace(mine, "Equation" => "Equaton"))),
            ("a misspelt equation behind a report", "is its keyword misspelt", model_folder("misspelt_later",
                mine * reports * "Equaton E_more (all,r,REG) mine(r) = 2 * y(r);")),
            ("a misspelt variable", "is its keyword misspelt", model_folder("misspelt_variable",
                "Varable (change)(all,r,REG) mine(r);\nEquation E_mine (all,r,REG) mine(r) = y(r);")),
            ("a condensation in the model file", "takes the condensation from gtapv7.sti", model_folder("omit", mine * "Omit mine;")),
            ("a display that the reader takes for a formula", "cannot read it behind a Formula", model_folder("display",
                mine * "Coefficient (all,r,REG) TWICE(r);\nFormula (all,r,REG) TWICE(r) = 2 * INCOME(r);\nDisplay TWICE;")),
            ("a coefficient from another file", "from the file GTAPDATA",
                model_folder("file", coefficient * "Read X from file MYFILE header \"XX\";" * mine)),
            ("a coefficient without a value", "nothing gives it a value", model_folder("no_value", coefficient *
                "Variable (all,r,REG) mine(r);\nEquation E_mine (all,r,REG) mine(r) = X(r) * y(r);")),
            ("a formula for one of the data", "SAVE is one of the data",
                model_folder("datum", "Formula (initial)(all,r,REG) SAVE(r) = 1.01 * SAVE(r);" * mine)),
            ("the same behind the last equation", "SAVE is one of the data",
                model_folder("datum_late", mine * "Formula (initial)(all,r,REG) SAVE(r) = 1.01 * SAVE(r);")),
            # what the solver has of the standard model in its own code
            ("one of the data from another header", "the solver takes VDPP from where the standard model has it", changed("header",
                "VDPP from file GTAPDATA header \"VDPP\"" => "VDPP from file GTAPDATA header \"ZZPP\"")),
            ("one of the data from the parameters", "the solver takes VDPP from where the standard model has it", changed("parameter",
                "VDPP from file GTAPDATA header \"VDPP\"" => "VDPP from file GTAPPARM header \"ESBD\"")),
            ("a second Read for one of the data", "the solver takes VDPP from where the standard model has it",
                model_folder("second_read", "Read VDPP from file GTAPDATA header \"ZZPP\";" * mine)),
            ("a Read for one of the welfare coefficients", "gives it its first value by a Formula",
                model_folder("welfare_read", "Read INCOMEEV from file GTAPDATA header \"INEV\";" * mine)),
            ("the mobility of the endowments from another header", "the solver takes ENDOWFLAG from where", changed("flags",
                "ENDOWFLAG from file GTAPPARM header \"EFLG\"" => "ENDOWFLAG from file GTAPPARM header \"EFLX\"")),
            ("the regions from another header", "works out the set REG as the standard model", changed("regions",
                "read elements from file GTAPSETS header \"REG\"" => "read elements from file GTAPSETS header \"REGX\"")),
            ("another definition of a derived set", "works out the set NMRG as the standard model", changed("derived",
                "= COMM - MARG;" => "= COMM - COMM;")),
            ("another condition for the mobile endowments", "works out the set ENDWM as the standard model", changed("mobile",
                "ENDOWFLAG(e,\"mobile\") ne 0" => "ENDOWFLAG(e,\"fixed\") ne 0")),
            ("the types of mobility in another order", "works out the set ENDWT as the standard model", changed("types",
                "(mobile, sluggish, fixed)" => "(fixed, sluggish, mobile)")),
            ("one of the data over its sets in another order", "VDPP is declared over (COMM,REG)", changed("order",
                r"Coefficient \(ge 0\)\(all,c,COMM\)\(all,r,REG\)\s+VDPP\(c,r\)" => "Coefficient (ge 0)(all,r,REG)(all,c,COMM) VDPP(r,c)")),
            ("a price of an Update statement as a change", "PPD is declared over (COMM,REG), in per cent", changed("unit",
                r"Variable \(all,c,COMM\)\(all,r,REG\)\s+ppd\(c,r\)" => "Variable (change)(all,c,COMM)(all,r,REG) ppd(c,r)")),
            # sets of one's own
            ("a set made from others, in a sum", "cannot work out the elements", model_folder("set_sum",
                "Set GOODS = COMM - MARG;\nSubset GOODS is subset of COMM;\nVariable (all,r,REG) mine(r);\n" *
                "Equation E_mine (all,r,REG) mine(r) = sum{c,GOODS, pds(c,r)};")),
            ("a set read from the database, in a formula", "cannot work out the elements", model_folder("set_read", coefficient *
                "Set GOODS read elements from file GTAPSETS header \"MARG\";\nFormula (all,r,REG) X(r) = sum{c,GOODS, VPP(c,r)};" * mine)),
            ("a range of elements", "is not the name of an element", model_folder("range",
                "Set AGES (age1-age3);\nVariable (all,a,AGES) mine(a);\nEquation E_mine (all,a,AGES) mine(a) = ywld;")),
            ("a mapping", "no mappings between sets", model_folder("mapping", "Set BLOC (north, south);\nMapping R2B from REG to BLOC;" * mine)),
            # what else a text can say that the solver would have read otherwise
            ("a strong comment", "strong comments", model_folder("strong", "![[!\n" * mine * "!]]!")),
            ("a coefficient declared twice", "INCOME is declared already", model_folder("twice", "Coefficient (all,r,REG) INCOME(r);" * mine)),
            ("a formula for a name that is not declared", "no coefficient INCOM is declared", model_folder("not_declared",
                "Formula (all,r,REG) INCOM(r) = 5;" * mine)),
            ("an integer", "works in real numbers", model_folder("integer", "Coefficient (integer)(all,r,REG) X(r);" * mine)),
            ("a default for what is not zero over zero", "one default for a division by zero", model_folder("nonzero",
                "Zerodivide (nonzero_by_zero) default 5.0;" * mine)),
            ("a coefficient used before it has its values", "X has no values yet", model_folder("early", coefficient *
                "Coefficient (all,r,REG) Z(r);\nFormula (all,r,REG) Z(r) = X(r);\nFormula (all,r,REG) X(r) = 1.0;" * mine)),
            ("a coefficient that gets other values after its use", "X gets other values further down", model_folder("later", coefficient *
                "Coefficient (all,r,REG) Z(r);\nFormula (all,r,REG) X(r) = 1.0;\nFormula (all,r,REG) Z(r) = X(r);\n" *
                "Formula (all,r,REG) X(r) = 2.0;" * mine)),
            ("a coefficient made from itself at every point", "write Formula (initial)", model_folder("itself",
                "Formula (all,c,COMM)(all,r,REG) ESUBM(c,r) = 1.1 * ESUBM(c,r);" * mine)),
            ("a coefficient read twice", "ESUBD is read already", model_folder("read_twice",
                "Read ESUBD from file GTAPPARM header \"ESBM\";" * mine)),
            ("an equation behind the reports", "stands behind the reports of the model", at_the_end("behind", mine)))
        found = said(folder)
        expect(occursin(wanted, found), "$name: expected a message with \"$wanted\", got: $found")
        wanted == "nothing gives it a value" ||
            expect(occursin(r"^line \d+ of ", found), "$name: the message does not give the line: $found")
    end
    # a parameter from another header is the user's to choose, and so are reports behind the equations, mappings among them
    for (name, folder) in (("a parameter from another header", changed("other_parameter",
                "ESUBD from file GTAPPARM header \"ESBD\"" => "ESUBD from file GTAPPARM header \"ESBM\"")),
            ("a mapping in a report", model_folder("mapping_report", mine * "Set BLOC (north, south);\nMapping R2B from REG to BLOC;\n" *
                "Formula (initial)(all,r,REG) R2B(r) = 1;")))
        expect(said(folder) == "taken", "$name: " * said(folder))
    end
    # a set that the solver cannot fill is in nobody's way where nothing it solves uses it
    unused = "Set GOODS = COMM - MARG;\nSubset GOODS is subset of COMM;\n" * mine
    expect(said(model_folder("set_unused", unused)) == "taken", "a set that is not used: " * said(model_folder("set_unused", unused)))
    # a launcher says so before it makes anything of the model
    folder, out = joinpath(WORK, "model_update"), joinpath(WORK, "work", "prepared", "with_update")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--model-dir", folder, "--out", out)
    expect(code != 0 && occursin("would keep its first value", output), "exit $code:\n" * last(output, 800))
    expect(!isfile(joinpath(folder, "gtapv7.jct")) && !isdir(out), "something was made of it")
end

# An index that a coefficient has at another place took the first element of its set there, without a word.
test("own model: an index over the wrong set is refused, and none of the standard model") do
    sets = Dict("reg" => ["ssa", "eu", "row"], "comm" => ["food", "mnfcs", "svces"], "acts" => ["food", "mnfcs", "svces"],
        "marg" => ["svces"], "nmrg" => ["food", "mnfcs"], "endw" => ["land", "unsklab", "sklab", "capital", "natres"],
        "endwt" => ["mobile", "sluggish", "fixed"], "endwc" => ["capital"], "endwm" => ["unsklab", "sklab", "capital"],
        "endws" => ["land"], "endwf" => ["natres"], "endwms" => ["unsklab", "sklab", "capital", "land"],
        "demd" => ["land", "unsklab", "sklab", "capital", "natres", "food", "mnfcs", "svces"])
    said(folder) = try
        path = joinpath(folder, "gtapv7.tab")
        program = GTAPTabCompiler.parse_tab_program_file(path)
        GTAPModelText.check_indices(path, GTAPModelText.program_in_force(program, path, Set{String}()), sets)
        "taken"
    catch problem
        sprint(showerror, problem)
    end
    expect(said(joinpath(REPO, "model")) == "taken", "the standard model: " * said(joinpath(REPO, "model")))
    mine(formula) = "Coefficient (all,r,REG) X(r);\nFormula (all,r,REG) X(r) = $formula;\n" *
        "Variable (all,r,REG) mine(r);\nEquation E_mine (all,r,REG) mine(r) = X(r) * y(r);"
    for (name, wanted, formula) in (("two indices exchanged", "place 1 of VPP is for the set COMM", "sum{c,COMM, VPP(r,c)}"),
            ("an element of another set", "does not have the element ssa", "VPP(\"ssa\",r)"),
            ("an index too many", "VPP is declared over 2 sets and has 1 here", "VPP(r)"),
            ("a condition that does not hold it off", "place 1 of VTMD", "sum{c,COMM, VTMD(c,r)}"),
            ("an index in a sum of numbers", "the index c is used as a number", "sum{c,COMM, c + 1}"),
            ("an index compared with a number", "the index c is used as a number", "sum{c,COMM, IF[c = 1, VPP(c,r)]}"),
            ("an index above another", "the index c is used as a number", "sum{c,COMM, sum{d,COMM, IF[c > d, VPP(c,r)]}}"))
        found = said(model_folder("index", mine(formula)))
        expect(occursin(r"^line \d+ of ", found) && occursin(wanted, found), "$name: expected \"$wanted\", got: $found")
    end
    # the same in the condition of a formula and in that of an equation
    for (what, text) in ("a formula" => "Coefficient (all,c,COMM) X(c);\nFormula (all,c,COMM) X(c) = 0;\nFormula (all,c,COMM: c = 1) X(c) = 1;\n" *
                "Variable (all,c,COMM) mine(c);\nEquation E_mine (all,c,COMM) mine(c) = X(c) * ywld;",
            "an equation" => "Variable (all,c,COMM) mine(c);\nEquation E_mine (all,c,COMM: c > 1) mine(c) = ywld;")
        found = said(model_folder("index", text))
        expect(occursin("the index c is used as a number", found), "the condition of $what: got: $found")
    end
    held_off = "sum{c,COMM, IF[c in MARG, VTMD(c,r)]}"
    expect(said(model_folder("index", mine(held_off))) == "taken", "a condition that holds it off: " * said(model_folder("index", mine(held_off))))
end

# The places of two elements were compared, each in its own set: services, the one margin commodity, is the third commodity and
# the first margin, so that food was taken for it.  An initial formula was worked out by another part of the solver, rightly.
test("own model: two indices are the same when they stand for the same element") do
    forms = (("match", "sum{m,MARG, IF[c = m, 1, 0]}", (0, 0, 1)), ("turned", "sum{m,MARG, IF[m = c, 1, 0]}", (0, 0, 1)),
        ("other", "sum{m,MARG, IF[c ne m, 1, 0]}", (1, 1, 0)), ("plain", "sum{n,NMRG, IF[c = n, 1, 0]}", (1, 1, 0)),
        ("within", "sum{d,COMM, IF[c = d, 1, 0]}", (1, 1, 1)), ("both", "sum{m,MARG, IF[c = m and c ne \"food\", 2, 0]}", (0, 0, 2)))
    text = join("Coefficient (all,c,COMM) X$name$kind(c);\nFormula $(kind == "i" ? "(initial)" : "")(all,c,COMM) X$name$kind(c) = $formula;\n" *
        "Variable (change)(all,c,COMM) mine$name$kind(c);\n" *
        "Equation E_mine$name$kind (all,c,COMM) mine$name$kind(c) = X$name$kind(c) * y(\"ssa\");\n"
        for (name, formula, _) in forms for kind in ("i", "n"))
    folder, out = model_folder("indices", "Set ONE_REGION (ssa);\nSubset ONE_REGION is subset of REG;\n" *
        replace(text, "y(\"ssa\")" => "sum{r,ONE_REGION, y(r)}")), joinpath(WORK, "work", "prepared", "indices")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--model-dir", folder, "--out", out)
    expect(code == 0, "the preparation, exit $code:\n" * last(output, 1500))
    code, output = run_fast("indices", TMSFSE, "--standard", out, "--model-dir", folder)
    expect(code == 0, "exit $code:\n" * last(output, 1500))
    # value and sum of the rates: the one of a change, the other of a percentage
    found = Dict((fields[1], fields[3]) => parse.(Float64, fields[7:8]) for fields in
        (split(line, ',') for line in readlines(joinpath(RUNS, "indices", "results", "julia_integrated_solution.csv"))[2:end]))
    income = found[("y", "ssa")][2]
    for (name, formula, wanted) in forms, kind in ("i", "n"), (c, commodity) in enumerate(("food", "mnfcs", "svces"))
        value = found[("mine$name$kind", commodity)][1] / income
        expect(abs(value - wanted[c]) < 1e-6, "$formula$(kind == "i" ? ", initial" : "") is $value for $commodity, not $(wanted[c])")
    end
end

# Two equations that say the same, the second multiplied by two.  Their coefficients are zero before the simulation and not
# after its start; the variables were said to be held unchanged, came out as 9.9 and 20.7 per cent where income grows by
# 4.8, and the run ended with exit code 0.
test("own model: an equation whose coefficients start from zero and grow is refused in the run") do
    equations(kind) = """
        Coefficient (all,r,REG) BASEINC(r);
        Formula (initial)(all,r,REG) BASEINC(r) = INCOME(r);
        Coefficient (all,r,REG) GROWN(r);
        Formula (all,r,REG) GROWN(r) = INCOME(r) - BASEINC(r);
        Variable (all,r,REG) once(r);
        Variable (all,r,REG) twice(r);
        """ * (kind == "zero" ? """
        Equation E_once (all,r,REG) GROWN(r) * once(r) = GROWN(r) * y(r);
        Equation E_twice (all,r,REG) 2 * GROWN(r) * twice(r) = 2 * GROWN(r) * y(r);
        """ : """
        Equation E_once (all,r,REG) once(r) = y(r);
        Equation E_twice (all,r,REG) [BASEINC(r) + GROWN(r)] * twice(r) = INCOME(r) * y(r);
        """)
    for (kind, refused) in (("zero", true), ("divided", false))
        folder, out = model_folder("grows_" * kind, equations(kind)), joinpath(WORK, "work", "prepared", "grows_" * kind)
        code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--model-dir", folder, "--out", out)
        expect(code == 0, "$kind: the preparation, exit $code:\n" * last(output, 1500))
        for setting in ("accurate", "reference")
            code, output = run_fast("grows_" * kind, TMSFSE, "--standard", out, "--model-dir", folder, "--setting", setting)
            results = joinpath(RUNS, "grows_" * kind, "results")
            if refused
                expect(code != 0 && occursin(r"the equation of (once|twice)\(\w+\) has no coefficient at the start of the run", output),
                    "$kind, $setting, exit $code:\n" * last(output, 1500))
                expect(!isfile(joinpath(results, "summary.csv")), "$kind, $setting: the run has results")
            else
                expect(code == 0, "$kind, $setting, exit $code:\n" * last(output, 1500))
                found = Dict((fields[1], fields[3]) => parse(Float64, fields[7]) for fields in
                    (split(line, ',') for line in readlines(joinpath(results, "julia_integrated_solution.csv"))[2:end]))
                for name in ("once", "twice"), region in ("ssa", "eu", "row")
                    expect(abs(found[(name, region)] - found[("y", region)]) < 1e-4,
                        "$setting: $name($region) is $(found[(name, region)]), income $(found[("y", region)])")
                end
            end
        end
    end
end

# The gap is of that equation; it was put down to the accounts of the database.
test("own model: another equation for a contribution to EV is named where the contributions miss it") do
    model = model_folder("population"; change=r"(Equation E_CNTpop\b[^;]*)(?=;)" => s"\1 + 0.01 * EVSCALFACT(r) * INCOME(r) * y(r)")
    folder = joinpath(WORK, "work", "prepared", "population")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--model-dir", model, "--out", folder)
    expect(code == 0, "the preparation failed:\n" * last(output, 800))
    code, output = run_fast("population", TMSFSE, "--standard", folder, "--model-dir", model, "--welfare", "on")
    expect(code == 0 && occursin("other equations than the standard model (E_CNTpop)", output) &&
        !occursin("accounts of a region", output), "another equation for a contribution, exit $code:\n" * last(output, 1500))
end

# With the solver before: the formula behind the last equation passed over, where the guide puts new statements; the default
# left in the place of what was read; the values before the simulation moving with the simulation, since the two
# coefficients that read one header had one array.  GEMSIM 12.2 has the results of a database with the elasticity changed.
test("own model: reads and formulas count in the order of the file, wherever they stand") do
    parameters = joinpath(WORK, "db_more_elastic")
    database_copy(parameters)
    arrays = GTAPHarIO.read_har(joinpath(parameters, "default.prm"))
    named(header) = arrays[findfirst(array -> strip(array.header) == header, arrays)]
    substitution = copy(named("ESBD").values)
    named("ESBM").values .*= 1.1f0
    GTAPHarIO.write_har(joinpath(parameters, "default.prm"), arrays)
    prepare_and_run(name, extra...) = begin
        folder = joinpath(WORK, "work", "prepared", name)
        code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--out", folder, extra...)
        expect(code == 0, "$name, the preparation, exit $code:\n" * last(output, 1500))
        code, output = run_fast(name, TMSFSE, "--standard", folder, extra...)
        expect(code == 0, "$name, exit $code:\n" * last(output, 1500))
    end
    prepare_and_run("more_elastic", "--db", parameters)
    folder = model_folder("order_of_the_file", """
        Coefficient (parameter)(all,c,COMM)(all,r,REG) OWNPAR(c,r) # a default, and what the file has behind it #;
        Formula (initial)(all,c,COMM)(all,r,REG) OWNPAR(c,r) = 0.0;
        Read (ifheaderexists) OWNPAR from file GTAPPARM header "ESBD";
        Variable (all,c,COMM)(all,r,REG) mine(c,r);
        Equation E_mine (all,c,COMM)(all,r,REG) mine(c,r) = OWNPAR(c,r) * y(r);
        Coefficient (parameter)(all,r,REG) OWNDEF(r) # a default that stays: the file has no such header #;
        Formula (initial)(all,r,REG) OWNDEF(r) = 2.0;
        Read (ifheaderexists) OWNDEF from file GTAPPARM header "NONE";
        Variable (all,r,REG) twice(r);
        Equation E_twice (all,r,REG) twice(r) = OWNDEF(r) * y(r);
        Coefficient (all,c,COMM)(all,r,REG) VDPPBASE(c,r) # VDPP before the simulation #;
        Read VDPPBASE from file GTAPDATA header "VDPP";
        Variable (change)(all,c,COMM)(all,r,REG) growth(c,r) # in per cent of it #;
        Equation E_growth (all,c,COMM)(all,r,REG) growth(c,r) = [VDPP(c,r) / VDPPBASE(c,r)] * [ppd(c,r) + qpd(c,r)];
        Formula (initial)(all,c,COMM)(all,r,REG) ESUBM(c,r) = 1.1 * ESUBM(c,r); ! behind the last equation !
        """)
    prepare_and_run("order_of_the_file", "--model-dir", folder)
    code, output = compare(joinpath(RUNS, "order_of_the_file"), joinpath(RUNS, "more_elastic"), "--tolerance", "exact")
    expect(code == 0 && occursin("(716 compared)", output), "the elasticity of the formula behind the last equation, exit $code:\n$output")
    # the check of the demand equations does not judge the model by the elasticity of the file, which it does not use
    checked = readlines(joinpath(RUNS, "order_of_the_file", "results", "behaviour_check.csv"))
    expect(count(contains("the model file has its own ESUBM"), checked) == 2 && all(line -> endswith(line, ",0,\"\"") ||
        contains(line, "its own"), checked[2:end]), "the behaviour check:\n" * join(checked, "\n"))
    rows = Dict{Vector{String},Vector{Float64}}()
    for line in readlines(joinpath(RUNS, "order_of_the_file", "results", "julia_integrated_solution.csv"))[2:end]
        fields = String.(split(line, ','))
        rows[filter(!isempty, vcat(fields[1], fields[3:6]))] = parse.(Float64, fields[7:9])      # the result, the sum of the rates
    end
    before, after = (GTAPHarIO.read_har(path) for path in (joinpath(EXAMPLE, "basedata.har"),
        joinpath(RUNS, "order_of_the_file", "results", "julia_gauss_updated.har")))
    spending(arrays) = Float64.(arrays[findfirst(array -> strip(array.header) == "VDPP", arrays)].values)
    grown = 100 .* (spending(after) ./ spending(before) .- 1)
    for (r, region) in enumerate(("ssa", "eu", "row"))
        income = rows[["y", region]][2]
        expect(isapprox(rows[["twice", region]][2], 2 * income; rtol=1e-6), "twice($region): $(rows[["twice", region]])")
        for (c, commodity) in enumerate(("food", "mnfcs", "svces"))
            expect(isapprox(rows[["mine", commodity, region]][2], substitution[c, r] * income; rtol=1e-6),
                "mine($commodity,$region) is $(rows[["mine", commodity, region]][2]), ESBD has $(substitution[c, r]), income $income")
            expect(abs(rows[["growth", commodity, region]][1] - grown[c, r]) < 1e-3,
                "growth($commodity,$region) is $(rows[["growth", commodity, region]][1]), VDPP grew by $(grown[c, r]) per cent")
        end
    end
end

# The standard model has a few forms of a formula and of an equation; a model of one's own may have others: conditions, sums in
# sums and in the denominator, an equation solved for its left side, a variable on both sides, a block given values in pieces,
# indices in another order.  The values are those of GEMSIM 12.2 (Gragg, 80/160/240 steps in 4 subintervals), for each
# variable over its cells, the first index fastest.  (This model showed that the limit for pivots was wrong: no factor of it in
# single precision passed its check; see "preparation: the limit for pivots ..." below.)
const FORMS = """
    Coefficient (all,r,REG) HHINC(r);
    Formula (all,r,REG) HHINC(r) = sum{c,COMM, VPP(c,r)};
    Coefficient (all,c,COMM)(all,r,REG) SHR(c,r);
    Zerodivide default 0.0;
    Formula (all,c,COMM)(all,r,REG) SHR(c,r) = VPP(c,r) / HHINC(r);
    Zerodivide off;
    Coefficient (parameter)(all,c,COMM)(all,r,REG) SHRBASE(c,r);
    Formula (initial)(all,c,COMM)(all,r,REG) SHRBASE(c,r) = VPP(c,r) / HHINC(r);
    Coefficient SCALER;
    Formula SCALER = 0.5 + 1/4 - 1/8 * 2;
    Coefficient (all,c,COMM)(all,r,REG) PIECE(c,r);
    Formula (all,c,COMM)(all,r,REG) PIECE(c,r) = 1.0;
    Formula (all,c,NMRG)(all,r,REG) PIECE(c,r) = 2.0 * SHR(c,r);
    Formula (all,r,REG) PIECE("food",r) = 3.0;
    Set TWO (food,mnfcs);
    Subset TWO is subset of COMM;
    Coefficient (all,c,TWO)(all,r,REG) PART(c,r);
    Formula (all,c,TWO)(all,r,REG) PART(c,r) = VPP(c,r) / sum{d,TWO, VPP(d,r)};
    Coefficient (all,s,REG)(all,d,REG) FLOW(s,d);
    Formula (all,d,REG)(all,s,REG) FLOW(s,d) = sum{c,COMM, VMSB(c,s,d)};
    Coefficient (all,s,REG)(all,d,REG) BACK(s,d);
    Formula (all,s,REG)(all,d,REG) BACK(s,d) = FLOW(d,s) + IF[s = d, 1.0] + IF[s ne d and FLOW(s,d) > 100, 2.0] ;

    Variable (all,r,REG) mineb(r);
    Equation E_mineb (all,r,REG) mineb(r) = [1 / HHINC(r)] * sum{c,COMM, VPP(c,r)*qpa(c,r)};
    Variable (all,r,REG) minec(r);
    Equation E_minec (all,r,REG) HHINC(r) * minec(r) = VPP("food",r)*[qpa("food",r) - qpa("mnfcs",r)];
    Variable (all,r,REG) mined(r);
    Equation E_mined (all,r,REG) 0 = -mined(r) + [SCALER + SHR("food",r)]*[y(r) - p(r)];
    Variable (all,r,REG) minee(r);
    Equation E_minee (all,r,REG) minee(r) = IF[VPP("food",r) > VPP("mnfcs",r), y(r)] + IF[VPP("food",r) <= VPP("mnfcs",r), p(r)];
    Variable (all,r,REG) minef(r);
    Equation E_minef (all,r,REG) minef(r) = [1 / sum{e,ENDW, sum{a,ACTS, EVFP(e,a,r)}}] * sum{e,ENDW, sum{a,ACTS, EVFP(e,a,r)*[qfe(e,a,r) + pfe(e,a,r)]}};
    Variable (change)(all,r,REG) mineg(r);
    Equation E_mineg (all,r,REG) mineg(r) = 0.01 * HHINC(r) * y(r);
    Variable (all,c,COMM)(all,r,REG) mineh(c,r);
    Equation E_mineh (all,c,COMM)(all,r,REG) mineh(c,r) = IF[c = "food", qpa(c,r)] + IF[c in MARG, ppa(c,r)];
    Variable (all,r,REG) minei(r);
    Equation E_minei (all,r,REG) minei(r) = sum{s,REG, IF[FLOW(s,r) > 100, VMSB("food",s,r) / sum{t,REG, VMSB("food",t,r)} * qxs("food",s,r)]};
    Variable (all,r,REG) minej(r);
    Equation E_minej (all,r,REG) minej(r) = -[-y(r)] - 2 * p(r);
    Variable (all,r,REG) minek(r);
    Equation E_minek (all,r,REG) minek(r) = y(r) + y(r) - 2*y(r) + p(r);
    Variable (all,r,REG) minel(r);
    Equation E_minel (all,r,REG) minel(r) = 0.5*minel(r) + y(r);
    Variable (all,c,TWO)(all,r,REG) minem(c,r);
    Equation E_minem (all,c,TWO)(all,r,REG) minem(c,r) = SHR(c,r)*qpa(c,r) + PIECE(c,r)*ppa(c,r) + PART(c,r)*y(r);
    Variable (all,r,REG) minen(r);
    Equation E_minen (all,r,REG) minen(r) = VMSB("food",r,r) / [1 + VMSB("food",r,r)] * qxs("food",r,r);
    Variable mineo;
    Equation E_mineo mineo = sum{r,REG, HHINC(r) / sum{s,REG, HHINC(s)} * y(r)};
    Variable (all,r,REG) minep(r);
    Equation E_minep (all,r,REG) minep(r) = mineo + minem("food",r) + mineb(r);
    Variable (all,c,COMM)(all,r,REG) mineq(c,r);
    Equation E_mineq (all,c,COMM)(all,r,REG) mineq(c,r) = SHRBASE(c,r) * qpa(c,r) - SHR(c,r) * ppa(c,r);
    Variable (all,r,REG) miner(r);
    Equation E_miner (all,r,REG) y(r) - miner(r) = p(r);
    Variable (all,d,REG) mines(d);
    Equation E_mines (all,d,REG)
        sum{s,REG, sum{c,COMM, VMSB(c,s,d)*qxs(c,s,d)}} = sum{s,REG, sum{c,COMM, VMSB(c,s,d)}} * mines(d);
    Variable (all,c,COMM)(all,r,REG) minet(c,r);
    Equation E_minet (all,c,COMM)(all,r,REG) minet(c,r) = IF[c in MARG, IF[SHR(c,r) > 0.1, qpa(c,r)]] + IF[SHR(c,r) <= 0.1, 3*y(r)] + IF[c = "food", p(r)];
    Variable (all,c,COMM)(all,s,REG) mineu(c,s);
    Equation E_mineu (all,s,REG)(all,c,COMM) sum{d,REG, VMSB(c,s,d)} * mineu(c,s) = sum{d,REG, VMSB(c,s,d)*qxs(c,s,d)};
    Variable (change)(all,s,REG)(all,d,REG) minev(s,d);
    Equation E_minev (all,s,REG)(all,d,REG) minev(s,d) = 1 / FLOW(s,d) * sum{c,COMM, VMSB(c,s,d)*pmds(c,s,d)} + BACK(s,d) * y(s);
    Variable (change)(all,s,REG)(all,d,REG) minew(s,d);
    Equation E_minew (all,s,REG)(all,d,REG) minew(s,d) = minev(d,s) - minev(s,d);
    Variable (all,r,REG) minex(r);
    Equation E_minex (all,r,REG) minex(r) = [1 / HHINC(r)] * [HHINC(r) * y(r)];
    Variable (all,c,NMRG)(all,r,REG) miney(c,r);
    Equation E_miney (all,c,NMRG)(all,r,REG) miney(c,r) = PIECE(c,r) * sum{d,MARG, qpa(d,r)} - sum{d,NMRG, SHR(d,r)} * qpa(c,r);
    Variable (all,r,REG) minez(r);
    Equation E_minez (all,r,REG) minez(r) = LOGE(HHINC(r)) / 10 * y(r);
    """
const GEMSIM_FORMS = """
    mineb 0.37028092 -0.00527645 -0.0006867204
    minec -0.12334326 0.010685563 0.00030334652
    mined 0.32727122 -0.0054509854 -0.00069131795
    minee 1.6897874 -0.05207183 -0.0062037
    minef 1.6422534 -0.04303473 -0.0071998634
    mineg 3607.0847 -3027.1958 -917.91125
    mineh 0.18532425 0 1.2043921 0.057987593 0 -0.040715728 0.0005221704 0 -0.0063090334
    minei 5.27654 0.5969886 -0.03461323
    minej -0.9047533 0.043493237 0.005164021
    minek 1.3006555 -0.05207183 -0.0062037
    minel 3.4081287 -0.1213004 -0.014486752
    minem 6.9665103 1.135407 -0.56939185 -0.05349326 -0.030505536 -0.006151442
    minen -2.2109563 -1.183396 0.021539282
    mineo -0.0018910131
    minep 7.360561 -0.57651836 -0.03308247
    mineq -0.59892803 -0.033321783 -0.31241405 0.032516185 0.0011909256 0.018267335 0.0015807719 0.00076690677 0.0035544494
    miner 0.384135 -0.008601229 -0.0010400062
    mines 1.956412 0.044763077 -0.008648653
    minet 1.3006555 0 0.4323783 -0.05207183 0 -0.012814298 -0.0062037 0 -0.000809884
    mineu 25.554106 -4.936114 -4.815302 -0.66377217 0.16700786 0.13534874 -0.25087988 0.009652329 0.017392231
    minev 8808.185 -2377.2485 -321.03616 68263.01 -90170.9 -6841.7246 73839.88 -53207.35 -20232.844
    minew 0 70640.25 74160.89 -70640.25 0 -46365.637 -74160.89 46365.637 0
    minex 1.6897874 -0.06066861 -0.00724364
    miney 1.1919034 -0.11031083 -0.058459587 0.002146124 -0.0026142998 0.00016056749
    minez 2.0789707 -0.093551315 -0.011846601
    """
test("own model: forms that the standard model does not use are read as GEMPACK reads them") do
    folder, out = model_folder("forms", FORMS), joinpath(WORK, "work", "prepared", "forms")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--model-dir", folder, "--out", out)
    expect(code == 0, "the preparation, exit $code:\n" * last(output, 1500))
    code, output = run_fast("forms", TMSFSE, "--standard", out, "--model-dir", folder)
    expect(code == 0, "exit $code:\n" * last(output, 1500))
    found = Dict{Vector{String},Float64}()
    for line in readlines(joinpath(RUNS, "forms", "results", "julia_integrated_solution.csv"))[2:end]
        fields = String.(split(line, ','))
        found[filter(!isempty, vcat(fields[1], fields[3:6]))] = parse(Float64, fields[7])
    end
    regions, goods = ["ssa", "eu", "row"], ["food", "mnfcs", "svces"]
    for line in split(strip(GEMSIM_FORMS), '\n')
        name, values... = String.(split(line))
        cells = length(values) == 1 ? [String[]] : length(values) == 3 ? [[r] for r in regions] :
            length(values) == 6 ? vec([[c, r] for c in goods[1:2], r in regions]) :
            vec([[a, r] for a in (name in ("minev", "minew") ? regions : goods), r in regions])
        for (cell, value) in zip(cells, parse.(Float64, values))
            own = found[vcat(name, cell)]
            expect(abs(own - value) <= 1.0e-5 * (1 + abs(value)), "$name($(join(cell, ","))) is $own, GEMSIM has $value")
        end
    end
end

# The solver took TABLO's formulas from the 310th on as those of its condensation, whatever the model file had before them.
test("own model: the formulas that TABLO's condensation made are found, whatever comes before them") do
    code = raw"""
        using GTAPFastSolver
        const G = GTAPFastSolver
        axt = G.GTAPAXTReader.read_axt(ARGS[1])
        declared = Set(item.name for item in G.GTAPTabCompiler.parse_tab_program_file(ARGS[2]).coefficients)
        first_one(formulas) = G.GTAPAXTNative.first_generated_formula(typeof(axt)(axt.version, axt.set_names, axt.set_elements,
            axt.coefficients, axt.variables, axt.equations, formulas, axt.submatrices, axt.backsolves, axt.formula_initial,
            axt.outer_headers), declared)
        # as it is; with five formulas fewer before them; with three more
        println(join((first_one(axt.formulas), first_one(axt.formulas[6:end]), first_one(vcat(axt.formulas[1:3], axt.formulas))), " "))
        """
    said = IOBuffer()
    process = run(pipeline(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "--project=" * joinpath(REPO, "package"), "-e", code,
        joinpath(REPO, "model", "gtapv7.axt"), joinpath(REPO, "model", "gtapv7.tab")])); stdout=said, stderr=said))
    output = String(take!(said))
    expect(process.exitcode == 0 && occursin("310 305 313", output), "exit $(process.exitcode):\n" * last(output, 800))
end

# Units were taken from names: a variable declared (change) came out as a percentage (35.28 for a trade balance of 30.22), a
# percentage whose name begins with `cnt` was scaled like a contribution to EV, formulas marked (initial) were worked out
# again at every point of the path, and an equation that reads EV or a contribution had them before they were corrected.
# GEMPACK 12.2 (Gragg, 20/40/60 steps in 8 subintervals) has the same results for such a model in all 1,448 cells.
test("own model: a changed model is solved as its text says") do
    folder = model_folder("own_text", """
        Variable (change)(all,r,REG) balancecopy(r) # a change, by its declaration only #;
        Equation E_balancecopy # a copy of the trade balance # (all,r,REG) balancecopy(r) = del_tbal(r);
        Variable (linear,change)(all,r,REG) balanceshift(r) # a change that is shocked #;
        Variable (change)(all,r,REG) balancetwo(r);
        Equation E_balancetwo (all,r,REG) balancetwo(r) = del_tbal(r) + balanceshift(r);
        Variable (all,r,REG) del_incomecopy(r) # a percentage with the name of a change #;
        Equation E_del_incomecopy (all,r,REG) del_incomecopy(r) = y(r);
        Variable (all,r,REG) cntincome(r) # a percentage with the name of a contribution #;
        Equation E_cntincome (all,r,REG) cntincome(r) = y(r);
        Coefficient (all,r,REG) BASEINC(r) # income before the simulation #;
        Formula (initial)(all,r,REG) BASEINC(r) = INCOME(r);
        Variable (change)(all,r,REG) incomegrowth(r) # in per cent of the income before the simulation #;
        Equation E_incomegrowth (all,r,REG) incomegrowth(r) = [INCOME(r) / BASEINC(r)] * y(r);
        Variable (change)(all,r,REG) evcopy(r);
        Equation E_evcopy (all,r,REG) evcopy(r) = EV(r);
        Variable (change)(all,r,REG) termscopy(r);
        Equation E_termscopy (all,r,REG) termscopy(r) = CNTtotr(r);
        Variable (change)(all,r,REG) tariffcopy(r) # of a contribution that the condensation substitutes #;
        Equation E_tariffcopy (all,r,REG) tariffcopy(r) = sum{c,COMM, sum{s,REG, CNTqms(c,s,r)}};
        """)
    own = replace(read(SCOPE, String), r"qesf\s*;" => "qesf balanceshift ;")
    scope = joinpath(WORK, "scope_own_text.cmf")
    write(scope, own * "\nShock balanceshift(\"SSA\") = 1;\nShock balanceshift(\"EU\") = 1;\n")
    write(joinpath(folder, "standard.cmf"), own[1:last(findfirst(r"Rest endogenous;"i, own))] * "\n")
    tariffs = "Shock tms(\"Food\",\"SSA\",\"EU\") = 150;\nShock tms(\"Mnfcs\",\"SSA\",\"EU\") = 100;\n"
    scenario = joinpath(WORK, "own_text.cmf")
    write(scenario, tariffs * """
        Shock balanceshift("SSA") = -160;
        Shock balanceshift("EU") = 50;
        Subtotal tms = the tariffs ;
        Subtotal balanceshift = the shifter ;
        """)
    prepared_folder = joinpath(WORK, "work", "prepared", "own_text")
    code, output = call("prepare.jl", "standard", "--scope", scope, "--paths", PATHS, "--model-dir", folder, "--out",
        prepared_folder)
    expect(code == 0, "the preparation failed:\n" * last(output, 1500))
    code, output = call("run_fast.jl", "--name", "own_text", "--scenario", scenario, "--scope", scope, "--paths", PATHS,
        "--model-dir", folder, "--standard", prepared_folder, "--welfare", "on")
    expect(code == 0, "exit $code:\n" * last(output, 1500))
    # by variable and region: the result and the parts of the two groups
    rows = Dict{Tuple{String,String},Vector{Float64}}()
    for line in readlines(joinpath(RUNS, "own_text", "results", "subtotals.csv"))[2:end]
        fields = split(line, ',')
        fields[2] == "1" && (rows[(fields[1], fields[3])] = parse.(Float64, fields[7:9]))
    end
    near(a, b) = all(isapprox.(a, b; atol=1.0e-6, rtol=1.0e-9))
    for (region, shift) in (("ssa", -160.0), ("eu", 50.0), ("row", 0.0))
        result(name) = rows[(name, region)]
        for (copy, of) in ("balancecopy" => "del_tbal", "del_incomecopy" => "y", "cntincome" => "y", "evcopy" => "ev",
                "termscopy" => "cnttotr", "tariffcopy" => "cntqmsr")
            expect(near(result(copy), result(of)), "$copy($region), result and parts: $(result(copy)); $of has $(result(of))")
        end
        expect(near(result("balancetwo"), result("del_tbal") .+ [shift, 0.0, shift]),
            "balancetwo($region) is $(result("balancetwo")); the trade balance is $(result("del_tbal")), the shock $shift")
        expect(abs(result("incomegrowth")[1] - result("y")[1]) < 1.0e-3, "income grows by $(result("y")[1]) per cent in " *
            "$region; by its value before the simulation the run has $(result("incomegrowth")[1])")
    end
    # the standard model, whose welfare block is put right by rules of its own, has the same results
    prepared()
    alone = joinpath(WORK, "own_text_tariffs.cmf")
    write(alone, tariffs)
    code, output = run_fast("own_text_standard", alone, "--welfare", "on")
    expect(code == 0, "the standard model, exit $code:\n" * last(output, 800))
    code, output = compare(joinpath(RUNS, "own_text"), joinpath(RUNS, "own_text_standard"), "--tolerance", "exact")
    expect(code == 0 && occursin("(3320 compared)", output), "the standard model has other results, exit $code:\n$output")
end

# ------------------------------------------------------------------------------------------------- the run folder

test("run folder: a run under an earlier run's name leaves nothing of the earlier run, and what is not the solver's") do
    prepared()
    results = joinpath(RUNS, "again", "results")
    code, output = run_fast("again", UNIEUSSA, "--welfare", "on")
    expect(code == 0 && all(isfile, joinpath.(results, ("welfare.har", "subtotals.csv", "welfare_subtotal_1.har"))),
        "the first run, exit $code:\n" * last(output, 800))
    expect(occursin("\"welfare_decomposition\"", closing(output)) && occursin("\"subtotals\"", closing(output)),
        "the first run's record lacks its welfare decomposition or its groups")
    # files of the user beside those of the run
    own = (joinpath(results, "my_notes.txt"), joinpath(RUNS, "again", "my_chart.txt"), joinpath(RUNS, "again", "work", "my_draft.txt"))
    foreach(file -> write(file, "a file of the user"), own)
    sleep(1.1)
    started = time()
    code, output = run_fast("again", TMSFSE)
    expect(code == 0, "the second run, exit $code:\n" * last(output, 800))
    # any file of the first run that is still there: one the launcher does not know as the solver's (RESULT_FILES)
    left = filter(name -> name != "my_notes.txt" && mtime(joinpath(results, name)) < started - 0.5, readdir(results))
    expect(isempty(left), "files of the earlier run are still there: " * join(left, ", "))
    expect(all(file -> isfile(file) && read(file, String) == "a file of the user", own), "a file of the user was taken")
    expect(occursin(r"not files of the solver: my_notes\.txt\r?\n", output), "the launcher does not name what it left:\n" * first(output, 600))
    record = closing(output)
    expect(!occursin("\"welfare_decomposition\"", record) && !occursin("\"subtotals\"", record) &&
        !occursin("results by group of shocks", output), "the second run reports figures of the first:\n$record")
    expect(occursin("earlier run of this name", output), "the launcher does not say that it replaced an earlier run")
    values = read(joinpath(results, "julia_integrated_solution.csv"), String)
    expect(occursin(r"ev,1,ssa,,,,1061\.59", values), "the results are not those of TMSFSE")
end

test("run folder: every file that the solver can write into results is known to the launcher") do
    known = from_source("run_fast.jl", "const RESULT_FILES", "\"Those of `names` that `root` has", "is_result_file")
    written = String[]
    for file in ("scripts/run_gtap_gragg_condensed.jl", "scripts/run_gtap_gragg_condensed_batch.jl", "run_fast.jl")
        for found in eachmatch(r"joinpath\((?:output_dir|results_dir|results|root, \"results\"),\s*\"([^\"]+)\"", read(joinpath(REPO, file), String))
            push!(written, replace(found.captures[1], r"\$\(interval_index\)|\$group" => "1", r"\$\(integrator\)" => "gauss"))
        end
    end
    expect(length(unique(written)) > 15, "only $(length(unique(written))) names found in the code")
    unknown = filter(name -> !Base.invokelatest(known, name), unique(written))
    expect(isempty(unknown), "not in RESULT_FILES of run_fast.jl: " * join(unknown, ", "))
end

"Every file under a folder with its content: what a call that must touch nothing has to leave as it is."
state_of(folder) = Dict(relpath(joinpath(root, name), folder) => read(joinpath(root, name))
    for (root, _, names) in walkdir(folder) for name in names)

test("run folder: a dry run on a name that has been run touches nothing, with results or without") do
    prepared()
    isfile(joinpath(RUNS, "again", "results", "summary.csv")) || run_fast("again", TMSFSE)
    folder = joinpath(RUNS, "again")
    before = state_of(folder)
    code, output = run_fast("again", UNIEUSSA, "--dry-run", "--welfare", "on")
    expect(code != 0 && occursin("dry run would replace", output), "exit $code:\n" * last(output, 800))
    expect(state_of(folder) == before, "a file of the run was changed or removed")
    # a run that stopped before it wrote a result: results\ empty, then not there; with and without its log
    stopped = joinpath(RUNS, "stopped_early")
    mkpath(joinpath(stopped, "work"))
    mkpath(joinpath(stopped, "results"))
    for name in ("configuration.json", "cases.csv", "solve.log")
        cp(joinpath(folder, name), joinpath(stopped, name); force=true)
    end
    write(joinpath(stopped, "work", "stage.har"), "what the run had in hand")
    for take_away in ("", "results", "solve.log")
        isempty(take_away) || rm(joinpath(stopped, take_away))
        before = state_of(stopped)
        code, output = run_fast("stopped_early", TMSFSE, "--dry-run")
        expect(code != 0 && occursin("dry run would replace", output), "without $take_away: exit $code:\n" * last(output, 800))
        expect(state_of(stopped) == before, "without $take_away: a dry run changed or removed a file")
    end
    # a run in its place: what the stopped run had in work\ is not taken away
    code, output = run_fast("stopped_early", TMSFSE)
    expect(code == 0 && isfile(joinpath(stopped, "work", "stage.har")), "a run in the place of one that stopped, exit $code:\n" * last(output, 800))
end

test("run folder: a dry run takes the place of a dry run only, and removes nothing") do
    prepared()
    code, output = run_fast("dry", TMSFSE, "--dry-run")
    expect(code == 0, "the first dry run, exit $code:\n" * last(output, 800))
    write(joinpath(RUNS, "dry", "my_notes.txt"), "a file of the user")
    code, output = run_fast("dry", UNIEUSSA, "--dry-run")
    expect(code == 0 && occursin("unieussa", read(joinpath(RUNS, "dry", "configuration.json"), String)),
        "the second dry run, exit $code:\n" * last(output, 800))
    expect(isfile(joinpath(RUNS, "dry", "my_notes.txt")), "a file of the user was removed")
    code, output = run_fast("dry", TMSFSE)
    expect(code == 0 && isfile(joinpath(RUNS, "dry", "my_notes.txt")), "a run after dry runs, exit $code:\n" * last(output, 800))
end

test("run folder: a dry run makes nothing of a model, nor does a run without a prepared folder") do
    prepared()
    folder = model_folder("dry", ETAK)
    made() = filter(name -> !(name in ("gtapv7.tab", "gtapv7.sti")), readdir(folder))
    standard = joinpath(WORK, "work", "prepared", "standard")
    for (name, wanted, extra) in (("no_preparation", "prepare the closure", ("--standard", joinpath(WORK, "not_there"))),
            ("no_preparation_dry", "prepare the closure", ("--standard", joinpath(WORK, "not_there"), "--dry-run")),
            ("not_condensed", "is not condensed yet", ("--standard", standard, "--dry-run")))
        code, output = run_fast(name, TMSFSE, "--model-dir", folder, extra...)
        expect(code != 0 && occursin(wanted, output), "$name: exit $code:\n" * last(output, 800))
        expect(isempty(made()), "$name: made in the model folder: " * join(made(), ", "))
    end
end

test("run folder: a folder that the solver did not write is left alone, by a run and by a dry run") do
    prepared()
    # what another program or the user may have under a name of a run: results, a folder work, a scenario file
    for (name, path) in (("thesis", joinpath("results", "thesis.txt")), ("drafts", joinpath("work", "chapter.txt")),
            ("mine", "mine.cmf"))
        folder = joinpath(RUNS, name)
        mkpath(dirname(joinpath(folder, path)))
        path == "mine.cmf" ? cp(TMSFSE, joinpath(folder, path); force=true) : write(joinpath(folder, path), "not a file of the solver")
        before = state_of(folder)
        for extra in ((), ("--dry-run",))
            scenario = path == "mine.cmf" ? joinpath(folder, path) : TMSFSE
            code, output = run_fast(name, scenario, extra...)
            expect(code != 0 && occursin("was not written by this solver", output), "$name $(join(extra)): exit $code:\n" * last(output, 800))
            expect(state_of(folder) == before, "$name $(join(extra)): a file was changed, removed or added")
        end
    end
    # files that no run writes to are in nobody's way
    folder = joinpath(RUNS, "shared")
    mkpath(folder)
    write(joinpath(folder, "my_notes.txt"), "a file of the user")
    code, output = run_fast("shared", TMSFSE)
    expect(code == 0 && isfile(joinpath(folder, "my_notes.txt")), "a folder with a file of the user, exit $code:\n" * last(output, 800))
    for name in ("..", "a.", "a ")
        code, output = run_fast(name, TMSFSE)
        expect(code != 0 && occursin("cannot be one", output), "the name `$name` was taken, exit $code:\n" * last(output, 600))
    end
    code, output = call("run_fast.jl", "--name", "twin", "Twin", "--scenario", TMSFSE, UNIEUSSA, "--scope", SCOPE, "--paths", PATHS)
    expect(code != 0 && occursin("names must differ", output), "two names of one folder, exit $code:\n" * last(output, 600))
end

test("run folder: what stops a call is found before any file is touched") do
    prepared()
    isfile(joinpath(RUNS, "again", "results", "summary.csv")) || run_fast("again", TMSFSE)
    before = state_of(joinpath(RUNS, "again"))
    unchanged(what) = expect(state_of(joinpath(RUNS, "again")) == before, "$what: a file of the earlier run was changed or removed")
    # the second run of the call has a folder that is not the solver's
    mkpath(joinpath(RUNS, "thesis", "results"))
    write(joinpath(RUNS, "thesis", "results", "thesis.txt"), "not a file of the solver")
    code, output = call("run_fast.jl", "--name", "again", "thesis", "--scenario", TMSFSE, UNIEUSSA, "--scope", SCOPE,
        "--paths", PATHS)
    expect(code != 0 && occursin("was not written by this solver", output), "exit $code:\n" * last(output, 800))
    unchanged("another folder of the call")
    # a shock outside the scope file
    outside = joinpath(WORK, "outside.cmf")
    write(outside, "Shock pop(\"SSA\") = 1;\n")
    code, output = run_fast("again", outside)
    expect(code != 0 && occursin("outside the scope file", output), "exit $code:\n" * last(output, 800))
    unchanged("a shock outside the scope")
    # a character outside ASCII
    curly = joinpath(WORK, "curly.cmf")
    write(curly, read(TMSFSE, String) * "\nSubtotal tms = the EU\u2019s tariff ;\n")
    code, output = run_fast("again", curly)
    expect(code != 0 && occursin("outside ASCII", output) && occursin("line ", output), "exit $code:\n" * last(output, 800))
    unchanged("a character outside ASCII")
end

test("run folder: a run from the command file of the run it replaces") do
    prepared()
    isfile(joinpath(RUNS, "again", "results", "summary.csv")) || run_fast("again", TMSFSE)
    first_run = joinpath(WORK, "first_run.csv")
    cp(joinpath(RUNS, "again", "results", "julia_integrated_solution.csv"), first_run; force=true)
    code, output = run_fast("again", joinpath(RUNS, "again", "again.cmf"))
    expect(code == 0, "exit $code:\n" * last(output, 800))
    code, output = compare(joinpath(RUNS, "again"), first_run, "--tolerance", "exact")
    expect(code == 0, "its results are others:\n" * last(output, 600))
end

# What a run replaces was removed before the solver had looked at the prepared folder, and a run that was refused, or stopped
# half way, had taken the results of the earlier run of its name with it.
test("run folder: a run that fails leaves the results of the earlier run of its name") do
    prepared()
    folder = joinpath(RUNS, "kept")
    waiting = joinpath(folder, "replaced_run")
    code, output = run_fast("kept", TMSFSE)
    expect(code == 0 && !ispath(waiting), "the first run, exit $code:\n" * last(output, 800))
    solution_of_before = read(joinpath(folder, "results", "julia_integrated_solution.csv"), String)
    command_file = read(joinpath(folder, "kept.cmf"), String)
    write(joinpath(folder, "results", "my_notes.txt"), "a file of the user")
    kept(what) = expect(isfile(joinpath(waiting, "results", "summary.csv")) && read(joinpath(waiting, "kept.cmf"), String) == command_file &&
        read(joinpath(waiting, "results", "julia_integrated_solution.csv"), String) == solution_of_before,
        "$what: the earlier run is not in replaced_run")
    if Sys.iswindows()
        # An unattended call must first stop before it touches the existing run.
        code, output = run_fast("kept", UNIEUSSA, "--guard-gb", "1000000")
        expect(code == 2 && occursin("--accept-long-run", output) &&
            occursin("\"cancelled\": true", closing(output)), "the capacity warning did not stop the run")
        expect(!ispath(waiting) && read(joinpath(folder,"kept.cmf"),String)==command_file &&
            read(joinpath(folder,"results","julia_integrated_solution.csv"),String)==solution_of_before,
            "the forecast moved or changed the previous results")
        for _ in 1:2                                 # stopped by the guard, and then once more
            code, output = run_fast("kept", UNIEUSSA, "--guard-gb", "1000000", "--accept-long-run")
            expect(code != 0 && occursin("those of the earlier run of this name are kept in", output), "exit $code:\n" * last(output, 1200))
            kept("a run that was stopped")
            expect(!isfile(joinpath(folder, "results", "summary.csv")), "the results of before stand where those of the new run would")
        end
    end
    code, output = run_fast("kept", UNIEUSSA)
    expect(code == 0 && !ispath(waiting), "the run that ended, exit $code; left: $(ispath(waiting) ? readdir(waiting) : "")\n" * last(output, 800))
    expect(read(joinpath(folder, "results", "my_notes.txt"), String) == "a file of the user", "a file of the user was taken")
    # a folder of that name that is not the solver's
    mkpath(waiting)
    write(joinpath(waiting, "my_notes.txt"), "a file of the user")
    before = state_of(folder)
    code, output = run_fast("kept", TMSFSE)
    expect(code != 0 && occursin("was not written by this solver", output) && state_of(folder) == before, "exit $code:\n" * last(output, 800))
    rm(waiting; recursive=true)
    # a file of the earlier run that a program has open cannot be moved: everything goes back, and the call stops
    Sys.iswindows() || return nothing
    before = state_of(folder)
    held = open(joinpath(folder, "results", "summary.csv"))
    code, output = run_fast("kept", TMSFSE)
    close(held)
    expect(code != 0 && occursin("cannot be moved", output) && state_of(folder) == before,
        "with a file open, exit $code; other than before: $(join(keys(filter(entry -> get(before, entry.first, nothing) != entry.second, state_of(folder))), ", "))\n" *
        last(output, 800))
end

module LauncherUnderTest end

# The backup went as soon as there was a summary.csv, whatever was in it.
test("run folder: the results of before are kept until those of the new run are whole") do
    isdefined(LauncherUnderTest, :settle_replaced) || Base.include(LauncherUnderTest, joinpath(REPO, "run_fast.jl"))
    launcher(name, arguments...) = Base.invokelatest(Base.invokelatest(getglobal, LauncherUnderTest, name), arguments...)
    whole = "integrator,solution_rows,total_wall_seconds\ngauss,1,2.5\n"
    for (what, summary, rows, kept) in (("no summary", nothing, 1, true), ("an empty one", "", 1, true),
            ("a header alone", first(split(whole, '\n')) * "\n", 1, true), ("a row cut off", whole[1:end-6], 1, true),
            ("a row without its end", whole[1:end-1], 1, true), ("a solution cut off", whole, 0, true), ("a whole one", whole, 1, false))
        folder = joinpath(WORK, "work", "settle_" * replace(what, ' ' => '_'))
        results, waiting = joinpath(folder, "results"), joinpath(folder, "replaced_run")
        left(text, summary_text, count) = begin
            mkpath(results)
            write(joinpath(folder, "configuration.json"), "{\n  \"launcher\": \"run_fast.jl\"\n}\n")
            write(joinpath(results, "julia_integrated_solution.csv"), HEADER * text^count)
            summary_text === nothing || write(joinpath(results, "summary.csv"), summary_text)
        end
        left("the earlier run\n", whole, 1)
        redirect_stdout(devnull) do
            launcher(:put_aside, folder, "settle")
            left("the new run\n", summary, rows)
            launcher(:settle_replaced, folder, "settle")
        end
        saved = joinpath(waiting, "results", "julia_integrated_solution.csv")
        expect(isfile(saved) == kept && (!kept || read(saved, String) == HEADER * "the earlier run\n"),
            "$what: the earlier results are " * (kept ? "gone" : "still there"))
        # and once more: what is not whole does not take the place of what waits
        kept || continue
        redirect_stdout(() -> launcher(:put_aside, folder, "settle"), devnull)
        expect(isfile(saved) && read(saved, String) == HEADER * "the earlier run\n", "$what: the next run took the earlier results")
    end
end

# With a run waiting in replaced_run, the run that had ended after it was removed as soon as the next run of the name
# began: a run that then failed or was stopped had taken whole results, which no version before did.
test("run folder: a run that ended waits beside the one in replaced_run until the next run has its results") do
    isdefined(LauncherUnderTest, :settle_replaced) || Base.include(LauncherUnderTest, joinpath(REPO, "run_fast.jl"))
    launcher(name, arguments...) = Base.invokelatest(Base.invokelatest(getglobal, LauncherUnderTest, name), arguments...)
    quietly(name, arguments...) = redirect_stdout(() -> launcher(name, arguments...), devnull)
    whole = "integrator,solution_rows,total_wall_seconds\ngauss,1,2.5\n"
    folder = joinpath(WORK, "work", "settle_three")
    results, waiting, attempt = joinpath(folder, "results"), joinpath(folder, "replaced_run"), joinpath(folder, "replaced_attempt")
    left(text) = begin
        mkpath(results)
        write(joinpath(folder, "configuration.json"), "{\n  \"launcher\": \"run_fast.jl\"\n}\n")
        write(joinpath(results, "julia_integrated_solution.csv"), HEADER * text)
        write(joinpath(results, "summary.csv"), whole)
    end
    has(place, text) = (file = joinpath(place, "results", "julia_integrated_solution.csv"); isfile(file) && read(file, String) == HEADER * text)
    where_they_are() = join([basename(place) * ": " * (isdir(joinpath(place, "results")) ? join(readdir(joinpath(place, "results")), " ") : "-")
        for place in (folder, waiting, attempt)], "; ")
    left("the first run\n")
    quietly(:put_aside, folder, "settle")
    left("the second run\n")
    quietly(:settle_replaced, folder, "settle", false)              # it ended, and did not pass its checks
    expect(has(waiting, "the first run\n") && has(folder, "the second run\n") && !ispath(attempt), "after the second run: " * where_they_are())
    # a file of the second run that a program has open: nothing is taken, and the next call is not refused for what was left
    if Sys.iswindows()
        before = state_of(folder)
        held = open(joinpath(results, "summary.csv"))
        stopped = try quietly(:put_aside, folder, "settle"); "" catch problem; sprint(showerror, problem) end
        close(held)
        expect(occursin("cannot be moved", stopped) && state_of(folder) == before, "with a file open: $stopped; " * where_they_are())
        quietly(:refuse_folder, folder, "settle")
    end
    # the third run does not end: neither run is taken, and not by a fourth that does not end either
    for _ in 1:2
        quietly(:put_aside, folder, "settle")
        expect(has(waiting, "the first run\n") && has(attempt, "the second run\n"), "while the next run is made: " * where_they_are())
        mkpath(results)
        write(joinpath(results, "julia_integrated_solution.csv"), HEADER)       # (what a run that was stopped leaves)
        quietly(:settle_replaced, folder, "settle", false)
        expect(has(waiting, "the first run\n") && has(attempt, "the second run\n"), "after a run that did not end: " * where_they_are())
        quietly(:refuse_folder, folder, "settle")
    end
    # a run that ends without passing its checks takes the place of the second; the first stays
    quietly(:put_aside, folder, "settle")
    left("the fifth run\n")
    quietly(:settle_replaced, folder, "settle", false)
    expect(has(waiting, "the first run\n") && !ispath(attempt) && has(folder, "the fifth run\n"), "after a run that ended: " * where_they_are())
    # a run that passes its checks: nothing waits any more
    quietly(:put_aside, folder, "settle")
    expect(has(waiting, "the first run\n") && has(attempt, "the fifth run\n"), "while the last run is made: " * where_they_are())
    left("the sixth run\n")
    quietly(:settle_replaced, folder, "settle", true)
    expect(!ispath(waiting) && !ispath(attempt) && has(folder, "the sixth run\n"), "after a run that passed: " * where_they_are())
end

# The option stopped with an error of Julia's on every database that has no region named usa, the example among them.
test("run folder: the integrated reports of a database without the region usa are refused in words") do
    prepared()
    code, output = run_fast("no_usa", TMSFSE, "--integrated-reports", "on")
    expect(code != 0 && occursin("the database has no region named usa", output) &&
        occursin("run without --integrated-reports on", output), "exit $code:\n" * last(output, 1200))
end

test("run folder: a run that the memory guard stopped is known as a run, and another takes its place") do
    prepared()
    code, output = call("run_fast.jl", "--name", "guard_1", "guard_2", "--scenario", TMSFSE, UNIEUSSA, "--scope", SCOPE,
        "--paths", PATHS, "--setting", "reference", "--guard-gb", "1000000", "--accept-long-run")
    Sys.iswindows() || return nothing            # the guard reads the memory of Windows only
    expect(code != 0 && occursin("stopped by the memory guard", output), "the guard did not stop the call, exit $code:\n" * last(output, 800))
    for name in ("guard_1", "guard_2")
        before = state_of(joinpath(RUNS, name))
        code, output = run_fast(name, TMSFSE, "--dry-run")
        expect(code != 0 && occursin("dry run would replace", output), "$name, a dry run: exit $code:\n" * last(output, 800))
        expect(state_of(joinpath(RUNS, name)) == before, "$name: a dry run changed or removed a file")
    end
    code, output = run_fast("guard_2", TMSFSE)
    expect(code == 0 && !isfile(joinpath(RUNS, "guard_2", "results", "diagnosis.txt")),
        "a run in the place of one that was stopped, exit $code:\n" * last(output, 800))
end

# ------------------------------------------------------------------------------------------------- the preparation

# The preparation wrote its logs and its notes over files of the same names, deleted an empty guarded.txt, a folder
# factor_trial, and any folder named like a factor in the making that came into its folder while it ran.
const PREPARED_NAMES = from_source("prepare.jl", "const PREPARED_NAMES", "# the mark of a folder", "PREPARED_NAMES")
prepare_into(folder, arguments...) = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--out", folder, arguments...)

test("preparation: nothing that the solver did not write is touched") do
    out(name) = joinpath(WORK, "work", "prepared", name)
    # ASSEMBLE.LOG is assemble.log to Windows, and the mark is written under a name of its own before it takes its place
    for (number, path) in enumerate(("assemble.log", "ASSEMBLE.LOG", "Factor_Check.TOML", "preparation.json.new", "guarded.txt", "structure.jls", "preparation.json", "factor.log", "factor_by_rows.log",
            "factor_check.toml", joinpath("matrix", "my_notes.txt"), joinpath("factor", "my_notes.txt"),
            joinpath("factor_trial", "my_notes.txt"), joinpath("factor", "handle.pds")))
        folder = out("not_ours_$number")
        mkpath(dirname(joinpath(folder, path)))
        write(joinpath(folder, path), "a file of the user")
        before = state_of(folder)
        code, output = prepare_into(folder)
        expect(code != 0 && occursin("which a preparation would write to", output), "$path, exit $code:\n" * last(output, 800))
        expect(state_of(folder) == before, "$path: something was changed, removed or added")
    end
    # files under other names are in nobody's way, the scope file among them; and a folder that looks like a factor in the
    # making and comes into the folder while the preparation runs is not one of its own
    folder = out("shared")
    mkpath(folder)
    own_scope = joinpath(folder, "my_scope.cmf")
    cp(SCOPE, own_scope)
    write(joinpath(folder, "compile_trace.txt"), "a file of the user")
    other = joinpath(folder, "factor_being_made_by_hand", "my_notes.txt")
    said = joinpath(WORK, "shared.txt")
    process = run(pipeline(Cmd(String[JULIA, "--startup-file=no", joinpath(REPO, "prepare.jl"), "standard", "--scope", own_scope,
        "--paths", PATHS, "--out", folder]); stdout=said, stderr=said); wait=false)
    while process_running(process) && !isfile(joinpath(folder, "preparation.json"))
        sleep(0.05)
    end
    expect(process_running(process), "the preparation ended before the folder could be put into it")
    mkpath(dirname(other))
    write(other, "a file of the user")
    wait(process)
    expect(process.exitcode == 0, "beside files of the user, exit $(process.exitcode):\n" * last(read(said, String), 1200))
    expect(all(file -> isfile(file) && read(file, String) == "a file of the user", (other, joinpath(folder, "compile_trace.txt"))),
        "a file of the user was taken")
    expect(occursin("the factor by columns", read(said, String)), "no second factor was tried: the test shows less than it should")
    # what is left has names that the next call knows
    unknown = filter(name -> !(name in ("my_scope.cmf", "compile_trace.txt", "factor_being_made_by_hand")) &&
        !occursin(PREPARED_NAMES, name), readdir(folder))
    expect(isempty(unknown), "the preparation left names that are not in PREPARED_NAMES: " * join(unknown, ", "))
    # a second factor beside the first, whose log has a name that is taken
    write(joinpath(folder, "factor_double.log"), "a file of the user")
    code, output = call("prepare.jl", "factor", "--scope", SCOPE, "--paths", PATHS, "--out", folder, "--factor-precision", "double")
    expect(code == 0 && read(joinpath(folder, "factor_double.log"), String) == "a file of the user" &&
        isfile(joinpath(folder, "factor_double_2.log")), "a second factor, exit $code:\n" * last(output, 800))
    write(joinpath(folder, "factor_rows_check.toml"), "a file of the user")
    code, output = call("prepare.jl", "factor", "--scope", SCOPE, "--paths", PATHS, "--out", folder, "--factor-form", "rows")
    expect(code != 0 && read(joinpath(folder, "factor_rows_check.toml"), String) == "a file of the user",
        "a check file that is not the solver's, exit $code:\n" * last(output, 800))
end

test("preparation: a file in the place of a factor that is not finished is left alone") do
    prepared()
    store = joinpath(WORK, "work", "prepared", "standard", "factor_double")
    expect(!ispath(store), "the example has a factor in double precision already")
    mkpath(store)
    write(joinpath(store, "handle.pds"), "a file of the user")
    code, output = call("prepare.jl", "factor", "--scope", SCOPE, "--paths", PATHS, "--factor-precision", "double")
    expect(code != 0 && occursin("is not a finished factor", output) && readdir(store) == ["handle.pds"] &&
        read(joinpath(store, "handle.pds"), String) == "a file of the user", "exit $code:\n" * last(output, 800))
    rm(store; recursive=true)
end

test("preparation: what a preparation left when it was stopped makes way, by its mark") do
    folder = joinpath(WORK, "work", "prepared", "stopped")
    mark(process, finished) = write(joinpath(folder, "preparation.json"), "{\n  \"prepared_by\": \"gtap-fast-solver\",\n" *
        "  \"finished\": $finished,\n  \"process\": $process,\n  \"tag\": \"AbCd1234\"\n}\n")
    for (path, content) in ((joinpath("matrix", "matrix_nzval.f64"), "half a file"), (joinpath("factor", "handle.pds"), "half a file"),
            (joinpath("factor_being_made_AbCd1234_rows", "handle.pds"), "half a file"), ("assemble.log", "a log"),
            (joinpath("factor_being_made_other_rows", "handle.pds"), "of another call"), ("my_notes.txt", "a file of the user"))
        mkpath(dirname(joinpath(folder, path)))
        write(joinpath(folder, path), content)
    end
    before = state_of(folder)
    code, output = prepare_into(folder)
    expect(code != 0 && occursin("which a preparation would write to", output) && state_of(folder) == before,
        "without its mark, exit $code:\n" * last(output, 800))
    mark(getpid(), false)                            # this process runs
    before = state_of(folder)
    code, output = prepare_into(folder)
    expect(code != 0 && occursin("a preparation is being made in", output) && state_of(folder) == before,
        "while its process runs, exit $code:\n" * last(output, 800))
    ended = run(Cmd(String[JULIA, "--startup-file=no", "-e", "print(getpid())"]), devnull, devnull; wait=false)
    number = getpid(ended)
    wait(ended)
    mark(number, false)
    code, output = prepare_into(folder)
    expect(code == 0, "in its place, exit $code:\n" * last(output, 1200))
    expect(!ispath(joinpath(folder, "factor_being_made_AbCd1234_rows")) && isfile(joinpath(folder, "my_notes.txt")) &&
        isfile(joinpath(folder, "factor_being_made_other_rows", "handle.pds")), "left: " * join(readdir(folder), ", "))
    expect(occursin("\"finished\": true", read(joinpath(folder, "preparation.json"), String)), "the mark does not say that it is finished")
    code, output = prepare_into(folder)
    expect(code != 0 && occursin("already holds a prepared matrix", output), "a second time, exit $code:\n" * last(output, 800))
end

test("preparation: a factor that fails its check is not there for a run to take") do
    folder = joinpath(WORK, "work", "prepared", "weak_factor")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--out", folder)
    expect(code == 0, "the preparation failed:\n" * last(output, 800))
    rm(joinpath(folder, "factor"); recursive=true)            # the matrix stays, and a factor is made for it again ...
    code = raw"""
        using GTAPFastSolver
        marks(out) = count(name -> isfile(joinpath(out, name, "checkpoint.complete")), readdir(out))
        Core.eval(GTAPFastSolver, :(check_solve(system, fac, scope) =
            error("the check solve did not converge; factors marked as finished: ", $marks($(ARGS[2])))))
        exit(Base.invokelatest(GTAPFastSolver.prepare, ["factor", ARGS...]))
        """                                                   # ... by a process in which no check converges
    said = IOBuffer()
    process = run(pipeline(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "--project=" * joinpath(REPO, "package"), "-e",
        code, SCOPE, folder])); stdout=said, stderr=said))
    output = String(take!(said))
    expect(process.exitcode != 0 && occursin("the check solve did not converge", output),
        "the check was to fail, exit $(process.exitcode):\n" * last(output, 800))
    expect(occursin("factors marked as finished: 0", output), "the mark is there before the check:\n" * first(output, 600))
    marks = [joinpath(root, name) for (root, _, names) in walkdir(folder) for name in names if name == "checkpoint.complete"]
    expect(isempty(marks) && !any(contains("_being_made_"), readdir(folder)),
        "left in the folder: " * join(vcat(marks, readdir(folder)), ", "))
    code, output = run_fast("weak_factor", TMSFSE, "--standard", folder, "--dry-run")
    expect(code != 0 && occursin("prepare the closure", output), "a dry run took it, exit $code:\n" * last(output, 800))
    # the folder has its matrix, and the factor alone is made when it can be
    code, output = call("prepare.jl", "factor", "--scope", SCOPE, "--paths", PATHS, "--out", folder)
    expect(code == 0 && isfile(joinpath(folder, "factor", "checkpoint.complete")), "the factor, exit $code:\n" * last(output, 800))
end

# The factor of a changed model on a small database could fail its check in single precision, by chance of the order of the
# pivots, and the preparation stopped there.  The limit for pivots was that of double precision.
test("preparation: the limit for pivots is the one that goes with the precision, and is in the check file") do
    prepared()
    limit = from_source("scripts/gtap_prepare_steps.jl", "const SINGLE_PRECISION_LIMIT_BELOW", "\"\"\"\nFactorise the assembled matrix", "pivot_exponent")
    expect([Base.invokelatest(limit, double, unknowns) for double in (false, true), unknowns in (716, 49_999, 50_000, 643_184)] ==
        [4 4 8 8; 8 8 8 8], "the limits")
    written = readlines(joinpath(WORK, "work", "prepared", "standard", "factor_check.toml"))
    expect("pivot_perturbation_exponent = 4" in written, "the check file of the factor:\n" * join(written, "\n"))
    iterations = parse(Int, only(match(r"iterations = (\d+)", join(written, "\n")).captures))
    expect(iterations <= 3, "the check solve took $iterations iterations")
end

# And if none in single precision passes all the same, one in double precision takes its place.  Here the limit is taken away in
# single precision only: by rows the factor then has pivots of zero.
test("preparation: a factor in double precision takes the place of one in single precision that is too weak") do
    prepared()
    for small in (true, false)                            # in one process, and step by step as for a large database
        what, folder = small ? "in one process" : "step by step", joinpath(WORK, "work", "prepared", small ? "too_weak" : "in_steps")
        code, output = withenv("GTAP_FACTOR_PIVOT_EXPONENT" => "0,8", "GTAP_SMALL_DATABASE" => small ? nothing : "no") do
            prepare_into(folder, "--factor-form", "rows")
        end
        expect(code == 0 && occursin("in single precision none passes its check solve; one in double precision does", output) &&
            occursin("\"factor_precision\": \"double\"", output), "$what, exit $code:\n" * last(output, 1500))
        expect(!ispath(joinpath(folder, "factor")) && isfile(joinpath(folder, "factor_double", "checkpoint.complete")) &&
            !any(contains("_being_made_"), readdir(folder)), "$what, in the folder: " * join(readdir(folder), ", "))
    end
    # a run takes the factor that is there, and one that is asked for has to be there
    folder = joinpath(WORK, "work", "prepared", "too_weak")
    code, output = run_fast("in_double", TMSFSE, "--standard", folder)
    expect(code == 0 && occursin("\"factor_precision\": \"double\"", output), "the run, exit $code:\n" * last(output, 1200))
    code, output = run_fast("in_single", TMSFSE)
    expect(code == 0 && occursin("\"factor_precision\": \"single\"", output), "the run in single precision, exit $code:\n" * last(output, 1200))
    code, output = compare(joinpath(RUNS, "in_double"), joinpath(RUNS, "in_single"), "--tolerance", "exact")
    expect(code == 0 && occursin("(716 compared)", output), "the two factors, exit $code:\n$output")
    # a closure with a swap, whose correction was refused with a factor in double precision
    swap = "\nSwap qe(\"UnskLab\",\"EU\") = pefactreal(\"UnskLab\",\"EU\");\n"
    scope, scenario, closure = (joinpath(WORK, name) for name in ("scope_swap.cmf", "tariff_swap.cmf", "closure_swap"))
    write(scope, read(SCOPE, String) * swap)
    write(scenario, read(TMSFSE, String) * swap)
    code, output = call("prepare.jl", "closure", "--scope", scope, "--paths", PATHS, "--out", closure)
    expect(code == 0, "the closure with a swap, exit $code:\n" * last(output, 1200))
    for (name, extra) in ("swap_in_double" => ["--standard", folder], "swap_in_single" => String[])
        code, output = call("run_fast.jl", "--name", name, "--scenario", scenario, "--scope", scope, "--paths", PATHS,
            "--closure", closure, extra...)
        expect(code == 0, "$name, exit $code:\n" * last(output, 1200))
    end
    code, output = compare(joinpath(RUNS, "swap_in_double"), joinpath(RUNS, "swap_in_single"), "--tolerance", "exact")
    expect(code == 0 && occursin("(716 compared)", output), "the closure with a swap on the two factors, exit $code:\n$output")
    code, output = run_fast("asked_for", TMSFSE, "--standard", folder, "--factor-precision", "single")
    expect(code != 0 && occursin("missing", output), "a factor in single precision, which is not there, exit $code:\n" * last(output, 800))
    # a call that names the precision gets no other
    code, output = withenv("GTAP_FACTOR_PIVOT_EXPONENT" => "0,8") do
        prepare_into(joinpath(WORK, "work", "prepared", "single_only"), "--factor-form", "rows", "--factor-precision", "single")
    end
    expect(code != 0 && occursin("The factor of the matrix failed its check solve", output) &&
        !ispath(joinpath(WORK, "work", "prepared", "single_only", "factor_double")), "single alone, exit $code:\n" * last(output, 1200))
end

# Windows renames no folder of which a program has a file open, as a virus scanner has for a while; Julia's mv then copied
# the factor and stopped at the removal of the first one.
"A new folder among the temporary files, or nothing where an open file holds no folder (other systems, Google Drive)."
function folder_that_is_held()
    folder = mktempdir()
    mkpath(joinpath(folder, "before"))
    held = open(joinpath(folder, "before", "file"), "w")
    renamed = ccall(:jl_fs_rename, Int32, (Cstring, Cstring), joinpath(folder, "before"), joinpath(folder, "after")) >= 0
    close(held)
    return renamed ? nothing : folder
end

test("preparation: a factor takes its name though a program still reads a file of it") do
    folder = folder_that_is_held()
    folder === nothing && return nothing
    from, to = joinpath(folder, "being_made"), joinpath(folder, "its_name")
    mkpath(from)
    write(joinpath(from, "checkpoint.complete"), "whole")
    held = open(joinpath(from, "checkpoint.complete"))
    said = try
        GTAPModelFolder.rename_folder(from, to; patience=1.0)
        "renamed"
    catch problem
        sprint(showerror, problem)
    end
    expect(occursin("is complete, but it could not be renamed", said) && isfile(joinpath(from, "checkpoint.complete")) && !ispath(to),
        "with the file open for good: " * said)
    Timer(_ -> close(held), 2.0)
    GTAPModelFolder.rename_folder(from, to)
    expect(readdir(to) == ["checkpoint.complete"] && !ispath(from), "with the file closed after two seconds")
    # and one that is not kept is removed with the same patience
    held_again = open(joinpath(to, "checkpoint.complete"))
    Timer(_ -> close(held_again), 2.0)
    GTAPModelFolder.remove_folder(to)
    expect(!ispath(to), "the folder that was to go is there")
end

# A finished factor whose folder kept the name it was made under was taken for one in the making, and cleaned away.
test("preparation: a finished factor that could not take its name is kept, and the user is told") do
    folder = folder_that_is_held()
    folder === nothing && return nothing
    mkpath(joinpath(folder, "matrix"))
    foreach(name -> write(joinpath(folder, name), ""), (joinpath("matrix", "artifact.complete"), "structure.jls"))
    code = raw"""
        pushfirst!(LOAD_PATH, ARGS[1])
        using GTAPLauncher
        const scope, paths, kept, out = ARGS[2:end]
        # in place of the process that makes the factor: one that another program holds, beside one that was never finished
        GTAPLauncher.CHILD_STAND_IN[] = function (parts)
            any(endswith("prepare_run.jl"), parts) || return 0
            finished, stopped = ("factor_being_made_" * parts[end] * form for form in ("_held", "_stopped"))      # (the tag of the call)
            for (name, file) in ((finished, "checkpoint.complete"), (stopped, "handle.pds"))
                mkpath(joinpath(out, name))
                write(joinpath(out, name, file), "")
            end
            held = open(joinpath(out, finished, "checkpoint.complete"))
            try
                GTAPLauncher.GTAPModelFolder.rename_folder(joinpath(out, finished), joinpath(out, "factor"); patience=0.0)
            catch problem
                write(joinpath(out, "factor.log"), "ERROR: LoadError: ", sprint(showerror, problem), "\n")
            finally
                close(held)
            end
            return 1
        end
        exit(GTAPLauncher.prepare(["factor", "--scope", scope, "--paths", paths, "--kept-code", kept, "--out", out]))
        """
    said = IOBuffer()
    process = run(pipeline(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "-e", code, joinpath(REPO, "launcher"), SCOPE,
        PATHS, joinpath(WORK, "kept_for_the_stand_in"), folder])); stdout=said, stderr=said))
    output = String(take!(said))
    left = filter(startswith("factor_being_made_"), readdir(folder))
    expect(process.exitcode == 1 && length(left) == 1 && isfile(joinpath(folder, left[1], "checkpoint.complete")),
        "the finished factor is to be the one that is left, exit $(process.exitcode), left: $(join(left, ", "))\n" * last(output, 1200))
    expect(occursin("the factor need not be made again", output) && occursin(left[1] * "\" factor", output),
        "the user is not told:\n" * last(output, 1200))
end

# An error that the diagnosis does not know left nothing on the screen but the record with its exit code.
test("preparation: an error that the diagnosis does not know is given as the log has it") do
    folder = joinpath(WORK, "work", "prepared", "unknown_error")
    code = raw"""
        pushfirst!(LOAD_PATH, ARGS[1])
        using GTAPLauncher
        const scope, paths, kept, out = ARGS[2:end]
        # in place of the process that assembles the matrix
        GTAPLauncher.CHILD_STAND_IN[] = function (parts)
            any(endswith("prepare_run.jl"), parts) || return 0
            write(joinpath(out, "assemble.log"), "ERROR: LoadError: an error of a new kind\nStacktrace:\n [1] main\n")
            return 1
        end
        exit(GTAPLauncher.prepare(["standard", "--scope", scope, "--paths", paths, "--kept-code", kept, "--out", out]))
        """
    said = IOBuffer()
    process = run(pipeline(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "-e", code, joinpath(REPO, "launcher"), SCOPE,
        PATHS, joinpath(WORK, "kept_for_the_stand_in"), folder])); stdout=said, stderr=said))
    output = String(take!(said))
    expect(process.exitcode == 1 && occursin("the preparation failed: an error of a new kind (its logs are in", output),
        "exit $(process.exitcode):\n" * last(output, 1200))
end

test("preparation: without a settings file, what is missing is said") do
    bare = joinpath(WORK, "bare")                   # a copy of the launchers without paths.toml
    mkpath(bare)
    foreach(name -> cp(joinpath(REPO, name), joinpath(bare, name); force=true),
        ("prepare.jl", "launcher_common.jl", "setup.jl", "progress.jl", "preparation_estimate.jl",
            "planning.jl", "aggregation_advice.jl", "VERSION", "scripts", "model"))
    out = joinpath(WORK, "bare_prepared")
    command = Cmd(String[JULIA, "--startup-file=no", joinpath(bare, "prepare.jl"), "standard", "--scope", SCOPE,
        "--db", EXAMPLE, "--out", out])
    said = IOBuffer()
    process = run(pipeline(ignorestatus(addenv(command, "GTAP_LAUNCHER" => "plain")); stdout=said, stderr=said))
    output = String(take!(said))
    expect(process.exitcode != 0 && occursin("no folder for --kept-code", output), "exit $(process.exitcode):\n" * last(output, 800))
    expect(!isdir(out), "a folder was made")
end

test("preparation: capital that the database makes neither mobile nor sluggish is refused in words") do
    # the model takes capital from the mobile and sluggish endowments (ENDWC is subset of ENDWMS); the preparation
    # stopped on such a database with "AXT set 7 is not a subset of target set 11"
    folder = database_copy(joinpath(WORK, "fixed_capital"))
    arrays = GTAPHarIO.read_har(joinpath(folder, "default.prm"))
    flags = arrays[findfirst(array -> strip(array.header) == "EFLG", arrays)]
    capital = findfirst(label -> lowercase(strip(label)) == "capital", flags.labels[1])
    flags.values[capital, :] .= [0, 0, 1]                                        # mobile, sluggish, fixed
    GTAPHarIO.write_har(joinpath(folder, "default.prm"), arrays)
    paths = joinpath(WORK, "paths_fixed_capital.toml")
    write(paths, "database = '$folder'\nwork = '$(joinpath(WORK, "work_fixed_capital"))'\n")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", paths)
    expect(code != 0 && occursin("EFLG must classify capital as mobile or sluggish", output) &&
        occursin("ENDWC to be a subset of ENDWMS", output), "exit $code:\n" * last(output, 800))
    expect(!occursin("AXT set", output), "the refusal speaks of the sets of the model's table:\n" * last(output, 800))
end

# --------------------------------------------------------------------------------------------------- the database

test("database: a prepared folder is refused for another basedata.har or default.prm than its own") do
    prepared()
    code, output = run_fast("same_data", TMSFSE, "--db", database_copy(joinpath(WORK, "db_same")))
    expect(code == 0, "the same database in another folder was refused, exit $code:\n" * last(output, 800))
    # before anything is touched: the results of the earlier run of the name are where they were
    before = state_of(joinpath(RUNS, "same_data"))
    for file in ("basedata.har", "default.prm")
        other = database_copy(joinpath(WORK, "db_other_" * first(split(file, '.'))); change=file)
        for extra in ((), ("--dry-run",))
            code, output = run_fast("same_data", TMSFSE, "--db", other, extra...)
            expect(code != 0 && occursin("is not the $file it was prepared with", output) || !isempty(extra) && code != 0,
                "another $file, exit $code:\n" * last(output, 1200))
            expect(state_of(joinpath(RUNS, "same_data")) == before, "another $file: a file of the earlier run was changed or removed")
        end
    end
end

"Gives the matrix and the factor of a prepared folder another identifier, in the description and in the mark of each."
function identify(folder, identifier; marks=true, descriptions=true)
    for (part, description, mark) in (("matrix", "metadata.jls", "artifact.complete"), ("factor", "checkpoint_metadata.jls", "checkpoint.complete"))
        path = joinpath(folder, part, description)
        if descriptions
            metadata = deserialize(path)
            changes = haskey(metadata, :storage_id) ? (artifact_id=identifier, storage_id=identifier) : (artifact_id=identifier,)
            serialize(path, merge(metadata, changes))
        end
        marks && write(joinpath(folder, part, mark), identifier, "\n")
    end
    return nothing
end

# A folder of before version 2.0.0 has the digest of basedata.har for its identifier, and nothing looked at default.prm.
test("database: a folder that an earlier version prepared is refused for another database than its own") do
    old = joinpath(WORK, "work", "prepared", "standard_old")
    code, output = prepare_into(old)
    expect(code == 0, "the preparation failed:\n" * last(output, 800))
    identify(old, bytes2hex(open(sha256, joinpath(EXAMPLE, "basedata.har"))))
    code, output = run_fast("old_folder", TMSFSE, "--standard", old)
    expect(code == 0, "the folder's own database was refused, exit $code:\n" * last(output, 1200))
    solution_of_before = read(joinpath(RUNS, "old_folder", "results", "julia_integrated_solution.csv"), String)
    for (file, wanted) in ("basedata.har" => "is not the basedata.har it was prepared with", "default.prm" => "of its matrix")
        other = database_copy(joinpath(WORK, "db_old_" * first(split(file, '.'))); change=file)
        code, output = run_fast("old_folder", TMSFSE, "--standard", old, "--db", other)
        expect(code != 0 && occursin(wanted, output), "another $file, exit $code:\n" * last(output, 1500))
        # basedata.har is compared before the run starts; default.prm by the matrix, when the earlier run has made way
        place = file == "basedata.har" ? () : ("replaced_run",)
        expect(read(joinpath(RUNS, "old_folder", place..., "results", "julia_integrated_solution.csv"), String) == solution_of_before,
            "another $file: the results of the earlier run are gone")
    end
end

# The database was known by a file of its own, database_files.txt: without it, or with another one in its place, a run on
# other parameters was taken.
test("database: what identifies a prepared folder cannot be taken away or exchanged") do
    folder = joinpath(WORK, "work", "prepared", "standard_identity")
    code, output = prepare_into(folder)
    expect(code == 0, "the preparation failed:\n" * last(output, 800))
    expect(!isfile(joinpath(folder, "database_files.txt")), "a record beside the matrix, which could be missing or another one")
    mark = joinpath(folder, "matrix", "artifact.complete")
    own = read(mark, String)
    digest(where, file) = bytes2hex(open(sha256, joinpath(where, file)))
    expect(strip(own) == join(("$file=$(digest(EXAMPLE, file))" for file in ("basedata.har", "default.prm", "sets.har")), ";"),
        "the identifier is not made of the digests of the three files: $own")
    other = database_copy(joinpath(WORK, "db_identity"); change="default.prm")
    for (what, text) in ("no identifier" => "", "a digest cut short" => own[1:end-9], "another word" => "complete\n",
            "the identifier of the other database" => replace(own, digest(EXAMPLE, "default.prm") => digest(other, "default.prm")))
        write(mark, text)
        for db in (EXAMPLE, other)
            code, output = run_fast("identity", TMSFSE, "--standard", folder, "--db", db)
            expect(code != 0 && (occursin("has files of another preparation in it", output) || occursin("made from another database", output)),
                "$what, $(db == other ? "another" : "its own") database, exit $code:\n" * last(output, 1200))
        end
    end
    # in both places, so that they agree: the solver looks at the matrix where the identifier says nothing of the files
    identify(folder, "complete")
    code, output = run_fast("identity", TMSFSE, "--standard", folder, "--db", other)
    expect(code != 0 && occursin("of its matrix", output), "an identifier without digests, exit $code:\n" * last(output, 1200))
    code, output = run_fast("identity", TMSFSE, "--standard", folder)
    expect(code == 0, "its own database, known by its matrix, exit $code:\n" * last(output, 1200))
end

"A copy of the example database in which `change` has worked on the arrays of a file, given by their headers."
function database_with(change, name, file)
    folder = database_copy(joinpath(WORK, "db_" * name))
    path = joinpath(folder, file)
    arrays = GTAPHarIO.read_har(path)
    changed = change(Dict(strip(array.header) => array for array in arrays))
    GTAPHarIO.write_har(path, changed isa Function ? filter(changed, arrays) : arrays)
    return folder
end

# The bytes of the code files were in the identity of a prepared folder, and git gives a clone on Windows other line ends than a
# ZIP download has: a folder prepared with the one was refused by the other.
test("preparation: the line ends of the code files do not make another solver") do
    source = replace(read(joinpath(REPO, "scripts", "gtap_native_condensed.jl"), String), "\r\n" => "\n")
    code = source[first(findfirst("const NATIVE_MATRIX_CACHE_CODE_FILES", source)):(first(findfirst("\"\"\"\n    refuse_another_matrix(", source)) - 1)]
    plain(text) = replace(text, "\r\n" => "\n")
    forms = Dict("lf" => plain, "crlf" => text -> replace(plain(text), "\n" => "\r\n"), "changed" => text -> plain(text) * "# another line\n")
    solver = Dict(map(collect(forms)) do (name, form)
        folder = mkpath(joinpath(WORK, "code_" * name))
        for file in filter(endswith(".jl"), readdir(joinpath(REPO, "scripts")))
            write(joinpath(folder, file), name == "changed" && file != "gtap_axt_reader.jl" ? plain(read(joinpath(REPO, "scripts", file), String)) :
                form(read(joinpath(REPO, "scripts", file), String)))
        end
        name => Core.eval(Module(), Meta.parse("begin\nusing SHA\n" * replace(code, "@__DIR__" => repr(folder)) *
            "\n(now=_native_matrix_cache_identity, by_bytes=(paths...) -> _identity_of_files(String, paths...), same=_same_identity)\nend"))
    end)
    files = vcat([joinpath(REPO, "model", name) for name in ("gtapv7.axt", "gtapv7.axs", "gtapv7.tab", "gtapv7.sti")], joinpath(EXAMPLE, "sets.har"))
    ask(name, what, arguments...) = Base.invokelatest(getfield(solver[name], what), arguments...)
    now = Dict(name => ask(name, :now, files...) for name in keys(solver))
    before = Dict(name => ask(name, :by_bytes, files...) for name in keys(solver))       # as up to version 2.1.0
    expect(now["lf"] == now["crlf"] && before["lf"] != before["crlf"], "the two forms have identities of their own")
    expect(now["lf"] == before["lf"], "the identity of a copy with plain line feeds is not what it was")
    for own in ("lf", "crlf"), other in ("lf", "crlf")
        expect(ask(own, :same, before[other], now[own]), "a folder prepared by the $other copy before is refused by the $own copy")
    end
    expect(!ask("lf", :same, now["changed"], now["lf"]) && !ask("changed", :same, before["crlf"], now["changed"]),
        "a solver with other code was taken for the same")
end

# The identifier says of which database a folder was made.  With structure.jls of another folder in it, which has the equations
# held back for flows that its own database lacks, a run ended with infinite results and exit code 0.
test("database: a file of another prepared folder among those of a folder is found") do
    without_exports = database_with("no_exports", "basedata.har") do arrays
        for header in ("VXSB", "VFOB", "VCIF", "VMSB")
            reshape(arrays[header].values, 3, 3, 3)[1, 1, :] .= 0          # food of SSA
        end
    end
    folders = Dict(name => joinpath(WORK, "work", "prepared", "mixed_" * name) for name in ("own", "other", "near"))
    # the third has the matrix of the first with a few other values
    databases = Dict("own" => EXAMPLE, "other" => without_exports,
        "near" => database_copy(joinpath(WORK, "db_near"); change="default.prm"))
    for name in ("own", "other", "near")
        code, output = prepare_into(folders[name], "--db", databases[name])
        expect(code == 0, "the preparation, exit $code:\n" * last(output, 1200))
    end
    expect(isfile(joinpath(folders["other"], "guarded.txt")) && !isfile(joinpath(folders["own"], "guarded.txt")),
        "the second database was to lack flows that the model counts on")
    solution_file(name) = joinpath(RUNS, "mixed_" * name, "results", "julia_integrated_solution.csv")
    for name in ("own", "other")
        code, output = run_fast("mixed_" * name, TMSFSE, "--standard", folders[name], "--db", databases[name])
        expect(code == 0, "the $name folder as it was made, exit $code:\n" * last(output, 1200))
    end
    values = joinpath("matrix", "matrix_nzval.f64")
    for (name, from, file, wanted) in (("own", "other", "structure.jls", "its structure.jls holds back"),
            ("other", "own", "structure.jls", "its structure.jls does not hold back"),
            ("own", "near", values, "entries of its matrix are not"), ("own", "other", values, "bytes; expected"))
        path, of_before = joinpath(folders[name], file), read(solution_file(name))
        isfile(path) || throw(Failed("no $file in the prepared folder: $(readdir(dirname(path)))"))
        made = read(path)
        cp(joinpath(folders[from], file), path; force=true)
        code, output = run_fast("mixed_" * name, TMSFSE, "--standard", folders[name], "--db", databases[name])
        expect(code != 0 && occursin(wanted, output), "$file of the $from folder in the $name one, exit $code:\n" * last(output, 1500))
        kept = joinpath(RUNS, "mixed_" * name, "replaced_run", "results", "julia_integrated_solution.csv")
        expect(isfile(kept) && read(kept) == of_before, "$file: the results of the earlier run are gone")
        write(path, made)
        code, output = run_fast("mixed_" * name, TMSFSE, "--standard", folders[name], "--db", databases[name])
        expect(code == 0, "with its own file again, exit $code:\n" * last(output, 800))
    end
end

# PW_PM(c,r) is zero over zero where a region does not export a commodity, and 1 by the solver.  A formula with a condition on
# it saw what is not a number, for which every comparison is false, and kept the answer.
test("own model: a formula reads the value that the solver gives to zero over zero") do
    without_exports = database_with("no_exports_own", "basedata.har") do arrays
        for header in ("VXSB", "VFOB", "VCIF", "VMSB")
            reshape(arrays[header].values, 3, 3, 3)[1, 1, :] .= 0          # food of SSA
        end
    end
    folder, out = model_folder("zero_by_zero", """
        Coefficient (all,c,COMM)(all,r,REG) LOWRATIO(c,r);
        Formula (all,c,COMM)(all,r,REG) LOWRATIO(c,r) = IF[PW_PM(c,r) < 5, 1];
        Coefficient (all,c,COMM)(all,r,REG) FROMIT(c,r);
        Formula (all,c,COMM)(all,r,REG) FROMIT(c,r) = 1;
        Formula (all,c,COMM)(all,r,REG: PW_PM(c,r) < 5) FROMIT(c,r) = 2 * LOWRATIO(c,r);
        Variable (change)(all,c,COMM)(all,r,REG) low(c,r);
        Equation E_low (all,c,COMM)(all,r,REG) low(c,r) = LOWRATIO(c,r) * y(r);
        Variable (change)(all,c,COMM)(all,r,REG) from(c,r);
        Equation E_from (all,c,COMM)(all,r,REG) from(c,r) = FROMIT(c,r) * y(r);
        """), joinpath(WORK, "work", "prepared", "zero_by_zero")
    code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", PATHS, "--model-dir", folder, "--out", out,
        "--db", without_exports)
    expect(code == 0, "the preparation, exit $code:\n" * last(output, 1500))
    expect(occursin("PW_PM = 1.0 in 1 cells", read(joinpath(out, "guarded.txt"), String)), "guarded.txt does not say what was given")
    code, output = run_fast("zero_by_zero", TMSFSE, "--standard", out, "--model-dir", folder, "--db", without_exports)
    expect(code == 0, "exit $code:\n" * last(output, 1500))
    rates = Dict((fields[1], fields[3], fields[4]) => parse(Float64, fields[8]) for fields in
        (split(line, ',') for line in readlines(joinpath(RUNS, "zero_by_zero", "results", "julia_integrated_solution.csv"))[2:end]))
    for (name, times) in ("low" => 1, "from" => 2), c in ("food", "mnfcs", "svces"), r in ("ssa", "eu", "row")
        expect(abs(rates[(name, c, r)] - times * rates[("y", r, "")]) < 1e-6,
            "$name($c,$r) is $(rates[(name, c, r)]); $times times income is $(times * rates[("y", r, "")])")
    end
end

# The model file gives ESUBQ the default 0 and reads ESBQ behind it; the solver did both in the other order.  Where each
# activity makes one commodity, as in the GTAP Data Base, nothing depends on it.  GEMSIM 12.2: Gragg, 20/40/60 steps in 4 subintervals.
test("database: ESBQ, how well the same commodity of two activities substitutes, is used") do
    folder = database_with("joint", "basedata.har") do arrays
        # a tenth of the output of each of the first two activities is the commodity of the other
        for header in ("MAKS", "MAKB"), region in 1:3
            values = arrays[header].values
            moved = 0.1f0 * min(values[1, 1, region], values[2, 2, region])
            values[[1, 5] .+ 9 * (region - 1)] .-= moved
            values[[2, 4] .+ 9 * (region - 1)] .+= moved
        end
    end
    parameters = GTAPHarIO.read_har(joinpath(folder, "default.prm"))
    parameters[findfirst(array -> strip(array.header) == "ESBQ", parameters)].values .= 0.5f0
    GTAPHarIO.write_har(joinpath(folder, "default.prm"), parameters)
    out = joinpath(WORK, "work", "prepared", "joint")
    code, output = prepare_into(out, "--db", folder)
    expect(code == 0, "the preparation failed:\n" * last(output, 1200))
    code, output = run_fast("joint", TMSFSE, "--standard", out, "--db", folder)
    expect(code == 0, "exit $code:\n" * last(output, 1200))
    rows = readlines(joinpath(RUNS, "joint", "results", "julia_integrated_solution.csv"))
    for (row, wanted, within) in (("ev,1,ssa,,,,", 1100.308, 0.05), ("ev,1,eu,,,,", -797.879, 0.05), ("ev,1,row,,,,", -217.659, 0.05),
            ("qo,2,food,ssa,,,", 3.40568, 0.0005), ("qo,2,mnfcs,ssa,,,", -1.84717, 0.0005), ("del_tbal,1,eu,,,,", -169.087, 0.02))
        value = parse(Float64, split(only(filter(startswith(row), rows)), ',')[7])
        expect(abs(value - wanted) < within, "$row is $value, GEMSIM has $wanted")
    end
    # a file without the header: the default of the model file holds
    without = database_with(_ -> (array -> strip(array.header) != "ESBQ"), "without_esbq", "default.prm")
    code, output = prepare_into(joinpath(WORK, "work", "prepared", "without_esbq"), "--db", without)
    expect(code == 0, "without ESBQ, exit $code:\n" * last(output, 1200))
end

test("database: what the standard model file reads behind a default, and if it is there, is known to the solver") do
    path = joinpath(REPO, "model", "gtapv7.tab")
    last_read, optional = from_source("scripts/gtap_axt_native.jl", "const STANDARD_OPTIONAL_READS", "\"\"\"\nThe model file and the values",
        "(STANDARD_READ_LAST, STANDARD_OPTIONAL_READS)")
    statements = GTAPModelText.model_statements(read(path, String))
    replaced = GTAPModelText.replaced_by_reads(GTAPTabCompiler.parse_tab_program_file(path), statements)
    expect(Set(first.(replaced)) == Set(last_read), "read behind a formula: $(first.(replaced)); the solver has $last_read")
    expect(GTAPModelText.optional_reads(path) == optional, "read if it is there: $(GTAPModelText.optional_reads(path)); the solver has $optional")
end

# Numbers were taken by their places, whatever the names beside them: with the regions of sets.har in another order the
# tariff cut of the example fell on another region, and the run ended well.
test("database: arrays whose elements are not those of the sets, in their order, are refused") do
    turned(array, axis) = begin
        array.labels[axis] .= array.labels[axis][[2, 1, 3]]
        array.values .= selectdim(copy(array.values), axis, [2, 1, 3])
    end
    for (name, file, change, wanted) in (
            ("the regions of sets.har", "sets.har", arrays -> (arrays["REG"].values .= arrays["REG"].values[[2, 1, 3]]; nothing), "does not have the elements of the set REG"),
            ("one flow", "basedata.har", arrays -> (turned(arrays["VDPP"], 2); nothing), "the array VDPP does not have"),
            ("one parameter", "default.prm", arrays -> (turned(arrays["ESBG"], 1); nothing), "the array ESBG does not have"),
            ("the types of mobility", "default.prm", arrays -> (turned(arrays["EFLG"], 2); nothing), "the array EFLG does not have"),
            ("another name", "default.prm", arrays -> (arrays["ETRE"].labels[2][1] = "XXX"; nothing), "place 1 is xxx and not ssa"))
        short = "labels_" * first(split(wanted))  * string(hash(name); base=16)[1:4]
        out = joinpath(WORK, "work", "prepared", short)
        code, output = prepare_into(out, "--db", database_with(change, short, file))
        expect(code != 0 && occursin(wanted, output), "$name, exit $code:\n" * last(output, 1200))
        expect(!isfile(joinpath(out, "matrix", "artifact.complete")), "$name: a matrix was prepared")
    end
end

# GEMPACK stops on an Assertion statement of the model file that does not hold; the solver passed them over.
test("database: what the model file asserts is looked at") do
    for (name, change, wanted) in (
            ("a negative elasticity", arrays -> (arrays["ESBM"].values[1, 1] = -4; nothing), r"Assertion \(all,c,COMM\)\(all,r,REG\) ESUBM\(c,r\) ge 0`, for \(food,ssa\)"),
            ("an endowment without a type", arrays -> (arrays["EFLG"].values[2, :] .= 0; nothing), r"EFLG gives the endowment \w+ 0 types of mobility"),
            ("an endowment with two", arrays -> (arrays["EFLG"].values[1, 1:2] .= 1; nothing), r"EFLG gives the endowment \w+ 2 types of mobility"))
        short = "asserts_" * string(hash(name); base=16)[1:4]
        code, output = prepare_into(joinpath(WORK, "work", "prepared", short), "--db", database_with(change, short, "default.prm"))
        expect(code != 0 && occursin(wanted, output), "$name, exit $code:\n" * last(output, 1200))
    end
    # those of the standard model are all looked at
    prepared()
    passed_over = filter(contains("not looked at: the Assertion"), readlines(joinpath(WORK, "work", "prepared", "standard", "assemble.log")))
    expect(isempty(passed_over), join(passed_over, "\n"))
end

# ------------------------------------------------------------------------------------------------ the aggregation

# The mapping to start from gave every region the land elasticity of the first.
test("aggregation: a mapping that keeps every element leaves the flows and the parameters as they are") do
    folder = database_copy(joinpath(WORK, "db_regional"))
    arrays = GTAPHarIO.read_har(joinpath(folder, "default.prm"))
    varied = 0
    for array in arrays
        array.kind == :real && ndims(array.values) == 2 && strip(array.sets[2]) == "REG" || continue
        foreach(region -> array.values[:, region] .*= 1 + 0.25f0 * region, axes(array.values, 2))
        varied += 1
    end
    expect(varied > 8, "only $varied parameters of the example are by region")
    # and a parameter of a model of the user's own, for which there is no rule
    push!(arrays, GTAPHarIO.har_real("OWNP", "a parameter of my own", "OWNPAR", ["REG"], [["SSA", "EU", "ROW"]], [1.5, 2.5, 3.5]))
    GTAPHarIO.write_har(joinpath(folder, "default.prm"), arrays)
    # a region that imports nothing of a commodity and buys nothing of another, an endowment that no region supplies: the
    # weights of their parameters are zero, and the aggregation wrote 0 in their place
    flows = GTAPHarIO.read_har(joinpath(folder, "basedata.har"))
    flow(header) = flows[findfirst(array -> strip(array.header) == header, flows)].values
    foreach(header -> flow(header)[1, :, 1] .= 0, ("VMFP", "VMFB"))
    foreach(header -> flow(header)[1, 1] = 0, ("VMPP", "VMPB", "VMGP", "VMGB", "VMIP", "VMIB"))
    foreach(header -> flow(header)[2, 2] = 0, ("VDPP", "VMPP", "VDPB", "VMPB"))
    foreach(header -> flow(header)[1, :, :] .= 0, ("EVOS", "EVFB", "EVFP"))
    GTAPHarIO.write_har(joinpath(folder, "basedata.har"), flows)
    mapping, same = joinpath(WORK, "same.agg"), joinpath(WORK, "db_regional_same")
    code, output = call("aggregate.jl", "--source", folder, "--write-mapping", mapping)
    expect(code == 0, "the mapping, exit $code:\n" * last(output, 800))
    code, output = call("aggregate.jl", "--source", folder, "--mapping", mapping, "--out", same)
    expect(code == 0, "the aggregation, exit $code:\n" * last(output, 800))
    for file in ("basedata.har", "default.prm")
        before, after = (Dict(strip(array.header) => array for array in GTAPHarIO.read_har(joinpath(where, file))
            if array.kind == :real) for where in (folder, same))
        for (header, array) in before
            found = after[header].values
            expect(found == array.values, "$file, $header: $(vec(array.values)[1:min(end, 6)]) became $(vec(found)[1:min(end, 6)])")
        end
    end
    # two regions merged: where neither imports the commodity, the simple average of the two
    two = joinpath(WORK, "two_regions.agg")
    write(two, replace(read(mapping, String), r"(?m)^(EU +)(.*&  )EU[ \t]*$" => s"\1\2SSA", r"(?m)^EU +& .*\r?\n" => ""))
    flow("VMFP")[1, :, 2] .= 0
    foreach(header -> flow(header)[1, 2] = 0, ("VMPP", "VMGP", "VMIP"))
    without_imports = joinpath(WORK, "db_without_imports")
    mkpath(without_imports)
    foreach(file -> cp(joinpath(folder, file), joinpath(without_imports, file); force=true), ("sets.har", "default.prm"))
    GTAPHarIO.write_har(joinpath(without_imports, "basedata.har"), flows)
    merged = joinpath(WORK, "db_two_regions")
    code, output = call("aggregate.jl", "--source", without_imports, "--mapping", two, "--out", merged)
    expect(code == 0 && occursin("header OWNP has no aggregation rule and is left out", output), "two regions merged, exit $code:\n" * last(output, 800))
    elasticity(where) = (arrays = GTAPHarIO.read_har(joinpath(where, "default.prm"));
        arrays[findfirst(array -> strip(array.header) == "ESBM", arrays)].values)
    expect(isapprox(elasticity(merged)[1, 1], (elasticity(folder)[1, 1] + elasticity(folder)[1, 2]) / 2; rtol=1e-6),
        "ESBM of a commodity that neither of two regions imports: $(elasticity(folder)[1, 1:2]) became $(elasticity(merged)[1, 1])")
    # a slip in the elasticity of an endowment was passed over, and the average of the database taken
    land = only(line for line in eachline(mapping) if occursin(r"^Land\s.*&.*&.*&", line))
    for slip in ("-0,2", "minus one", "NaN")
        with_slip = joinpath(WORK, "slip.agg")
        write(with_slip, replace(read(mapping, String), land => join([split(land, '&')[1:2]; " $slip "; ""], '&')))
        code, output = call("aggregate.jl", "--source", folder, "--mapping", with_slip, "--out", joinpath(WORK, "db_slip"))
        expect(code != 0 && occursin("which is not a number", output), "the elasticity $slip, exit $code:\n" * last(output, 600))
    end
end

# The arrays were taken by place: with the regions of one flow in another order, names and numbers together, two regions
# exchanged what their households buy, and the world totals were as before.
test("aggregation: arrays whose elements are not those of the sets, in their order, are refused") do
    mapping = joinpath(WORK, "labels.agg")
    code, output = call("aggregate.jl", "--source", EXAMPLE, "--write-mapping", mapping)
    expect(code == 0, "the mapping, exit $code:\n" * last(output, 800))
    turned(array, axis) = begin
        array.labels[axis] .= array.labels[axis][[2, 1, 3]]
        array.values .= selectdim(copy(array.values), axis, [2, 1, 3])
    end
    for (number, (file, change, wanted)) in enumerate((
            ("basedata.har", arrays -> (turned(arrays["VDPP"], 2); nothing), "the array VDPP does not have the elements of the set REG"),
            ("basedata.har", arrays -> (turned(arrays["EVFP"], 2); nothing), "the array EVFP does not have the elements of the set ACTS"),
            ("default.prm", arrays -> (turned(arrays["ESBM"], 1); nothing), "the array ESBM does not have the elements of the set COMM"),
            ("sets.har", arrays -> (arrays["REG"].values .= arrays["REG"].values[[2, 1, 3]]; nothing), "does not have the elements of the set REG")))
        out = joinpath(WORK, "db_labels_out_$number")
        code, output = call("aggregate.jl", "--source", database_with(change, "agg_labels_$number", file), "--mapping", mapping, "--out", out)
        expect(code != 0 && occursin(wanted, output), "$file, exit $code:\n" * last(output, 800))
        expect(!isdir(out) || isempty(readdir(out)), "$file: something was written")
    end
    # the long names of the GTAP Data Base have a byte that is no letter to Julia (Türkiye): version 2.0.1 stopped on it
    path = joinpath(database_copy(joinpath(WORK, "db_long_names")), "sets.har")
    arrays = GTAPHarIO.read_har(path)
    push!(arrays, GTAPHarIO.har_string("LREG", "long names", ["Sub-Saharan Africa", "T\xfcrkiye", "Rest of World"]))
    GTAPHarIO.write_har(path, filter(array -> strip(array.header) != "LREG" || array === last(arrays), arrays))
    code, output = call("aggregate.jl", "--source", dirname(path), "--write-mapping", joinpath(WORK, "long_names.agg"))
    expect(code == 0, "the mapping with long names, exit $code:\n" * last(output, 800))
    code, output = call("aggregate.jl", "--source", dirname(path), "--mapping", joinpath(WORK, "long_names.agg"), "--out",
        joinpath(WORK, "db_long_names_out"))
    expect(code == 0, "long names, exit $code:\n" * last(output, 800))
    # names in another case, and numbers for names, are no other order
    cased = database_with("agg_labels_case", "basedata.har") do arrays
        arrays["VDPP"].labels[2] .= uppercase.(arrays["VDPP"].labels[2])
        arrays["VMPP"].labels[2] .= string.(1:3)
        nothing
    end
    code, output = call("aggregate.jl", "--source", cased, "--mapping", mapping, "--out", joinpath(WORK, "db_labels_case_out"))
    expect(code == 0, "names in capitals, exit $code:\n" * last(output, 800))
end

# With VDPP by region and commodity the flow came out right and the parameters that it weighs did not (INCP 1.00 for 0.80);
# an endowment without a type of mobility became a mobile one.
test("aggregation: arrays over other sets than the model's, and an endowment without a type, are refused") do
    isdefined(@__MODULE__, :GTAPAggregate) || include(joinpath(REPO, "scripts", "gtap_aggregate.jl"))
    dimensions = Base.invokelatest(getglobal, Base.invokelatest(getglobal, @__MODULE__, :GTAPAggregate), :DIMENSIONS)
    program = GTAPTabCompiler.parse_tab_program_file(joinpath(REPO, "model", "gtapv7.tab"))
    sets = Dict(item.name => [uppercase(qualifier.set_name) for qualifier in item.qualifiers] for item in program.coefficients)
    for read_spec in program.reads
        header = uppercase(read_spec.header)
        read_spec.file_name in ("gtapdata", "gtapparm") && !isempty(sets[read_spec.name]) || continue
        expect(get(dimensions, header, nothing) == sets[read_spec.name], "$header: the model has it over $(sets[read_spec.name])")
    end
    mapping = joinpath(WORK, "dimensions.agg")
    code, output = call("aggregate.jl", "--source", EXAMPLE, "--write-mapping", mapping)
    expect(code == 0, "the mapping, exit $code:\n" * last(output, 800))
    exchanged(array) = begin
        reverse!(array.sets)
        reverse!(array.labels)
        array.values = permutedims(array.values)
        nothing
    end
    one_type = "one of its types (mobile, sluggish, fixed) has to be 1"
    for (number, (file, change, wanted)) in enumerate((
            ("basedata.har", arrays -> exchanged(arrays["VDPP"]), "the array VDPP is over (REG,COMM), and the model has it over (COMM,REG)"),
            ("default.prm", arrays -> exchanged(arrays["INCP"]), "the array INCP is over (REG,COMM)"),
            ("basedata.har", arrays -> (arrays["MAKS"].sets[1:2] = ["ACTS", "COMM"]; nothing), "the array MAKS is over (ACTS,COMM,REG)"),
            ("default.prm", arrays -> (arrays["EFLG"].values[1, :] .= 0; nothing), one_type),
            ("default.prm", arrays -> (arrays["EFLG"].values[1, 1:2] .= 1; nothing), one_type),
            ("default.prm", arrays -> (arrays["EFLG"].values[1, :] .*= 0.5f0; nothing), one_type)))
        source, out = database_with(change, "agg_dimensions_$number", file), joinpath(WORK, "db_dimensions_out_$number")
        code, output = call("aggregate.jl", "--source", source, "--mapping", mapping, "--out", out)
        expect(code != 0 && occursin(wanted, output), "$number, exit $code:\n" * last(output, 800))
        expect(!isdir(out) || isempty(readdir(out)), "$number: something was written")
    end
end

# GTAPAgg saves an aggregation as a header array file now.
test("aggregation: the header array file of GTAPAgg gives what its text form gives") do
    text, binary = joinpath(WORK, "two_forms.agg"), joinpath(WORK, "two_forms.agr")
    code, output = call("aggregate.jl", "--source", EXAMPLE, "--write-mapping", text)
    expect(code == 0, "the mapping, exit $code:\n" * last(output, 800))
    write(text, replace(read(text, String), r"(?m)^(EU +)(.*&  )EU[ \t]*$" => s"\1\2SSA", r"(?m)^EU +& .*\r?\n" => ""))
    isdefined(@__MODULE__, :GTAPAggregate) || include(joinpath(REPO, "scripts", "gtap_aggregate.jl"))
    of_module(name) = Base.invokelatest(getglobal, Base.invokelatest(getglobal, @__MODULE__, :GTAPAggregate), name)
    mapping = Base.invokelatest(of_module(:read_agg_file), text)
    sets = Dict(strip(array.header) => array.values for array in GTAPHarIO.read_har(joinpath(EXAMPLE, "sets.har")) if array.kind == :strings)
    arrays(activities) = [GTAPHarIO.har_string(header, "", String.(values)) for (header, values) in (
        "COM" => sets["COMM"], "MCOM" => [mapping.sector_map[lowercase(code)] for code in sets["COMM"]], "ACOM" => mapping.sectors, "ECOM" => mapping.sector_text,
        "ACT" => sets["ACTS"], "MACT" => activities, "AACT" => mapping.sectors, "EACT" => mapping.sector_text,
        "REG" => sets["REG"], "MREG" => [mapping.region_map[lowercase(code)] for code in sets["REG"]], "AREG" => mapping.regions, "EREG" => mapping.region_text,
        "END" => sets["ENDW"], "MEND" => [mapping.endowment_map[lowercase(code)] for code in sets["ENDW"]], "AEND" => mapping.endowments,
        "EEND" => [haskey(mapping.endowment_etrae, name) ? string(mapping.endowment_etrae[name]) : "mobile" for name in mapping.endowments])]
    GTAPHarIO.write_har(binary, arrays([mapping.sector_map[lowercase(code)] for code in sets["ACTS"]]))
    for (form, file) in ("text" => text, "binary" => binary)
        code, output = call("aggregate.jl", "--source", EXAMPLE, "--mapping", file, "--out", joinpath(WORK, "db_form_" * form))
        expect(code == 0, "$form, exit $code:\n" * last(output, 800))
    end
    for file in ("basedata.har", "sets.har", "default.prm")
        expect(read(joinpath(WORK, "db_form_text", file)) == read(joinpath(WORK, "db_form_binary", file)), "$file is another one")
    end
    for (number, (wrong, wanted)) in enumerate((arrays(reverse([mapping.sector_map[lowercase(code)] for code in sets["ACTS"]])) => "are not mapped as the commodities",
            filter(array -> array.header != "MREG", arrays(mapping.sectors)) => "it has no MREG"))
        GTAPHarIO.write_har(binary, wrong)
        code, output = call("aggregate.jl", "--source", EXAMPLE, "--mapping", binary, "--out", joinpath(WORK, "db_form_wrong_$number"))
        expect(code != 0 && occursin(wanted, output), "$wanted, exit $code:\n" * last(output, 800))
    end
end

# ---------------------------------------------------------------------------------------------------- the accuracy

"A scenario whose intervals are not settled by the sweeps of a setting: the EU's tariffs on all goods of SSA cut by 60 per cent."
function large_cut()
    path = joinpath(WORK, "cut_by_60.cmf")
    isfile(path) || write(path, join("Shock tms(\"$commodity\",\"SSA\",\"EU\") = -60;\n" for commodity in ("Food", "Mnfcs", "Svces")))
    return path
end

"The sweeps that each interval of a run took, and the stage residual it ended with (collocation_accuracy.csv)."
function intervals_of(run_name)
    lines = filter(!isempty, readlines(joinpath(RUNS, run_name, "results", "collocation_accuracy.csv")))
    header = split(lines[1], ',')
    sweeps, residual = findfirst(==("completed_iterations"), header), findfirst(==("maximum_scaled_stage_residual"), header)
    rows = [split(line, ',') for line in lines[2:end]]                 # the two columns stand before any quoted field
    return [parse(Int, row[sweeps]) for row in rows], [parse(Float64, row[residual]) for row in rows]
end

test("accuracy: an interval is swept on to a limit that is below the solver's tolerance for a settled one") do
    prepared()
    # The solver takes an interval for settled at 0.0001.  With a limit below that it stopped there, with sweeps left,
    # and the launcher then said `needs refinement` of the interval.
    code, output = run_fast("limit_below", large_cut(), "--refine-limit", "1e-7")
    expect(code == 0, "exit $code:\n" * last(output, 800))
    sweeps, residuals = intervals_of("limit_below")
    expect(length(sweeps) == 4 && maximum(sweeps) > 3, "no interval took a sweep beyond the three of the setting: $sweeps")
    # an interval above the limit has had the three sweeps of the setting and the three of --extra-sweeps
    expect(all(residual <= 1e-7 || taken == 6 for (taken, residual) in zip(sweeps, residuals)),
        "an interval ended above the limit with sweeps left: sweeps $sweeps, residuals $residuals")
    expect(occursin("needs refinement: run", output) == any(>(1e-7), residuals),
        "the launcher and the table of the intervals ($residuals) do not say the same:\n" * last(output, 600))
end

test("accuracy: the summary of a run says of its intervals what the launcher says, without extra sweeps too") do
    prepared()
    # Without extra sweeps the launcher gave the solver no limit, and the summary of the run said that no interval
    # needed refinement of a run that the launcher marked `needs refinement`.
    for (name, options, limit, unsettled) in (("says_no_extra", ("--refine-limit", "1e-7", "--extra-sweeps", "0"), 1e-7, true),
            ("says_extra", ("--refine-limit", "1e-7"), 1e-7, nothing), ("says_default", (), 0.005, false),
            ("says_default_no_extra", ("--extra-sweeps", "0"), 0.005, false))
        code, output = run_fast(name, large_cut(), options...)
        expect(code == 0, "$name: exit $code:\n" * last(output, 800))
        said = occursin("\"needs_refinement\": true", closing(output))
        unsettled === nothing || expect(said == unsettled, "$name: the launcher says needs_refinement $said")
        expect(summary_of(name, "stage_refinement_needed") == string(said), "$name: the launcher says needs_refinement " *
            "$said, the summary of the run " * summary_of(name, "stage_refinement_needed"))
        expect(parse(Float64, summary_of(name, "collocation_refinement_limit")) == limit,
            "$name: the summary has the limit " * summary_of(name, "collocation_refinement_limit"))
        expect(any(>(limit), last(intervals_of(name))) == said, "$name: the table of the intervals says otherwise")
    end
    expect(first(intervals_of("says_no_extra")) == [3, 3, 3, 3], "without extra sweeps the intervals took " *
        string(first(intervals_of("says_no_extra"))) * " sweeps")
    # where no extra sweep is taken, a run without them is the same run
    results_of(name) = read(joinpath(RUNS, name, "results", "julia_integrated_solution.csv"))
    expect(results_of("says_default") == results_of("says_default_no_extra"), "the results at the default limit differ without extra sweeps")
end

test("accuracy: the rule that ends the sweeps of an interval, and the limit at which a run is stopped (stage_accuracy.jl)") do
    code, output = test_file("stage_accuracy.jl"; package=true)
    expect(code == 0, "tests\\stage_accuracy.jl, exit $code:\n" * last(output, 1500))
end

"The words with which the launcher started the solver for a run, and the folder of its kept code (configuration.json)."
function launch_of(run_name)
    text = read(joinpath(RUNS, run_name, "configuration.json"), String)
    plain(word) = replace(String(word), "\\\\" => "\\", "\\\"" => "\"")
    words = [plain(found.captures[1]) for found in
        eachmatch(r"\"((?:[^\"\\]|\\.)*)\"", match(r"\"launch\":\s*\[(.*?)\]"s, text).captures[1])]
    return words, plain(match(r"\"kept_code\":\s*\"((?:[^\"\\]|\\.)*)\"", text).captures[1])
end

"The solver started as the launcher started it for a run, with these options in place of its own: (exit code, everything it printed)."
function solver(run_name, options::Pair{String,String}...)
    words, kept = launch_of(run_name)
    for (name, value) in options
        place = findfirst(==("--" * name), words)
        place === nothing ? append!(words, ("--" * name, value)) : (words[place + 1] = value)
    end
    out = joinpath(WORK, "solver_output.txt")
    command = addenv(Cmd(words), "GTAP_COMPILED_CODE" => kept, "GTAP_GENERATED_CODE_GENERIC" => "1")
    process = open(out, "w") do stream
        run(pipeline(ignorestatus(command); stdout=stream, stderr=stream))
    end
    return process.exitcode, read(out, String)
end

test("accuracy: a program that starts the solver itself can have a run stopped at an interval above a limit") do
    prepared()
    code, output = run_fast("stage_limit", TMSFSE)
    expect(code == 0, "exit $code:\n" * last(output, 800))
    results = joinpath(RUNS, "stage_limit", "results")
    written() = filter(name -> name in ("summary.csv", "julia_integrated_solution.csv") || startswith(name, "checkpoint_interval"),
        isdir(results) ? readdir(results) : String[])
    checkpoints = "write-interval-checkpoints" => "true"
    # a limit that no interval meets: the run stops at the first, before a checkpoint, a summary or a solution
    rm(results; recursive=true)
    code, output = solver("stage_limit", "collocation-stage-limit" => "1e-13", checkpoints)
    expect(code != 0 && occursin("Gauss interval 1 rejected", output), "a limit of 1e-13, exit $code:\n" * last(output, 800))
    expect(isempty(written()), "the run that was stopped left " * join(written(), ", "))
    # no such limit, and a limit for more sweeps that no interval meets: the run ends, and says so of every interval
    code, output = solver("stage_limit", "collocation-refinement-limit" => "1e-13", "collocation-refinement-iterations" => "0",
        checkpoints)
    expect(code == 0 && occursin("needs refinement gauss interval=1 ", output) && !occursin("accepted gauss interval", output),
        "a limit for more sweeps of 1e-13, exit $code:\n" * last(output, 800))
    expect(summary_of("stage_limit", "stage_refinement_needed") == "true" &&
        summary_of("stage_limit", "continuation_complete") == "true", "the summary does not say that the run ended and needs refinement")
    expect(count(startswith("checkpoint_interval"), readdir(results)) == 8, "not the checkpoints of four intervals: " * join(written(), ", "))
    # resumed from those checkpoints with a limit: the intervals that are there are held to it
    foreach(name -> rm(joinpath(results, name)), ("summary.csv", "julia_integrated_solution.csv"))
    code, output = solver("stage_limit", "collocation-stage-limit" => "1e-13", "collocation-refinement-limit" => "1e-13",
        "collocation-refinement-iterations" => "0", checkpoints, "resume" => "true")
    expect(code != 0 && occursin("resuming after interval=4", output) && occursin("Gauss interval 1 rejected", output),
        "resumed with a limit of 1e-13, exit $code:\n" * last(output, 800))
    expect(!isfile(joinpath(results, "summary.csv")), "the resumed run that was stopped wrote a summary")
    # a limit that is not a number of use is refused in words
    for value in ("NaN", "-1")
        code, output = solver("stage_limit", "collocation-stage-limit" => value)
        expect(code != 0 && occursin("The collocation stage limit must be finite and nonnegative", output),
            "a limit of $value, exit $code:\n" * last(output, 600))
    end
end

# -------------------------------------------------------------------------------------------------- the diagnosis

# The sweeps of all runs of a call were taken for those of one: interval 2 of the last hid interval 2 of the first.
test("diagnosis: the runs of one call are looked at one by one, whatever their order") do
    sweep(interval, residuals...) = join("gauss interval=$interval iteration=$number max_scaled_stage_residual=$residual " *
        "max_scaled_stage_residual_header=vdip max_scaled_stage_residual_component_index=1 rest\n"
        for (number, residual) in enumerate(residuals))
    settled = sweep(1, 0.4, 1.0e-3, 1.0e-6) * sweep(2, 0.5, 1.0e-3, 1.0e-6)
    unsettled = sweep(1, 0.4, 1.0e-3, 1.0e-6) * sweep(2, 0.5, 0.4, 0.3)
    stopped = sweep(1, 0.4, 0.9, 1.7) * "ERROR: LoadError: Non-finite state value in vdip\n"
    lines_of(number, text, ends) = "batch scenario=$number label=run_$number started\n" * text *
        (ends ? "batch scenario=$number label=run_$number completed seconds=1.0 output=x\n" : "")
    # for each of two runs: how many cells did not settle, and whether the run is said to have stopped
    function found(first_text, second_text; ends=(true, true))
        log = "the start of the process\r\n" * lines_of(1, first_text, ends[1]) * lines_of(2, second_text, ends[2])
        parts = GTAPFailureDiagnosis.parts_of_log(log, 2)
        expect(all(part -> part.started, parts) && Tuple(part.completed for part in parts) == ends, "the parts of the log: $parts")
        return map(parts) do part
            report, _, cells = GTAPFailureDiagnosis.diagnose(part.text, EXAMPLE, TMSFSE)
            (length(cells), occursin("The solver stopped", report))
        end
    end
    expect(found(unsettled, settled) == [(1, false), (0, false)], "one that did not settle, then one that did: $(found(unsettled, settled))")
    expect(found(settled, unsettled) == [(0, false), (1, false)], "the same two in the other order: $(found(settled, unsettled))")
    expect(found(settled, stopped; ends=(true, false)) == [(0, false), (1, true)], "one that stopped after one that settled")
    # a call whose second run stops: its folder has the diagnosis, that of the third why it has no results
    prepared()
    absurd = joinpath(WORK, "absurd.cmf")
    write(absurd, "Shock tms(\"Food\",\"SSA\",\"EU\") = -99.9999999;\n")
    code, output = call("run_fast.jl", "--name", "good", "bad", "never", "--scenario", TMSFSE, absurd, UNIEUSSA, "--scope",
        SCOPE, "--paths", PATHS)
    of(name) = (file = joinpath(RUNS, name, "results", "diagnosis.txt"); isfile(file) ? read(file, String) : "")
    expect(code != 0, "the second run was to stop:\n" * last(output, 800))
    expect(isempty(of("good")) && occursin("The solver stopped", of("bad")), "the diagnoses of the first two:\n" * of("good") * of("bad"))
    not_started = "run never: not started, since the process stopped in run bad\n"
    expect(of("never") == not_started && occursin(not_started, replace(output, "\r\n" => "\n")),
        "no word of the run that was not started:\n" * of("never") * last(output, 1500))
end

# A shock of -100 per cent, and whatever the solver refuses in words of its own, was an error the diagnosis does not know,
# to be reported.
test("diagnosis: a shock of -100 per cent is explained, and a refusal in words is passed on") do
    prepared()
    scenario = joinpath(WORK, "hundred.cmf")
    write(scenario, "Shock tms(\"Food\",\"SSA\",\"EU\") = -100;\n")
    code, output = run_fast("hundred", scenario)
    expect(code != 0 && occursin("are powers, one plus the rate", output) && !occursin("does not know", output),
        "a shock of -100, exit $code:\n" * last(output, 1200))
    for (file, opening) in (("run_gtap_gragg_condensed.jl", "The tables of the welfare file add up"),
            ("gtap_nonlinear_state.jl", "is exogenous in this closure"))
        expect(occursin(opening, read(joinpath(REPO, "scripts", file), String)), "$file has no message with \"$opening\" any more")
    end
    # a shock on a variable that the closure leaves endogenous: said to be unknown, and to be reported
    for problem in ("component of", "or unavailable component of", "variable")
        message = "Cannot shock endogenous $problem"
        expect(occursin(message, read(joinpath(REPO, "scripts", "gtap_condensed_eq4.jl"), String)), "no message \"$message\" any more")
        said = GTAPFailureDiagnosis.known_errors("ERROR: LoadError: $message qo under this closure\nStacktrace:\n")
        expect(any(contains("only an exogenous variable can be shocked"), said), "not explained: $message")
    end
    for refusal in ("The tables of the welfare file add up the contributions as the standard model does. Run without.",
            "The variable ev is exogenous in this closure.  Swap another one", "line 12 of my.cmf: the solver does not know this")
        said = GTAPFailureDiagnosis.known_errors("ERROR: LoadError: $refusal\nStacktrace:\n")
        expect(any(line -> occursin(refusal, line), said), "not passed on: $refusal")
    end
end

# The launcher looked for the run that was begun and not ended; a process that stops after the last one has none.
test("diagnosis: a process that ends badly after its last run is looked at too") do
    prepared()
    code = raw"""
        pushfirst!(LOAD_PATH, ARGS[1])
        using GTAPLauncher
        const scenario, scope, paths, kept, log = ARGS[2:end]
        # in place of the solver process: its log, and the exit code of one that stopped
        GTAPLauncher.CHILD_STAND_IN[] = function (parts)
            any(endswith("run.jl"), parts) || return 0
            write(log, "batch scenario=1 label=ends_badly started\n",
                "batch scenario=1 label=ends_badly completed seconds=1.0 output=x\nERROR: OutOfMemoryError()\n")
            return 1
        end
        exit(GTAPLauncher.run_fast(["--name", "ends_badly", "--scenario", scenario, "--scope", scope, "--paths", paths,
            "--kept-code", kept]))
        """
    said = IOBuffer()
    process = run(pipeline(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "-e", code, joinpath(REPO, "launcher"), TMSFSE, SCOPE,
        PATHS, joinpath(WORK, "kept_for_the_stand_in"), joinpath(RUNS, "ends_badly", "solve.log")])); stdout=said, stderr=said))
    output = String(take!(said))
    expect(process.exitcode == 1 && occursin("DIAGNOSIS OF THE RUN", output) && occursin("OutOfMemoryError", output),
        "exit $(process.exitcode):\n" * last(output, 1500))
end

# --------------------------------------------------------------------------------------------- the behaviour check

test("behaviour check: flows smaller than single precision holds are not taken for a gap") do
    prepared()
    run_folder = joinpath(RUNS, "for_the_check")
    isfile(joinpath(run_folder, "results", "julia_integrated_solution.csv")) || run_fast("for_the_check", TMSFSE)
    # a purchase of 4e-45 of the domestic and of the imported good (three times the smallest number of single
    # precision), of which rounding made 4e-45 and 3e-45: as a share, a gap of ten percentage points
    folder = joinpath(WORK, "dust")
    mkpath(folder)
    for (source, name, imported) in ((joinpath(EXAMPLE, "basedata.har"), "basedata.har", 4.2f-45),
            (joinpath(run_folder, "results", "julia_gauss_updated.har"), "julia_gauss_updated.har", 2.8f-45))
        arrays = GTAPHarIO.read_har(source)
        for (header, value) in (("VDFP", 4.2f-45), ("VMFP", imported))
            array = arrays[findfirst(array -> strip(array.header) == header, arrays)]
            array.values[1] = value
        end
        GTAPHarIO.write_har(joinpath(folder, name), arrays)
    end
    foreach(name -> cp(joinpath(EXAMPLE, name), joinpath(folder, name); force=true), ("default.prm", "sets.har"))
    cp(joinpath(run_folder, "results", "julia_integrated_solution.csv"), joinpath(folder, "julia_integrated_solution.csv"); force=true)
    code = "using GTAPFastSolver; groups = GTAPFastSolver.GTAPBehaviourCheck.check(ARGS[1], ARGS[1], ARGS[2], ARGS[3]); " *
        "println(\"above the limit: \", sum(g.above for g in groups), \"; cells: \", sum(g.cells for g in groups))"
    output = read(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "--project=" * joinpath(REPO, "package"), "-e", code,
        folder, joinpath(REPO, "model", "gtapv7.tab"), joinpath(REPO, "model", "gtapv7.sti")])), String)
    expect(occursin("above the limit: 0;", output), "the check counts a gap in a flow of 4e-45: " * last(output, 400))
    expect(parse(Int, match(r"cells: (\d+)", output).captures[1]) > 100, "the check looked at nothing: " * output)
end

test("behaviour check: under a shock to the efficiency of imports (ams) the imports are checked (ams_behaviour.jl)") do
    # the check left the two groups of the imports out when a scenario shocked ams
    code, output = test_file("ams_behaviour.jl")
    expect(code == 0, "tests\\ams_behaviour.jl, exit $code:\n" * last(output, 1500))
end

test("behaviour check: with ams made endogenous by a swap the imports are left out, and no gap is reported") do
    prepared()
    # The EU's imports of food are the target and the efficiency of food from SSA the instrument.  The check took
    # ams for unchanged and reported a gap of 3.3 per cent in the price of the composite import that was not there.
    swap = "Swap ams(\"Food\",\"SSA\",\"EU\") = qms(\"Food\",\"EU\");\n"
    scope, scenario = joinpath(WORK, "scope_ams_swap.cmf"), joinpath(WORK, "ams_swap.cmf")
    write(scope, read(SCOPE, String), "\n", swap, "Shock qms(\"Food\",\"EU\") = 1;\n")
    write(scenario, swap, "Shock qms(\"Food\",\"EU\") = 5;\nShock tms(\"Food\",\"SSA\",\"EU\") = -10;\n")
    closure = joinpath(WORK, "work", "prepared", "closure_ams_swap")
    code, output = call("prepare.jl", "closure", "--scope", scope, "--paths", PATHS, "--out", closure)
    expect(code == 0, "the preparation of the closure, exit $code:\n" * last(output, 800))
    code, output = call("run_fast.jl", "--name", "ams_swap", "--scenario", scenario, "--scope", scope, "--paths", PATHS,
        "--closure", closure)
    expect(code == 0 && occursin(", 0 above ", output), "exit $code:\n" * last(output, 800))
    groups = [fields_of(line) for line in readlines(joinpath(RUNS, "ams_swap", "results", "behaviour_check.csv"))[2:end]]
    imports = filter(group -> startswith(group[1], "\"imports by source"), groups)
    expect(length(groups) == 10 && length(imports) == 2, "not the ten groups of the check, two of them of the imports")
    expect(all(group -> group[3] == "0" && occursin("the closure does not fix all components of ams", group[7]), imports),
        "the imports are not left out with the reason: " * join(join.(imports, ','), "; "))
    expect(all(group -> parse(Int, group[3]) > 0 && group[6] == "0", setdiff(groups, imports)), "another group is left out or has a gap")
end

# ---------------------------------------------------------------------------------------------------- the launcher

test("launcher: the exit code of a solver process that ended with -1 is passed on (windows_exit.jl)") do
    # Windows gives 4294967295 for it, and the launcher stopped at its own exit with an InexactError
    code, output = test_file("windows_exit.jl")
    expect(code == 0, "tests\\windows_exit.jl, exit $code:\n" * last(output, 1500))
end

test("launcher: an ordinary call compiles little in the launcher process") do
    # The launcher's own part of a call had grown by a second: Julia compiled 143 methods in it at every call (48 in
    # version 2.1.2).  The workload that is compiled into the launcher package stopped short of the code that
    # estimates a run and writes its record, ran other code for another kind of stream than a call has, and
    # Julia kept none of the methods of its own library that the workload reached with types found at the call.
    prepared()
    trace = joinpath(WORK, "launcher_trace.txt")
    out = joinpath(WORK, "call_output.txt")
    command = Cmd(String[JULIA, "--startup-file=no", "--trace-compile=" * trace, joinpath(REPO, "run_fast.jl"), "--name",
        "little", "--scenario", TMSFSE, "--scope", SCOPE, "--paths", PATHS])
    compiled = 0
    for _ in 1:2        # (the first call may be the one that builds the launcher package or keeps the code of the model)
        rm(trace; force=true)
        process = open(stream -> run(pipeline(ignorestatus(command); stdout=stream, stderr=stream)), out, "w")
        expect(process.exitcode == 0, "the run failed:\n" * last(read(out, String), 1500))
        compiled = isfile(trace) ? countlines(trace) : 0
    end
    expect(compiled <= 60, "the launcher process compiled $compiled methods in an ordinary call (35 when this test was " *
        "written): the workload of launcher\\src\\GTAPLauncher.jl no longer goes through what a call goes through, or Julia " *
        "no longer keeps what the workload compiles (keep_compiled, in the same file)")
end

# The estimate of a run was written to the error stream at every call, where version 2.1.2 wrote nothing unless
# something was wrong.  Windows PowerShell makes an error of every line a program writes there once the stream is
# redirected (2>&1), and a script that stops on errors stopped on a run that went well.
test("launcher: a call that goes well writes nothing to the error stream") do
    prepared()
    said, errors = joinpath(WORK, "quiet_output.txt"), joinpath(WORK, "quiet_errors.txt")
    for (script, arguments) in (("run_fast.jl", ("--name", "quiet", "--scenario", TMSFSE, "--scope", SCOPE, "--paths", PATHS)),
            ("run_fast.jl", ("--scenario", TMSFSE, "--scope", SCOPE, "--paths", PATHS, "--estimate-only")),
            ("prepare.jl", ("standard", "--scope", SCOPE, "--paths", PATHS, "--estimate-only")))
        command = Cmd(String[JULIA, "--startup-file=no", joinpath(REPO, script), arguments...])
        process = open(said, "w") do stream
            open(errors, "w") do error_stream
                run(pipeline(ignorestatus(command); stdout=stream, stderr=error_stream))
            end
        end
        output = read(said, String)
        expect(process.exitcode == 0, "$script $(join(arguments, ' ')): exit $(process.exitcode)\n" * last(output, 800) * read(errors, String))
        expect(isempty(strip(read(errors, String))), "$script $(join(arguments, ' ')) wrote to the error stream: " * first(read(errors, String), 400))
        expect(occursin("Estimated ", output) && startswith(last(split(strip(output), '\n')), "{"),
            "$script $(join(arguments, ' ')): the estimate is not in the output, or the record does not close it:\n" * last(output, 600))
    end
end

# The workload of the launcher package left a task waiting on a timer (the memory guard of a call, which sleeps two
# seconds), and Julia said so at the first call after every update, in words that read like a fault.  Kept in a
# global, such a task made the build fail: every call then compiled the launchers as scripts, and said nothing.
test("launcher: its package builds without a word") do
    out = joinpath(WORK, "build_output.txt")
    code = "pushfirst!(LOAD_PATH, raw\"$(joinpath(REPO, "launcher"))\"); " *
        "Base.compilecache(Base.PkgId(Base.UUID(\"2b01fda0-ab18-4007-afb7-9ab51bc9cf95\"), \"GTAPLauncher\")); " *
        "using GTAPLauncher; print(\"failed in the workload: \", GTAPLauncher.WORKLOAD_FAILED)"
    process = open(out, "w") do stream
        run(pipeline(ignorestatus(Cmd(String[JULIA, "--startup-file=no", "-e", code])); stdout=stream, stderr=stream))
    end
    said = read(out, String)
    expect(process.exitcode == 0 && endswith(strip(said), "failed in the workload: String[]"),
        "the launcher package is not built, or its workload failed (exit $(process.exitcode)):\n" * last(said, 1200))
    expect(strip(said) == "failed in the workload: String[]", "the build of the launcher package says:\n" * first(said, 1200))
end

# The first call after an installation is estimated with five minutes and more for a build of the solver package,
# which the installation has made already.  On a machine with few threads that alone reached the ten minutes at
# which a launcher asks, or stops where there is no terminal: at the first command of the guide.
test("launcher: the allowance for a first build of the solver package does not make a job a long one") do
    isdefined(LauncherUnderTest, :settle_replaced) || Base.include(LauncherUnderTest, joinpath(REPO, "run_fast.jl"))
    launcher(name, arguments...) = Base.invokelatest(Base.invokelatest(getglobal, LauncherUnderTest, name), arguments...)
    room = (ram=64.0, commit=64.0, disk=100.0)
    plan(seconds, pending) = (seconds=seconds, ram_gib=1.0, commit_gib=2.0, disk_gib=0.1, pending=pending)
    timed(warnings) = any(contains("warning threshold"), warnings)
    expect(!timed(launcher(:plan_warnings, plan(700.0, 640.0), room, 600.0, 3.0)), "a job of a minute with a first build of the package is taken for a long one")
    expect(timed(launcher(:plan_warnings, plan(700.0, 0.0), room, 600.0, 3.0)), "a job of 700 seconds is not taken for a long one")
    expect(timed(launcher(:plan_warnings, plan(1300.0, 640.0), room, 600.0, 3.0)), "a job of 660 seconds beside the build is not taken for a long one")
    expect(timed(launcher(:plan_warnings, (seconds=700.0, ram_gib=1.0, commit_gib=2.0, disk_gib=0.1), room, 600.0, 3.0)), "a plan that names no build is not judged by its seconds")
end

# The estimate of a run read the Subtotal statements of its scenario whatever --subtotals said, so that a file with
# such a statement that the solver does not act on, which ran with --subtotals off, stopped the call.
test("command files: with --subtotals off the Subtotal statements are left unread, by the estimate too") do
    prepared()
    scenario = joinpath(WORK, "subtotal_unread.cmf")
    write(scenario, read(TMSFSE, String) * "\nSubtotal tms the tariffs ;\n")
    code, output = run_fast("unread", scenario, "--subtotals", "off")
    expect(code == 0, "with --subtotals off, exit $code:\n" * last(output, 1200))
    code, output = run_fast("unread_on", scenario)
    expect(code != 0 && occursin("has no equals sign", output), "without the option the statement is not refused, exit $code:\n" * last(output, 800))
end

# ----------------------------------------------------------------------------------------------------- the session

"""
A session of run_fast.jl with these options: `work` is given a function that sends one command and returns its exit code
and what the session printed for it.  Returns the exit code of the session.
"""
function in_session(work, options...; paths=PATHS)
    errors = joinpath(WORK, "session_errors.txt")
    command = Cmd(String[JULIA, "--startup-file=no", joinpath(REPO, "run_fast.jl"), "--session", "--scope", SCOPE,
        "--paths", paths, options...])
    process = open(pipeline(ignorestatus(command); stderr=errors), "r+")
    function send(line)
        println(process, line)
        said = String[]
        while true
            answer = readline(process)
            isempty(answer) && eof(process) && throw(Failed("the session ended in: $line\n" * join(last(said, 5), '\n') *
                "\n" * last(read(errors, String), 1500)))
            done = match(r"^\{\"session\": \"done\", \"exit\": (-?\d+)", answer)
            done === nothing || return parse(Int, done.captures[1]), join(said, '\n')
            push!(said, answer)
        end
    end
    try
        work(send)
        println(process, "quit")
    finally
        close(process.in)
        wait(process)
    end
    return process.exitcode
end

"The files of two runs that hold results, byte for byte: the names of those that differ."
differing_results(first_run, second_run, names) = filter(name -> read(joinpath(RUNS, first_run, "results", name)) !=
    read(joinpath(RUNS, second_run, "results", name)), collect(names))

test("session: a run has the results that it has alone, whatever ran before it") do
    prepared()
    solution_files = ("julia_integrated_solution.csv", "julia_gauss_updated.har", "behaviour_check.csv")
    alone = ("s_uni" => (UNIEUSSA, "--welfare", "on"), "s_ref" => (TMSFSE, "--setting", "reference"), "s_acc" => (TMSFSE,))
    for (name, arguments) in alone
        code, output = run_fast(name * "_alone", arguments...)
        expect(code == 0, "$name alone, exit $code:\n" * last(output, 800))
    end
    status = in_session("--calibrate", "off") do send
        for (name, arguments) in (alone..., "s_fast" => (TMSFSE, "--setting", "fast"), "s_acc_again" => (TMSFSE,))
            code, said = send("--name $name --scenario \"$(arguments[1])\" " * join(arguments[2:end], ' '))
            expect(code == 0, "$name in the session, exit $code:\n" * last(said, 800))
            expect(occursin(r"session: solver process \d+ started", said) == (name == "s_uni"),
                "the solver was " * (name == "s_uni" ? "not started" : "started again") * " for $name:\n" * first(said, 600))
        end
    end
    expect(status == 0, "the session ended with $status")
    for (one, other) in ("s_uni" => "s_uni_alone", "s_ref" => "s_ref_alone", "s_acc" => "s_acc_alone", "s_acc_again" => "s_acc_alone")
        names = one == "s_uni" ? (solution_files..., "welfare.har", "volume.har", "subtotals.csv", "welfare_subtotal_1.har") :
            solution_files
        differ = differing_results(one, other, names)
        expect(isempty(differ), "$one and $other differ in " * join(differ, ", "))
    end
end

test("session: a command that is refused and a run that stops end neither the session nor what follows them") do
    prepared()
    run_fast("s_plain", TMSFSE)
    impossible = joinpath(WORK, "impossible.cmf")
    write(impossible, "Shock tms(\"Food\",\"SSA\",\"EU\") = -100;\n")
    status = in_session("--calibrate", "off") do send
        for line in ("--name s_a --scenario nowhere.cmf", "--nome s_a", "--name 's_a",
                "--session --name s_a --scenario \"$TMSFSE\"")
            code, said = send(line)
            expect(code != 0 && !occursin(r"solver process \d+ started", said), "$line, exit $code:\n$said")
        end
        code, said = send("--name s_a --scenario \"$TMSFSE\"")
        expect(code == 0, "the first run, exit $code:\n" * last(said, 800))
        code, said = send("--name s_stops --scenario \"$impossible\"")
        expect(code != 0, "a shock of -100 per cent ended with 0")
        expect(isfile(joinpath(RUNS, "s_stops", "results", "diagnosis.txt")), "the run that stopped has no diagnosis")
        code, said = send("--name s_b --scenario \"$TMSFSE\"")
        expect(code == 0 && occursin(r"solver process \d+ started", said), "the run after the stop, exit $code:\n" * last(said, 800))
    end
    expect(status != 0, "a session with commands that failed ended with 0")
    for name in ("s_a", "s_b")
        differ = differing_results(name, "s_plain", ("julia_integrated_solution.csv", "julia_gauss_updated.har"))
        expect(isempty(differ), "$name and the run alone differ in " * join(differ, ", "))
    end
    for (option, value) in ("--name" => "x", "--scenario" => TMSFSE)
        code, output = call("run_fast.jl", "--session", option, value)
        expect(code == 2 && occursin("belongs in the line of a command", output), "--session $option, exit $code:\n$output")
    end
end

test("session: a system that is not small gets a process of its own, with --stage-mode sequential too") do
    prepared()
    check = joinpath(WORK, "work", "prepared", "standard", "factor_check.toml")
    text = read(check, String)
    expect(occursin(r"unknowns = 716\b", text), "factor_check.toml does not give the unknowns")
    line = "--name s_large --scenario \"$TMSFSE\" "
    try
        status = in_session("--calibrate", "off") do send
            code, said = send(line)
            expect(code == 0 && occursin(r"solver process \d+ started", said), "a small system, exit $code:\n" * last(said, 800))
            write(check, replace(text, r"unknowns = 716\b" => "unknowns = 50000"))
            code, said = send(line * "--stage-mode sequential")
            expect(code == 0 && occursin("gets a process of its own", said), "50,000 unknowns, exit $code:\n" * last(said, 800))
        end
        expect(status == 0, "the session ended with $status")
    finally
        write(check, text)
    end
end

test("session: another database, and one prepared again meanwhile, are read afresh") do
    prepared()
    folder = joinpath(WORK, "session_database")
    settings = joinpath(WORK, "session_paths.toml")
    write(settings, "database = '$folder'\nwork = '$(joinpath(WORK, "session_work"))'\nruns = '$RUNS'\n")
    function prepare_other(change)
        rm(joinpath(WORK, "session_work", "prepared"); recursive=true, force=true)
        database_copy(folder; change=change)
        code, output = call("prepare.jl", "standard", "--scope", SCOPE, "--paths", settings)
        expect(code == 0, "the preparation of the copy, exit $code:\n" * last(output, 800))
    end
    values(name) = read(joinpath(RUNS, name, "results", "julia_integrated_solution.csv"), String)
    prepare_other("basedata.har")
    status = in_session("--calibrate", "off") do send
        for (name, paths, started) in (("s_own", PATHS, true), ("s_other", settings, true), ("s_other_2", settings, false),
                ("s_own_2", PATHS, true))
            code, said = send("--name $name --scenario \"$TMSFSE\" --paths \"$paths\"")
            expect(code == 0 && occursin(r"solver process \d+ started", said) == started, "$name, exit $code:\n" * last(said, 800))
        end
        code, said = send("--name s_other_3 --scenario \"$TMSFSE\" --paths \"$settings\"")
        expect(code == 0, "s_other_3, exit $code:\n" * last(said, 800))
        # a file that the solver has read is not as it was
        touch(joinpath(folder, "default.prm"))
        code, said = send("--name s_touched --scenario \"$TMSFSE\" --paths \"$settings\"")
        expect(code == 0 && occursin("started again", said), "s_touched, exit $code:\n" * last(said, 800))
        # the same folders with another database in them
        expect(first(send("release")) == 0, "the solver process was not released")
        prepare_other(nothing)
        code, said = send("--name s_changed --scenario \"$TMSFSE\" --paths \"$settings\"")
        expect(code == 0 && occursin(r"solver process \d+ started", said), "s_changed, exit $code:\n" * last(said, 800))
    end
    expect(status == 0, "the session ended with $status")
    expect(values("s_own") == values("s_own_2") == values("s_changed"), "the example has other results after another database")
    expect(values("s_other") == values("s_other_2") == values("s_other_3") == values("s_touched") != values("s_own"),
        "the changed database does not have results of its own")
end

# The launcher asked Julia whether the solver process was there, and Julia knows of a process what it heard at the
# launcher's last wait.  A command that came at once after the process had died, under a name that had not been run
# before (the launcher then prints nothing, and so does not wait, before it sends the run), went to a process that
# was gone: exit 1, no results, and a diagnosis that asked the user for a report.  The command after it was served.
test("session: a command that follows the death of the solver process at once is run by another process") do
    prepared()
    code, output = run_fast("s_dead_alone", TMSFSE)
    expect(code == 0, "the run alone, exit $code:\n" * last(output, 800))
    status = in_session("--calibrate", "off") do send
        code, said = send("--name s_dead_before --scenario \"$TMSFSE\"")
        named = match(r"session: solver process (\d+) started", said)
        expect(code == 0 && named !== nothing, "the first run, exit $code:\n" * last(said, 800))
        pid = String(named.captures[1])
        run(pipeline(ignorestatus(Sys.iswindows() ? `taskkill /F /PID $pid` : `kill -9 $pid`); stdout=devnull, stderr=devnull))
        code, said = send("--name s_dead_after --scenario \"$TMSFSE\"")
        expect(code == 0 && occursin(r"session: solver process \d+ started", said),
            "the command after the death of the solver process, exit $code:\n" * last(said, 800))
    end
    expect(status == 0, "the session ended with $status")
    differ = differing_results("s_dead_after", "s_dead_alone", ("julia_integrated_solution.csv", "julia_gauss_updated.har"))
    expect(isempty(differ), "the run after the death of the solver process and the run alone differ in " * join(differ, ", "))
end

# A session started its solver process without Julia's trace of what it compiles, and that trace is what the launcher
# hands to the step that keeps the model code.  Code that a session was the first to compile was kept without its
# compiled methods, and every process after it compiled the code again: on GTAP 12b at 10 x 65, 43 to 45 seconds at
# the start of every session in place of 8, until an ordinary call had been made.  Here the 3 x 3 with its code as
# written (--setup specialized: what a database above the limit for a small one gets) and a store that holds nothing.
test("session: model code that a session is the first to compile is kept with its compiled methods") do
    prepared()
    kept = joinpath(WORK, "session_kept_code")
    rm(kept; recursive=true, force=true)
    compiled = Int[]
    "How many methods the closing record of a run says it compiled (0 for none), or nothing if it does not say."
    function methods_compiled(said)
        found = match(r"\"methods_compiled_in_run\": (\d+|null)", said)
        return found === nothing ? nothing : something(tryparse(Int, found.captures[1]), 0)
    end
    for number in 1:2
        name = "s_compiles_$number"
        status = in_session("--calibrate", "off", "--setup", "specialized", "--kept-code", kept) do send
            code, said = send("--name $name --scenario \"$TMSFSE\"")
            expect(code == 0, "$name, exit $code:\n" * last(said, 800))
            if number == 1
                ahead = match(r"kept code: package \S+: (\d+) functions, (\d+) methods compiled ahead", said)
                expect(ahead !== nothing, "the code that the first run compiled was not kept:\n" * last(said, 800))
                expect(parse(Int, ahead.captures[2]) > 0, "the code was kept without its compiled methods: " * ahead.match)
            end
            count = methods_compiled(said)
            expect(count !== nothing && count > 0, "$name: the closing record does not say how many methods the run compiled")
            push!(compiled, count)
            trace = joinpath(RUNS, name, "compile_trace.txt")
            expect(isfile(trace) && filesize(trace) > 0, "$name has no compile trace in its folder")
            # the same run once more compiles next to nothing, and its own trace says so
            code, said = send("--name $(name)_again --scenario \"$TMSFSE\"")
            again = methods_compiled(said)
            expect(code == 0 && again !== nothing && again < count ÷ 4,
                "$(name)_again, exit $code: $(again) methods compiled after $count in the run before it")
        end
        expect(status == 0, "session $number ended with $status")
    end
    expect(compiled[2] < compiled[1], "the process that found the code kept compiled $(compiled[2]) methods, the one " *
        "that was the first to compile it $(compiled[1])")
end

# ----------------------------------------------------------------------------------------------- the issue report

test("issue report: the base-year values that a diagnosis quotes are withheld") do
    error_file = joinpath(WORK, "error.txt")
    write(error_file, """
        run_fast.jl: the run stopped
        Cells that carried the largest stage residual after a sweep (limit 0.005):
          VDIP(ele,lbn)  residual 1.0 (interval 1, sweep 1); base value US\$ 6.819 m

        Regions of these cells, base data in US\$ million:
          region   investment   depreciation       saving   consumption
          lbn             451           2913         -127         31456

        What is known to cause this, and the swap to try:
          lbn (investment): gross investment is US\$ 451.3 m against depreciation of US\$ 2.9 bn: net investment is negative
          kgz (saving): saving is US\$ -1.3 bn against consumption of US\$ 7.8 bn
        pass=9 residual=3.2e-5
        """)
    report = joinpath(WORK, "issue_report.md")
    code, output = call("report_issue.jl", "--command", "julia run_fast.jl --name mine", "--error-file", error_file, "--out", report)
    expect(code == 0 && isfile(report), "exit $code:\n" * last(output, 800))
    text = read(report, String)
    for value in ("6.819", "451", "2913", "-127", "31456", "2.9 bn", "1.3 bn", "7.8 bn")
        expect(!occursin(value, text), "the report holds the base-year value $value")
    end
    # a draft is written over by the next one, a file of another kind is not
    write(joinpath(WORK, "notes.md"), "my notes")
    for (file, taken) in (report => true, joinpath(WORK, "notes.md") => false)
        code, said = call("report_issue.jl", "--command", "julia run_fast.jl --name mine", "--error-file", error_file, "--out", file)
        expect((code == 0) == taken && occursin("Drafted by", read(file, String)) == taken, "$file, exit $code:\n" * last(said, 600))
    end
    expect(occursin("[withheld]", text) && occursin("VDIP(ele,lbn)", text) && occursin("residual=3.2e-5", text),
        "the report lost what it should keep (the cell, the residual) or does not mark what it withheld")
    # the link carries the report: whoever opens it sends the text to GitHub, and has to know before
    warning, link = findfirst("sends its text to GitHub", output), findfirst("/issues/new?", output)
    expect(warning !== nothing && link !== nothing && first(warning) < first(link),
        "the script does not say, above the link, that opening it sends the report:\n" * output)
end

# ------------------------------------------------------------------------------------------------------- the end

failed = [name for (name, message) in OUTCOMES if !isempty(message)]
println(length(OUTCOMES) - length(failed), " of ", length(OUTCOMES), " tests passed",
    isempty(failed) ? "" : "; failed: " * join(failed, "; "))
exit(isempty(failed) && !isempty(OUTCOMES) ? 0 : 1)
