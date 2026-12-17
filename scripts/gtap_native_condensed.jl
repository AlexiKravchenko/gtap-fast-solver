module GTAPNativeCondensed

using Serialization
using SHA
using SparseArrays
using ..GTAPAXSNative
using ..GTAPAXTNative
using ..GTAPCondensedEQ4
using ..GTAPTabCompiler
using ..GTAPModelText

const XN = GTAPAXSNative
const AN = GTAPAXTNative
const CE = GTAPCondensedEQ4
const TC = GTAPTabCompiler

mutable struct NativeCondensedMatrixCache
    selected::XN.SelectedAXSAXTMatrixCache{Float64}
    endogenous::SparseMatrixCSC{Float64,Int32}
    exogenous::SparseMatrixCSC{Float32,Int32}
    endogenous_count::Int64
    exogenous_count::Int64
end

mutable struct NativeExogenousMatrixCache
    selected::XN.SelectedAXSAXTMatrixCache{Float64}
    matrix::SparseMatrixCSC{Float32,Int32}
end

mutable struct NativeCondensedProvider
    state::AN.AXTNativeState
    static_pass::XN.CompiledAXSStaticPass
    submatrix_pass::AN.CompiledAXTSubmatrixPass
    backsolve_pass::AN.CompiledAXTBacksolvePass
    variables::Vector{CE.CondensedVariable}
    set_names::Vector{String}
    set_elements::Vector{Vector{String}}
    data_reads::Vector{TC.TabRead}
    source_path::String
    matrix_cache_identity::String
    matrix_cache::Union{Nothing,NativeCondensedMatrixCache}
    matrix_cache_source::String
    exogenous_cache::Union{Nothing,NativeExogenousMatrixCache}
    data_token::UInt
    last_timings::Dict{Symbol,Float64}
    guard::Any                      # (guard) nothing, or the EquationGuard of the database
    changes::Set{String}            # (model text) the variables declared as changes; the others are percentages
    own_text::Bool                  # (model text) a model of the user's own, solved as its text says
    # (own text) the first values of the coefficients of the welfare block that a run carries, by the name of its state
    first_values::Dict{String,Vector{Float64}}
end

# (guard) Equations that have no coefficient in a database: every term of such an equation is a flow that the
# database does not have (the three export summaries of a commodity that a region does not export: E_vxwfob,
# E_pxw, E_qxw), so it says 0 = 0 and its row of the matrix is empty.  The variable the equation is named after
# is then held unchanged: a one goes where its own coefficient stands, at every refresh, before the zeros of
# the matrix are dropped.  Found by the preparation (equations_without_coefficients), kept with the structure
# of the prepared folder, and never looked for in a run: a database that has none pays nothing.
mutable struct EquationGuard
    rows::Vector{Int}               # rows of the condensed system
    columns::Vector{Int}            # for each, the column of its variable among all retained variables
    labels::Vector{String}          # for each, the cell as pxw(oil,ind)
    positions::Vector{Int}          # where the ones go in the values of ...
    selected::Any                   # ... this selected matrix (they are found again when it is another)
    # the other places of those rows, as (place in the values, number of the row in `rows`), by selected matrix
    others::IdDict{Any,Vector{Tuple{Int,Int}}}
end
EquationGuard(rows, columns, labels) =
    EquationGuard(rows, columns, labels, Int[], nothing, IdDict{Any,Vector{Tuple{Int,Int}}}())

# The places of a selected matrix that are in the rows of the guard, without the ones it fills itself.
function _other_places(guard::EquationGuard, matrix, filled)
    number = zeros(Int32, size(matrix, 1))
    for (place, row) in pairs(guard.rows)
        number[row] = place
    end
    found = Tuple{Int,Int}[]
    for position in eachindex(matrix.rowval)
        place = number[matrix.rowval[position]]
        place == 0 || position in filled || push!(found, (position, Int(place)))
    end
    return found
end

"""
(guard) Stops when an equation that had no coefficient at the start of the run, and whose variable is held unchanged for
that reason, has one further along the path.  In the standard model this cannot be: a flow that is zero stays zero.  In a
model of the user's own a coefficient can start from zero and grow (what has been collected since the start, say).  The
equation then has something to say, and the one in the place of its own coefficient would make another equation of it.
"""
function _refuse_live_equations(guard::EquationGuard, selected, filled)
    matrix = selected.matrix
    if !haskey(guard.others, selected)
        # two at most, the matrix and that of the shocked variables: what is kept here is kept in memory with its matrix
        length(guard.others) < 2 || empty!(guard.others)
        guard.others[selected] = _other_places(guard, matrix, filled)
    end
    others = guard.others[selected]
    values = matrix.nzval
    for (position, place) in others
        iszero(values[position]) && continue
        label = guard.labels[place]
        error("the equation of $label has no coefficient at the start of the run, where all of them are zero, and has ",
            "one further along the path of the shocks.  The start does not say what $label is there, and the solver holds ",
            "it unchanged, which is wrong from here on.  Write the equation so that its own variable has a coefficient ",
            "that is not zero in the database (divide it by the coefficient that starts from zero), and prepare again")
    end
    return nothing
end

function _guard_positions(guard::EquationGuard, cache)
    selected = cache.selected
    matrix = selected.matrix
    positions = Int[]
    for (row, global_column, label) in zip(guard.rows, guard.columns, guard.labels)
        column = Int(selected.column_mapping[global_column])
        0 < column <= cache.endogenous_count || error(
            "the equation of $label has no coefficient in this database, and $label is not endogenous under " *
            "this closure: the solver can only hold it unchanged where it is an unknown",
        )
        found = 0
        for position in matrix.colptr[column]:(matrix.colptr[column + 1] - 1)
            matrix.rowval[position] == row && (found = Int(position); break)
        end
        found > 0 || error("the equation of $label has no coefficient in this database and no place for its own")
        push!(positions, found)
    end
    return positions
end

# The ones of the guard, into the values of the selected matrix that has just been refreshed.  `at_start`: the data are those
# of the database, for which refuse_another_guard looks at the rows.
function _apply_equation_guard!(provider, cache; at_start=false)
    guard = provider.guard
    guard === nothing && return nothing
    if guard.selected !== cache.selected
        guard.positions = _guard_positions(guard, cache)
        guard.selected = cache.selected
        empty!(guard.others)
    end
    at_start || _refuse_live_equations(guard, cache.selected, guard.positions)
    values = cache.selected.matrix.nzval
    for position in guard.positions
        values[position] = 1.0
    end
    return nothing
end

"""
The equations of the condensed system that have no coefficient for this database and closure (an empty row of
the matrix, and no term in a shocked variable either), each with the variable it is named after: E_pxw(c,r)
with pxw(c,r).  Returns nothing when there is none, the guard otherwise; stops when such an equation cannot be
matched with a variable of the same name over the same sets.
"""
function equations_without_coefficients(provider::NativeCondensedProvider, system)
    filled = falses(size(system.matrix, 1))
    for row in rowvals(system.matrix)
        filled[row] = true
    end
    all(filled) && return nothing
    for row in rowvals(system.exogenous_matrix)
        filled[row] = true
    end
    empty = findall(!, filled)
    isempty(empty) && return nothing
    state, pass = provider.state, provider.static_pass
    equations = sort!([Int(number) for number in pass.retained_equation_numbers];
        by=number -> pass.equation_offsets[number])
    firsts = [pass.equation_offsets[number] for number in equations]
    variable_number = Dict(lowercase(layout.name) => number for (number, layout) in pairs(state.variable_layouts))
    rows, columns, labels = Int[], Int[], String[]
    for row in empty
        equation = state.equation_layouts[equations[searchsortedlast(firsts, row)]]
        component = row - pass.equation_offsets[equations[searchsortedlast(firsts, row)]] + 1
        parts, rest = String[], component - 1
        for (set_number, size) in zip(equation.set_numbers, equation.dimensions)
            push!(parts, state.sets[set_number][rest % size + 1])
            rest ÷= size
        end
        cell = isempty(parts) ? "" : "(" * join(parts, ",") * ")"
        name = lowercase(equation.name)
        number = startswith(name, "e_") ? get(variable_number, name[3:end], 0) : 0
        number > 0 && state.variable_layouts[number].set_numbers == equation.set_numbers &&
            pass.variable_offsets[number] > 0 || error(
            "the equation $(equation.name)$cell has no coefficient in this database, and the solver cannot " *
            "tell which variable to hold unchanged in its place: it does so for an equation E_x over the " *
            "sets of a variable x that the condensation keeps",
        )
        push!(rows, row)
        push!(columns, Int(pass.variable_offsets[number]) + component - 1)
        push!(labels, name[3:end] * cell)
    end
    return EquationGuard(rows, columns, labels)
end

const NONLINEAR_STATE_RATE_NAMES = (
    "pds", "pms", "qes", "peb", "qo", "po", "qc",
    "qga", "pga", "qpa", "ppa", "qinv", "pid", "pim", "pia",
    "qms", "pt", "qst", "psave", "qsave", "pinv", "kb", "dpsum",
    "pfd", "pfm", "qfd", "qfm", "pfe", "pes", "qfe",
    "ps", "pca", "qca",
    "pgd", "pgm", "qgd", "qgm",
    "ppd", "ppm", "qpd", "qpm", "qid", "qim",
    "qxs", "pfob", "pcif", "pmds", "qtmfsd",
    "tms", "tm", "txs", "tx", "to", "tinc", "tpreg", "tpd", "tpm",
    "ams", "atm", "atf", "ats", "atd", "atmfsd", "ptrans",
    "aosec", "aoreg", "aoall", "ao",
    "avasec", "avareg", "ava",
    "aintsec", "aintreg", "aintall", "aint", "qint", "pint",
    "afcom", "afsec", "afreg", "afall", "afa", "qfa", "pfa",
    "afecom", "afesec", "afereg", "afeall", "afe", "qva", "pva",
)

# (own text, gtap_model_text.jl) The coefficients of the welfare block that start from an initial formula and move by an
# Update statement.  A run carries them in its state, under these names with `aux_` before them (gtap_nonlinear_state.jl).
# For the standard model they stay out of the matrix, and the rates they enter are corrected after the solve; for a
# model of the user's own they go into it at every refresh, so that whatever reads them is right.
const WELFARE_COEFFICIENTS = (
    "utilpriv", "utilgov", "utilsave", "incomeev", "utilprivev", "utilgovev", "utilsaveev",
    "vppev", "privexpev", "govexpev", "saveev", "utilelasev",
)
# the variables that move them, by the Update statements of the model
const WELFARE_RATE_NAMES = ("up", "ug", "qsave", "pop", "yev", "upev", "ugev", "qsaveev", "qpev", "ypev", "ygev", "ysaveev",
    "uelasev")

"The variables whose rates a run takes from every solution: those that move its state."
rate_names(own_text::Bool) = own_text ? Tuple(union(NONLINEAR_STATE_RATE_NAMES, WELFARE_RATE_NAMES)) :
    NONLINEAR_STATE_RATE_NAMES

const NATIVE_MATRIX_CACHE_CODE_FILES = (
    "gtap_axt_reader.jl",
    "gtap_axt_compiler.jl",
    "gtap_har_state.jl",
    "gtap_tab_compiler.jl",
    "gtap_tab_formula_codegen.jl",
    "gtap_axt_native.jl",
    "gtap_axs_reader.jl",
    "gtap_axs_native.jl",
    "gtap_condensed_eq4.jl",
    "gtap_native_condensed.jl",
)

# Matrix-cache version 3 included this orchestration file in its identity. The
# sidecar path does not alter the serialized matrix layout or coefficient emitters,
# so retain the compatible identity while existing v3 caches are in service.
const NATIVE_MATRIX_CACHE_V3_CONDENSED_CODE_HASH =
    "de5761e7c0cf0a6ed4b39228b157d8579daede82631853db515e3289e13b4c24"
const NATIVE_MATRIX_CACHE_V3_AXT_NATIVE_CODE_HASH =
    "33b14a4e08cdd0ab82de4b297e7cc0589ddbf9ae47cf196ba3a7fd7ddcadd1c"
const NATIVE_MATRIX_CACHE_V3_EQ4_CODE_HASH =
    "4e10d87665a5fc5a92948945d5ebd423d274db80b5568065c1f9884745a3f7a9"

# (change 10) Two of the files whose content enters the identity now hand the generated code to
# generated_function instead of Core.eval; what that code computes is unchanged.  Their digests are taken of the
# text as it was before (the added lines carry the mark "# (change 10)", the call is renamed back), so the
# structures stored before the change stay valid and any other edit of these files still changes the identity.
# (change 11) The static matrix blocks are made into several functions instead of one (gtap_axs_native.jl), again
# with added lines only, marked "# (change 11)": the same values in the same order, so the same rule applies.
# (Its mark is also found in a file with Windows line ends, as a git checkout can give; the test for the mark of
# change 10 is left as it was, so that an identity taken of such a file before stays what it is.)
# (change 12) Two indices over different sets are compared by their elements (gtap_tab_formula_codegen.jl), added lines
# too.  The standard model compares none.  What a structure holds does not depend on it; a matrix that was prepared with
# the comparison by places is found by its values (refuse_another_matrix).
function _code_before_change_10(text)
    lines = [line for line in split(text, '\n')
             if !endswith(line, "# (change 10)") && !endswith(rstrip(line, '\r'), "# (change 11)") &&
             !endswith(rstrip(line, '\r'), "# (change 12)")]
    return replace(join(lines, '\n'), "generated_function(" => "Core.eval(")
end

# The line ends of the code files say nothing of what the code does, and git gives a clone on Windows others than a ZIP
# download has.  The identity is taken of the files with plain line feeds.  Up to version 2.1.0 it was taken of their bytes: a
# folder prepared then has the identity of the one form or the other, or, from a copy with both, of the files as they are.
# Those two go with the identity here, and a structure that has one of them is taken too.
const _IDENTITIES_BY_BYTES = Dict{String,Vector{String}}()
const _IDENTITIES_LOCK = ReentrantLock()

function _native_matrix_cache_identity(paths...)
    forms = (bytes -> replace(String(bytes), "\r\n" => "\n"),
        bytes -> replace(replace(String(bytes), "\r\n" => "\n"), "\n" => "\r\n"), String)
    identity, others... = [_identity_of_files(form, paths...) for form in forms]
    lock(() -> _IDENTITIES_BY_BYTES[identity] = collect(others), _IDENTITIES_LOCK)
    return identity
end

"Whether a stored structure was made by this code for this model: `stored` is its identity, `own` that of the provider."
_same_identity(stored, own) = stored == own ||
    stored in lock(() -> get(_IDENTITIES_BY_BYTES, own, String[]), _IDENTITIES_LOCK)

function _identity_of_files(code_text, axt_path, axs_path, tab_path, sti_path, sets_path)
    inputs = (
        ("axt", abspath(axt_path)),
        ("axs", abspath(axs_path)),
        ("tab", abspath(tab_path)),
        ("sti", abspath(sti_path)),
        ("sets", abspath(sets_path)),
        (("code/" * name, joinpath(@__DIR__, name)) for name in NATIVE_MATRIX_CACHE_CODE_FILES)...,
    )
    manifest = String[
        "format=3",
        "julia=$(VERSION.major).$(VERSION.minor)",
        "word_size=$(Sys.WORD_SIZE)",
    ]
    for (role, path) in inputs
        isfile(path) || error("Native matrix cache identity input is missing: $path")
        digest = if role == "code/gtap_native_condensed.jl"
            NATIVE_MATRIX_CACHE_V3_CONDENSED_CODE_HASH
        elseif role == "code/gtap_axt_native.jl"
            NATIVE_MATRIX_CACHE_V3_AXT_NATIVE_CODE_HASH
        elseif role == "code/gtap_condensed_eq4.jl"
            NATIVE_MATRIX_CACHE_V3_EQ4_CODE_HASH
        elseif role in ("code/gtap_tab_formula_codegen.jl", "code/gtap_axs_native.jl")
            bytes2hex(sha256(_code_before_change_10(code_text(read(path)))))
        elseif startswith(role, "code/")
            bytes2hex(sha256(code_text(read(path))))
        else
            bytes2hex(sha256(read(path)))
        end
        push!(manifest, "$role=$digest")
    end
    return bytes2hex(sha256(codeunits(join(manifest, '\n'))))
end

"""
    refuse_another_matrix(folder, prepared, own)

(database of a prepared folder, gtap_database_identity.jl) Stops when the matrix of a prepared folder is not the one that the
run has worked out from its own database at the initial data: the folder is of another database, or a file of another
folder is among its own.  The two may be of closures that differ by swaps: compared are the columns that both have.  Two entries
are the same when they differ by less than a millionth of the largest entry of their row (rounding is far below that).
"""
function refuse_another_matrix(folder, prepared, own)
    size(prepared.matrix) == size(own.matrix) &&
        length(prepared.global_to_endogenous) == length(own.global_to_endogenous) ||
        error("The prepared folder $folder was made from another database: its matrix does not have the size of that of the ",
            "database of this run")
    scale = zeros(Float64, size(own.matrix, 1))
    for (row, value) in zip(rowvals(own.matrix), nonzeros(own.matrix))
        scale[row] = max(scale[row], abs(value))
    end
    columns = [(Int(one), Int(other)) for (one, other) in zip(prepared.global_to_endogenous, own.global_to_endogenous)
               if one > 0 && other > 0]
    differing = zeros(Int, length(columns))
    Threads.@threads for number in eachindex(columns)
        one, other = columns[number]
        differing[number] = _entries_that_differ(prepared.matrix, one, own.matrix, other, scale)
    end
    total = sum(differing)
    total == 0 || error("The prepared folder $folder was made from another database: $total entries of its matrix are not ",
        "those of the database of this run.  (Or a file of another prepared folder was put among its files, or it was ",
        "prepared by a version of the solver that worked out a formula of the model in another way.)  Prepare this database ",
        "into a new folder (prepare.jl) and name that folder, or name the database the folder belongs to")
    return nothing
end

"""
    refuse_another_guard(provider, own, source)

(guard) The guard comes from the structure of a prepared folder (`source`), and what it holds back follows the values of the
database.  Stops when it is not that of the matrix which the run has worked out from its own database (`own`, at the
initial data): when an equation that it holds back has a coefficient, or when one without any is not held back.  Under
the guard of another database the variables of live equations would be held unchanged, and the run would end all the same.
"""
function refuse_another_guard(provider::NativeCondensedProvider, own, source)
    filled = zeros(Int32, size(own.matrix, 1))
    for matrix in (own.matrix, own.exogenous_matrix), (row, value) in zip(rowvals(matrix), nonzeros(matrix))
        filled[row] += !iszero(value)
    end
    guard = provider.guard
    live = guard === nothing ? String[] : [label for (row, label) in zip(guard.rows, guard.labels) if filled[row] != 1]
    bare = count(iszero, filled)
    isempty(live) && bare == 0 && return nothing
    error("The prepared folder $(dirname(abspath(source))) has files of another preparation in it: its structure.jls ",
        isempty(live) ? "does not hold back $bare equations that have no coefficient in the database of this run" :
        "holds back $(length(live)) equations that have coefficients in the database of this run ($(first(live)), say)",
        ".  Prepare the database into a new folder (prepare.jl) and name that folder")
end

# How many entries of a column of one matrix and a column of another differ; an entry that one of them lacks is zero there.
function _entries_that_differ(first_matrix, first_column, second_matrix, second_column, scale)
    differing = 0
    i, i_last = first_matrix.colptr[first_column], first_matrix.colptr[first_column + 1]
    j, j_last = second_matrix.colptr[second_column], second_matrix.colptr[second_column + 1]
    @inbounds while i < i_last || j < j_last
        first_row = i < i_last ? Int(first_matrix.rowval[i]) : typemax(Int)
        second_row = j < j_last ? Int(second_matrix.rowval[j]) : typemax(Int)
        row = min(first_row, second_row)
        gap = 0.0
        first_row == row && (gap += Float64(first_matrix.nzval[i]); i += 1)
        second_row == row && (gap -= Float64(second_matrix.nzval[j]); j += 1)
        differing += !(abs(gap) <= 1.0e-6 * scale[row])
    end
    return differing
end

function clone_native_condensed_provider(provider::NativeCondensedProvider)
    clone = deepcopy(provider)
    clone !== provider || error("Native provider clone aliases its source")
    clone.state !== provider.state || error("Native provider state was not cloned")
    if provider.matrix_cache !== nothing
        clone.matrix_cache !== provider.matrix_cache || error(
            "Native provider matrix cache was not cloned",
        )
        clone.matrix_cache.selected.raw_values !==
            provider.matrix_cache.selected.raw_values || error(
            "Native provider raw coefficient values were not cloned",
        )
        clone.matrix_cache.endogenous.nzval !== provider.matrix_cache.endogenous.nzval || error(
            "Native provider endogenous matrix values were not cloned",
        )
    end
    if provider.exogenous_cache !== nothing
        clone.exogenous_cache !== provider.exogenous_cache || error(
            "Native provider exogenous cache was not cloned",
        )
        clone.exogenous_cache.selected.raw_values !==
            provider.exogenous_cache.selected.raw_values || error(
            "Native provider exogenous raw values were not cloned",
        )
        clone.exogenous_cache.matrix.nzval !== provider.exogenous_cache.matrix.nzval ||
            error("Native provider exogenous matrix values were not cloned")
    end
    empty!(clone.last_timings)
    return clone
end

function save_native_condensed_matrix_cache(provider::NativeCondensedProvider, path)
    cache = provider.matrix_cache
    cache === nothing && error("Native matrix cache has not been initialized")
    destination = abspath(path)
    mkpath(dirname(destination))
    temporary = destination * ".tmp.$(getpid())"
    ispath(temporary) && rm(temporary; force=true)
    try
        open(temporary, "w") do stream
            serialize(stream, (
                version=3,
                identity=provider.matrix_cache_identity,
                row_count=provider.static_pass.row_count,
                column_count=provider.static_pass.column_count,
                raw_entry_count=length(cache.selected.raw_values),
                cache=cache,
                # (guard) plain arrays, so that the file names no type of the solver for them
                guard=provider.guard === nothing ? nothing :
                    (rows=provider.guard.rows, columns=provider.guard.columns, labels=provider.guard.labels),
            ))
        end
        mv(temporary, destination; force=true)
        provider.matrix_cache_source = destination
    finally
        ispath(temporary) && rm(temporary; force=true)
    end
    return filesize(destination)
end

function load_native_condensed_matrix_cache!(provider::NativeCondensedProvider, path)
    source = abspath(path)
    isfile(source) || error("Native matrix cache does not exist: $source")
    payload = open(deserialize, source)
    payload.version == 3 || error("Unsupported native matrix cache version")
    _same_identity(payload.identity, provider.matrix_cache_identity) || error(
        "Native matrix cache identity differs from the compiled model inputs or code",
    )
    payload.row_count == provider.static_pass.row_count || error(
        "Native matrix cache row count differs from the compiled model",
    )
    payload.column_count == provider.static_pass.column_count || error(
        "Native matrix cache column count differs from the compiled model",
    )
    cache = payload.cache
    cache isa NativeCondensedMatrixCache || error("Invalid native matrix cache payload")
    length(cache.selected.column_mapping) == payload.column_count || error(
        "Native matrix cache column mapping has the wrong length",
    )
    length(cache.selected.raw_values) == payload.raw_entry_count || error(
        "Native matrix cache raw-value buffer has the wrong length",
    )
    length(cache.selected.raw_to_csc) == payload.raw_entry_count || error(
        "Native matrix cache scatter mapping has the wrong length",
    )
    size(cache.selected.matrix, 1) == payload.row_count || error(
        "Native matrix cache selected matrix has the wrong row count",
    )
    provider.matrix_cache = cache
    provider.matrix_cache_source = source
    provider.exogenous_cache = nothing
    # (guard) a structure stored before the guard existed has none
    kept = hasproperty(payload, :guard) ? payload.guard : nothing
    provider.guard = kept === nothing ? nothing : EquationGuard(kept.rows, kept.columns, kept.labels)
    empty!(provider.last_timings)
    return provider
end

function _condensed_variables(state, static_pass)
    variables = CE.CondensedVariable[]
    for number in static_pass.retained_variable_numbers
        layout = state.variable_layouts[number]
        offset = static_pass.variable_offsets[number]
        push!(variables, CE.CondensedVariable(
            lowercase(layout.name),
            offset,
            layout.component_count,
            Int.(layout.set_numbers),
        ))
    end
    return variables
end

function prepare_native_condensed_provider(
    axt_path,
    axs_path,
    tab_path,
    sti_path,
    sets_path,
    basedata_path,
    parameter_path,
    ;
    timings=nothing,
)
    started = time_ns()
    # (model text) the standard model, or one of the user's own; of the latter, what the solver cannot follow stops here
    own_text = !GTAPModelText.is_standard(tab_path)
    own_text && GTAPModelText.check_model(tab_path)
    state = AN.prepare_axt_native_state(
        axt_path,
        tab_path,
        sets_path,
        basedata_path,
        parameter_path,
        timings=timings,
        own_text=own_text,
    )
    state_done = time_ns()
    sti = TC.parse_tab_sti_file(sti_path)
    sti_done = time_ns()
    static_pass = XN.compile_axs_static_pass(state, sti, axs_path)
    static_done = time_ns()
    submatrix_pass = AN.compile_axt_submatrix_pass(state, sti)
    submatrix_done = time_ns()
    backsolve_pass = AN.compile_axt_backsolve_pass(state, rate_names(own_text))
    backsolve_done = time_ns()
    static_pass.row_count == submatrix_pass.row_count || error(
        "Native AXS and AXT row counts differ",
    )
    static_pass.column_count == submatrix_pass.column_count || error(
        "Native AXS and AXT column counts differ",
    )
    variables = _condensed_variables(state, static_pass)
    sum(variable.component_count for variable in variables) == static_pass.column_count ||
        error("Native retained-variable metadata has the wrong component count")
    # the coefficients that the data of the run go into: those with an Update statement, which in the standard model are
    # all that are read from the database
    moving = own_text ? GTAPModelText.updated_coefficients(tab_path) : nothing
    data_reads = [
        read_spec for read_spec in state.tab_context.program.reads
        if read_spec.file_name == "gtapdata" && (moving === nothing || read_spec.name in moving)
    ]
    first_values = Dict{String,Vector{Float64}}()
    if own_text
        for name in WELFARE_COEFFICIENTS
            first_values["aux_" * name] = copy(_values_of(state, name))
        end
    end
    metadata_done = time_ns()
    matrix_cache_identity = _native_matrix_cache_identity(
        axt_path,
        axs_path,
        tab_path,
        sti_path,
        sets_path,
    )
    identity_done = time_ns()
    if timings !== nothing
        timings[:prepare_axt_state_total] = (state_done - started) / 1e9
        timings[:parse_sti] = (sti_done - state_done) / 1e9
        timings[:compile_axs_static] = (static_done - sti_done) / 1e9
        timings[:compile_axt_submatrices] = (submatrix_done - static_done) / 1e9
        timings[:compile_axt_backsolves] = (backsolve_done - submatrix_done) / 1e9
        timings[:prepare_provider_metadata] = (metadata_done - backsolve_done) / 1e9
        timings[:matrix_cache_identity] = (identity_done - metadata_done) / 1e9
    end
    return NativeCondensedProvider(
        state,
        static_pass,
        submatrix_pass,
        backsolve_pass,
        variables,
        lowercase.(copy(state.axt.set_names)),
        deepcopy(state.sets),
        data_reads,
        abspath(axt_path),
        matrix_cache_identity,
        nothing,
        "",
        nothing,
        zero(UInt),
        Dict{Symbol,Float64}(),
        nothing,
        GTAPModelText.change_variables(state.tab_context.program),
        own_text,
        first_values,
    )
end

"The values of a coefficient of the model file as an array (a coefficient without a set: one value)."
function _values_of(state, name)
    value = get(state.tab_context.values, name, nothing)
    value isa TC.TabArray || error("The model file does not have the coefficient $(uppercase(name)) over the sets of the " *
        "standard model, which the solver carries through a run")
    return value.values
end

"(own text) The first values of what a run carries of the welfare block, as the model file works them out."
function first_welfare_values!(data, provider::NativeCondensedProvider)
    foreach(((key, values),) -> data[key] = copy(values), provider.first_values)
    return data
end

function sync_native_data!(provider::NativeCondensedProvider, data; timings=nothing)
    started = time_ns()
    for read_spec in provider.data_reads
        source = get(data, read_spec.header, nothing)
        source === nothing && read_spec.name == "vernum" && continue        # the version of the database: nothing moves it
        source === nothing && error("The run does not carry $(uppercase(read_spec.name)), which the model file reads from " *
            "the header $(uppercase(read_spec.header)) and moves by an Update statement")
        target = get(provider.state.tab_context.values, read_spec.name, nothing)
        if target isa TC.TabArray
            length(target.values) == length(source) || error(
                "Native state size changed for $(read_spec.header)",
            )
            copyto!(target.values, source)
        elseif target isa Real
            length(source) == 1 || error(
                "Native scalar state $(read_spec.header) received multiple values",
            )
            provider.state.tab_context.values[read_spec.name] = Float64(only(source))
        else
            error("Native state target $(read_spec.name) is unavailable")
        end
    end
    if provider.own_text
        for name in WELFARE_COEFFICIENTS
            source = get(data, "aux_" * name, nothing)
            source === nothing || copyto!(_values_of(provider.state, name), source)
        end
    end
    copied = time_ns()
    AN.refresh_axt_coefficients!(provider.state; timings=timings)
    provider.data_token = objectid(data)
    timings === nothing || (timings[:data_copy] = (copied - started) / 1e9)
    return provider
end

function ensure_native_data!(provider::NativeCondensedProvider, data; timings=nothing)
    provider.data_token == objectid(data) && return false
    sync_native_data!(provider, data; timings=timings)
    return true
end

function _selected_column_mapping(
    provider,
    exogenous_names,
    closure_swaps,
    required_exogenous_shocks,
)
    exogenous = Set(lowercase.(String.(collect(exogenous_names))))
    exogenous_components, _ = CE.resolve_component_closure(
        provider.variables,
        provider.set_names,
        provider.set_elements,
        exogenous,
        closure_swaps,
    )
    required_exogenous_columns = required_exogenous_shocks === nothing ? nothing :
        CE.required_shock_global_columns(
            provider.variables,
            provider.set_names,
            provider.set_elements,
            exogenous,
            required_exogenous_shocks,
            exogenous_components,
        )
    column_count = provider.static_pass.column_count
    mapping = zeros(Int32, column_count)
    global_to_endogenous = zeros(Int32, column_count)
    global_to_exogenous = zeros(Int32, column_count)
    endogenous_column = 0
    for global_column in 1:column_count
        exogenous_components[global_column] && continue
        endogenous_column += 1
        mapping[global_column] = Int32(endogenous_column)
        global_to_endogenous[global_column] = Int32(endogenous_column)
    end
    endogenous_column == provider.static_pass.row_count || error(
        "Native closure has $endogenous_column endogenous components for " *
        "$(provider.static_pass.row_count) equations",
    )
    exogenous_column = 0
    for global_column in 1:column_count
        exogenous_components[global_column] || continue
        if required_exogenous_columns !== nothing &&
            !(global_column in required_exogenous_columns)
            continue
        end
        exogenous_column += 1
        mapping[global_column] = Int32(endogenous_column + exogenous_column)
        global_to_exogenous[global_column] = Int32(exogenous_column)
    end
    required_exogenous_columns === nothing ||
        exogenous_column == length(required_exogenous_columns) || error(
            "Not all native shocked exogenous columns were selected",
        )
    return (
        mapping=mapping,
        endogenous_count=endogenous_column,
        exogenous_count=exogenous_column,
        global_to_endogenous=global_to_endogenous,
        global_to_exogenous=global_to_exogenous,
        exogenous_names=exogenous,
    )
end

function _split_selected_matrix(combined, endogenous_count, exogenous_count)
    size(combined, 2) == endogenous_count + exogenous_count || error(
        "Native selected matrix has the wrong column count",
    )
    endogenous = SparseMatrixCSC(
        size(combined, 1),
        endogenous_count,
        ones(Int32, endogenous_count + 1),
        Int32[],
        Float64[],
    )
    exogenous = SparseMatrixCSC(
        size(combined, 1),
        exogenous_count,
        ones(Int32, exogenous_count + 1),
        Int32[],
        Float32[],
    )
    boundary = Int(combined.colptr[endogenous_count + 1]) - 1
    endogenous_nonzeros = count(!iszero, @view combined.nzval[1:boundary])
    exogenous_nonzeros = count(!iszero, @view combined.nzval[(boundary + 1):end])
    sizehint!(endogenous.rowval, endogenous_nonzeros)
    sizehint!(endogenous.nzval, endogenous_nonzeros)
    sizehint!(exogenous.rowval, exogenous_nonzeros)
    sizehint!(exogenous.nzval, exogenous_nonzeros)
    return _compress_split_matrix!(
        endogenous,
        exogenous,
        combined,
        endogenous_count,
        exogenous_count,
    )
end

function _compress_columns!(target, combined, first_column, column_count)
    # Same result as one push! per kept entry, on all Julia threads: count, prefix sum, copy.
    counts = Vector{Int}(undef, column_count)
    Threads.@threads for local_column in 1:column_count
        source_column = first_column + local_column - 1
        kept = 0
        @inbounds for source in combined.colptr[source_column]:(combined.colptr[source_column + 1] - 1)
            kept += !iszero(combined.nzval[source])
        end
        @inbounds counts[local_column] = kept
    end
    total = 0
    @inbounds for local_column in 1:column_count
        target.colptr[local_column] = Int32(total + 1)
        total += counts[local_column]
    end
    target.colptr[column_count + 1] = Int32(total + 1)
    resize!(target.rowval, total)
    resize!(target.nzval, total)
    _copy_kept_entries!(target.rowval, target.nzval, target.colptr, combined, first_column, column_count)
    return target
end

# Separate function so that the element types are known when the threaded loop is compiled.
function _copy_kept_entries!(rowval, nzval, colptr, combined, first_column, column_count)
    Threads.@threads for local_column in 1:column_count
        source_column = first_column + local_column - 1
        position = Int(colptr[local_column])
        @inbounds for source in combined.colptr[source_column]:(combined.colptr[source_column + 1] - 1)
            value = combined.nzval[source]
            iszero(value) && continue
            rowval[position] = combined.rowval[source]
            nzval[position] = value
            position += 1
        end
    end
    return nothing
end

function _compress_split_matrix!(
    endogenous,
    exogenous,
    combined,
    endogenous_count,
    exogenous_count,
)
    _compress_columns!(endogenous, combined, 1, endogenous_count)
    _compress_columns!(
        exogenous,
        combined,
        endogenous_count + 1,
        exogenous_count,
    )
    return endogenous, exogenous
end

function _refresh_split_matrix!(cache::NativeCondensedMatrixCache)
    return _compress_split_matrix!(
        cache.endogenous,
        cache.exogenous,
        cache.selected.matrix,
        cache.endogenous_count,
        cache.exogenous_count,
    )
end

function _matrix_cache_matches(cache, selection, output_columns)
    cache === nothing && return false
    cache.endogenous_count == selection.endogenous_count || return false
    cache.exogenous_count == selection.exogenous_count || return false
    cache.selected.output_column_count == output_columns || return false
    return cache.selected.column_mapping == selection.mapping
end

function _endogenous_cache_matches(cache, selection)
    cache === nothing && return false
    cache.endogenous_count == selection.endogenous_count || return false
    length(cache.selected.column_mapping) == length(selection.global_to_endogenous) ||
        return false
    @inbounds for global_column in eachindex(selection.global_to_endogenous)
        cached_column = cache.selected.column_mapping[global_column]
        cached_endogenous = 0 < cached_column <= cache.endogenous_count ?
            cached_column : Int32(0)
        cached_endogenous == selection.global_to_endogenous[global_column] || return false
    end
    return true
end

function _exogenous_cache_matches(cache, selection)
    cache === nothing && return false
    cache.selected.output_column_count == selection.exogenous_count || return false
    return cache.selected.column_mapping == selection.global_to_exogenous
end

function _empty_sparse_matrix(::Type{Tv}, row_count, column_count) where {Tv}
    return SparseMatrixCSC(
        row_count,
        column_count,
        ones(Int32, column_count + 1),
        Int32[],
        Tv[],
    )
end

function _prefix_timings!(target, prefix, source)
    for (name, seconds) in source
        target[Symbol(prefix, name)] = seconds
    end
    return target
end

function _refresh_exogenous_cache!(provider, selection)
    timings = Dict{Symbol,Float64}()
    cache_hit = _exogenous_cache_matches(provider.exogenous_cache, selection)
    if cache_hit
        _refresh_selected_cache!(
            provider.exogenous_cache.selected,
            provider.static_pass,
            provider.submatrix_pass,
            provider.state;
            timings=timings,
        )
    else
        expected_nnz = max(1024, 24 * selection.exogenous_count)
        selected = XN.build_axs_axt_selected_cache(
            provider.static_pass,
            provider.submatrix_pass,
            provider.state,
            selection.global_to_exogenous,
            selection.exogenous_count;
            output_value_type=Float64,
            expected_nnz=expected_nnz,
            timings=timings,
        )
        matrix = _empty_sparse_matrix(
            Float32,
            provider.static_pass.row_count,
            selection.exogenous_count,
        )
        sizehint!(matrix.rowval, nnz(selected.matrix))
        sizehint!(matrix.nzval, nnz(selected.matrix))
        provider.exogenous_cache = NativeExogenousMatrixCache(selected, matrix)
    end
    _compress_columns!(
        provider.exogenous_cache.matrix,
        provider.exogenous_cache.selected.matrix,
        1,
        selection.exogenous_count,
    )
    return provider.exogenous_cache.matrix, cache_hit, timings
end

# --- additions of the FTA benchmark task, change 7: a faster refresh that gives the same matrix -----------

const _PARTITION_VALUE_COUNTS = WeakKeyDict{Any,Vector{Int}}()
const _PARTITION_VALUE_COUNTS_LOCK = ReentrantLock()

# The refresh of a stored selection, as XN.refresh_axs_axt_selected_cache!, but the matrix blocks write their
# values by position straight into the raw-value array (no per-thread buffers, no copy).  How many values each
# partition writes is found at the first refresh of a structure in a process, one partition after another.
# The per-thread buffers that come with a stored structure are not used and are released.
function _refresh_selected_cache!(cache, static_pass, submatrix_pass, state; timings=nothing)
    partitions = length(submatrix_pass.partition_runs)
    empty_indices = Int32[]
    emitter = AN.NativeValueEmitter()
    raw = cache.raw_values
    started = time_ns()
    empty!(raw)
    Base.invokelatest(
        static_pass.run!,
        state.coefficients,
        cache.column_mapping,
        empty_indices,
        empty_indices,
        raw,
        emitter,
    )
    static_done = time_ns()
    static_count = length(raw)
    total = length(cache.raw_to_csc)
    static_count <= total || error(
        "Native coefficient sparsity changed from $total entries; rebuild the selected matrix cache",
    )
    counts = lock(_PARTITION_VALUE_COUNTS_LOCK) do
        get(_PARTITION_VALUE_COUNTS, cache, nothing)
    end
    resize!(raw, total)
    if counts === nothing || length(counts) != partitions
        for buffer in cache.submatrix_value_buffers
            empty!(buffer)
            sizehint!(buffer, 0)
        end
        scratch = Vector{eltype(raw)}(undef, total - static_count)
        counts = zeros(Int, partitions)
        written = static_count
        for partition in 1:partitions
            sink = AN.NativeValueSink(scratch, 0, length(scratch))
            Base.invokelatest(
                submatrix_pass.partition_runs[partition],
                state.coefficients,
                cache.column_mapping,
                empty_indices,
                empty_indices,
                sink,
                emitter,
            )
            counts[partition] = sink.position
            written + sink.position <= total || error(
                "Native coefficient sparsity changed from $total entries; rebuild the selected matrix cache",
            )
            copyto!(raw, written + 1, scratch, 1, sink.position)
            written += sink.position
        end
        written == total || error(
            "Native coefficient sparsity changed from $total to $written entries; " *
            "rebuild the selected matrix cache",
        )
        lock(_PARTITION_VALUE_COUNTS_LOCK) do
            _PARTITION_VALUE_COUNTS[cache] = counts
        end
    else
        static_count + sum(counts) == total || error(
            "Native coefficient sparsity changed from $total to $(static_count + sum(counts)) entries; " *
            "rebuild the selected matrix cache",
        )
        offsets = cumsum(vcat(static_count, counts))
        Threads.@threads :dynamic for partition in 1:partitions
            sink = AN.NativeValueSink(raw, offsets[partition], offsets[partition + 1])
            Base.invokelatest(
                submatrix_pass.partition_runs[partition],
                state.coefficients,
                cache.column_mapping,
                empty_indices,
                empty_indices,
                sink,
                emitter,
            )
            sink.position == offsets[partition + 1] || error(
                "Native coefficient sparsity changed in partition $partition; " *
                "rebuild the selected matrix cache",
            )
        end
    end
    submatrix_done = time_ns()
    _add_raw_values!(
        cache.matrix.nzval,
        cache.raw_to_csc,
        raw,
        cache.has_duplicate_entries,
        THREADED_ADD[] ? _later_values(cache) : nothing,
    )
    scatter_done = time_ns()
    if timings !== nothing
        timings[:static_emission] = (static_done - started) / 1e9
        timings[:submatrix_emission] = (submatrix_done - static_done) / 1e9
        timings[:value_scatter] = (scatter_done - submatrix_done) / 1e9
        timings[:raw_entry_count] = Float64(length(raw))
        timings[:csc_entry_count] = Float64(nnz(cache.matrix))
    end
    return cache.matrix
end

# (change 9a) The values are added into the matrix on all Julia threads, with the same result bit for bit.
# Nearly every matrix entry receives one value.  The first value of each entry is written by the thread that
# owns its stretch of values, so no two threads write the same entry; the few later values of an entry are then
# added one after another, in the order of the plain loop.  GTAP_NATIVE_THREADED_ADD=0: the plain loop.
const THREADED_ADD = Ref(get(ENV, "GTAP_NATIVE_THREADED_ADD", "1") != "0")
const _LATER_VALUES = WeakKeyDict{Any,Any}()
const _LATER_VALUES_LOCK = ReentrantLock()

# The values that are not the first of their matrix entry, in ascending order; found once per structure.
# `nothing` if some entry receives no value at all: the plain loop sets such an entry to zero.
function _later_values(cache)
    positions = cache.raw_to_csc
    entry_count = length(cache.matrix.nzval)
    key = (objectid(positions), length(positions), entry_count)
    record = lock(_LATER_VALUES_LOCK) do
        get(_LATER_VALUES, cache, nothing)
    end
    record !== nothing && record.key == key && return record.later
    seen = falses(entry_count)
    later = Int32[]
    @inbounds for index in eachindex(positions)
        position = positions[index]
        if seen[position]
            push!(later, Int32(index))
        else
            seen[position] = true
        end
    end
    result = all(seen) ? later : nothing
    lock(_LATER_VALUES_LOCK) do
        _LATER_VALUES[cache] = (key=key, later=result)
    end
    return result
end

function _add_raw_values!(target, positions, raw, has_duplicates, later=nothing)
    if later === nothing || Threads.nthreads() == 1 || (!has_duplicates && !isempty(later))
        if has_duplicates
            fill!(target, zero(eltype(target)))
            @inbounds for index in eachindex(raw)
                target[positions[index]] += raw[index]
            end
        else
            @inbounds for index in eachindex(raw)
                target[positions[index]] = raw[index]
            end
        end
        return target
    end
    total = length(raw)
    chunks = max(1, min(4 * Threads.nthreads(), div(total, 500_000)))
    Threads.@threads :dynamic for chunk in 1:chunks
        _write_first_values!(
            target,
            positions,
            raw,
            later,
            div((chunk - 1) * total, chunks) + 1,
            div(chunk * total, chunks),
            has_duplicates,
        )
    end
    @inbounds for index in later
        target[positions[index]] += raw[index]
    end
    return target
end

# Values first_index to last_index, leaving out the later values of an entry.  With duplicate entries the plain
# loop starts every entry from zero and adds, so the first value is written as zero plus the value (this
# matters only for the sign of a zero).
function _write_first_values!(target, positions, raw, later, first_index, last_index, from_zero)
    cursor = searchsortedfirst(later, first_index)
    next_later = cursor <= length(later) ? Int(later[cursor]) : 0
    start = zero(eltype(target))
    @inbounds for index in first_index:last_index
        if index == next_later
            cursor += 1
            next_later = cursor <= length(later) ? Int(later[cursor]) : 0
        else
            value = raw[index]
            target[positions[index]] = from_zero ? start + value : value
        end
    end
    return nothing
end

const _SELECTION_MEMO = WeakKeyDict{Any,Any}()
const _SELECTION_MEMO_LOCK = ReentrantLock()

# The closure selection of the last call, kept while the closure, the swaps and the shocks are the same.
function _selected_column_mapping_cached(provider, exogenous_names, closure_swaps, required_exogenous_shocks)
    key = hash((exogenous_names, closure_swaps, required_exogenous_shocks))
    entry = lock(_SELECTION_MEMO_LOCK) do
        get(_SELECTION_MEMO, provider, nothing)
    end
    entry !== nothing && entry.key == key && return entry.selection
    selection = _selected_column_mapping(
        provider,
        exogenous_names,
        closure_swaps,
        required_exogenous_shocks,
    )
    lock(_SELECTION_MEMO_LOCK) do
        _SELECTION_MEMO[provider] = (key=key, selection=selection)
    end
    return selection
end

function evaluate_native_condensed_system(
    provider::NativeCondensedProvider,
    data;
    exogenous_names=CE.BASIC_GTAP_CLOSURE,
    closure_swaps=NamedTuple[],
    required_exogenous_shocks=nothing,
    expected_nnz::Integer=0,
    at_start::Bool=false,
)
    timings = empty!(provider.last_timings)
    started = time_ns()
    sync_native_data!(provider, data; timings=timings)
    synchronized = time_ns()
    selection = _selected_column_mapping_cached(
        provider,
        exogenous_names,
        closure_swaps,
        required_exogenous_shocks,
    )
    selected = time_ns()
    output_columns = selection.endogenous_count + selection.exogenous_count
    cache_hit = _matrix_cache_matches(provider.matrix_cache, selection, output_columns)
    endogenous_cache_hit = cache_hit || _endogenous_cache_matches(
        provider.matrix_cache,
        selection,
    )
    exogenous_cache_hit = false
    cache_checked = time_ns()
    if cache_hit
        _refresh_selected_cache!(
            provider.matrix_cache.selected,
            provider.static_pass,
            provider.submatrix_pass,
            provider.state;
            timings=timings,
        )
        _apply_equation_guard!(provider, provider.matrix_cache; at_start=at_start)
        matrix, exogenous_matrix = _refresh_split_matrix!(provider.matrix_cache)
    elseif endogenous_cache_hit
        _refresh_selected_cache!(
            provider.matrix_cache.selected,
            provider.static_pass,
            provider.submatrix_pass,
            provider.state;
            timings=timings,
        )
        _apply_equation_guard!(provider, provider.matrix_cache; at_start=at_start)
        matrix, _ = _refresh_split_matrix!(provider.matrix_cache)
        exogenous_matrix, exogenous_cache_hit, exogenous_timings =
            _refresh_exogenous_cache!(provider, selection)
        at_start || provider.guard === nothing ||
            _refuse_live_equations(provider.guard, provider.exogenous_cache.selected, ())
        _prefix_timings!(timings, "exogenous_", exogenous_timings)
    else
        selected_cache = XN.build_axs_axt_selected_cache(
            provider.static_pass,
            provider.submatrix_pass,
            provider.state,
            selection.mapping,
            output_columns;
            output_value_type=Float64,
            expected_nnz=expected_nnz,
            timings=timings,
        )
        matrix, exogenous_matrix = _split_selected_matrix(
            selected_cache.matrix,
            selection.endogenous_count,
            selection.exogenous_count,
        )
        provider.matrix_cache = NativeCondensedMatrixCache(
            selected_cache,
            matrix,
            exogenous_matrix,
            selection.endogenous_count,
            selection.exogenous_count,
        )
        provider.matrix_cache_source = ""
        provider.exogenous_cache = nothing
        warmup_started = time_ns()
        warmup_timings = Dict{Symbol,Float64}()
        XN.refresh_axs_axt_selected_cache!(
            selected_cache,
            provider.static_pass,
            provider.submatrix_pass,
            provider.state;
            timings=warmup_timings,
        )
        _apply_equation_guard!(provider, provider.matrix_cache; at_start=at_start)
        matrix, exogenous_matrix = _refresh_split_matrix!(provider.matrix_cache)
        timings[:value_emitter_warmup] = (time_ns() - warmup_started) / 1e9
        for (name, seconds) in warmup_timings
            timings[Symbol("warmup_", name)] = seconds
        end
    end
    matrix_done = time_ns()
    timings[:coefficient_refresh] = (synchronized - started) / 1e9
    timings[:closure_selection] = (selected - synchronized) / 1e9
    timings[:cache_check] = (cache_checked - selected) / 1e9
    timings[:matrix_refresh_total] = (matrix_done - cache_checked) / 1e9
    timings[:cache_hit] = cache_hit ? 1.0 : 0.0
    timings[:endogenous_cache_hit] = endogenous_cache_hit ? 1.0 : 0.0
    timings[:exogenous_cache_hit] = exogenous_cache_hit ? 1.0 : 0.0
    endogenous_variables = CE.CondensedVariable[]
    for variable in provider.variables
        columns = variable.global_offset:(
            variable.global_offset + variable.component_count - 1
        )
        any(column -> selection.global_to_endogenous[column] > 0, columns) &&
            push!(endogenous_variables, variable)
    end
    return CE.CondensedEquationSystem(
        matrix,
        exogenous_matrix,
        provider.variables,
        endogenous_variables,
        selection.global_to_endogenous,
        selection.global_to_exogenous,
        provider.set_names,
        provider.set_elements,
        selection.exogenous_names,
        "native:" * provider.source_path,
    )
end

function detach_native_condensed_system(system::CE.CondensedEquationSystem)
    return CE.CondensedEquationSystem(
        copy(system.matrix),
        copy(system.exogenous_matrix),
        system.variables,
        system.endogenous_variables,
        system.global_to_endogenous,
        system.global_to_exogenous,
        system.set_names,
        system.set_elements,
        system.exogenous_names,
        system.source_path,
    )
end

# The endogenous components of one retained variable, from the solution of the condensed system.  Its other
# components keep the zero the array was made with.
function _retained_rates!(values, solution, to_endogenous, offset)
    last_column = offset + length(values) - 1
    last_column <= length(to_endogenous) || error("a retained variable reaches beyond the columns of the system")
    for component in eachindex(values)
        column = to_endogenous[offset + component - 1]
        if column > 0
            values[component] = solution[column]
        end
    end
    return values
end

# The shocked exogenous components of the retained variables.  `ranges`: (first column, components, variable
# number) of each retained variable wanted, in the order of the columns.  A component is shocked once: the
# reader of the command file refuses a second shock of it (gtap_command_file.jl).
function _shocked_rates!(rates, applied_shocks, ranges, to_endogenous, to_exogenous)
    isempty(ranges) && return rates
    firsts = [range[1] for range in ranges]
    for shock in applied_shocks
        global_column = Int(shock.global_column)
        position = searchsortedlast(firsts, global_column)
        position == 0 && continue
        first_column, count, number = ranges[position]
        global_column < first_column + count || continue
        to_endogenous[global_column] > 0 && continue
        to_exogenous[global_column] > 0 || continue
        rates[number][global_column - first_column + 1] = Float64(shock.value)
    end
    return rates
end

function evaluate_native_variable_rates(
    provider::NativeCondensedProvider,
    system,
    solution,
    applied_shocks;
    coefficients=nothing,
)
    pass = provider.backsolve_pass
    layouts = provider.state.variable_layouts
    rates = [Float64[] for _ in eachindex(layouts)]
    target_numbers = Set(pass.target_variable_numbers)
    to_endogenous = system.global_to_endogenous
    to_exogenous = system.global_to_exogenous
    ranges = Tuple{Int,Int,Int}[]

    for number in pass.required_variable_numbers
        layout = layouts[number]
        values = zeros(Float64, layout.component_count)
        offset = Int(provider.static_pass.variable_offsets[number])
        if offset > 0
            _retained_rates!(values, solution, to_endogenous, offset)
            push!(ranges, (offset, length(values), Int(number)))
        elseif !(number in target_numbers)
            error(
                "AXT backsolve dependency $(layout.name) is neither retained nor backsolved",
            )
        end
        rates[number] = values
    end
    _shocked_rates!(rates, applied_shocks, sort!(ranges), to_endogenous, to_exogenous)

    # `coefficients`: the arrays as they were when this system was refreshed (stage batching); default live
    AN.evaluate_axt_backsolves!(
        pass,
        provider.state,
        rates;
        coefficients=(coefficients === nothing ? provider.state.coefficients : coefficients),
    )
    output = Dict{String,Any}()
    for number in pass.requested_variable_numbers
        layout = layouts[number]
        output[lowercase(layout.name)] = reshape(
            rates[number],
            Tuple(layout.dimensions),
        )
    end
    return output
end

# --- additions of the FTA benchmark task (2 December 2026): one provider serving several stage evaluations ---

# Give the refreshed matrix to the caller and let the provider refresh into another buffer next time
# (`spare`: a matrix released earlier, or nothing).  Without this the next refresh would overwrite it.
function release_native_condensed_system!(provider::NativeCondensedProvider, system, spare)
    cache = provider.matrix_cache
    (cache !== nothing && system.matrix === cache.endogenous) ||
        return detach_native_condensed_system(system)
    spare === nothing || size(spare) == size(system.matrix) || error(
        "Spare matrix buffer has the wrong dimensions",
    )
    cache.endogenous = spare === nothing ? _empty_sparse_matrix(
        Float64,
        size(system.matrix, 1),
        size(system.matrix, 2),
    ) : spare
    return CE.CondensedEquationSystem(
        system.matrix,
        copy(system.exogenous_matrix),
        system.variables,
        system.endogenous_variables,
        system.global_to_endogenous,
        system.global_to_exogenous,
        system.set_names,
        system.set_elements,
        system.exogenous_names,
        system.source_path,
    )
end

backsolve_coefficient_numbers(provider::NativeCondensedProvider) =
    AN.axt_backsolve_coefficient_numbers(provider.state, rate_names(provider.own_text))

# Copy the coefficient arrays the backsolve reads into `buffer` (allocated on first use).  Every other entry is
# one shared array of NaN, so that a read outside the copied set cannot go unnoticed.
function snapshot_backsolve_coefficients!(buffer, provider::NativeCondensedProvider, numbers)
    live = provider.state.coefficients
    if buffer === nothing
        poison = fill(NaN, maximum(length, live; init=1))
        buffer = Vector{Vector{Float64}}(undef, length(live))
        fill!(buffer, poison)
        for number in numbers
            buffer[number] = Vector{Float64}(undef, length(live[number]))
        end
    end
    length(buffer) == length(live) || error("Coefficient snapshot has the wrong family count")
    Threads.@threads for position in eachindex(numbers)
        number = numbers[position]
        copyto!(buffer[number], live[number])
    end
    return buffer
end

# Run the backsolve once on the live coefficients and once on a snapshot of them: the results must be equal.
function check_backsolve_snapshot(provider::NativeCondensedProvider, system, numbers)
    live = provider.state.coefficients
    solution = [sin(0.37 * index) for index in 1:size(system.matrix, 2)]
    reference = evaluate_native_variable_rates(provider, system, solution, NamedTuple[])
    snapshot = snapshot_backsolve_coefficients!(nothing, provider, numbers)
    copied = evaluate_native_variable_rates(
        provider,
        system,
        solution,
        NamedTuple[];
        coefficients=snapshot,
    )
    return (
        identical=all(isequal(reference[name], copied[name]) for name in keys(reference)),
        variables=length(reference),
        coefficient_count=length(live),
        snapshot_bytes=sum(Int[sizeof(live[number]) for number in numbers]),
        total_bytes=sum(Int[sizeof(values) for values in live]),
    )
end

export NativeCondensedMatrixCache, NativeExogenousMatrixCache, NativeCondensedProvider
export EquationGuard, equations_without_coefficients
export release_native_condensed_system!, backsolve_coefficient_numbers
export snapshot_backsolve_coefficients!, check_backsolve_snapshot
export evaluate_native_condensed_system, evaluate_native_variable_rates
export detach_native_condensed_system
export clone_native_condensed_provider, ensure_native_data!, prepare_native_condensed_provider
export sync_native_data!, first_welfare_values!
export load_native_condensed_matrix_cache!, save_native_condensed_matrix_cache
export refuse_another_guard, refuse_another_matrix

end
