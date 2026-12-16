# Model code turned into functions once, and kept (change 10 of the FTA benchmark task, 2 December 2026).
#
# The solver writes Julia code for the model it is given (the formulas of the TAB file, the blocks of the matrix,
# the recovery of the substituted variables) and turns every piece into a function.  It did so with Core.eval, which
# makes a new function each time, and Julia compiles a new function when it is first called: about 30 s in every
# process, for a small model as for a large one, and again for every further copy of the same code in a process.
#
# generated_function(origin, code) stands in for Core.eval(origin, code).  The function it gives runs the same
# code with the same names in reach, so it computes the same thing, and
#   - the same code asked for again in the process gets the function made the first time (compiled once);
#   - when the solver runs as a package and the environment variable GTAP_COMPILED_CODE names a folder, the
#     code is written there, a later step (keep, below) compiles it into a small package of its own, and every
#     later process that asks for the same code loads the compiled function from that package.
#
# "The same code" is decided on the code itself, never on file names or dates.  The expression is expanded
# (macros such as @threads), the names Julia makes up (gensym, macro hygiene: they differ from process to
# process) are numbered in order of appearance, line numbers are blanked, and the result is hashed.  A function
# is reused only for code with the same hash, under the same module of the solver.
#
# Each function lives in a module of its own, Main.G_<hash> (in a kept package: GTAPKept_<id>.G_<hash>), that
# sees every name of the module the code was written for: the same "using" list and an import of each of its
# names.  A name that could not be found would stop the run with an UndefVarError at the first call.
#
# GTAP_GENERATED_CODE=plain in the environment switches all of this off: Core.eval as before.
#
# One function for every database of a model (the generic form, further down): with
# GTAP_GENERATED_CODE_GENERIC=1 in the environment, which the launchers set for a small database, the whole
# numbers that the generators write into the code (sizes of sets, strides, offsets, places of elements) are taken
# out of it and handed to the function when it is called.  What is left is the same for every database of the
# model, so it is compiled once: with the solver itself for the standard model (BUILT_IN), in a kept package for
# any other.
module GTAPGeneratedCode

using SHA
using Serialization

export generated_function

const LOCK = ReentrantLock()
const FUNCTIONS = Dict{String,Any}()                    # hash => function, in this process
const KEPT = Dict{String,String}()                      # hash => kept package that holds it (index of the store)
const LOADED = Set{String}()                            # hashes of loaded kept packages not asked for yet
const INDEX_OF = Ref("")                                # the store whose index is in KEPT
const COUNTS = Dict(:compiled => 0, :again => 0, :kept => 0, :plain => 0, :built_in => 0)
# hash => function of a piece of generic code that was compiled with the solver package (build_in, below)
const BUILT_IN = Dict{String,Any}()
# the module that functions are made in while the solver package is built; nothing in a run (they go to Main)
const BUILDING_INTO = Ref{Union{Nothing,Module}}(nothing)
const NOTED = Set{String}()
const REPORT_AT_EXIT = Ref(false)

const PlainNumber = Union{Bool,Int8,Int16,Int32,Int64,Int128,UInt8,UInt16,UInt32,UInt64,UInt128,Float16,Float32,
    Float64}
const Literal = Union{PlainNumber,String,Char,Nothing}
const BLANK_LINE = LineNumberNode(0, :generated)
const ORIGIN_NAME = :__generated_code_origin__

packaged() = Base.moduleroot(@__MODULE__) !== Main
store() = packaged() ? get(ENV, "GTAP_COMPILED_CODE", "") : ""

function note(text)
    text in NOTED && return nothing
    push!(NOTED, text)
    println("generated code: ", text)
    flush(stdout)
    return nothing
end

brief(err) = first(replace(sprint(showerror, err), r"\s+" => " "), 300)

# --- the code in a form that is the same in every process --------------------------------------------------------

machine_made(name::Symbol) = startswith(String(name), "#")

function readable_part(name::Symbol)
    parts = [part for part in split(String(name), '#') if !isempty(part) && !all(isdigit, part)]
    return isempty(parts) ? "" : String(last(parts))
end

# Only code made of expressions, names, plain literals and arrays or tuples of numbers is taken.  The generator
# writes the positions of a subset in a larger set into the code as an array of integers, which the code only
# reads: such an array is copied here, so the function owns it, and its numbers are part of the hash.  Anything
# else in the code (a function object, an array of other things) could be shared with the caller, and a stored
# copy would not be: such code is evaluated as before.
plain_array(code) = code isa Array && isconcretetype(eltype(code)) && eltype(code) <: PlainNumber
plain_tuple(code) = code isa Tuple && all(item -> item isa Literal, code)

# Julia's own expansion of the macros of a long piece of code (macroexpand) took half the time a process needs to
# get the code of a small model ready, and the generators use two macros only: @inbounds everywhere, and @threads
# for loops that are given to the threads.  Code whose only macro is @inbounds is therefore not expanded by Julia
# when it is asked for in the generic form: plain_form writes out what Base.@inbounds writes.  (Code as written
# keeps Julia's expansion, so that its hashes, and the packages kept under them, stay what they are.)
inbounds_macro(name) = name === Symbol("@inbounds") ||
    (name isa GlobalRef && name.name === Symbol("@inbounds")) ||
    (name isa Expr && name.head === :. && last(name.args) == QuoteNode(Symbol("@inbounds")))

function inbounds_only(code)
    code isa Expr || return true
    code.head === :macrocall && !(inbounds_macro(code.args[1]) && length(code.args) == 3) && return false
    return all(inbounds_only, code.args)
end

function plain_form(code, names::Dict{Symbol,Symbol})
    if code isa Expr
        if code.head === :macrocall
            # (reached for code that inbounds_only passed) Base.@inbounds: the value of the block, with the
            # checks of positions switched off around it
            (inbounds_macro(code.args[1]) && length(code.args) == 3) || error("a macro call in the code")
            value = Symbol("#g", length(names) + 1, "#val")
            names[value] = value
            return Expr(:block, Expr(:inbounds, true),
                Expr(:local, Expr(:(=), value, plain_form(code.args[3], names))), Expr(:inbounds, :pop), value)
        end
        plain = Expr(code.head)
        for argument in code.args
            push!(plain.args, plain_form(argument, names))
        end
        return plain
    elseif code isa Symbol
        machine_made(code) || return code
        return get!(names, code) do
            Symbol("#g", length(names) + 1, "#", readable_part(code))
        end
    elseif code isa LineNumberNode
        return BLANK_LINE
    elseif code isa QuoteNode
        (code.value isa Symbol || code.value isa Literal) || error("quoted ", typeof(code.value), " in the code")
        return code
    elseif code isa GlobalRef || code isa Literal || plain_tuple(code)
        return code
    elseif plain_array(code)
        return copy(code)
    end
    error(typeof(code), " in the code")
end

# what the last branch of write_form writes before the value of a number of the three commonest types (the name
# of the type, made into a Symbol each time, was a tenth of the time of a hash)
type_form(name) = vcat(0x08, 0x02, collect(reinterpret(UInt8, [Int32(sizeof(name))])), collect(codeunits(name)))
const INT64_FORM = type_form("Int64")
const FLOAT64_FORM = type_form("Float64")
const BOOL_FORM = type_form("Bool")

function write_form(io, code)
    if code isa Expr
        write(io, 0x01, Int32(length(code.args)))
        write_form(io, code.head)
        foreach(argument -> write_form(io, argument), code.args)
    elseif code isa Symbol
        text = String(code)
        write(io, 0x02, Int32(sizeof(text)), text)
    elseif code isa LineNumberNode
        write(io, 0x03)
    elseif code isa QuoteNode
        write(io, 0x04)
        write_form(io, code.value)
    elseif code isa GlobalRef
        write(io, 0x05)
        write_form(io, Symbol(join(fullname(code.mod), '.')))
        write_form(io, code.name)
    elseif code isa String
        write(io, 0x06, Int32(sizeof(code)), code)
    elseif code === nothing
        write(io, 0x07)
    elseif code isa Array
        write(io, 0x09, Int32(ndims(code)))
        write_form(io, Symbol(eltype(code)))
        foreach(extent -> write(io, Int64(extent)), size(code))
        write(io, code)
    elseif code isa Tuple
        write(io, 0x0a, Int32(length(code)))
        foreach(item -> write_form(io, item), code)
    elseif code isa Int64
        write(io, INT64_FORM, code)
    elseif code isa Float64
        write(io, FLOAT64_FORM, code)
    elseif code isa Bool
        write(io, BOOL_FORM, code)
    else
        write(io, 0x08)
        write_form(io, Symbol(typeof(code)))
        write(io, code)
    end
    return nothing
end

# "form 3" since change 11 (10 December 2026).  A kept package is rebuilt whole whenever the solver changes, and
# the packages kept before change 11 hold the static matrix blocks as one function, which Julia 1.13 takes a
# quarter of an hour to compile.  The new form number gives every piece of code a new hash, so those packages are
# never asked for again (they can be deleted) and the code is kept afresh, in the first run, in about a minute.
function hash_of(origin::Module, plain, form::AbstractString="")
    io = IOBuffer()
    # (the generic form of a piece of code names itself, so that it never shares a hash with code as written)
    write(io, "GTAP generated code, form 3\n", form, string(VERSION), "\n", join(fullname(origin), '.'), "\n")
    write_form(io, plain)
    return bytes2hex(sha256(take!(io)))[1:32]
end

# --- the generic form: one function for every database of a model -----------------------------------------------

# The generators write the numbers of a database into the code: `for i in 1:7`, `c12[1 + (i - 1) * 1 + (j - 1) * 7]`,
# the place of a named element, the places of a subset in its set as a tuple or an array.  Two databases with
# different sets therefore have different code, although every statement is the same.  Here every whole number
# of the code is read from a vector the function is handed (`#numbers[k]` where the number stood), and every
# array of numbers, and every tuple of whole numbers or of true and false that is read by position, is taken
# from a second vector (`#arrays`) at the head of the function.  The code that is left, the shape, is the same
# for all databases whose sets relate in the same way, and the function made of it is called with the numbers of
# the database at hand: it computes what the code as written computes, in the same order.
#
# Left as written: numbers that are not of type Int (0.0, 1.0, 0.01: they are the model's, not the database's),
# true and false, the exponent of a power (x^2 is not the same operation as x^n), the 1 of the generators' own
# index arithmetic (`x - 1`, `1 + x`, `1:n`: half of all the numbers, and the same in every database), and
# everything in a part of the code that is not a value: the names of a function's arguments, types, and what
# the compiler is told (inbounds).  Code that holds a form not listed below is not made generic: it is compiled
# as written.
#
# (The numbers are read where they stood and not given names at the head of the function: with thousands of
# values that live from the first statement to the last, Julia 1.13 had not compiled the code of the standard
# model after ten minutes and seven gigabytes.)
const NUMBERS = Symbol("#numbers")
const ARRAYS = Symbol("#arrays")
const GENERIC_FORM = "generic 1\n"
# expressions whose parts are values (or hold values further in)
const WALKED = Set([:call, :(=), :ref, :local, :block, :for, :while, :if, :elseif, :., :+=, :-=, :*=, :/=, :||,
    :&&, :string, :let, :tuple, :vect, :kw, :parameters, :return, :comparison, :break, :continue])
# expressions that are left as they are
const LEFT = Set([:inbounds, :meta, :boundscheck, :loopinfo, :line, :quote, :inert, :curly, :global, :const])

generic() = get(ENV, "GTAP_GENERATED_CODE_GENERIC", "") == "1"

struct TakenOut
    numbers::Vector{Int64}
    arrays::Vector{Any}
    head::Vector{Expr}                  # the statements that give the names their values
end

struct NotGeneric <: Exception
    what::String
end

function number_read!(taken::TakenOut, value::Int64)
    push!(taken.numbers, value)
    return Expr(:ref, NUMBERS, length(taken.numbers))
end

array_type(array::Array) = Expr(:curly, GlobalRef(Core, :Array), GlobalRef(Core, nameof(eltype(array))), ndims(array))

function array_name!(taken::TakenOut, array::Array)
    push!(taken.arrays, array)
    name = Symbol("#a", length(taken.arrays))
    push!(taken.head, Expr(:local, Expr(:(=), name,
        Expr(:(::), Expr(:ref, ARRAYS, length(taken.arrays)), array_type(array)))))
    return name
end

"A tuple of whole numbers, or of true and false, written out in the code."
listed(code) = code isa Expr && code.head === :tuple && !isempty(code.args) &&
    (all(item -> item isa Int64, code.args) || all(item -> item isa Bool, code.args))

called_as(called, name::Symbol) = called === name || (called isa GlobalRef && called.name === name)
# the 1 of `x - 1`, `1 + x` and `1:n`: written by the generators for the place of an element in an array
own_one(code::Expr, place::Int) = code.args[place] === 1 && length(code.args) == 3 &&
    ((place == 3 && called_as(code.args[1], :-)) || (place == 2 && called_as(code.args[1], :+)) ||
     (place == 2 && called_as(code.args[1], :(:))))

function take_out(code, taken::TakenOut)
    code isa Int64 && return number_read!(taken, code)
    plain_array(code) && return array_name!(taken, code)
    code isa Expr || return code
    head = code.head
    head in LEFT && return code
    result = Expr(head)
    if head === :ref && listed(code.args[1])
        # a tuple read by position: its length is that of a set
        items = code.args[1].args
        push!(result.args, array_name!(taken, items[1] isa Bool ? Bool[items...] : Int64[items...]))
        foreach(part -> push!(result.args, take_out(part, taken)), code.args[2:end])
    elseif head === :call && called_as(code.args[1], :^) && length(code.args) == 3 && code.args[3] isa Int64
        push!(result.args, code.args[1], take_out(code.args[2], taken), code.args[3])
    elseif head === :call
        # the function called is not a value of the database
        push!(result.args, code.args[1])
        for place in 2:length(code.args)
            push!(result.args, own_one(code, place) ? 1 : take_out(code.args[place], taken))
        end
    elseif head === :(::)
        push!(result.args, take_out(code.args[1], taken))
        append!(result.args, code.args[2:end])
    elseif head === :-> || head === :function
        # the arguments of a function inside the code stay as written; its body is taken through
        push!(result.args, code.args[1])
        foreach(part -> push!(result.args, take_out(part, taken)), code.args[2:end])
    elseif head in WALKED
        foreach(part -> push!(result.args, take_out(part, taken)), code.args)
    else
        throw(NotGeneric("an expression :$head"))
    end
    return result
end

"""
    generic_form(plain)

The shape of a piece of code (an anonymous function in plain form) and the numbers taken out of it:
`(shape, numbers, arrays)`, or nothing when the code holds a form that is not taken through.  The shape is a
function of `#numbers`, `#arrays` and the arguments of the code.
"""
function generic_form(plain)
    (plain isa Expr && plain.head === :-> && length(plain.args) == 2) || return nothing
    taken = TakenOut(Int64[], Any[], Expr[])
    body = try
        take_out(plain.args[2], taken)
    catch err
        err isa NotGeneric || rethrow()
        note("a piece of code is not made generic (" * err.what * "): it is compiled as written")
        return nothing
    end
    arguments = plain.args[1]
    own = arguments isa Expr && arguments.head === :tuple ? arguments.args : Any[arguments]
    # the numbers are read without a check of the position inside the code's own @inbounds: one check here
    count = length(taken.numbers)
    fits = Expr(:||, Expr(:call, GlobalRef(Base, :(==)), Expr(:call, GlobalRef(Base, :length), NUMBERS), count),
        Expr(:call, GlobalRef(Base, :error), "generic code was handed the numbers of another piece of code"))
    shape = Expr(:->, Expr(:tuple, NUMBERS, ARRAYS, own...), Expr(:block, fits, taken.head..., body))
    return (shape=shape, numbers=taken.numbers, arrays=taken.arrays)
end

# GTAP_GENERATED_CODE_LIST=<file> in the environment: every piece of code asked for adds a line to the file, its
# hash, its module, and for generic code how many numbers and arrays were taken out.  Two databases whose lists
# show the same hashes share their compiled code.
function listed_in(hash, origin, taken)
    file = get(ENV, "GTAP_GENERATED_CODE_LIST", "")
    isempty(file) && return nothing
    open(file, "a") do io
        println(io, hash, '\t', join(fullname(origin), '.'), '\t',
            taken === nothing ? "as written" : "generic\t$(length(taken.numbers))\t$(length(taken.arrays))")
    end
    return nothing
end

"A function made of a shape, with the numbers of one database: called like the function of the code as written."
struct Generic <: Function
    made::Any
    numbers::Vector{Int64}
    arrays::Vector{Any}
end
(call::Generic)(arguments...) = Base.invokelatest(call.made, call.numbers, call.arrays, arguments...)

# --- a module that sees what the origin sees, and the function in it ----------------------------------------------

function adopt_names!(home::Module, origin::Module)
    # jl_module_usings gives the list latest first
    for used in reverse(ccall(:jl_module_usings, Any, (Any,), origin)::Vector{Any})
        ccall(:jl_module_using, Cvoid, (Any, Any), home, used)
    end
    Core.eval(home, Expr(:const, Expr(:(=), ORIGIN_NAME, origin)))
    wanted = [name for name in names(origin; all=true, imported=true)
              if !machine_made(name) && name !== nameof(home) && name !== ORIGIN_NAME]
    for part in Iterators.partition(wanted, 100)
        Core.eval(home, Expr(:import, Expr(:(:), Expr(:., :., ORIGIN_NAME), (Expr(:., name) for name in part)...)))
    end
    return home
end

# `light`: the function is compiled without optimisation (a setting of its module).  For generic code that a
# process meets for the first time and needs at once: the preparation of a small database with a model that is
# not compiled with the solver.  The kept package that later processes load is compiled in full (rebuild).  A
# setting of the module and not the -O0 of a process: with that flag Julia 1.11 builds, and then runs, an
# unoptimised copy of the whole solver.
function build(parent::Module, hash::AbstractString, origin::Module, plain; light::Bool=false)
    home = Core.eval(parent, Expr(:module, false, Symbol("G_", hash), Expr(:block)))
    light && Core.eval(home, macroexpand(Base, :(Base.Experimental.@compiler_options optimize=0)))
    adopt_names!(home, origin)
    return Core.eval(home, plain)
end

# --- the store: code waiting to be kept, and kept packages -------------------------------------------------------

function read_index!(folder)
    INDEX_OF[] == folder && return KEPT
    empty!(KEPT)
    INDEX_OF[] = folder
    path = joinpath(folder, "index.txt")
    isfile(path) || return KEPT
    for line in eachline(path)
        fields = split(line, '\t')
        length(fields) == 2 && (KEPT[String(fields[1])] = String(fields[2]))
    end
    return KEPT
end

function load_kept(folder, package)
    folder in LOAD_PATH || push!(LOAD_PATH, folder)
    return Base.require(Main, Symbol(package))
end

function kept_function(hash)
    folder = store()
    isempty(folder) && return nothing
    package = get(read_index!(folder), hash, "")
    isempty(package) && return nothing
    try
        seconds = @elapsed kept = load_kept(folder, package)
        println("generated code: kept package ", package, " loaded in ", round(seconds; digits=1), " s")
        flush(stdout)
        for (other, made) in zip(getglobal(kept, :HASHES), getglobal(kept, :FUNCTIONS))
            haskey(FUNCTIONS, other) && continue
            FUNCTIONS[other] = made
            push!(LOADED, other)
        end
        delete!(LOADED, hash)
        return get(FUNCTIONS, hash, nothing)
    catch err
        note("kept package $package could not be loaded, its code is compiled in this run: " * brief(err))
        foreach(other -> KEPT[other] == package && delete!(KEPT, other), collect(keys(KEPT)))
        return nothing
    end
end

function set_pending(hash, origin, plain, form="")
    folder = store()
    (isempty(folder) || haskey(read_index!(folder), hash)) && return nothing
    try
        path = joinpath(mkpath(joinpath(folder, "pending")), hash * ".jls")
        isfile(path) && return nothing
        serialize(path * ".part", (origin=origin, code=plain, form=form))
        mv(path * ".part", path; force=true)
    catch err
        note("code could not be written to the store: " * brief(err))
    end
    return nothing
end

function report()
    counts = COUNTS
    total = counts[:compiled] + counts[:kept] + counts[:plain] + counts[:built_in]
    total == 0 && return nothing
    println("generated code: ", total, " functions; ",
        counts[:built_in] > 0 ? "$(counts[:built_in]) compiled with the solver, " : "",
        counts[:kept], " from kept packages, ", counts[:compiled],
        " compiled in this process", counts[:plain] > 0 ? " and $(counts[:plain]) evaluated as before" : "",
        "; asked for again ", counts[:again], " times",
        isempty(store()) ? "" : "; store " * store())
    flush(stdout)
    return nothing
end

"""
    generated_function(origin, code)

The function that `Core.eval(origin, code)` would give, made once per distinct code (see the top of this file).
"""
function generated_function(origin::Module, code)
    get(ENV, "GTAP_GENERATED_CODE", "") == "plain" && return Core.eval(origin, code)
    prepared = try
        plain = plain_form(generic() && inbounds_only(code) ? code : macroexpand(origin, code),
            Dict{Symbol,Symbol}())
        taken = generic() ? generic_form(plain) : nothing
        taken === nothing ? (hash_of(origin, plain), plain, nothing) :
            (hash_of(origin, taken.shape, GENERIC_FORM), taken.shape, taken)
    catch err
        note("a piece of code is evaluated as before: " * brief(err))
        nothing
    end
    return lock(LOCK) do
        if !REPORT_AT_EXIT[]
            REPORT_AT_EXIT[] = true
            atexit(report)
        end
        if prepared === nothing
            COUNTS[:plain] += 1
            return Core.eval(origin, code)
        end
        hash, plain, taken = prepared
        listed_in(hash, origin, taken)
        # (generic form) the function of the shape, called with the numbers of this database
        with_numbers = made -> taken === nothing ? made : Generic(made, taken.numbers, taken.arrays)
        found = get(FUNCTIONS, hash, nothing)
        if found !== nothing
            # a function that came with a kept package loaded for another one is counted as kept, once
            COUNTS[hash in LOADED ? :kept : :again] += 1
            delete!(LOADED, hash)
            return with_numbers(found)
        end
        made = get(BUILT_IN, hash, nothing)
        if made !== nothing
            COUNTS[:built_in] += 1
            FUNCTIONS[hash] = made
            return with_numbers(made)
        end
        made = BUILDING_INTO[] === nothing ? kept_function(hash) : nothing
        if made === nothing
            made = try
                build(something(BUILDING_INTO[], Main), hash, origin, plain;
                    light=taken !== nothing && BUILDING_INTO[] === nothing)
            catch err
                note("a piece of code is evaluated as before: " * brief(err))
                COUNTS[:plain] += 1
                return Core.eval(origin, code)
            end
            COUNTS[:compiled] += 1
            if BUILDING_INTO[] === nothing
                set_pending(hash, origin, plain, taken === nothing ? "" : GENERIC_FORM)
            else
                BUILT_IN[hash] = made
            end
        else
            COUNTS[:kept] += 1
        end
        FUNCTIONS[hash] = made
        return with_numbers(made)
    end
end

"""
    forget_asked!()

Empties the record of what this process asked for and reported.  Called when the code of the standard model has
been compiled into the solver package (package\\src\\built_in.jl): what stays is BUILT_IN.
"""
function forget_asked!()
    lock(LOCK) do
        empty!(FUNCTIONS)
        empty!(KEPT)
        empty!(LOADED)
        empty!(NOTED)
        INDEX_OF[] = ""
        foreach(key -> COUNTS[key] = 0, collect(keys(COUNTS)))
        REPORT_AT_EXIT[] = false
    end
    return nothing
end

# --- one long piece of code as several functions (change 11, 10 December 2026) ----------------------------------

# The time Julia's compiler (LLVM) takes for one function grows much faster than the function's length, and how
# much faster depends on the version: the static matrix blocks of the standard GTAP model written as one function
# (495 blocks, 150,000 lines of intermediate code) took Julia 1.13 fourteen to sixteen minutes; the same blocks as
# sixteen functions of 32 blocks take it five seconds.  A generator that writes a long list of independent blocks
# therefore cuts the list into parts, makes one function of each part and calls them in the order of the list:
# the same statements run in the same order, so the result is the same.
#
# GTAP_NATIVE_BLOCKS_PER_FUNCTION in the environment sets the number of blocks in a part (32 unless given).
function blocks_per_function()
    value = parse(Int, get(ENV, "GTAP_NATIVE_BLOCKS_PER_FUNCTION", "32"))
    value > 0 || error("GTAP_NATIVE_BLOCKS_PER_FUNCTION must be positive")
    return value
end

"""
    block_parts(count)

The ranges that cut a list of `count` blocks into parts of `blocks_per_function()` blocks, in order.
"""
function block_parts(count::Integer)
    step = blocks_per_function()
    return [first:min(first + step - 1, count) for first in 1:step:count]
end

function names_in!(found::Set{Symbol}, code)
    if code isa Symbol
        push!(found, code)
    elseif code isa Expr
        foreach(argument -> names_in!(found, argument), code.args)
    end
    return found
end

"""
    statements_in_use(setup, blocks)

Those of the statements `local name = ...` in `setup` whose name occurs in `blocks`: a part of a long list of
blocks needs only the names its own blocks read.
"""
function statements_in_use(setup::Vector{Expr}, blocks::Vector{Expr})
    used = Set{Symbol}()
    foreach(block -> names_in!(used, block), blocks)
    return Expr[statement for statement in setup if statement.args[1].args[1] in used]
end

"""
    in_order(functions)

One function that calls each of `functions` with its own arguments, in order, and returns nothing.  The calls go
through `invokelatest`, as every call of a generated function does.
"""
function in_order(functions::Vector{Function})
    return function (arguments...)
        for part in functions
            Base.invokelatest(part, arguments...)
        end
        return nothing
    end
end

# --- compiling ahead: the lines of --trace-compile replayed while a package is built ----------------------------

# Julia started with --trace-compile=<file> writes one line, precompile(Tuple{...}), for every method it compiles.
# The lines name every type in full (SparseArrays.SparseMatrixCSC{...}, GTAPFastSolver.IntegratedState, ...).
# Each line is evaluated in `into`, the package being built, with every loaded library bound to its name by a
# "let" around the line: Julia does not allow new names in other modules while it builds a package.  A line
# that no longer applies (a renamed method, a changed type) is skipped; nothing depends on any single line.
function replay_statements(into::Module, path::AbstractString)
    done, skipped = 0, 0
    isfile(path) || return done, skipped
    reachable = Dict{Symbol,Module}(Symbol(id.name) => loaded for (id, loaded) in Base.loaded_modules)
    root = Base.moduleroot(into)
    reachable[nameof(root)] = root
    bindings = Expr(:block, (Expr(:(=), name, value) for (name, value) in reachable)...)
    for line in eachline(path)
        statement = strip(line)
        startswith(statement, "precompile(") || continue
        try
            outcome = Core.eval(into, Expr(:let, bindings, Meta.parse(statement)))
            outcome === true ? (done += 1) : (skipped += 1)
        catch
            skipped += 1
        end
    end
    return done, skipped
end

trace_lines(path) = [String(line) for line in eachline(path)
                     if startswith(line, "precompile(Tuple{") && endswith(line, "})")]

# --- keeping: from code waiting in the store to a compiled package ------------------------------------------------

# Called by a kept package while Julia builds it: the function of one stored piece of code.
function rebuild(parent::Module, hash::AbstractString, path::AbstractString)
    stored = deserialize(path)
    form = hasproperty(stored, :form) ? stored.form : ""
    hash_of(stored.origin, stored.code, form) == hash || error("the code in $path does not have the hash $hash")
    return build(parent, hash, stored.origin, stored.code)
end

function package_source(name, solver, hashes)
    return """
    # Written by GTAPGeneratedCode.keep (gtap_generated_code.jl in the solver's scripts).  Compiled functions of
    # model code that the solver generated: <hash>.jls holds the code of each, statements.jl the methods that
    # runs compiled for them (lines of Julia's --trace-compile).  Safe to delete with its line in ..\\..\\index.txt.
    module $name
    using $solver
    include_dependency("statements.jl")
    const HASHES = $(repr(hashes))
    const FUNCTIONS = Any[
        $solver.GTAPGeneratedCode.rebuild(@__MODULE__, hash, joinpath(@__DIR__, hash * ".jls")) for hash in HASHES
    ]
    const REPLAY = $solver.GTAPGeneratedCode.replay_statements(@__MODULE__, joinpath(@__DIR__, "statements.jl"))
    end
    """
end

"""
    keep(folder, traces...; compile=true, refresh=String[])

Turn the code waiting in `folder\\pending` into a kept package, with the methods that the traced runs compiled for
it, and add the methods that those runs compiled for packages kept earlier.  With `compile` the packages that
changed, and those named in `refresh`, are built at once if they need it (otherwise the next run that needs one
builds it).  Returns what was done.
"""
function keep(folder::AbstractString, traces::AbstractString...; compile::Bool=true, refresh=String[])
    packaged() || error("code is kept only when the solver runs as a package")
    folder = abspath(folder)
    solver = Base.moduleroot(@__MODULE__)
    index = read_index!(folder)
    lines = unique!(reduce(vcat, (trace_lines(trace) for trace in traces if isfile(trace)); init=String[]))
    changed = String[]
    done = Dict{String,Any}("new_package" => "", "new_functions" => 0, "added_statements" => 0)
    waiting = joinpath(folder, "pending")
    hashes = isdir(waiting) ? sort!([first(splitext(file)) for file in readdir(waiting) if endswith(file, ".jls")]) :
        String[]
    filter!(hash -> !haskey(index, hash), hashes)
    if !isempty(hashes)
        name = "GTAPKept_" * bytes2hex(sha256(join(hashes, '\n')))[1:16]
        source = mkpath(joinpath(folder, name, "src"))
        for hash in hashes
            mv(joinpath(waiting, hash * ".jls"), joinpath(source, hash * ".jls"); force=true)
        end
        # Only the methods of the generated code go into the package.  The other methods a run compiles belong
        # to the solver itself and are compiled ahead with it (package\src\precompile_statements.jl): a package
        # loaded in the middle of a run is seen only by calls made through invokelatest, as the calls of the
        # generated functions are, not by the code that was already running.
        # In the run the functions were in Main.G_<hash>, which Julia writes as G_<hash>; in the package they
        # are in <package>.G_<hash>.
        in_run = Regex("(?<![.\\w])(?:Main\\.)?G_(" * join(hashes, '|') * ")\\.")
        own = [replace(line, in_run => SubstitutionString(name * ".G_\\1.")) for line in lines
               if occursin(in_run, line)]
        write(joinpath(source, "statements.jl"), join(own, '\n'), '\n')
        write(joinpath(source, name * ".jl"), package_source(name, nameof(solver), hashes))
        write(joinpath(folder, name, "Project.toml"), """
            name = "$name"
            uuid = "$(Base.uuid5(Base.PkgId(solver).uuid, name))"

            [deps]
            $(nameof(solver)) = "$(Base.PkgId(solver).uuid)"
            """)
        open(joinpath(folder, "index.txt"), "a") do io
            foreach(hash -> println(io, hash, '\t', name), hashes)
        end
        foreach(hash -> index[hash] = name, hashes)
        push!(changed, name)
        done["new_package"], done["new_functions"] = name, length(hashes)
    end
    # methods compiled in these runs for code that was kept before: added to that package, which is then rebuilt
    for name in unique(values(index))
        name in changed && continue
        path = joinpath(folder, name, "src", "statements.jl")
        isfile(path) || continue
        known = Set(eachline(path))
        further = [line for line in lines if occursin(name * ".G_", line) && !(line in known)]
        isempty(further) && continue
        open(io -> foreach(line -> println(io, line), further), path, "a")
        push!(changed, name)
        done["added_statements"] += length(further)
    end
    for name in refresh
        (name in changed || !(name in values(index))) || push!(changed, name)
    end
    done["packages"] = Dict{String,Any}()
    if compile
        for name in changed
            seconds = @elapsed kept = load_kept(folder, name)
            done["packages"][name] = Dict("seconds" => round(seconds; digits=1),
                "functions" => length(getglobal(kept, :HASHES)), "statements_replayed" => getglobal(kept, :REPLAY)[1],
                "statements_skipped" => getglobal(kept, :REPLAY)[2])
        end
    end
    return done
end

end
