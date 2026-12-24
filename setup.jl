# Included by prepare.jl and run_fast.jl after the HAR reader. These choices never
# change factor construction, tolerances, the accuracy setting or the closure.
const SETUP_MODES = ("auto", "stock", "generic", "specialized")
const GENERIC_LIMIT = 210_000
function setup_shape(db)
    counts = Dict(strip(a.header) => length(a.values) for a in
        GTAPShockRules.GTAPHarIO.read_har(joinpath(db, "sets.har")))
    r, s, m = (get(counts, k, 0) for k in ("REG", "COMM", "MARG"))
    f = get(counts, "ENDW", 0)
    ms = get(counts, "ENDM", 0) + get(counts, "ENDS", 0)
    c = get(counts, "ENDC", 1)
    # Sum the retained variables by set. Only the standard condensation is eligible.
    rows = (27 + 3f)*r*s + (81 + 3ms + c + m)*r + 12s + 2m + 15
    valid = r > 0 && s > 0 && get(counts, "ACTS", 0) == s && 0 < m <= s &&
        f == 8 && ms == 7 && c == 1
    return (; r, s, m, f, rows, valid, bilateral=r*r*s, margins=m*r*r*s, inputs=r*s*s)
end

function setup_default(db, model, here, mode; available=Sys.free_memory())
    stock = small_database(db)
    mode == "generic" && return true
    mode == "specialized" && return false
    if mode == "stock" || !is_builtin_model(model, here) || get(ENV,"GTAP_SMALL_DATABASE","") == "no"
        return stock
    end
    shape = setup_shape(db)
    shape.valid || return stock
    # Provisional preparation envelope. One package process holds the matrix and
    # factor together. Do not extrapolate it to full-size or very asymmetric data.
    return stock || (shape.rows <= GENERIC_LIMIT && shape.margins <= 850_000 &&
        shape.inputs <= 250_000 && available >= 2^30 + 64_000 * shape.rows)
end
