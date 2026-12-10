# helpers/famousOperators.jl -- a small committed library of OPT recipes that people use all the
# time, so that nobody rebuilds them (Claude-authored, Dec. 2026; nothing in src/ is touched).
#
#   rec = famousOperator("lab2D_SH_div_OPT3")          # load (or build once, then store)
#   verifyFamousOperators()                            # rebuild every entry, compare, report
#   verifyFamousOperators(["lab2D_SH_div_OPT3"])       # just some
#   famousOperatorsStatus()                            # table: size, date, engine hash, verified?
#
# The returned object is exactly what makeOPTsemiSymbolic returns (Dict with "recette"), so it can be
# passed as "optRec" to numericalOperatorConstruction like a recipe from data/semiSymbolic.
#
# Store: helpers/famousOperators/<name>.jld2 (committed: see the .gitignore exception) and one
# human-readable helpers/famousOperators/manifest.toml with, for every entry,
#   params (the exact Dict given to makeOPTsemiSymbolic), date, Julia version, flexOPT git commit,
#   engineHash (content hash of the src/ files that build recipes), bytes, valueHash, lastVerified.
#
# "Is it still a good one?" -- two levels:
#   * cheap, at every load: if engineHash differs from the current sources, a warning says the recipe
#     was built by an older engine and suggests verifyFamousOperators(). Nothing is rebuilt silently.
#   * real, on demand: verifyFamousOperators rebuilds in a temporary folder and compares every
#     coefficient after substituting the same random values for all material/node symbols.
#     If they agree (rtol 1e-10 on the CPU), lastVerified is updated; if not, the stored entry is
#     kept and the difference is reported -- `replace=true` overwrites it after you have looked.
#
# Recipes are built on the CPU in Float64 (index.md decision: ≤ 3 coordinates).

using JLD2, TOML, SHA, Dates, Random, Symbolics

const FAMOUS_OPERATORS_DIR = joinpath(@__DIR__, "famousOperators")
const FAMOUS_OPERATORS_MANIFEST = joinpath(FAMOUS_OPERATORS_DIR, "manifest.toml")
const FAMOUS_OPERATORS_WARN_BYTES = 5_000_000   # git space is limited: warn above 5 MB per entry

# ---------------------------------------------------------------- the catalogue
# Standard OPT3 parameters (as dev/freeSurfacePointSource/run.jl), OPT5 as dev/cutCells/env.jl.
function _famousParams(equation::AbstractString, scheme::AbstractString, Δ)
    itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
    p = Dict{String,Any}(
        "famousEquationType" => equation, "Δ" => Δ,
        "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3,
        "supplementaryOrder" => 2, "variationalForm" => flexOPT.DEFAULT_FORM[],
        "taylor_inverse_mode" => :weak_operator_optimized,
        "fieldItpl" => itpl, "materItpl" => itpl)
    if scheme == "OPT5"
        p["pointsInSpace"] = 5
        p["fieldItpl"] = merge(itpl, (offsetSpace=2.0,)); p["materItpl"] = merge(itpl, (offsetSpace=2.0,))
    elseif scheme != "OPT3"
        throw(ArgumentError("scheme must be OPT3 or OPT5"))
    end
    # static / frequency equations have no time coordinate
    characteristics, _ = flexOPT.famousEquations(equation)
    if !any(c -> string(c) == "t", characteristics.coordinates)
        p["pointsInTime"] = 1          # as application/Outputs_1D (orderBtime kept at 1)
    end
    return p
end

"""
Catalogue: name => (equation, scheme, Δ). Grid units (Δx = Δz = 1); Δt = 0.5 for time equations.
Add an entry here, then famousOperator(name) builds and stores it once.
"""
const FAMOUS_OPERATOR_CATALOGUE = let cat = Dict{String,Tuple{String,String,Any}}()
    for pde in ("SH", "GPR", "diffusion", "advdiff", "elastic"), form in ("div", "expanded", "frozen")
        cat["lab2D_$(pde)_$(form)_OPT3"] = ("lab2D_$(pde)_$(form)", "OPT3", (1.0, 1.0, 0.5))
    end
    for pde in ("helmholtz", "static"), form in ("div", "expanded", "frozen")
        cat["lab2D_$(pde)_$(form)_OPT3"] = ("lab2D_$(pde)_$(form)", "OPT3", (1.0, 1.0))
    end
    # gallery entries used often outside the lab
    cat["2DsismoTimeIsoHeteroSingleForce_OPT3"] = ("2DsismoTimeIsoHeteroSingleForce", "OPT3", (1.0, 1.0, 0.5))
    cat["2DacousticTime_OPT3"] = ("2DacousticTime", "OPT3", (1.0, 1.0, 0.5))
    cat
end

# ---------------------------------------------------------------- provenance
"Content hash of the src/ files that build recipes (motorsOPT, compactSymbolicFunctions, batchSymbolics)."
function recipeEngineHash(root=normpath(joinpath(@__DIR__, "..")))
    src = joinpath(root, "src")
    files = String[]
    for sub in ("motorsOPT", "compactSymbolicFunctions")
        for (dir, _, names) in walkdir(joinpath(src, sub)), n in names
            endswith(n, ".jl") && push!(files, joinpath(dir, n))
        end
    end
    push!(files, joinpath(src, "batchFiles", "batchSymbolics.jl"))
    ctx = SHA.SHA1_CTX()
    for f in sort!(filter(isfile, files))
        SHA.update!(ctx, Vector{UInt8}(relpath(f, src))); SHA.update!(ctx, read(f))
    end
    bytes2hex(SHA.digest!(ctx))[1:16]
end

_gitCommit(root=normpath(joinpath(@__DIR__, ".."))) =
    try readchomp(`git -C $root rev-parse --short HEAD`) catch; "unknown" end

_readManifest() = isfile(FAMOUS_OPERATORS_MANIFEST) ? TOML.parsefile(FAMOUS_OPERATORS_MANIFEST) : Dict{String,Any}()
function _writeManifest(m)
    mkpath(FAMOUS_OPERATORS_DIR)
    open(FAMOUS_OPERATORS_MANIFEST, "w") do io
        println(io, "# helpers/famousOperators/manifest.toml -- written by helpers/famousOperators.jl, do not edit by hand")
        TOML.print(io, m; sorted=true)
    end
end

# TOML cannot hold NamedTuples or Symbols: store params as their repr (exact, re-evaluable)
_paramsRepr(p) = Dict{String,Any}(k => repr(v) for (k, v) in p)

# ---------------------------------------------------------------- numerical fingerprint
# Every Num coefficient is evaluated with the same pseudo-random value for each symbol (seeded by the
# symbol's name), so two recipes are compared as numbers, independently of how Symbolics prints them.
function _symbolValue(s)
    h = reinterpret(UInt64, SHA.sha1(string(s))[1:8])[1]
    return 0.5 + rand(Xoshiro(h))          # in [0.5, 1.5): never 0, never huge
end
function _numericRecipe(recipe)
    lhs = recipe["recette"].lhs.Ajiννᶜ
    rhs = recipe["recette"].rhs.Γjiννᶜ
    ev(a) = map(a) do c
        v = Symbolics.unwrap(c)
        v isa Number && return Float64(v)
        vars = Symbolics.get_variables(v)
        Float64(Symbolics.value(Symbolics.substitute(v, Dict(s => _symbolValue(s) for s in vars))))
    end
    return (lhs=ev(lhs), rhs=ev(rhs))
end
function _valueHash(numeric)
    ctx = SHA.SHA1_CTX()
    for a in (numeric.lhs, numeric.rhs)
        SHA.update!(ctx, Vector{UInt8}(string(size(a))))
        SHA.update!(ctx, collect(reinterpret(UInt8, round.(vec(a); sigdigits=10))))
    end
    bytes2hex(SHA.digest!(ctx))[1:16]
end
_relDiff(a, b) = size(a) == size(b) ? maximum(abs.(a .- b); init=0.0) / max(maximum(abs.(b); init=0.0), eps()) : Inf

# ---------------------------------------------------------------- build / load
function _buildRecipe(name)
    haskey(FAMOUS_OPERATOR_CATALOGUE, name) || throw(ArgumentError("$name is not in FAMOUS_OPERATOR_CATALOGUE"))
    equation, scheme, Δ = FAMOUS_OPERATOR_CATALOGUE[name]
    params = _famousParams(equation, scheme, Δ)
    runtime = copy(params); runtime["recipe_backend"] = :cpu
    seconds = @elapsed recipe = flexOPT.makeOPTsemiSymbolic(runtime)
    return recipe, params, seconds
end

function _store!(name, recipe, params, seconds)
    mkpath(FAMOUS_OPERATORS_DIR)
    file = joinpath(FAMOUS_OPERATORS_DIR, name * ".jld2")
    jldsave(file, true; recipe)                           # compressed
    bytes = filesize(file)
    bytes > FAMOUS_OPERATORS_WARN_BYTES &&
        @warn "$name: $(round(bytes / 1e6; digits=1)) MB -- heavier than the $(FAMOUS_OPERATORS_WARN_BYTES ÷ 1_000_000) MB budget for a committed file"
    m = _readManifest()
    m[name] = Dict{String,Any}(
        "params" => _paramsRepr(params), "built" => string(now()), "buildSeconds" => round(seconds; digits=1),
        "julia" => string(VERSION), "gitCommit" => _gitCommit(), "engineHash" => recipeEngineHash(),
        "bytes" => bytes, "valueHash" => _valueHash(_numericRecipe(recipe)), "lastVerified" => string(now()))
    _writeManifest(m)
    return file
end

"""
    famousOperator(name; build=true)

Load a stored recipe; if absent and `build`, build it once (CPU, Float64) and store it.
Warns (does not rebuild) when the recipe engine has changed since it was stored.
"""
function famousOperator(name::AbstractString; build::Bool=true)
    file = joinpath(FAMOUS_OPERATORS_DIR, name * ".jld2")
    if !isfile(file)
        build || error("$name is not stored; famousOperator(\"$name\") builds it")
        @info "famousOperator: building $name once (it will be stored in helpers/famousOperators/)"
        recipe, params, seconds = _buildRecipe(name)
        _store!(name, recipe, params, seconds)
        return recipe
    end
    entry = get(_readManifest(), name, nothing)
    if entry !== nothing && entry["engineHash"] != recipeEngineHash()
        @warn "famousOperator: $name was built on $(entry["built"][1:10]) (commit $(entry["gitCommit"])) by an " *
              "older recipe engine; run verifyFamousOperators([\"$name\"]) to confirm it is still a good one"
    end
    return JLD2.load(file, "recipe")
end

"""
    verifyFamousOperators(names=all stored; rtol=1e-10, replace=false)

Rebuild each recipe with the current sources and compare every coefficient with the stored one.
Prints one line per entry; returns a Dict name => (ok, relDiff, seconds).
"""
function verifyFamousOperators(names=nothing; rtol=1e-10, replace::Bool=false)
    m = _readManifest()
    names = isnothing(names) ? sort!(collect(keys(m))) : collect(names)
    results = Dict{String,Any}()
    for name in names
        stored = famousOperator(name; build=false)
        fresh, params, seconds = _buildRecipe(name)
        d = max(_relDiff(_numericRecipe(fresh).lhs, _numericRecipe(stored).lhs),
                _relDiff(_numericRecipe(fresh).rhs, _numericRecipe(stored).rhs))
        ok = d <= rtol
        println(rpad(name, 40), ok ? "  OK  " : "  DIFFERS", "  max rel. diff = ", round(d; sigdigits=3),
                "  (rebuilt in ", round(seconds; digits=1), " s)")
        if ok
            m[name]["lastVerified"] = string(now()); m[name]["engineHash"] = recipeEngineHash()
            m[name]["gitCommit"] = _gitCommit()
        elseif replace
            _store!(name, fresh, params, seconds); m = _readManifest()
            println("    -> replaced by the rebuilt recipe")
        end
        results[name] = (ok=ok, relDiff=d, seconds=seconds)
    end
    _writeManifest(m)
    return results
end

"Table of the stored entries: size, build date, whether the engine changed since, last verification."
function famousOperatorsStatus()
    m = _readManifest(); h = recipeEngineHash()
    isempty(m) && return println("no famous operators stored yet")
    println(rpad("name", 40), rpad("MB", 7), rpad("built", 12), rpad("engine", 10), "last verified")
    for name in sort!(collect(keys(m)))
        e = m[name]
        println(rpad(name, 40), rpad(string(round(e["bytes"] / 1e6; digits=2)), 7), rpad(e["built"][1:10], 12),
                rpad(e["engineHash"] == h ? "same" : "CHANGED", 10), e["lastVerified"][1:10])
    end
end
