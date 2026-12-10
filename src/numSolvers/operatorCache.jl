# src/numSolvers/operatorCache.jl -- cache of prepared volume operators (A, L, R) on disk
# (Claude-authored, Nov. 2026; included in module flexOPT after linearSolution.jl)
#
# Performance step 1 of the time-marching runs (Nov. 2026): the volume operator of a
# case (numericalOperatorConstruction + prepareLinearSystem) depends only on
#   recipe (scheme, form, ...), material models, grid shape, Cerjan padding, Δ,
# and NOT on the surface geometry. The cut-cell and zigzag runs of one case, and every
# rerun on the same grid, can therefore share it. The closures
# A_fun!/b_fun! are rebuilt from (A, L, R) with _prepared_with_matrices, exactly as
# installRows does after replacing rows -- the reloaded system is bit-identical.
#
#   volume = cachedVolumeOperator(key; label="cutcells3d_flat3D") do
#       prepareLinearSystem(numericalOperatorConstruction(...)["numOperators"])
#   end
#
# `key` = Dict of everything the operator depends on (use volumeOperatorKey).
# Cache: data/operators/<label>_<hash>.jld2. The key also holds a hash of the src/ .jl
# sources that build operators (all of src/ except src/cutCells/), so any edit there
# invalidates the cache automatically. ENV FLEXOPT_OPERATOR_CACHE=0 disables it,
# =redo rebuilds and overwrites the entry.
#
# Not kept: left_operator, right_operator, residual_operator (matrix-free objects, unused
# by the cut-cell pipeline and by the predictor-corrector march); they are `nothing`.

using JLD2, SparseArrays, DrWatson, SHA

const OPERATOR_CACHE_VERSION = 1

"Content hash (SHA1) of the src/ .jl files that build volume operators (src/cutCells/ excluded)."
function operatorSourceHash(srcdir=normpath(joinpath(@__DIR__, "..")))
    files = String[]
    for (dir, _, names) in walkdir(srcdir)
        startswith(dir, joinpath(srcdir, "cutCells")) && continue
        for n in names
            endswith(n, ".jl") && push!(files, joinpath(dir, n))
        end
    end
    ctx = SHA.SHA1_CTX()
    for f in sort!(files)
        SHA.update!(ctx, Vector{UInt8}(relpath(f, srcdir)))
        SHA.update!(ctx, read(f))
    end
    bytes2hex(SHA.digest!(ctx))[1:16]
end

"SHA1 of material model arrays, every value (Base.hash samples large arrays: not safe here)."
function modelsHash(models)
    ctx = SHA.SHA1_CTX()
    for m in models
        SHA.update!(ctx, Vector{UInt8}(string(size(m), eltype(m))))
        SHA.update!(ctx, collect(reinterpret(UInt8, collect(vec(m)))))
    end
    bytes2hex(SHA.digest!(ctx))[1:16]
end

"""
    volumeOperatorKey(recipeParameters, models; shape, Δ, cerjan=nothing, extra...)

Cache key of a volume operator. `recipeParameters` = the Dict given to cachedRecipe
(backend removed; FLEXOPT_CPU_RECIPE recorded as cachedRecipe does).
"""
function volumeOperatorKey(recipeParameters, models; shape, Δ, cerjan=nothing, extra...)
    key = Dict{String,Any}(string(k) => v for (k, v) in recipeParameters if k != "recipe_backend")
    get(ENV, "FLEXOPT_CPU_RECIPE", "0") == "1" && (key["recipe_backend_resolved"] = "cpu")
    key["operator_shape"] = Tuple(shape)
    key["operator_Δ"] = Tuple(Δ)
    key["operator_models"] = modelsHash(models)
    key["operator_cerjan"] = cerjan === nothing ? "none" :
        (cerjan.kind === :displacement ? string((cerjan.lower, cerjan.upper, cerjan.damping)) :
            string((cerjan.lower, cerjan.upper, cerjan.damping, cerjan.kind)))   # old keys kept for :displacement
    key["operator_src"] = operatorSourceHash()
    key["operator_cache_version"] = OPERATOR_CACHE_VERSION
    key["julia"] = string(VERSION)
    for (k, v) in extra
        key[string(k)] = v
    end
    key
end

"Plain Dict of what is needed to rebuild a prepared numerical linear system."
function packVolume(v)
    Dict{String,Any}(
        "A" => v.A_unknown, "L" => v.L_known, "R" => v.R_force,
        "spaceShape" => Tuple(v.spaceShape), "NpointsSpace" => v.NpointsSpace,
        "NforcePoints" => v.NforcePoints, "NField" => v.NField, "NForceField" => v.NForceField,
        "timePointsUsedForOneStep" => v.timePointsUsedForOneStep,
        "free_surface_rows" => collect(v.free_surface_rows), "void_rows" => collect(v.void_rows),
        "b_size" => size(v.b_template), "b_eltype" => string(eltype(v.b_template)),
        "known_lhs_size" => size(v.known_lhs_template), "known_rhs_size" => size(v.known_rhs_template),
        "sponge" => (hasproperty(v, :sponge) ? v.sponge : nothing),
    )
end

"Prepared system (same fields as prepareNumericalLinearSystem, minus the matrix-free objects)."
function unpackVolume(d)
    T = d["b_eltype"] == "Float32" ? Float32 : Float64
    base = (
        is_numerical=true, residual_operator=nothing, left_operator=nothing, right_operator=nothing,
        b_template=zeros(T, d["b_size"]...),
        known_lhs_template=zeros(T, d["known_lhs_size"]...),
        known_rhs_template=zeros(T, d["known_rhs_size"]...),
        spaceShape=d["spaceShape"], NpointsSpace=d["NpointsSpace"], NforcePoints=d["NforcePoints"],
        NField=d["NField"], NForceField=d["NForceField"],
        timePointsUsedForOneStep=d["timePointsUsedForOneStep"],
        free_surface_rows=d["free_surface_rows"], void_rows=d["void_rows"],
        sponge=get(d, "sponge", nothing),
    )
    _prepared_with_matrices(base, d["A"], d["L"], d["R"])
end

"""
    cachedVolumeOperator(build, key; label="volume", cacheDir="operators") -> (volume, info)

`build()` returns a prepared numerical linear system (prepareLinearSystem output).
`info = (loaded, seconds, file)`.
"""
function cachedVolumeOperator(build::Function, key::Dict; label="volume", cacheDir="operators")
    mode = get(ENV, "FLEXOPT_OPERATOR_CACHE", "1")
    if mode == "0"
        t = @elapsed v = build()
        return v, (loaded=false, seconds=t, file="")
    end
    file = datadir(cacheDir, "$(label)_$(commonBatchs.hash_parameters(key)).jld2")
    mode == "redo" && isfile(file) && rm(file)
    if isfile(file)
        t = @elapsed v = unpackVolume(load(file, "volume"))
        return v, (loaded=true, seconds=t, file=file)
    end
    t = @elapsed v = build()
    mkpath(dirname(file))
    ts = @elapsed jldsave(file; volume=packVolume(v), key=key)
    @info "volume operator cached ($(round(ts; digits=1)) s, $(round(filesize(file) / 1e9; digits=2)) GB)" file
    return v, (loaded=false, seconds=t, file=file)
end
