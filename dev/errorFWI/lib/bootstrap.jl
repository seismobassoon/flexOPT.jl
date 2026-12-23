# dev/errorFWI/lib/bootstrap.jl -- paths and light packages. flexOPT itself is loaded only by
# `run.jl recipes` (lib/loadFlexOPT.jl): the other steps read the recipes it cached.
# makeOPTsemiSymbolic is called directly (no myProduceOrLoad), so data/ is never touched; recipes
# are cached in dev/errorFWI/outputs/cache.
import Pkg
const EF_ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const EF_DIR = joinpath(EF_ROOT, "dev", "errorFWI")
const EF_OUT = joinpath(EF_DIR, "outputs")
const EF_CACHE = joinpath(EF_OUT, "cache")
Base.active_project() == joinpath(EF_ROOT, "Project.toml") || Pkg.activate(EF_ROOT; io=devnull)
mkpath(EF_CACHE)
using JLD2, LinearAlgebra, SparseArrays, Printf, SHA, Dates, Statistics
