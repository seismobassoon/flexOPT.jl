#!/usr/bin/env julia
#
# test/runtests.jl -- control benchmarks of flexOPT.jl
#
# "Is my copy of flexOPT computing what it should?" Each benchmark has an exact solution; the error is
# compared with the reference value in test/reference.toml. See test/README.md.
#
#   julia --project=. test/runtests.jl                   quick level, for every new download
#   julia --project=. test/runtests.jl full              adds the tilted free surface and the full gallery
#   julia --project=. test/runtests.jl orders1D march1D  only these files
#
# Exit code 0 = everything passed. The measured values are written in test/last_run.toml.

using Test, TOML, Printf

include(joinpath(@__DIR__, "..", "scripts", "julia_version_notice.jl"))
juliaVersionNotice()

const QUICK_FILES = ["moments", "orders1D", "orders2D", "dispersion1D", "march1D"]
const FULL_FILES = ["nitscheBar1D", "freeSurface2D", "gallery"]
const FILES = isempty(ARGS) || ARGS == ["quick"] ? QUICK_FILES :
    ARGS == ["full"] ? [QUICK_FILES; FULL_FILES] : ARGS
let unknown = setdiff(FILES, [QUICK_FILES; FULL_FILES])
    isempty(unknown) || error("unknown benchmark $(join(unknown, ", ")); choose among $(join([QUICK_FILES; FULL_FILES], ", "))")
end

println("Loading flexOPT (the first time, Julia compiles it: about 20 minutes on a new installation) ...")
const LOAD_SECONDS = @elapsed try
    @eval using flexOPT
catch err
    # Julia also compiles the plotting packages of Project.toml; on a machine without a screen some of them
    # (GLMakie, GMT) fail and stop the first loading, although flexOPT itself is compiled and does not need them
    println("Some optional packages could not be compiled here; loading flexOPT without them ...")
    @eval using flexOPT
end
# never read a recipe from data/: an old recipe on disk would hide an error in the code
flexOPT.commonBatchs.CACHE_ENABLED[] = false
flexOPT.set_default_form!(:weak)

include(joinpath(@__DIR__, "lib", "reference.jl"))
include(joinpath(@__DIR__, "lib", "manufactured.jl"))

@printf("Julia %s, %s, %d thread(s); flexOPT loaded in %.0f s\n\n", VERSION, Sys.MACHINE, Threads.nthreads(), LOAD_SECONDS)

const PASSED = try
    @testset "flexOPT control benchmarks" begin
        for file in FILES
            println("== ", file); flush(stdout)
            seconds = @elapsed @testset "$file" begin
                include(joinpath(@__DIR__, "benchmarks", file * ".jl"))
            end
            @printf("   %.0f s\n\n", seconds); flush(stdout)
        end
    end
    true
catch err
    err isa Test.TestSetException || rethrow()
    false
end

writeLastRun(joinpath(@__DIR__, "last_run.toml"))
printSummary()
exit(PASSED ? 0 : 1)
