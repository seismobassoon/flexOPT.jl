# application/Playground/build_fast_start.jl — optional: make the Playground open in seconds
#
#   julia --project=application/Playground application/Playground/build_fast_start.jl
#
# Builds build/playground.{dylib,so,dll} (a "system image", ~300-500 MB, 5-15 min) on THIS
# computer. It is not in git (too big, and specific to the machine). The Start-* launchers use
# it automatically when it exists. Delete the build/ folder to go back to the normal start.

import Pkg, Libdl
Pkg.activate(temp = true)
Pkg.add("PackageCompiler")
using PackageCompiler
Pkg.activate(@__DIR__)
Pkg.instantiate()
out = mkpath(joinpath(@__DIR__, "build"))
create_sysimage(["GLMakie", "FileIO", "ImageIO", "Colors", "WAV"];
                sysimage_path = joinpath(out, "playground." * Libdl.dlext),
                precompile_execution_file = joinpath(@__DIR__, "precompile_workload.jl"),
                project = @__DIR__)
println("Done: the Start-* launchers will now use ", joinpath(out, "playground." * Libdl.dlext))
