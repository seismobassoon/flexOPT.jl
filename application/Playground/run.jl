# application/Playground/run.jl — start the Playground window (Claude-authored)
#
#   julia --project=application/Playground -t auto application/Playground/run.jl
#
# or simply double-click Start-Mac.command / Start-Windows.bat / Start-Linux.sh.
# The first start downloads and compiles the graphics packages (10-20 min, only once).

import Pkg
Pkg.activate(@__DIR__; io = devnull)
let ok = try
        @eval using GLMakie, FileIO, ImageIO, Colors, WAV
        true
    catch
        false
    end
    if !ok
        println("\n  First start: downloading and preparing the pieces (10-20 minutes, only once)...\n")
        Pkg.instantiate()
        Pkg.precompile()
    end
end

include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "models.jl"))
include(joinpath(@__DIR__, "gui.jl"))

println("  flexOPT.jl playground is opening (threads: $(Threads.nthreads())). Close the window to quit.")
fig, screen, playground = PlaygroundGUI.launch(@__DIR__)
isinteractive() || wait(screen)
