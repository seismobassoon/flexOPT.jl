# What build_fast_start.jl "rehearses" so that it is compiled in advance: open the window
# invisibly, run a few frames of each equation, close.
using GLMakie
include(joinpath(@__DIR__, "core.jl"))
include(joinpath(@__DIR__, "models.jl"))
include(joinpath(@__DIR__, "gui.jl"))
GLMakie.activate!(visible = false)
fig, screen, st = PlaygroundGUI.launch(@__DIR__)
sleep(3)
close(screen)
