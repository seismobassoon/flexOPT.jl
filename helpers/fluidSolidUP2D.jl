# helpers/fluidSolidUP2D.jl -- SUPERSEDED (2026-12-18): the u + P coupling now lives in
# src/fluidSolid/fluidSolidUP.jl (module FluidSolidUP, 2-D and 3-D, with Nobuaki Fuji's OK).
# The 2-D prototype that was here is kept in git history / the session scratchpad; rows now take
# CartesianIndex arguments (see the src header). This file only forwards:
include(joinpath(@__DIR__, "..", "src", "fluidSolid", "fluidSolidUP.jl"))
