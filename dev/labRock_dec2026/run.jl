# dev/labRock_dec2026/run.jl -- Lai et al. (2021) laboratory sample with flexOPT
# (cylinder of Aji granite with two polished flats, silicone jacket, MHz transducers).
# Plan and status: README.md in this folder.
#
# Step `sizing`  : grid sizes, memory and time steps for the band of the data (no flexOPT).
# Step `geometry`: level sets of the rock and of the jacket (sampleGeometry.jl), cut-cell
#                  classification with src/cutCells (geometry files only, seconds),
#                  volumes vs closed forms, cells cut by BOTH interfaces, slices.
#                  Cases = grid spacing: d050 (0.5 mm), d025 (0.25 mm), d0125 (0.125 mm).
#
# Run (flexOPT root):
#   julia --project=. dev/labRock_dec2026/run.jl sizing
#   julia --project=. dev/labRock_dec2026/run.jl geometry            # d050 d025
#   julia --project=. dev/labRock_dec2026/run.jl geometry d0125      # target grid (a few minutes)
# REPL:
#   julia> include("dev/labRock_dec2026/run.jl"); labRock("geometry", "d025")

if !@isdefined(flexopt_root)
    import Pkg
    function find_flexopt_root(start_dir=@__DIR__)
        directory = abspath(start_dir)
        while true
            isfile(joinpath(directory, "src", "flexOPT.jl")) && return directory
            parent = dirname(directory)
            parent == directory && error("Cannot locate flexOPT; set ENV[\"FLEXOPT_ROOT\"]")
            directory = parent
        end
    end
    global flexopt_root = haskey(ENV, "FLEXOPT_ROOT") ? abspath(expanduser(ENV["FLEXOPT_ROOT"])) : find_flexopt_root()
    Pkg.activate(flexopt_root)
end
include(joinpath(flexopt_root, "dev", "common", "devBootstrap.jl"))

labRock(args...) = (global APP_ARGS = collect(String, string.(args)); include(joinpath(@__DIR__, "run.jl")))

const LAB_SPACINGS = Dict("d050" => 0.5e-3, "d025" => 0.25e-3, "d0125" => 0.125e-3)
DEV = parseDevArgs(@isdefined(APP_ARGS) ? APP_ARGS : ARGS; steps=["sizing", "geometry"],
    defaultStep="geometry", cases=["d050", "d025", "d0125"], defaultCases=["d050", "d025"])
DEV_OUTPUT_DIR[] = joinpath(@__DIR__, "outputs")

include(joinpath(@__DIR__, "sampleGeometry.jl"))
using Printf

# geometry files of src/cutCells only (seconds), as dev/cutCells/run.jl does; loaded at top
# level so that the steps below call them in a newer world
if !@isdefined(LabCutCells) || DEV.reload
    @eval module LabCutCells
        const CUTCELLS_GEOMETRY_ONLY = true
        include(joinpath(Main.flexopt_root, "src", "cutCells", "cutCells.jl"))
    end
end
using .LabCutCells
using CairoMakie
CairoMakie.activate!(type="png")

# ================================================================ sizing
if "sizing" in DEV.steps
    DEV_STEP[] = "sizing"
    println("\n== grid sizes for the data band (OPT3; ~15 kB/node for an assembled 3-D operator)")
    vsMin, vpMax = 2660.0, 5800.0
    @printf("%-8s %-18s %10s %8s %9s %8s %7s %7s %7s\n",
        "dx(mm)", "domain", "nodes(M)", "dof(M)", "A,L,R(GB)", "dt(ns)", "steps", "S@2MHz", "S@3MHz")
    for dx in (0.125e-3, 0.1667e-3, 0.2e-3, 0.25e-3)
        nxy = 2ceil(Int, (outerRadius() + 3dx) / dx) + 1
        nz = round(Int, 2outerHalfHeight() / dx) + 7
        dt = 0.4dx / vpMax                     # same Courant number as the 3-D benchmarks (check per scheme)
        for (label, n) in (("full", nxy^2 * nz), ("half height", nxy^2 * cld(nz, 2)),
                           ("quarter (2 mirrors)", cld(nxy, 2) * nxy * cld(nz, 2)))
            @printf("%-8.4f %-18s %10.2f %8.1f %9.0f %8.1f %7d %7.1f %7.1f\n", dx * 1e3, label, n / 1e6,
                3n / 1e6, n * 15e3 / 1e9, dt * 1e9, ceil(Int, LAB.tmax / dt),
                vsMin / LAB.fDominant / dx, vsMin / LAB.fmaxS / dx)
        end
    end
    println("""
    S@f = points per minimum rock S wavelength. The 3-D cut-cell benchmark (dev/cutCells,
    ~4 % raw L2) ran at ~10.7 points per S wavelength at the Ricker dominant frequency.
    Silicone S (138 m/s): λ = $(round(138 / LAB.fDominant * 1e6; digits=1)) μm at 2 MHz -- not resolvable on
    any of these grids (see README, "the jacket").""")
end

# ================================================================ geometry
if "geometry" in DEV.steps
    DEV_STEP[] = "geometry"

    for case in DEV.cases
        dx = LAB_SPACINGS[case]
        println("\n== geometry $case (dx = $(dx * 1e3) mm)")
        axes3 = sampleAxes(dx)
        @printf("  grid %d × %d × %d = %.2f M nodes, jacket = %.1f cells\n",
            length.(axes3)..., prod(length.(axes3)) / 1e6, LAB.jacket / dx)
        t0 = time()
        lsRock = levelSetFromFunction(rockPhi, axes3)
        lsOuter = levelSetFromFunction(outerPhi, axes3)
        geomRock = CutCellGeometry(lsRock; maxDegree=1)
        geomOuter = CutCellGeometry(lsOuter; maxDegree=1)
        @printf("  level sets + cut cells: %.1f s\n", time() - t0)

        vRock = sum(geomRock.fraction) * dx^3
        vOuter = sum(geomOuter.fraction) * dx^3
        @printf("  rock volume    %.6e m³  (closed form %.6e, rel. error %.2e)\n",
            vRock, rockVolume(), vRock / rockVolume() - 1)
        @printf("  rock + jacket  %.6e m³  (closed form %.6e, rel. error %.2e)\n",
            vOuter, outerVolume(), vOuter / outerVolume() - 1)
        cutRock = count(==(2), geomRock.state)
        cutOuter = count(==(2), geomOuter.state)
        both = count(i -> geomRock.state[i] == 2 && geomOuter.state[i] == 2, eachindex(geomRock.state))
        @printf("  cut cells: rock/jacket %d, jacket/void %d, cut by BOTH %d\n", cutRock, cutOuter, both)
        both > 0 && println("  -> cells cut by both interfaces: stage 3 must handle them, or the jacket must be ≥ 2-3 cells")
        for pair in (:P, :S)
            s, r = transducerPositions(pair)
            @printf("  %s pair: source (%.3f, %.3f, %.3f) mm, receiver (%.3f, %.3f, %.3f) mm, φrock = %.3f / %.3f mm\n",
                pair, (s .* 1e3)..., (r .* 1e3)..., rockPhi(s) * 1e3, rockPhi(r) * 1e3)
        end

        # one code per cell: 0 void, 1 jacket, 2 rock, 3 cut rock/jacket, 4 cut jacket/void, 5 both
        cellCode = c -> begin
            a, b = geomRock.state[c], geomOuter.state[c]
            a == 2 && b == 2 ? 5 : a == 2 ? 3 : b == 2 ? 4 : a == 1 ? 2 : b == 1 ? 1 : 0
        end
        x, y, z = axes3
        centre = v -> (v[1:end-1] .+ v[2:end]) ./ 2 .* 1e3
        kz = findfirst(≈(LAB.zP), z) ; kz === nothing && (kz = argmin(abs.(z .- LAB.zP)))
        jy = argmin(abs.(y))
        horizontal = [cellCode(CartesianIndex(i, j, kz)) for i in 1:length(x)-1, j in 1:length(y)-1]
        vertical = [cellCode(CartesianIndex(i, jy, k)) for i in 1:length(x)-1, k in 1:length(z)-1]
        colours = cgrad([:white, :gold, :seagreen, :red, :royalblue, :purple], 6; categorical=true)
        fig = Figure(size=(1300, 620))
        ax1 = Axis(fig[1, 1]; aspect=DataAspect(), xlabel="x (mm)", ylabel="y (mm)",
            title="z = $(round(z[kz] * 1e3; digits=2)) mm, dx = $(dx * 1e3) mm")
        heatmap!(ax1, centre(x), centre(y), horizontal; colormap=colours, colorrange=(-0.5, 5.5))
        ax2 = Axis(fig[1, 2]; aspect=DataAspect(), xlabel="x (mm)", ylabel="z (mm)", title="y = 0")
        hm = heatmap!(ax2, centre(x), centre(z), vertical; colormap=colours, colorrange=(-0.5, 5.5))
        for (pair, colour) in ((:P, :black), (:S, :magenta))
            s, r = transducerPositions(pair)
            scatter!(ax1, [s[1], r[1]] .* 1e3, [s[2], r[2]] .* 1e3; color=colour, marker=[:star5, :utriangle], markersize=14)
            scatter!(ax2, [s[1], r[1]] .* 1e3, [s[3], r[3]] .* 1e3; color=colour, marker=[:star5, :utriangle], markersize=14)
        end
        Colorbar(fig[1, 3], hm; ticks=(0:5, ["void", "jacket", "rock", "cut rock|jacket", "cut jacket|void", "cut by both"]))
        devSave(fig, "sample_$case")
    end
    println("\nGEOMETRY DONE")
end
