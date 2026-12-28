# Free surface σ·n = 0 on a TILTED plane cut by the grid, anisotropic elastic and viscoelastic media.
# Reference: exact solutions of the half-space (one incident wave and all the reflected ones, or the
# Rayleigh wave), imposed on the nodes near the box sides; the error is measured on the others.
# usage: julia check_surface.jl 2D|3D [G values]
include(joinpath(@__DIR__, "env.jl"))
include(joinpath(@__DIR__, "..", "..", "helpers", "anisotropicFreeSurface.jl"))
const DIM = length(ARGS) > 0 ? ARGS[1] : "2D"; const N = DIM == "2D" ? 2 : 3
const Gs = length(ARGS) > 1 ? parse.(Float64, ARGS[2:end]) : (N == 2 ? [8.0, 16.0, 32.0] : [6.0, 12.0])
include(joinpath(@__DIR__, "surfaceCases.jl"))

if N == 2      # isotropic limit: same ghosts as src/cutCells/ghostBoundaries.jl
    λ, μ = 1.3, 0.8; n = 40; shape = (n, n); φ(p) = sum(normal .* (p .- (20.1, 20.3)))
    foot(p) = (d = φ(p); (p .- d .* Tuple(normal), Tuple(normal), d)); own_ = [φ(Float64.(Tuple(I))) <= 0 for I in CartesianIndices(shape)]
    mine = ghostMapAnisotropic(own_, foot, _ -> tiVoigt(λ + 2μ, λ + 2μ, λ, μ, μ, (0, 0, 1)))
    # away from the sides of the grid (near them src also accepts fits on fewer nodes than monomials)
    rows = [p + (f - 1) * n^2 for f in 1:2 for (p, I) in enumerate(CartesianIndices(shape)) if all(10 .< Tuple(I) .< n - 9)]
    theirs, _ = flexOPT.ghostMapElastic((1.0:n, 1.0:n), own_, foot, _ -> (λ, μ))
    @printf("isotropic limit, difference with the ghosts of src: %.1e\n", maximum(abs, (mine.E - theirs)[rows, :]))
end

results = Dict{Any,Vector{Float64}}()
for (label, axis) in (N == 2 ? [("vertical axis", (0.0, 0.0, 1.0)), ("axis 50° from z", (sind(50), 0.0, cosd(50)))] :
                      [("generic axis", (0.3, 0.5, 0.81))]), visco in (false, true)
    println(DIM, ", ", label, ", ", visco ? "viscoelastic" : "elastic")
    for G in Gs
        b = build(G, axis, visco)
        own = b.position[b.sys.map.ownIndex]
        S, _ = harmonicOperator(b.sys, exp(im * ω * b.dt))
        F = lu(S[b.free, b.free])
        cases = Any[("incident $(j), p = $(sl)", reflection(b.cω, ω * sl .* tangent, j)) for (j, sl) in ((1, 0.12), (2, 0.25), (1, 0.45))]
        push!(cases, ("Rayleigh", rayleigh(b.cω, tangent)))
        for (name, waves) in cases
            exact = onNodes(waves, own)
            x = F \ -(S[b.free, b.fixed] * exact[b.fixed])
            err = norm(x .- exact[b.free]) / norm(exact[b.free])
            push!(get!(results, (label, visco, name), Float64[]), err)
            @printf("    %-20s error %.3e\n", name, err)
        end
        flush(stdout)
    end
end
println("\nerrors and orders (G = ", Gs, ")")
for k in sort(collect(keys(results)); by=string)
    e = results[k]; println("  ", k, "  ", join([@sprintf("%.2e", v) for v in e], "  "), "   order ",
        join([@sprintf("%.2f", log(e[i] / e[i+1]) / log(Gs[i+1] / Gs[i])) for i in 1:length(e)-1], " "))
end
