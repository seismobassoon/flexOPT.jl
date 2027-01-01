# Test models: arrays (ρ, λ, μ), ρ relative to the reference, moduli × (Δt/Δx)² / ρ0 (as run3D.jl).
"""
    heteroModel(n; amp, wl, cfl) : smooth 3-D ±amp variations of Vs, Vp, ρ (independent phases), wavelength `wl` nodes.
    amp = 0 -> homogeneous; zonly=true -> variation in z only.
"""
function heteroModel(n; amp=0.04, wl=24.0, cfl=0.3, zonly=false, vpvs=sqrt(3.0))
    s(I, w, φ) = zonly ? sin(2π * I[3] / w[3] + φ[3]) :
        sin(2π * I[1] / w[1] + φ[1]) * sin(2π * I[2] / w[2] + φ[2]) * sin(2π * I[3] / w[3] + φ[3])
    w1, w2, w3 = wl .* (1.0, 1.1, 0.95), wl .* (1.15, 1.0, 1.05), wl .* (0.97, 1.08, 1.0)
    ρ = Array{Float64}(undef, n...); λ = similar(ρ); μ = similar(ρ)
    Threads.@threads for I in CartesianIndices(ρ)
        vp = cfl * (1 + amp * s(I, w1, (0.3, 1.1, 0.7))); vs = cfl / vpvs * (1 + amp * s(I, w2, (1.9, 0.2, 2.3)))
        r = 1 + amp * s(I, w3, (0.8, 2.1, 1.4))
        ρ[I] = r; μ[I] = r * vs^2; λ[I] = r * (vp^2 - 2vs^2)
    end
    [ρ, λ, μ]
end
