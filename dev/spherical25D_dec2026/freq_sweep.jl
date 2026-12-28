# dev/spherical25D_dec2026/freq_sweep.jl -- 2.5-D spectra on the p5 frequency grid (k = 0 … kmax), then seismograms
# (same inverse transform and cosine taper as dev/spherical1Delastic shTimeSeries, applied to both codes on the
# same band) against the 1-D DSMconv (h = 5 km) traces. Raw u_r wiggles, one scale for the section.
#   SPH25_DX (km, 25), SPH25_PTS (5), SPH25_KMAX (82: f ≤ 0.025 Hz)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
using JLD2, Printf, CairoMakie
ref = JLD2.load("/Users/nobuaki/Documents/Github/flexOPT/data/dev/spherical1Delastic/p5_spectra_e6df8252.jld2")["DSMconv_ref"]["fz"]
dx = 1e3 * parse(Float64, get(ENV, "SPH25_DX", "25")); pts = parse(Int, get(ENV, "SPH25_PTS", "5"))
kmax = parse(Int, get(ENV, "SPH25_KMAX", "82")); aniso = get(ENV, "SPH25_ANISO", "0") == "1"; tag = aniso ? "_TI" : ""
# SPH25_GAUSS = σ (cells): Gaussian source of physical width instead of the point force on the axis (the point force
# has an O(1) amplitude floor, see README); SPH25_BAND: ghost band (cells, 5 for OPT5 in 2-D)
σg = parse(Float64, get(ENV, "SPH25_GAUSS", "0")); band = parse(Float64, get(ENV, "SPH25_BAND", "3"))
tag *= (σg > 0 ? "_G$(σg)" : "") * (band != 3 ? "_B$(band)" : "")
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026"); mkpath(dir)
file = joinpath(dir, "sweep_m0_fz_dx$(dx / 1e3)_pts$(pts)_k$(kmax)$(tag).jld2")
if isfile(file)
    sp = JLD2.load(file)["sp"]
else
    sys = build25D(0; dx = dx, pts = pts, aniso = aniso, fit = flexOPT.GhostFit(band = band))
    b = σg > 0 ? forceRHS25DGauss(sys, 1e15, R - 590e3; σ = σg) : forceRHS25D(sys, 1e15, R - 590e3)
    fac = lu(matrix25D(sys, ref.ω[1] - im * ref.ωI))                 # symbolic analysis reused below
    ur = zeros(ComplexF64, kmax + 1, length(ref.θdeg)); t0 = time()
    for k in 0:kmax
        x = (lu!(fac, matrix25D(sys, ref.ω[k + 1] - im * ref.ωI)); fac \ b)
        ur[k + 1, :] .= surfaceU25D(sys, x, ref.θdeg)[1] ./ 1e3
        k % 10 == 0 && @printf("  k = %d/%d (%.0f s)\n", k, kmax, time() - t0)
    end
    sp = (ω = ref.ω[1:kmax+1], ωI = ref.ωI, tlen = ref.tlen, θdeg = ref.θdeg, ur = ur)
    jldsave(file; sp)
end
function series(ω, ωI, tlen, U; np = 2048, taper = 0.2)
    nω = length(ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    dt = tlen / np; ts = collect(0:np-1) .* dt; Δω = 2π / tlen
    tr = [ (0.5 * real(w[1] * U[1, ir]) + sum(real(w[k] * U[k, ir] * cis(ω[k] * tt)) for k in 2:nω)) * Δω / π * exp(ωI * tt)
           for tt in ts, ir in 1:size(U, 2)]
    return ts, tr
end
tt_, a = series(sp.ω, sp.ωI, sp.tlen, ref.ur[1:kmax+1, :]); _, c = series(sp.ω, sp.ωI, sp.tlen, sp.ur)
sel = tt_ .<= 2500
@printf("relative L2 (t ≤ 2500 s, all stations): %.3f; per station: %s\n", norm(c[sel, :] .- a[sel, :]) / norm(a[sel, :]),
    join([@sprintf("%d°:%.2f", θ, norm(c[sel, j] .- a[sel, j]) / norm(a[sel, j])) for (j, θ) in enumerate(sp.θdeg)], " "))
fig = Figure(size = (1000, 1100))
ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "epicentral distance (°)",
    title = "u_r, vertical force 1e15 N at 590 km on the axis, PREM, f ≤ $(round(sp.ω[end] / 2π, digits = 3)) Hz: 1-D DSM (black) vs 2.5-D OPT$(pts) m = 0$(aniso ? " TI" : " Voigt-iso"), dx $(round(Int, dx / 1e3)) km (red); raw, one scale")
g = 8.0 / maximum(abs, a[sel, :])
for (j, θ) in enumerate(sp.θdeg)
    lines!(ax, tt_[sel], θ .+ g .* a[sel, j], color = :black, linewidth = 1.2)
    lines!(ax, tt_[sel], θ .+ g .* c[sel, j], color = :red, linewidth = 0.9)
end
out = joinpath(@__DIR__, "outputs"); mkpath(out)
save(joinpath(out, "sweep_m0_fz_dx$(dx / 1e3)_pts$(pts)_k$(kmax)$(tag).png"), fig)
println("figure -> ", joinpath(out, "sweep_m0_fz_dx$(dx / 1e3)_pts$(pts)_k$(kmax)$(tag).png"))
