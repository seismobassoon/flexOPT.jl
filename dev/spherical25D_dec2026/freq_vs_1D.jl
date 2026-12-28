# dev/spherical25D_dec2026/freq_vs_1D.jl -- 2.5-D frequency solution (m = 0, vertical force on the axis, 590 km depth)
# against the existing 1-D spherical spectra of dev/spherical1Delastic (p5, DSMconv h = 5 km, same complex ω, same
# receivers). 1-D units: DSM convention (g cm⁻³, km s⁻¹, km): force 1 = 1e15 N, displacement in km.
#   SPH25_DX (km, default 50), SPH25_K (frequency indices of the p5 grid, default "33"), SPH25_PTS (3 | 5)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DLayered.jl"))
layered = get(ENV, "SPH25_LAYERED", "0") == "1"       # cut solid discontinuities (welded ghosts), radii in SPH25_CUTS (km)
cutsKm = let c = get(ENV, "SPH25_CUTS", "5701,5971,6151"); isempty(c) ? Float64[] : parse.(Float64, split(c, ",")) end
using JLD2, Printf
ref = JLD2.load("/Users/nobuaki/Documents/Github/flexOPT/data/dev/spherical1Delastic/p5_spectra_e6df8252.jld2")["DSMconv_ref"]["fz"]
dx = 1e3 * parse(Float64, get(ENV, "SPH25_DX", "50")); pts = parse(Int, get(ENV, "SPH25_PTS", "3"))
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
prem = premVoigt()
if layered
    sys = build25DLayered(0; dx = dx, pts = pts, prem = prem, ti = get(ENV, "SPH25_ANISO", "1") == "1", cuts = 1e3 .* cutsKm,
        fit = flexOPT.GhostFit(q = parse(Int, get(ENV, "SPH25_Q", "2")), radius = parse(Float64, get(ENV, "SPH25_RAD", "3.5")),
                               sigma = parse(Float64, get(ENV, "SPH25_SIG", "2.0")), band = parse(Float64, get(ENV, "SPH25_BAND", "3.0"))),
        weld = Symbol(get(ENV, "SPH25_WELD", "joint")), γN = parse(Float64, get(ENV, "SPH25_GAMMA", "20")))
    b = forceRHS25DLayered(sys, 1e15, R - 590e3)
else
    sys = build25D(0; dx = dx, pts = pts, prem = prem, aniso = get(ENV, "SPH25_ANISO", "0") == "1",
                   trueBC = get(ENV, "SPH25_TRUEBC", "0") == "1")
    σg = parse(Float64, get(ENV, "SPH25_GAUSS", "0"))
    b = σg > 0 ? forceRHS25DGauss(sys, 1e15, R - 590e3; σ = σg) : forceRHS25D(sys, 1e15, R - 590e3)
end
for k in parse.(Int, split(get(ENV, "SPH25_K", "33"), ","))
    ω = ref.ω[k + 1] - im * ref.ωI
    t = @elapsed x = lu(matrix25D(sys, ω)) \ b
    ur, uθ = layered ? surfaceU25DLayered(sys, x, ref.θdeg) : surfaceU25D(sys, x, ref.θdeg)
    @printf("\nf = %.4f Hz (T = %.0f s), dx %.0f km, pts %d, %.0f s; u_r in km (1-D DSMconv h = 5 km | 2.5-D)\n",
        real(ω) / 2π, 2π / real(ω), dx / 1e3, pts, t)
    a = ref.ur[k + 1, :]; c = ur ./ 1e3
    let d = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026", "points"); mkpath(d)
        tag = "k$(k)_dx$(dx / 1e3)_pts$(pts)_L$(layered ? join(Int.(cutsKm), "-") : "none")_TI$(get(ENV, "SPH25_ANISO", "0"))_BC$(get(ENV, "SPH25_TRUEBC", "0"))_G$(get(ENV, "SPH25_GAUSS", "0"))$(get(ENV, "SPH25_GNORM", "0") == "1" ? "n" : "")_O$(get(ENV, "SPH25_ODDSRC", "0"))$(layered ? "_W" * get(ENV, "SPH25_WELD", "joint") * get(ENV, "SPH25_GAMMA", "20") : "")"
        JLD2.jldsave(joinpath(d, tag * ".jld2"); ur = c, θdeg = ref.θdeg)
    end
    @printf("  relative L2 of u_r over the 18 stations: %.3f (10–90°: %.3f)\n", norm(c .- a) / norm(a), norm(c[1:9] .- a[1:9]) / norm(a[1:9]))
    get(ENV, "SPH25_QUIET", "0") == "1" && continue
    for (j, θ) in enumerate(ref.θdeg)
        a = ref.ur[k + 1, j]; c = ur[j] / 1e3
        @printf("  %3d°  1-D %+.3e%+.3ei  2.5-D %+.3e%+.3ei   ratio %.3f ∠ %+6.1f°\n", θ, real(a), imag(a), real(c), imag(c),
            abs(c) / abs(a), rad2deg(angle(c / a)))
    end
end
