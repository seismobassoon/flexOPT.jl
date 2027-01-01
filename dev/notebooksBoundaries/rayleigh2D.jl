# dev/notebooksBoundaries/rayleigh2D.jl -- ghost free surface of helpers/ghostFreeSurface.jl against an exact solution
#   julia -t2 --project=. dev/notebooksBoundaries/rayleigh2D.jl
# A Rayleigh wave packet in a homogeneous half-space (sum of harmonics, no dispersion) starts from its exact values at
# two time levels and runs along the surface; raw difference with the exact packet at the end, down to one wavelength.
# ENV: SCHEME=OPT3|OPT5|FD3 (FD3 = src/elasticWave2D.jl with its own free surface, flat on the nodes only), STRONG=1 (collocation), CASES="tilt:offset,...", RES (1 = 12 points per wavelength at k0),
# CFL (0.2), GHOST_DEGREE, GHOST_RADIUS, GHOST_SIGMA (fit of the ghosts, default 2, 3.5, 2), HALF (half-width in cells), PATH_LENGTH (distance travelled, in wavelengths)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(@__DIR__, "..", "cutCells", "env.jl"))
include(joinpath(@__DIR__, "..", "..", "helpers", "ghostFreeSurface.jl"))
using LinearAlgebra, Printf
scheme = get(ENV, "SCHEME", "OPT3"); strong = get(ENV, "STRONG", "0") == "1"
const vp, vs = 6000.0, 3464.0
ghostFit = flexOPT.GhostFit(q=parse(Int, get(ENV, "GHOST_DEGREE", "2")), radius=parse(Float64, get(ENV, "GHOST_RADIUS", "3.5")), sigma=parse(Float64, get(ENV, "GHOST_SIGMA", "2")))
res = parse(Int, get(ENV, "RES", "1")); half = parse(Int, get(ENV, "HALF", string(50res)))
h = 500.0; dt = parse(Float64, get(ENV, "CFL", "0.2")) * h / (sqrt(2) * vp); Λ = 12res * h; distance = parse(Float64, get(ENV, "PATH_LENGTH", "3")) * Λ
itpl = (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1)
scheme == "FD3" && include(joinpath(flexopt_root, "src", "elasticWave2D.jl"))
parameters = scheme == "FD3" ? nothing : schemeParameters(Dict{String,Any}("famousEquationType" => "2DsismoTimeIsoHeteroSingleForce",
    "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1, "pointsInSpace" => 3, "pointsInTime" => 3,
    "supplementaryOrder" => 2, "variationalForm" => :weak, "taylor_inverse_mode" => :weak_operator_optimized,
    "fieldItpl" => itpl, "materItpl" => itpl, "recipe_backend" => backend), scheme)
strong && (parameters = merge(parameters, Dict{String,Any}("orderBspace" => -1, "orderBtime" => -1,
    "supplementaryOrder" => 0, "variationalForm" => :strong)))
recipe = scheme == "FD3" ? nothing : cachedRecipe(parameters, "elastic2D_$(scheme)$(strong ? "_strong" : "")")
# Rayleigh velocity
rayleigh(ξ) = (2 - ξ)^2 - 4sqrt(1 - ξ) * sqrt(1 - ξ * (vs / vp)^2)
a, b = 0.5, 0.9999                                       # rayleigh(a) < 0 < rayleigh(b)
for _ in 1:60; m = (a + b) / 2; rayleigh(m) < 0 ? (global a = m) : (global b = m); end
const c = vs * sqrt(a); const γp, γs = sqrt(1 - (c / vp)^2), sqrt(1 - (c / vs)^2)
const k0 = 2π / Λ; const ks = k0 .* (0.3:0.025:2.0); const weights = exp.(-((ks ./ k0 .- 1) ./ 0.25) .^ 2 ./ 2)
# along the surface and upwards, at the abscissa s and the depth d (d < 0: analytic continuation, for the ghosts)
function exact(s, d)
    along = up = 0.0
    for (k, w) in zip(ks, weights)
        ep, es = exp(-γp * k * d), exp(-γs * k * d); sn, cs = sincos(k * s)
        along += w * (ep - 2γp * γs / (1 + γs^2) * es) * sn
        up -= w * γp * (ep - 2 / (1 + γs^2) * es) * cs
    end
    along / sum(weights), up / sum(weights)
end
function run((θ, offset))
    x = collect(-half:half) .* h; n = (-sind(θ), cosd(θ)); τ = (cosd(θ), sind(θ))
    φ(p, q) = p * n[1] + q * n[2] - offset * h
    one2D = ones(length(x), length(x))
    models = [one2D, (vp^2 - 2vs^2) * (dt / h)^2 .* one2D, vs^2 * (dt / h)^2 .* one2D]
    s = ghostFreeSurface(recipe, parameters, models, φ, (x, x); strong, fit=ghostFit)
    NP = s.NpointsSpace; points = vec([(p, q) for p in x, q in x])
    field(t) = (u = zeros(NP, 2); for (l, (p, q)) in enumerate(points)
        d = -φ(p, q); d > -5h || continue
        along, up = exact(p * τ[1] + q * τ[2] + distance / 2 - c * t, d)
        u[l, 1] = along * τ[1] + up * n[1]; u[l, 2] = along * τ[2] + up * n[2]
    end; u)
    steps = ceil(Int, distance / c / dt); known = cat(field(-dt), field(0.0); dims=3)
    p = flexOPT.equationAlignment(s, 2NP); F = lu(s.A_unknown[p, :]); b = copy(s.b_template)
    force = zeros(s.NforcePoints * s.NForceField * 3)
    for _ in 1:steps
        s.b_fun!(b, vcat(vec(known), force)); u = F \ b[p]
        known[:, :, 1] .= known[:, :, 2]; known[:, :, 2] .= reshape(u, NP, 2)
    end
    ex = field(steps * dt); zone(lo, hi) = [l for (l, (p, q)) in enumerate(points) if lo <= -φ(p, q) <= hi]
    e(I) = 100norm(known[I, :, 2] - ex[I, :]) / norm(ex[I, :])
    still = field(0.0); I = zone(0, Λ)
    @printf("RAYLEIGH %s%s %d points per wavelength, θ = %4.1f, offset %.2f: difference with the exact packet after %.1f wavelengths: %.2f %% (at the surface %.2f %%)\n",
        scheme, strong ? " strong" : "", 12res, θ, offset, distance / Λ, e(I), e(zone(0, 1.01h)))
end
function runFD3()                                          # same packet, surface on the nodes z = 0
    x = collect(-half:half) .* h; one2D = ones(length(x), length(x)); solid = repeat(reshape(x .<= 0, 1, :), length(x), 1)
    st = elasticWave2D.prepare_elastic_wave_2d((ρ=2.7one2D, Vpv=vp / 1e3 .* one2D, Vsv=vs / 1e3 .* one2D), (h, h);
        material_mask=solid, boundary_conditions=flexOPT.boundary_geometry(solid, (h, h)), dt=dt, T=Float64)
    packet(t, i) = [z <= 0 ? exact(p + distance / 2 - c * t, -z)[i] : 0.0 for p in x, z in x]
    st.ux .= packet(0.0, 1); st.uz .= packet(0.0, 2); st.ux_previous .= packet(-dt, 1); st.uz_previous .= packet(-dt, 2)
    steps = ceil(Int, distance / c / dt)
    for _ in 1:steps; elasticWave2D.step_elastic_wave_2d!(st); end
    e(I) = (a = (packet(steps * dt, 1)[:, I], packet(steps * dt, 2)[:, I]); 100norm((st.ux[:, I] - a[1], st.uz[:, I] - a[2])) / norm(a))
    @printf("RAYLEIGH FD3 %d points per wavelength, flat on the nodes: difference with the exact packet after %.1f wavelengths: %.2f %% (at the surface %.2f %%), max|u| %.3f, exact %.3f\n",
        12res, distance / Λ, e(findall(-Λ .<= x .<= 0)), e(findall(-1.01h .<= x .<= 0)), max(maximum(abs, st.ux), maximum(abs, st.uz)), maximum(abs, packet(steps * dt, 2)))
end
scheme == "FD3" ? runFD3() : foreach(run, [Tuple(parse.(Float64, split(q, ":"))) for q in split(get(ENV, "CASES", "0:0,20:0,0:0.37"), ",")])
