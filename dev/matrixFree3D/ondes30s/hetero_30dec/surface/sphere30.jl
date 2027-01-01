# Reference for the 30 s comparison: toroidal (SH) response of PREM (isotropic, elastic, no ocean) on the sphere to a point torque about the
# vertical, code of dev/spherical1Delastic (DSMconv, h = 2 km, solid mantle and crust). julia --project=. -t 6 .../sphere30.jl
include(joinpath(@__DIR__, "..", "..", "..", "common", "devBootstrap.jl"))
DEV = (reload=false, redo=String[], full=false)
include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "env.jl"))
using Serialization
prem = planet1D.getSet1Dmodel!(:PREM); R = prem.averagedPlanetRadiusInKilometer
function isoMaterials(model, iz, x)                                 # Voigt mean: L = N = mu = (2 L + N)/3, kappa from A, C, F
    m = elasticMaterials(model, iz, x); mu = (2m.L + m.N) / 3; M = (m.A + m.C) / 2; (ρ=m.ρ, A=M, C=M, F=M - 2mu, L=mu, N=mu, λ=m.λ)
end
# ENV Q=1: PREM Q_mu, mu(w) = mu (1 + ln(i w / 2 pi) / (pi Q))^2 at the complex frequency of the contour (reference period 1 s, dispersion included; anelasticOperator of lib/sources1D.jl takes the real one). Q_kappa plays no role in SH.
isoQ(n) = (model, iz, x) -> (m = isoMaterials(model, iz, x); q = _poly(model.C_Qμ[iz, :], x); c = q > 0 ? m.N * q^(-n) : 0.0; (ρ=0.0, A=c, C=c, F=0.0, L=c, N=c, λ=m.λ)); QON = get(ENV, "Q", "0") == "1"
zs = outerSolidZones(prem); prof = NamedTuple[]
for iz in zs, r in range(prem.bottomRadius[iz], prem.topRadius[iz], 41); m = isoMaterials(prem, iz, r / R); push!(prof, (; iz, r, rho=m.ρ, lam=m.F, mu=m.N, iq=isoQ(1)(prem, iz, r / R).N / m.N)); end
hs = parse(Float64, get(ENV, "SPH_H", "2")); sh = elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=hs, region=:outerSolid); scheme="DSMconv", materials=isoMaterials)
sq = QON ? [elasticGlobalSystem(:SH, prem, elasticRadialGrid(prem; h=hs, region=:outerSolid); scheme="DSMconv", materials=isoQ(n)) for n in 1:2] : nothing
opQ(w, l) = (A = elasticOperator(sh, w * R, l); QON || return A; e = log(im * w / 2π) / π; A .+ 2e .* elasticOperator(sq[1], 0.0, l) .+ e^2 .* elasticOperator(sq[2], 0.0, l))
zf = get(ENV, "CMB", "0") == "1" ? -R * log(prem.bottomRadius[first(zs)] / R) * 2 / 55 : 140.0; rs = R * exp(-zf / R); th = deg2rad.([8.0, 12.0, 16.0, 20.0]); tlen = 1638.4; fmax = 0.08; wI = -log(1e-2) / tlen
ws = [2π * k / tlen for k in 0:floor(Int, fmax * tlen)]; lm(w) = ceil(Int, w * R / 2.5) + 350; tabs = [normalisedLegendre(lm(ws[end]), 1, t) for t in th]
b = complex.(sourceLoads(sh, rs))[:, 1]; Ws = surfaceDofs(sh)[1]; U = zeros(ComplexF64, length(ws), length(th))
@time Threads.@threads for i in eachindex(ws); for l in 1:lm(ws[i])
    W = (lu(opQ(ws[i] - im * wI, l))\b)[Ws]; k = sqrt(l * (l + 1)); c = k * sqrt((2l + 1) / 4π) / rs / 2       # (1/2) (curl C)_r at the pole
    for (j, tab) in enumerate(tabs); U[i, j] += W * c * (-tab.D[l+1, 1] / k); end
end; end
serialize(joinpath(@__DIR__, "outputs", (get(ENV, "CMB", "0") == "1" ? (QON ? "sphereCMBQ_h" : "sphereCMB_h") : "sphere30_h") * "$(hs).jls"), (; R, prof, bottom=[prem.bottomRadius[z] for z in zs], top=[prem.topRadius[z] for z in zs], ws, wI, tlen, U, deg=rad2deg.(th), zf, rs, model="PREM without ocean (crust to the surface), isotropic Voigt mean, " * (QON ? "with Q_mu (reference period 1 s)" : "elastic") * ", sphere"))
println("PREM radius ", R, ", discontinuities (depth) ", [round(R - prem.topRadius[z]; digits=1) for z in zs], ", source depth ", R - rs); println("|U| at 30 s ", abs.(U[findmin(abs.(ws .- 2π / 30))[2], :]))
