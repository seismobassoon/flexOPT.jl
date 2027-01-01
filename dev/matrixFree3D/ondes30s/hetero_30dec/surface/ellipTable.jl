# Hydrostatic ellipticity eps(r) of PREM: Clairaut's equation in Radau's variable eta = r eps'/eps, eps(a) = 5 m / (2 (eta(a) + 2)), m = w^2 a^3 / (G M).   julia --project=. ellipTable.jl
include(joinpath(@__DIR__, "..", "..", "..", "common", "devBootstrap.jl")); DEV = (reload=false, redo=String[], full=false); include(joinpath(flexopt_root, "dev", "spherical1Delastic", "stages", "env.jl")); using Serialization
prem = planet1D.getSet1Dmodel!(:PREM); a = prem.averagedPlanetRadiusInKilometer; nl = length(prem.bottomRadius); N = 6371 * 2; r = range(0, a, N + 1)
rho(x, up) = (i = findfirst(i -> up ? prem.bottomRadius[i] <= x < prem.topRadius[i] : prem.bottomRadius[i] < x <= prem.topRadius[i], 1:nl); i === nothing && (i = up ? nl : 1); c = prem.C_ρ[i, :]; s = x / a; c[1] + s * (c[2] + s * (c[3] + s * c[4])))
M = zeros(N + 1); eta = zeros(N + 1); q(i, m, up) = i == 1 ? 1.0 : rho(r[i], up) / (3m / r[i]^3)      # rho / mean density below; M without 4 pi
for i in 1:N                                                         # r eta' = 6 - eta^2 + eta - ... : r eta' + eta^2 - eta - 6 + 6 (rho/rhobar)(eta + 1) = 0, Heun steps
    d = r[i+1] - r[i]; rm = r[i] + d / 2; M[i+1] = M[i] + d / 6 * (rho(r[i], true) * r[i]^2 + 4rho(rm, true) * rm^2 + rho(r[i+1], false) * r[i+1]^2)
    f(e, x, z) = x == 0 ? 0.0 : (6 + e - e^2 - 6z * (e + 1)) / x; k1 = f(eta[i], r[i], q(i, M[i], true)); k2 = f(eta[i] + d * k1, r[i+1], q(i + 1, M[i+1], false)); eta[i+1] = eta[i] + d / 2 * (k1 + k2)
end
mass = 4π * M[end] * 1e12; m = (7.292115e-5)^2 * (a * 1e3)^3 / (6.6743e-11 * mass); eps = zeros(N + 1); eps[end] = 5m / 2 / (eta[end] + 2)
for i in N:-1:2; eps[i] = eps[i+1] * exp(-(r[i+1] - r[i]) * (eta[i] / r[i] + eta[i+1] / r[i+1]) / 2); end; eps[1] = eps[2]
serialize(joinpath(@__DIR__, "outputs", "ellipticity_PREM.jls"), (; r=collect(r), eps, eta, m, mass)); g(x) = eps[round(Int, 2x)+1]
println("mass $(round(mass / 1e24; digits=4))e24 kg, 1/eps: surface ", round(1 / g(6371); digits=2), ", 670 km ", round(1 / g(5701); digits=2), ", CMB ", round(1 / g(3480); digits=2), ", ICB ", round(1 / g(1221.5); digits=2), ", eta(a) ", round(eta[end]; digits=4))
