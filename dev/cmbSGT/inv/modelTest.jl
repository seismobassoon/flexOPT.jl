# (Claude, 31 Dec 2026)  PREM or ak135? Time of source -> scatterer (40 km above the CMB) -> station minus PKIKP, ak135 minus PREM:  julia --project=. dev/cmbSGT/inv/modelTest.jl
include(joinpath(@__DIR__, "..", "env.jl")); include(joinpath(@__DIR__, "ellipticity.jl"))
a, b = planet1D.getSet1Dmodel!(:PREM), planet1D.getSet1Dmodel!(:ak135)
L(m) = (c = maximum(r for (r, s) in zip(m.topRadius, m.solid_or_fluid) if s == "F" && r > 3000); (ellipticityLeg(m, 6371.0, :pkikp), ellipticityLeg(m, c + 40, :down), ellipticityLeg(m, c + 40, :core), c)); A, B = L(a), L(b); println("CMB: ", A[4], " ", B[4])
t(l, d) = (x = d * 10 + 1; i = floor(Int, x); f = x - i; i + 1 > length(l.T) ? Inf : (1 - f) * l.T[i] + (f == 0 ? 0.0 : f * l.T[i+1]))
for D in (125, 130, 135, 139); println("PKIKP ", D, " deg: PREM ", round(t(A[1], D); digits=2), "  ak135 ", round(t(B[1], D); digits=2)); end
for D in (130, 135, 139); println(D, " deg, scatterer at x deg from one end: lead in PREM / ak135-PREM (s): ", join([(p = t(A[2], x) + t(A[3], D - x) - t(A[1], D); q = t(B[2], x) + t(B[3], D - x) - t(B[1], D); isfinite(p + q) ? "$x: $(round(p; digits=1)) / $(round(q - p; digits=2))" : "$x: -") for x in 2:3:40], "   ")); end
