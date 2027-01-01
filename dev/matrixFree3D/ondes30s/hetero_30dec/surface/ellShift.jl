# Time shift ellipsoid - sphere of S, SS, ScS measured on the marches (regionBox.jl) by correlation, T >= 30 s, against the ray integral (ellRay.jl), source depths of both runs taken into account.   ellShift.jl sphereRun ellipsoidRun
include("ellRay.jl"); using LinearAlgebra; o(n) = deserialize(joinpath(@__DIR__, "outputs", "region_$n.jls")); s, e = o(ARGS[1]), o(ARGS[2]); println("  ", s.model, "\n  ", e.model); Tm = parse(Float64, get(ENV, "TMIN", "30")); tt = collect(0:0.1:min(s.ts[end], e.ts[end]) - 1)
fr = 1/4000:1/4000:1.25/Tm; tp(f) = f < 1 / Tm ? 1.0 : 0.5 + 0.5cos(pi * (f * Tm - 1) / 0.25)
function lp(r, j); dt = r.ts[2] - r.ts[1]; y = zeros(length(tt)); w = [t > r.ts[end] - 50 ? cos(pi / 2 * (t - r.ts[end] + 50) / 50)^2 : 1.0 for t in r.ts]; for f in fr; y .+= 2 / 4000 * tp(f) .* real.(sum(r.u[:, j] .* w .* cis.(-2pi * f .* r.ts)) * dt .* cis.(2pi * f .* tt)); end; y; end
function lag(a, b, i); ls = -60:60; c = [dot(a[i.+l], b[i]) / norm(a[i.+l]) / norm(b[i]) for l in ls]; m = clamp(argmax(c), 2, 120); (ls[m] + 0.5 * (c[m-1] - c[m+1]) / (c[m-1] - 2c[m] + c[m+1])) * 0.1, c[m]; end
worst = 0.0; const WB, WA = parse.(Float64, split(get(ENV, "WIN", "35,45"), ","))
for (j, D) in enumerate(s.deg)
    a, b = lp(e, j), lp(s, j)
    for ph in ("S", "SS", "ScS")
        ph != "ScS" && D < 35 && continue                            # S, SS and Love together before
        ve, vs = ellRay(ph, D, e.rsrc0, e.path; rS=e.rS), ellRay(ph, D, s.rsrc0, nothing; rS=s.rS); isempty(ve) && continue; th = ve[1][1] + ve[1][2] - vs[1][1]; t = vs[1][1] + s.T0; t + 45 < tt[end] - 60 || continue
        i = findall(x -> t - WB < x < t + WA, tt); m, c = lag(a, b, i); global worst = max(worst, abs(m - th)); @printf("%-3s %4.0f deg (%.0f s): measured %+.3f s, ray integral %+.3f s (ellipticity %+.3f, source depth %+.3f), difference %+.3f s; correlation %.5f, amplitude %.3f of the largest\n", ph, D, vs[1][1], m, th, ve[1][2], th - ve[1][2], m - th, c, maximum(abs, b[i]) / maximum(abs, b))
    end
end
@printf("largest difference %.3f s\n", worst)
