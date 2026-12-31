# dev/cmbSGT/inv/ellipticity.jl   (Claude, 31 Dec 2026; asked by N. Fuji: correct at least for the ellipse)
# Travel time change of a leg (surface point -> point at radius r) between the sphere and the hydrostatic ellipsoid, first order along the ray of the sphere.
# Surfaces r = r0 (1 + h), h = -(2/3) ε(r0) P2(cos colatitude), speeds and scatterers move with them, ends keep their nominal radius and geocentric direction, so no interface term is left:
#   δt = ∫ [h + cos²i r0 ∂h/∂r0 + sin i cos i ∂h/∂ζ] ds / v      (cos i = dr/ds, ζ angle along the path)
# cos²(colatitude) is quadratic in (cos ζ, sin ζ): four integrals per ray (1, cc, ss, sc), tabulated against distance, give every azimuth.
struct EllLeg; Δ::Vector{Float64}; T::Vector{Float64}; I::Matrix{Float64}; end
"ε(r) from Clairaut's equation with the density of the model, scaled to `surface` at the top"
function ellipticityProfile(model; dr=1.0, surface=1 / 298.257)
    R = model.averagedPlanetRadiusInKilometer; r = collect(dr/2:dr:R); ρ = [(iz = findfirst(i -> model.bottomRadius[i] <= x <= model.topRadius[i], 1:model.nzone); elasticMaterials(model, iz, x / R).ρ) for x in r]
    m = cumsum(ρ .* r .^ 2) .* 3dr ./ (r .+ dr / 2) .^ 3; ε = ones(length(r)); η = 0.0                                        # Radau: η = r ε'/ε,  r η' = 6 + η - η² - 6 (ρ/ρmean) (η + 1)
    for i in 2:length(r); q = ρ[i] / m[i]; η += dr / r[i] * (6 + η - η^2 - 6q * (η + 1)); ε[i] = ε[i-1] * exp(η * dr / r[i]); end
    ε .*= surface / ε[end]; return r, ε
end
"Rays from the surface: `leg` = :down (first crossing of rx), :core (crossing of rx after turning in the liquid core), :pkikp (surface to surface through the inner core)"
function ellipticityLeg(model, rx, leg; dr=2.0, np=3000)
    R = model.averagedPlanetRadiusInKilometer; er, ε = ellipticityProfile(model); eps(r) = ε[clamp(round(Int, r + 0.5), 1, length(ε))]; b = sort(unique([collect(0.0:dr:R); model.bottomRadius[1:model.nzone]; R; rx])); b = b[[true; diff(b) .> 1e-6]]
    rm = (b[1:end-1] .+ b[2:end]) ./ 2; w = diff(b); v = [(iz = findfirst(i -> model.bottomRadius[i] <= x <= model.topRadius[i], 1:model.nzone); m = elasticMaterials(model, iz, x / R); sqrt(m.A / m.ρ)) for x in rm]
    e = eps.(rm); de = [(eps(x + 5 > R ? R : x + 5) - eps(max(x - 5, 1.0))) / 10 for x in rm]; u = rm ./ v; jx = findfirst(>(rx), rm); top = length(rm); icb, cmb = 1221.5, 3480.0; Δ = Float64[]; T = Float64[]; I = NTuple{4,Float64}[]
    for p in range(0.2, u[top] * 0.9999; length=np)
        jt = top; while jt >= 1 && u[jt] > p; jt -= 1; end; rt = jt == 0 ? 0.0 : b[jt+1]
        ok = leg === :down ? rt < rx : leg === :core ? icb < rt < cmb : rt < icb; ok || continue
        path = leg === :down ? [(j, -1) for j in top:-1:jx] : [[(j, -1) for j in top:-1:jt+1]; [(j, 1) for j in jt+1:(leg === :core ? jx - 1 : top)]]
        ζ = t = 0.0; s = zeros(4)
        for (j, d) in path
            c = sqrt(max(1e-12, 1 - (p / u[j])^2)); si = p / u[j]; ds = w[j] / c; dζ = si * ds / rm[j]; z = ζ + dζ / 2; ζ += dζ; dt = ds / v[j]; t += dt; k = d * c
            C, S = cos(z), sin(z); a = e[j] + k^2 * rm[j] * de[j]; q = si * k * e[j]; s .+= dt .* (a, a * C^2 - 2q * S * C, a * S^2 + 2q * S * C, a * S * C + q * (C^2 - S^2))
        end
        push!(Δ, ζ); push!(T, t); push!(I, Tuple(s))
    end
    g = collect(0:deg2rad(0.1):π); Tg = fill(Inf, length(g)); Ig = fill(NaN, 4, length(g))                                   # earliest branch
    for i in 1:length(Δ)-1
        abs(Δ[i+1] - Δ[i]) > 0.1 && continue; lo, hi = minmax(Δ[i], Δ[i+1])
        for n in searchsortedfirst(g, lo):searchsortedlast(g, hi); f = Δ[i+1] == Δ[i] ? 0.0 : (g[n] - Δ[i]) / (Δ[i+1] - Δ[i]); t = T[i] + f * (T[i+1] - T[i]); t < Tg[n] && (Tg[n] = t; Ig[:, n] .= I[i] .+ f .* (I[i+1] .- I[i])); end
    end
    k = findall(isfinite, Tg); for n in eachindex(g); isfinite(Tg[n]) || (Ig[:, n] .= Ig[:, k[argmin(abs.(k .- n))]]); end   # outside the rays (diffraction, shadow): nearest distance
    return EllLeg(g, Tg, Ig)
end
"δt (s) of a leg from the point at geocentric latitude la (deg), over the angle Δ (rad) at azimuth az (rad)"
@inline function ellipticityTime(L::EllLeg, la, Δ, az)
    n = clamp(round(Int, Δ / (L.Δ[2] - L.Δ[1])) + 1, 1, length(L.Δ)); A = sind(la); B = cosd(la) * cos(az)
    @inbounds return -(1 / 3) * (3 * (A^2 * L.I[2, n] + B^2 * L.I[3, n] + 2A * B * L.I[4, n]) - L.I[1, n])
end
