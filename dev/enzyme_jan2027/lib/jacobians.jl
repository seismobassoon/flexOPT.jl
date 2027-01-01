# Jacobian ∂R/∂h of the Richards residual, several ways. Every function fills nonzeros(J) through pos (see `pattern`).
import Enzyme, ForwardDiff

# derivative of the soil laws: by hand, or by Enzyme (any law written in Julia)
@inline dsat(s::Gardner, h) = h >= 0 ? zero(h) : s.α * exp(s.α * h)
@inline function dsat(s::VanGenuchten, h)
    h >= 0 && return zero(h)
    m = 1 - 1 / s.n; a = -s.α * h
    return m * s.n * s.α * a^(s.n - 1) * (1 + a^s.n)^(-m - 1)
end
@inline dθ_hand(s, h) = (s.θs - s.θr) * dsat(s, h)
@inline dKr_hand(s::Gardner, h) = dsat(s, h)
@inline function dKr_hand(s::VanGenuchten, h)
    h >= 0 && return zero(h)
    m = 1 - 1 / s.n; S = saturation(s, h); u = S^(1 / m); b = (1 - u)^m; B = 1 - b
    return (B^2 / (2sqrt(S)) + 2sqrt(S) * B * (1 - u)^(m - 1) * u / S) * dsat(s, h)
end
@inline dθ_enzyme(s, h) = Enzyme.autodiff(Enzyme.Forward, θ, Enzyme.Const(s), Enzyme.Duplicated(h, 1.0))[1]
@inline dKr_enzyme(s, h) = Enzyme.autodiff(Enzyme.Forward, Kr, Enzyme.Const(s), Enzyme.Duplicated(h, 1.0))[1]

"OPT tables + derivatives of the laws: J = A(K) + [Σ w K'(h_m) H_j on column m] + Γ θ'/dt. newton=false drops the K' part (Picard)."
function jacobianTables!(J, pos, h, hold, Ks, p::Problem{D,S,NS,NT}, dt, dθ::F1, dKr::F2; newton=true) where {D,S,NS,NT,F1,F2}
    nz = nonzeros(J); fill!(nz, 0.0)
    K = similar(h); dK = zero(h); C = similar(h)
    Threads.@threads :static for i in eachindex(h)
        @inbounds begin
            K[i] = Ks[i] * Kr(p.soil, h[i]); C[i] = dθ(p.soil, h[i]) / dt
            newton && (dK[i] = Ks[i] * dKr(p.soil, h[i]))
        end
    end
    Threads.@threads :static for i in eachindex(h)
        @inbounds begin
            if p.fixed[i]; nz[selfpos(p, pos, i)] += 1.0; continue; end
            for s in 1:NS; nz[pos[s, i]] += p.Γ[s] * C[p.nbr[s, i]]; end
            for t in 1:NT
                a = p.nbr[p.m[t], i]; c = p.nbr[p.j[t], i]
                nz[pos[p.j[t], i]] += p.w[t] * K[a]
                nz[pos[p.m[t], i]] += p.w[t] * dK[a] * (h[c] + p.z[c])
            end
        end
    end
    return J
end
@inline selfpos(p, pos, i) = (s = findfirst(==(Int32(i)), view(p.nbr, :, i)); pos[s, i])

"Row gradient of the scalar local residual: engine(f, h) -> SVector."
function jacobianLocal!(J, pos, h, hold, Ks, p::Problem{D,S,NS,NT}, dt, gradient::G) where {D,S,NS,NT,G}
    nz = nonzeros(J); fill!(nz, 0.0)
    th = [θ(p.soil, x) for x in hold]
    Threads.@threads :static for i in eachindex(h)
        @inbounds begin
            if p.fixed[i]; nz[selfpos(p, pos, i)] += 1.0; continue; end
            loc(v) = SVector{NS}(ntuple(s -> v[p.nbr[s, i]], Val(NS)))
            g = gradient(loc(h), loc(th), loc(Ks), loc(p.z), p.soil, p.m, p.j, p.w, p.Γ, p.load[i], dt)
            for s in 1:NS; nz[pos[s, i]] += g[s]; end
        end
    end
    return J
end
@inline gradEnzyme(h, args...) =
    Enzyme.autodiff(Enzyme.Reverse, rowResidual, Enzyme.Active, Enzyme.Active(h), map(Enzyme.Const, args)...)[1][1]
@inline gradForwardDiff(h, args...) = ForwardDiff.gradient(x -> rowResidual(x, args...), h)
