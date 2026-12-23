# Step B1 -- checks of the 2-D SH operators before any inversion.
const B_SCHEMES = (:CONVbox, :CONVfd, :OPT3w)
b_recipe(s) = efRecipe("lab2D_SH_div", s, (1.0, 1.0, 0.5))
smoothAnomaly(x, z; a=0.2, x0=40.0, z0=40.0, r=12.0) = 1 + a * exp(-((x - x0)^2 + (z - z0)^2) / r^2)

"max |z| over wavenumbers of a₊z² + a₀z + a₋ for Courant number C (homogeneous)."
function amplification(d, C)
    co = uniformCoefficients(d, "lhs", Dict("ρ" => 1.0, "μ" => (C / 0.5)^2)); m = 0.0     # recipe at Δt = 0.5: C = √μ · 0.5
    for kx in range(0, π; length=61), kz in range(0, π; length=61)
        a(τ) = sum((v * cos(o[1] * kx) * cos(o[2] * kz) for (o, v) in co if o[3] == τ); init=0.0)
        p, q, r = a(1), a(0), a(-1); s = sqrt(complex(q^2 - 4p * r))
        m = max(m, abs((-q + s) / 2p), abs((-q - s) / 2p))
    end
    return m
end

function runStepB1(schemes=B_SCHEMES)
    out = mkpath(joinpath(EF_OUT, "stepB1")); io = open(joinpath(out, "checks_$(join(schemes, "_")).csv"), "w"); println(io, "check,scheme,value,detail")
    rec(c, s, v, det="") = (println(rpad(c, 26), rpad(s, 9), @sprintf("%.4g", v), "   ", det); println(io, "$c,$s,$v,\"$det\""))
    S = Setup(40, 40, 0.1, 12, 60, [(12.0, 16.0)], [(28.0, 24.0), (26.0, 10.0), (14.0, 30.0)])
    for s in schemes
        d = b_recipe(s)
        Cs = 0.01:0.01:1.0; ok = [amplification(d, C) < 1 + 1e-4 for C in Cs]   # double roots on |z| = 1: round-off gives ~√eps
        lim = findfirst(!, ok); rec("CFL limit (homogeneous)", s, lim === nothing ? Inf : Cs[max(lim - 1, 1)], "largest stable C = cΔt/h, scan 0.01..1")
        # long heterogeneous march, 3000 steps at C = 0.4
        SL = Setup(40, 40, 0.1, 12, 1200, S.src, S.rec); D = Disc(d, SL, 1.0)
        tr = try forward(D, sim(D, gridOf(D, (x, z) -> smoothAnomaly(x, z; x0=20, z0=20))), SL, S.src[1]).traces catch e; println(e); fill(NaN, 1, 2) end
        n = size(tr, 2); rec("late/early max amplitude", s, maximum(abs, tr[:, n÷2:n]) / maximum(abs, tr[:, 1:n÷2]), "3000 steps, C = 0.4, anomaly +20 %")
        # adjoint gradient (labAdjoint, labGradient) vs finite differences, source through Γ
        D = Disc(d, S, 1.0); μ = gridOf(D, (x, z) -> smoothAnomaly(x, z; x0=20, z0=20)); rc = [node(D, r) for r in S.rec]
        dat = forward(D, sim(D, ones(size(μ))), S, S.src[1]).traces
        misfit(m) = 0.5sum(abs2, forward(D, sim(D, m), S, S.src[1]).traces - dat)
        T = sim(D, μ); F = forward(D, T, S, S.src[1]; store=true); r = F.traces - dat
        Λ = labAdjoint(T, k -> (g = zeros(D.n); g[rc] .= r[:, k]; g))
        G = labGradient(T, scaled(D, μ), F.U, Λ, ["μ"])["μ"] ./ D.h^2
        dir = gridOf(D, (x, z) -> sin(0.3x + 0.1) * cos(0.23z)); ε = 1e-4
        fd = (misfit(μ + ε * dir) - misfit(μ - ε * dir)) / 2ε; ad = sum(G .* dir)
        rec("gradient: |adj/fd - 1|", s, abs(ad / fd - 1), @sprintf("adjoint %.10e  finite differences %.10e", ad, fd))
        # the linearised traces used for J̃ against finite differences
        Φ = reduce(hcat, [sparse(vec(dir))]); dA = derivativeMatrices(D, Φ); J = jacobian(D, T, S, dA)[:, 1]
        jf = vec(forward(D, sim(D, μ + ε * dir), S, S.src[1]).traces - forward(D, sim(D, μ - ε * dir), S, S.src[1]).traces) / 2ε
        rec("Jacobian vs fd (rel L2)", s, norm(J - jf) / norm(jf))
        # reciprocity: swap source and receiver; homogeneous, smooth anomaly, finer grid
        for (name, a, h) in (("homogeneous", 0.0, 1.0), ("anomaly h", 0.2, 1.0), ("anomaly h/2", 0.2, 0.5))
            D = Disc(d, S, h); T = sim(D, gridOf(D, (x, z) -> smoothAnomaly(x, z; a, x0=26, z0=24, r=6)))
            go(p, q) = labForward(T, gammaSource(D, S, p); rec=[node(D, q)]).traces
            u, v = go(S.src[1], S.rec[1]), go(S.rec[1], S.src[1]); rec("reciprocity " * name, s, norm(u - v) / norm(u))
        end
    end
    # accuracy against the exact full-space solution before any edge reflection (first receiver)
    SA = Setup(60, 60, 0.1, 15, 60, [(20.0, 30.0)], [(40.0, 30.0), (34.0, 44.0)])
    for s in schemes, h in (1.0, 0.5, 1 / 3)
        D = Disc(b_recipe(s), SA, h); tr = forward(D, sim(D, ones(D.g.nx, D.g.nz)), SA, SA.src[1]).traces
        # reflections arrive after t0 + 40 - 1.2/f0 = 43
        k = 1:floor(Int, 43 / D.dt); e = [exact2D(hypot((r .- SA.src[1])...), (n - 1) * D.dt, 0.1, 15.0) for r in SA.rec, n in k]
        rec("error vs exact", s, norm(tr[:, k] - e) / norm(e), @sprintf("h = 1/%d of the coarse cell, 10 pts/λ on the coarse grid", round(Int, 1 / h)))
    end
    close(io)
end
