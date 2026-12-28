# dev/japanTrench_dec2026/stages/tilt_tests.jl -- rotation test of the cut sea floor (helpers/fluidSolidCut.jl):
# water half-space over a rock half-space, the interface through the centre of a 2-D box at angle θ (cut, a
# constant 0.37 cell offset along the normal so that θ = 0 is cut too), sponges all around, a Gaussian force
# 15 km below the interface pointing along −n. The whole configuration is rotated by θ = 10°, 20°; receivers on
# the rotated lines 2 km below (u, as normal / tangential components) and 2 km above (p) the floor, bilinear
# interpolation. Reference = θ = 0. v1 (real ω): the rock-only box already differed by 14–27 % between θ = 0 and
# 20° (sponge edges of the unrotated box, poor at 0.1 Hz) -> v2: ω − 0.15i, the sponge echoes damped by e^{-σ t}.
# v3: + a water-only box (pressure source) for the anisotropy of the acoustic operator (5 points per wavelength at 0.3 Hz). The same rotation of a rock-only box (no interface) measures the grid
# anisotropy of the volume operator, which the interface should not increase (as for the time-domain cut free
# surface, src/cutCells/README.md).
TILT_DX = parse(Float64, get(ENV, "JTD_TILT_DX", "1000"))      # same box (±60 km, 22 km sponge) at any dx
TILT = (dx=TILT_DX, N=1 + 2round(Int, 60e3 / TILT_DX), sponge=round(Int, 22e3 / TILT_DX), R=1e-4, thetas=[0.0, 10.0, 20.0], freqs=[0.1, 0.2, 0.3], σc=0.15, off=0.37,
    zs=-15e3, σ=1.5e3, recS=collect(-25e3:5e3:25e3), recD=2e3,
    rock=(vp=5800.0, vs=3200.0, ρ=2600.0), water=(ρ=1030.0, vp=1500.0))

function tiltRun(T, θdeg, mode)
    θ = deg2rad(θdeg); nrm = SVector(-sin(θ), cos(θ)); tan_ = SVector(cos(θ), sin(θ))
    N = T.N; shape = (N, N); Np = N^2; D = 2; LI = LinearIndices(shape); dx = T.dx
    c0 = (N + 1) ÷ 2; X(I) = SVector((I[1] - c0) * dx, (I[2] - c0) * dx)
    ax = (collect(0.0:N-1), collect(0.0:N-1))
    φfun = mode == :water ? (r -> dot(nrm, SVector(r[1] - (c0 - 1), r[2] - (c0 - 1))) - T.off) : mode == :fluid ? (r -> 1e3) : (r -> -1e3)
    ls = flexOPT.levelSetFromFunction(φfun, ax)
    r = T.rock
    ρa = fill(r.ρ, shape); μa = fill(r.ρ * r.vs^2, shape); λa = fill(r.ρ * (r.vp^2 - 2r.vs^2), shape)
    γa = zeros(shape); γf = zeros(shape)
    Ls = T.sponge * dx
    for I in CartesianIndices(shape)
        d = maximum(abs.(X(I))) - (c0 - 1 - T.sponge) * dx
        d > 0 || continue
        γa[I] = 3 * r.vp * log(1 / T.R) / (2Ls) * (d / Ls)^2
        γf[I] = 3 * T.water.vp * log(1 / T.R) / (2Ls) * (d / Ls)^2
    end
    P = cutUPParts(cutRecipe2, cutScheme2, ls, dx; λ=λa, μ=μa, ρ=ρa, γ=γa, γf=γf, ρf=T.water.ρ, cf=T.water.vp,
        fluid=(mode != :rock))
    idx(I, f) = LI[I] + (f - 1) * Np
    ring = [I for I in CartesianIndices(shape) if I[1] in (1, N) || I[2] in (1, N)]
    special = [idx(I, f) for I in ring for f in 1:3]
    srcPos = T.zs * nrm                    # 15 km below the floor (zs < 0) along the normal
    F = zeros(D * Np)
    for I in CartesianIndices(shape)
        g = exp(-sum(abs2, X(I) - srcPos) / (2T.σ^2)) / (2π * T.σ^2)
        F[LI[I]] = -nrm[1] * g; F[LI[I]+Np] = -nrm[2] * g
    end
    function bilin(u, pos, f)
        q = pos ./ dx .+ c0; i = floor(Int, q[1]); k = floor(Int, q[2]); a = q[1] - i; b = q[2] - k
        (1 - a) * (1 - b) * u[idx(CartesianIndex(i, k), f)] + a * (1 - b) * u[idx(CartesianIndex(i + 1, k), f)] +
        (1 - a) * b * u[idx(CartesianIndex(i, k + 1), f)] + a * b * u[idx(CartesianIndex(i + 1, k + 1), f)]
    end
    out = Dict("un" => ComplexF64[], "ut" => ComplexF64[], "p" => ComplexF64[])
    S = UPSolver(); offN = T.off * dx
    for f in T.freqs
        ω = 2π * f - im * T.σc             # complex frequency: the box edges (not rotated) must not be seen
        A, cons = cutUPOperator(P, ω)
        kk = ones(3Np); kk[special] .= 0
        A = Diagonal(kk) * A + sparse(special, special, ones(ComplexF64, length(special)), 3Np, 3Np)
        b = vcat(zeros(ComplexF64, Np), P.Ru * F); b[special] .= 0; b[cons] .= 0
        mode == :fluid && (b = vcat(ComplexF64.(F[1:Np] .* 0 .+ [exp(-sum(abs2, X(I) - srcPos) / (2T.σ^2)) for I in CartesianIndices(shape)][:]), zeros(ComplexF64, 2Np)); b[special] .= 0)
        b[Np+1:end] .*= repeat(P.solidRows, 2)          # Gaussian tails on nodes without a solid equation
        u = upSolve!(S, A, b)
        for s in T.recS
            ps = s * tan_ + (offN - T.recD) * nrm; pf = s * tan_ + (offN + T.recD) * nrm
            ux, uz = bilin(u, ps, 2), bilin(u, ps, 3)
            push!(out["un"], nrm[1] * ux + nrm[2] * uz); push!(out["ut"], tan_[1] * ux + tan_[2] * uz)
            push!(out["p"], mode != :rock ? bilin(u, pf, 1) : 0.0im)
        end
    end
    out
end

tiltResult = myProduceOrLoad(Dict{String,Any}("stage" => "tilt_tests", "codeVersion" => CODE_VERSION["tilt_tests"], "tilt" => TILT),
        GEO_CACHE_DIR, "tilt_tests") do cfg
    out = Dict{String,Any}()
    for mode in (:water, :rock, :fluid), θ in TILT.thetas
        t = @elapsed out["$(mode)_$(θ)"] = tiltRun(TILT, θ, mode)
        @printf("    %-5s θ = %4.1f°: %.1f s\n", mode, θ, t)
    end
    for mode in (:water, :rock, :fluid), θ in TILT.thetas[2:end], q in (mode == :water ? ("un", "ut", "p") : mode == :rock ? ("un", "ut") : ("p",))
        ref = out["$(mode)_0.0"][q]; v = out["$(mode)_$(θ)"][q]
        e = maximum(abs.(v .- ref)) / maximum(abs.(ref))
        @printf("  rotation %-5s θ = %4.1f° %-2s: max |X_θ − X_0| / max |X_0| = %.2f %%\n", mode, θ, q, 100e)
        nf = length(TILT.freqs); nr = length(TILT.recS)
        perf = [maximum(abs.(v[(j-1)*nr+1:j*nr] .- ref[(j-1)*nr+1:j*nr])) / maximum(abs.(ref[(j-1)*nr+1:j*nr])) for j in 1:nf]
        @printf("      per frequency %s\n", join([@sprintf("%.2f Hz %.2f %%", TILT.freqs[j], 100perf[j]) for j in 1:nf], ", "))
        out["err_$(mode)_$(θ)_$(q)"] = e
    end
    out
end
