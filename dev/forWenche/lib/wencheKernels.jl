# dev/forWenche/lib/wencheKernels.jl  (Claude-authored, 22 Dec 2026)
#
# Voxel-integrated traveltime and amplitude kernels (dlnVp, dlnVs) for many source-receiver
# pairs, on top of dev/spherical1DelasticKernel/lib.  Nothing in src/ is touched.
#
#   u(t)   = (Δω/π) e^{ωI t} Re Σ_k w'_k F_k u_k e^{iω_k t}        reference record
#   δT     = ∫ J_T δu dt,   J_T = -W ∂t u / ∫ W (∂t u)² dt
#   δlnA   = ∫ J_A δu dt,   J_A =  W u    / ∫ W u² dt
#   A_ij   = Re Σ_k c_ik ∫_Vj K_k(r) dV,   c_ik = (Δω/π) w'_k F_k ∫ J_i e^{iω_k t + ωI t} dt
#
# F_k = filter × source time function × (iω_c)^n is evaluated at the complex frequency
# ω_c = ω - iωI, i.e. at s = iω_c, which is exact for the damped synthesis.
# The SGTs hold the response to a Dirac moment: a real earthquake (step in moment) needs 1/s.

using LinearAlgebra, Printf

# ---------------------------------------------------------------------------
# filter, source time function
# ---------------------------------------------------------------------------

"""
    butterPoles(f) -> (value(s), poles)

Butterworth filter of `f = (kind, fmin, fmax, poles, zerophase, dt)`; same definition as
scipy.signal.butter / obspy / SAC (a band-pass of N poles has 2N poles in total).  dt > 0:
bilinear transform of the digital filter, with pre-warped corners.  One pass.
"""
function butterFilter(f)
    f.kind === :none && return (one=(s -> one(ComplexF64)), poles=ComplexF64[])
    warp(x) = f.dt > 0 ? 2 / f.dt * tan(π * x * f.dt) : 2π * x
    N = f.poles
    p0 = [cis(π * (2k + N - 1) / (2N)) for k in 1:N]            # prototype, ωc = 1
    toS(s) = f.dt > 0 ? 2 / f.dt * tanh(s * f.dt / 2) : s
    H0(p) = 1 / prod(p - q for q in p0)
    if f.kind === :lowpass
        w = warp(f.fmax); return (one=s -> H0(toS(s) / w), poles=p0 .* w)
    elseif f.kind === :highpass
        w = warp(f.fmin); return (one=s -> (z = toS(s); abs(z) < 1e-300 ? 0.0im : H0(w / z)), poles=w ./ p0)
    elseif f.kind === :bandpass
        w1, w2 = warp(f.fmin), warp(f.fmax); B = w2 - w1; w0² = w1 * w2
        pol = vcat([[(B * q + sg * sqrt(complex((B * q)^2 - 4w0²))) / 2 for sg in (1, -1)] for q in p0]...)
        return (one=s -> (z = toS(s); abs(z) < 1e-300 ? 0.0im : H0((z^2 + w0²) / (z * B))), poles=pol)
    end
    error("filter.kind must be :bandpass, :lowpass, :highpass or :none")
end

"Filter response at s (both passes if zerophase)."
function filterResponse(f, s; bf=butterFilter(f))
    return f.zerophase && f.kind !== :none ? bf.one(s) * bf.one(-s) : bf.one(s)
end

"Laplace transform of the unit-area source time function (moment rate), centred on t = 0."
function stfResponse(stf, s)
    τ = stf.halfDuration
    τ > 0 || return one(ComplexF64)
    sinhc(x) = abs(x) < 1e-6 ? 1 + x^2 / 6 : sinh(x) / x
    stf.kind === :triangle && return sinhc(s * τ / 2)^2         # isosceles triangle, base 2τ
    stf.kind === :boxcar && return sinhc(s * τ)                 # base 2τ
    stf.kind === :gaussian && return exp((s * τ / 1.628)^2 / 4) # SPECFEM convention
    error("stf.kind must be :triangle, :boxcar or :gaussian")
end

const RECORD_POWER = (displacement=-1, velocity=0, acceleration=1)

"F_k (see the head of the file) at the frequencies ω (rad/s)."
function recordFactors(cfg, ω, ωI)
    bf = butterFilter(cfg.filter)
    if cfg.filter.zerophase && !isempty(bf.poles)
        minimum(abs.(real.(bf.poles))) > 1.2ωI ||
            error("the damping ωI = $ωI is too strong for this zero-phase filter: increase tlen")
    end
    n = getfield(RECORD_POWER, cfg.record)
    return [(s = im * w + ωI; filterResponse(cfg.filter, s; bf=bf) * stfResponse(cfg.stf, s) * s^n) for w in ω]
end

const WE_TAPER = 0.1             # cosine taper on the last 10 % of the band

"Highest SGT frequency: the filter is below `tol` where the taper starts."
function chooseFmax(cfg; tol=0.02)
    cfg.sgtFmax > 0 && return Float64(cfg.sgtFmax)
    cfg.filter.kind in (:bandpass, :lowpass) || error("no upper corner in the filter: set sgtFmax")
    f = cfg.filter.fmax
    while abs(filterResponse(cfg.filter, im * 2π * f)) > tol
        f *= 1.005
    end
    return f / (1 - WE_TAPER)
end

weFrequencies(cfg) = [2π * k / cfg.tlen for k in 0:floor(Int, chooseFmax(cfg) * cfg.tlen)]
weωI(cfg) = -log(cfg.omegaiTlen) / cfg.tlen

# ---------------------------------------------------------------------------
# measurement weights
# ---------------------------------------------------------------------------

"Time synthesis tables shared by all the data of a run."
function synthesisTables(cfg, ω)
    ωI = weωI(cfg); Δω = 2π / cfg.tlen
    w = _taperWeights(length(ω), WE_TAPER); w[1] /= 2
    dt = min(0.5, 2π / maximum(ω) / 16)
    t = collect(0:dt:cfg.tlen-dt)
    return (ω=ω, ωI=ωI, dt=dt, t=t, g=(Δω / π) .* w .* recordFactors(cfg, ω, ωI))
end

"Record u(t) (and ∂t u) from the spectrum u_k at the times `t`."
function synthesise(tab, uω, t=tab.t)
    u = zeros(length(t)); du = zeros(length(t))
    for (i, tt) in enumerate(t)
        a = 0.0im; b = 0.0im
        for k in eachindex(uω)
            x = tab.g[k] * uω[k] * cis(tab.ω[k] * tt); a += x; b += (im * tab.ω[k] + tab.ωI) * x
        end
        e = exp(tab.ωI * tt); u[i] = real(a) * e; du[i] = real(b) * e
    end
    return u, du
end

windowValue(t, t1, t2, ramp) = t < t1 - ramp || t > t2 + ramp ? 0.0 :
    t < t1 ? 0.5 * (1 - cos(π * (t - t1 + ramp) / ramp)) :
    t > t2 ? 0.5 * (1 + cos(π * (t - t2) / ramp)) : 1.0

"(cT, cA, t, u, W): frequency weights of δT and δlnA for the window (t1, t2)."
function measurementWeights(tab, uω, t1, t2, ramp)
    t1 - ramp >= 0 && t2 + ramp <= tab.t[end] || error("window ($t1, $t2) s is outside 0 - tlen")
    t = tab.t[searchsortedfirst(tab.t, t1 - ramp):searchsortedlast(tab.t, t2 + ramp)]
    u, du = synthesise(tab, uω, t)
    W = windowValue.(t, t1, t2, ramp)
    JT = -du .* W ./ (sum(du .^ 2 .* W) * tab.dt)
    JA = u .* W ./ (sum(u .^ 2 .* W) * tab.dt)
    e = exp.(tab.ωI .* t)
    proj(J) = [tab.g[k] * sum(J[i] * e[i] * cis(tab.ω[k] * t[i]) for i in eachindex(t)) * tab.dt for k in eachindex(tab.ω)]
    return (cT=proj(JT), cA=proj(JA), t=t, u=u, W=W)
end

# ---------------------------------------------------------------------------
# voxels and quadrature
# ---------------------------------------------------------------------------

"""
    buildVoxels(cfg, model) -> NamedTuple

Layers of nearly equal-area cells, bottom to top; `cfg.dlat` is one number or one per layer.
`voxels[iv] = (layer, grid, cell)`: layers with the same dlat share a grid of cells.  Radial Gauss points are
placed separately on each side of a model discontinuity crossing a layer; `radii` are the
radii at which the SGTs are computed (no radial interpolation).
"""
function buildVoxels(cfg, model)
    R = model.averagedPlanetRadiusInKilometer
    edges = Float64.(collect(cfg.layers)); issorted(edges) && allunique(edges) || error("layers must increase")
    edges[end] <= R + 1e-9 || error("layers exceed the surface radius $R")
    x, w = gaussLegendre(cfg.quadR)
    discs = [b for b in model.bottomRadius if b > 0]
    radii = Float64[]; wr = Float64[]; layerOf = Int[]
    for il in 1:length(edges)-1
        e = sort(unique(vcat(edges[il], edges[il+1], [d for d in discs if edges[il] + 1e-6 < d < edges[il+1] - 1e-6])))
        for (a, b) in zip(e[1:end-1], e[2:end]), q in eachindex(x)
            r = (a + b) / 2 + (b - a) / 2 * x[q]
            push!(radii, r); push!(wr, (b - a) / 2 * w[q] * r^2); push!(layerOf, il)
        end
    end
    nlay = length(edges) - 1
    dl = cfg.dlat isa Number ? fill(Float64(cfg.dlat), nlay) : Float64.(collect(cfg.dlat))
    length(dl) == nlay || error("dlat needs one value, or one per layer ($nlay)")
    steps = unique(dl); grids = [cellGrid(s) for s in steps]
    voxels = NTuple{3,Int}[]; bounds = NTuple{6,Float64}[]; vol = Float64[]     # r1, r2, lat1, lat2, lon1, lon2
    for il in 1:nlay
        ig = findfirst(==(dl[il]), steps)
        for (ic, c) in enumerate(grids[ig])
            push!(voxels, (il, ig, ic)); push!(bounds, (edges[il], edges[il+1], c...))
            push!(vol, (edges[il+1]^3 - edges[il]^3) / 3 * (sind(c[2]) - sind(c[1])) * deg2rad(c[4] - c[3]))
        end
    end
    return (nlay=nlay, n=length(voxels), radii=radii, wr=wr, layerOf=layerOf, dlat=dl, voxels=voxels,
            bounds=reduce(hcat, collect.(bounds)), volume=vol)
end

"Nearly equal-area cells (lat1, lat2, lon1, lon2) of latitude step ≈ dlat."
function cellGrid(dlat)
    nb = round(Int, 180 / dlat); latEdges = collect(range(-90.0, 90.0; length=nb + 1))
    cells = NTuple{4,Float64}[]                                   # lat1, lat2, lon1, lon2
    for i in 1:nb
        a, b = latEdges[i], latEdges[i+1]
        nl = max(3, round(Int, 360 * rad2deg(sind(b) - sind(a)) / (180 / nb)^2))
        append!(cells, [(a, b, 360 * (j - 1) / nl, 360 * j / nl) for j in 1:nl])
    end
    return cells
end

# ---------------------------------------------------------------------------
# materials at the quadrature radii: contraction coefficients of the kernels
# ---------------------------------------------------------------------------
# Forward moduli (classic DSM split, sources1D.jl): A = cκ(A₀ - 4N₀/3) + cμ 4N₀/3 (C alike),
# F = cκ(F₀ + 2N₀/3) - cμ 2N₀/3, L = cμ L₀, N = cμ N₀.   Hence, ρ fixed:
#   δlnVp (Vs fixed): δA = 2cκA₀, δC = 2cκC₀, δF = 2cκηA₀
#   δlnVs (Vp fixed): δA = δC = (8/3)(cμ - cκ)N₀, δF = -4cκηL₀ - (4/3)(cμ - cκ)N₀, δL = 2cμL₀, δN = 2cμN₀

function moduliDerivatives(cfg, model, r, ω)
    R = model.averagedPlanetRadiusInKilometer
    iz = _zoneOfRadius(model, r); ξ = r / R; m = elasticMaterials(model, iz, ξ)
    η = abs(m.A - 2m.L) > 0 ? m.F / (m.A - 2m.L) : 1.0
    fac(Q) = (cfg.attenuation && Q > 0) ? (x = ω > 0 ? log(ω / 2π) / π : 0.0; (1 + x / Q + im / (2Q))^2) : one(ComplexF64)
    cκ = fac(_poly(model.C_Qκ[iz, :], ξ)); cμ = fac(_poly(model.C_Qμ[iz, :], ξ))
    d = (cμ - cκ) * m.N
    return (Vp=(A=2cκ * m.A, C=2cκ * m.C, F=2cκ * η * m.A, L=0.0im, N=0.0im),
            Vs=(A=8d / 3, C=8d / 3, F=-4cκ * η * m.L - 4d / 3, L=2cμ * m.L, N=2cμ * m.N))
end

# ---------------------------------------------------------------------------
# SGT store: one file per frequency (an interrupted job resumes)
# ---------------------------------------------------------------------------

sgtDir(cfg, family, rs) = joinpath(cfg.outDir, "sgt", family === :force ? "receiver" : @sprintf("source_r%.3f", rs))
sgtFile(dir, k) = joinpath(dir, @sprintf("freq_%04d.jld2", k))
sgtKey(cfg, vox) = string((model=cfg.model, attenuation=cfg.attenuation, scheme=cfg.scheme, h=cfg.h, tlen=cfg.tlen,
    omegaiTlen=cfg.omegaiTlen, fmax=chooseFmax(cfg), θstep=cfg.θstep, radii=hash(round.(vox.radii; digits=6))))

"Disk of every frequency not on disk yet; threads over frequencies."
function computeSGTs(cfg, vox, model, sys, family::Symbol, rs)
    dir = sgtDir(cfg, family, rs); mkpath(dir)
    ω = weFrequencies(cfg); key = sgtKey(cfg, vox); R = sys.psv.R
    keyFile = joinpath(dir, "key.txt")
    if isfile(keyFile)
        read(keyFile, String) == key || error("$dir holds SGTs of another configuration: use another outDir")
    else
        write(keyFile, key)
    end
    todo = [k for k in eachindex(ω) if !isfile(sgtFile(dir, k))]
    println(family, " rs = ", rs, " km: ", length(todo), " of ", length(ω), " frequencies to compute")
    LinearAlgebra.BLAS.set_num_threads(1)
    lk = ReentrantLock(); done = 0; t0 = time()
    Threads.@threads :greedy for k in reverse(todo)               # slowest (highest) first
        d = computeSGTDisk(sys.psv, sys.sh, model; family=family, rs_km=rs, radii=vcat(vox.radii, R),
            θdeg=0:cfg.θstep:180, tlen=cfg.tlen, fmax=chooseFmax(cfg), omegaiTlen=cfg.omegaiTlen, ωlist=[ω[k]],
            p=sourceOrderOf(cfg.scheme), anelastic=sys.an, verbose=false)
        nr = length(vox.radii)
        strain = ComplexF32.(d.strain[1, :, 1:nr, :]); surf = d.disp[1, :, nr+1, :]
        lock(lk) do
            tmp = sgtFile(dir, k) * ".tmp"
            jldopen(tmp, "w") do io
                io["strain"] = strain; io["surfaceDisp"] = surf
            end
            mv(tmp, sgtFile(dir, k); force=true)
            done += 1
            @printf("  f = %.4f Hz (%d/%d), %.0f s\n", ω[k] / 2π, done, length(todo), time() - t0); flush(stdout)
        end
    end
end

"All frequencies of one disk in memory: strain[iω, pair, ir, iθ]."
function loadSGTs(cfg, vox, family, rs)
    dir = sgtDir(cfg, family, rs); ω = weFrequencies(cfg)
    isfile(joinpath(dir, "key.txt")) || error("no SGTs in $dir: run step w1 first")
    read(joinpath(dir, "key.txt"), String) == sgtKey(cfg, vox) || error("$dir: SGTs of another configuration")
    miss = count(k -> !isfile(sgtFile(dir, k)), eachindex(ω))
    miss == 0 || error("$dir: $miss frequencies missing, run step w1 again")
    a = load(sgtFile(dir, 1)); nω = length(ω)
    strain = zeros(ComplexF32, nω, size(a["strain"])...); surf = zeros(ComplexF64, nω, 1, size(a["surfaceDisp"], 1), size(a["surfaceDisp"], 2))
    for k in 1:nω
        a = load(sgtFile(dir, k)); strain[k, :, :, :] .= a["strain"]; surf[k, 1, :, :] .= a["surfaceDisp"]
    end
    return (family=family, rs=rs, θstep=Float64(cfg.θstep), pairs=sgtPairs(family), strain=strain, surf=surf, ω=ω)
end

# ---------------------------------------------------------------------------
# fast evaluation of the strain of one source at one point, all frequencies
# ---------------------------------------------------------------------------

"Six-point Lagrange weights on the uniform θ grid (n points from 0)."
function lagrange6(θdeg, step, n)
    x = θdeg / step; lo = clamp(floor(Int, x) - 2, 0, n - 6)
    w = ntuple(6) do a
        v = 1.0
        for b in 1:6
            b == a || (v *= (x - (lo + b - 1)) / (a - b))
        end
        v
    end
    return lo, w
end

"Source / receiver ready for evaluation: rotation to the pole and pole-frame components."
struct PoleSource
    Rs::Matrix{Float64}
    a::Vector{Float64}
    moment::Bool
end
function PoleSource(family::Symbol, a, P::PointGeo)
    Rs, ap = sourceToPole(family, a, P)
    return PoleSource(Rs, collect(Float64, ap), family === :moment)
end

"""
    strainAt!(e, d, src, ir, θ, φ)

e[iω, c] = strain (rr, θθ, φφ, rθ, rφ, θφ) in the local geographic basis at (radii[ir], θ, φ).
"""
function strainAt!(e::Matrix{ComplexF32}, d, src::PoleSource, ir, θ, φ)
    sθ, cθ = sincos(θ); sφ, cφ = sincos(φ); Rs = src.Rs
    x, y, z = sθ * cφ, sθ * sφ, cθ
    qx = Rs[1, 1] * x + Rs[1, 2] * y + Rs[1, 3] * z
    qy = Rs[2, 1] * x + Rs[2, 2] * y + Rs[2, 3] * z
    qz = Rs[3, 1] * x + Rs[3, 2] * y + Rs[3, 3] * z
    θp = atan(hypot(qx, qy), qz); φp = atan(qy, qx); s, c = sincos(φp)
    b = rotatedComponents(src, c, s)
    lo, w = lagrange6(rad2deg(θp), d.θstep, size(d.strain, 4))
    fill!(e, 0)
    nω = size(e, 1); D = d.strain
    @inbounds for (ip, (is, ic)) in enumerate(d.pairs.strain)
        abs(b[is]) < 1e-14 && continue
        for j in 1:6
            f = Float32(b[is] * w[j]); it = lo + j
            @simd for k in 1:nω
                e[k, ic] += f * D[k, ip, ir, it]
            end
        end
    end
    # rotation about r̂ from the source frame to the geographic basis at the point:
    # θ̂_p = cosψ θ̂ + sinψ φ̂
    sp, cp = sincos(θp)
    tx, ty, tz = cp * c, cp * s, -sp                              # θ̂_p in the pole frame
    gx = Rs[1, 1] * tx + Rs[2, 1] * ty + Rs[3, 1] * tz            # back to geographic (Rsᵀ)
    gy = Rs[1, 2] * tx + Rs[2, 2] * ty + Rs[3, 2] * tz
    gz = Rs[1, 3] * tx + Rs[2, 3] * ty + Rs[3, 3] * tz
    C = Float32(gx * cθ * cφ + gy * cθ * sφ - gz * sθ); S = Float32(-gx * sφ + gy * cφ)
    CC = C * C; SS = S * S; CS = C * S
    @inbounds @simd for k in 1:nω
        tt, pp, rt, rp, tp = e[k, 2], e[k, 3], e[k, 4], e[k, 5], e[k, 6]
        e[k, 2] = CC * tt + SS * pp - 2CS * tp
        e[k, 3] = SS * tt + CC * pp + 2CS * tp
        e[k, 6] = CS * (tt - pp) + (CC - SS) * tp
        e[k, 4] = C * rt - S * rp
        e[k, 5] = S * rt + C * rp
    end
    return e
end

"Source components rotated by -φ about the pole (`rotateSourceAboutPole`, no allocation)."
@inline function rotatedComponents(src::PoleSource, c, s)
    a = src.a
    src.moment || return (a[1], c * a[2] + s * a[3], -s * a[2] + c * a[3], 0.0, 0.0, 0.0)
    rr, rt, rp, tt, tp, pp = a[1], a[2], a[3], a[4], a[5], a[6]
    return (rr, c * rt + s * rp, -s * rt + c * rp, c^2 * tt + s^2 * pp + 2c * s * tp,
            c * s * (pp - tt) + (c^2 - s^2) * tp, s^2 * tt + c^2 * pp - 2c * s * tp)
end

"Spectrum of the reference record at the receiver (Dirac moment), component n."
function surfaceSpectrum(d, S::PointGeo, M, Rcv::PointGeo, n)
    Rs, ap = sourceToPole(:moment, M, S); θp, φp, T = frameOf(Rs, Rcv)
    b = rotateSourceAboutPole(:moment, ap, φp); lo, w = lagrange6(θp, d.θstep, size(d.surf, 4))
    v = T' * collect(n); u = zeros(ComplexF64, length(d.ω))
    for (ip, (is, ic)) in enumerate(d.pairs.disp), j in 1:6
        u .+= (b[is] * w[j] * v[ic]) .* view(d.surf, :, 1, ip, lo + j)
    end
    return u
end

# ---------------------------------------------------------------------------
# rows of A for one event
# ---------------------------------------------------------------------------

"""
    eventRows(cfg, vox, model, dS, dR, S, M, data) -> (AT, AA, refs)

`data`: vector of (Rcv, comp, t1, t2).  AT, AA: N × ndata (Float32), N = 2·nvoxel, first all
the dlnVp unknowns then all the dlnVs ones.  AT in s, AA dimensionless, both per unit
relative velocity perturbation of the whole voxel.
"""
function eventRows(cfg, vox, model, dS, dR, S::PointGeo, M, data; verbose=true)
    ω = dS.ω; nω = length(ω); nd = length(data); nv = vox.n
    tab = synthesisTables(cfg, ω)
    refs = map(data) do d
        n = receiverDirection(d.comp, S, d.Rcv)
        measurementWeights(tab, surfaceSpectrum(dS, S, M, d.Rcv, n), d.t1, d.t2, cfg.ramp)
    end
    # data sharing a receiver and a component share the receiver-side strain
    groups = Dict{Any,Vector{Int}}()
    for (i, d) in enumerate(data)
        push!(get!(groups, (d.Rcv, d.comp), Int[]), i)
    end
    gl = [(PoleSource(:force, receiverDirection(k[2], S, k[1]), k[1]), v, k[1]) for (k, v) in groups]
    cT = [ComplexF32.(r.cT) for r in refs]; cA = [ComplexF32.(r.cA) for r in refs]
    src = PoleSource(:moment, M, S)
    # the strain is singular at the source and at the receivers: voxels near them get
    # more points, so that their spacing is below half the distance (≥ 15 km)
    nMax = maximum(quadraturePoints(view(vox.bounds, :, iv), 1e5, cfg.quadKm) for iv in 1:nv) * 2^WE_MAXLEVEL
    gauss = [gaussLegendre(n) for n in 1:nMax]
    der = [moduliDerivatives(cfg, model, r, w) for w in ω, r in vox.radii]
    qOf = [findall(==(il), vox.layerOf) for il in 1:vox.nlay]
    AT = zeros(Float32, 2nv, nd); AA = cfg.amplitude ? zeros(Float32, 2nv, nd) : zeros(Float32, 0, 0)
    LinearAlgebra.BLAS.set_num_threads(1)
    pool = Channel{Any}(Threads.nthreads())
    for _ in 1:Threads.nthreads()
        put!(pool, (eS=zeros(ComplexF32, nω, 6), eR=zeros(ComplexF32, nω, 6), P=zeros(ComplexF32, nω, 6),
                    Q=zeros(ComplexF32, nω, 6), kP=zeros(ComplexF32, nω), kS=zeros(ComplexF32, nω), acc=zeros(4, nd)))
    end
    t0 = time()
    Threads.@threads :dynamic for iv in 1:nv
        b = take!(pool); fill!(b.acc, 0)
        il = vox.voxels[iv][1]; box = view(vox.bounds, :, iv)
        dS_ = voxelDistance(box, S)
        npt = [quadraturePoints(box, min(dS_, voxelDistance(box, g[3])), cfg.quadKm) for g in gl]
        z1, z2 = sind(box[3]), sind(box[4]); φ1, φ2 = deg2rad(box[5]), deg2rad(box[6])
        for n in unique(npt), ir in qOf[il]
            x, w = gauss[n]
            for a in eachindex(x), c in eachindex(x)
                θ = acos((z1 + z2) / 2 + (z2 - z1) / 2 * x[a]); φ = (φ1 + φ2) / 2 + (φ2 - φ1) / 2 * x[c]
                dV = vox.wr[ir] * (z2 - z1) / 2 * w[a] * (φ2 - φ1) / 2 * w[c]
                strainAt!(b.eS, dS, src, ir, θ, φ)
                sourceContraction!(b.P, b.Q, b.eS, view(der, :, ir))
                for (g, (rec, ids, _)) in enumerate(gl)
                    npt[g] == n || continue
                    strainAt!(b.eR, dR, rec, ir, θ, φ)
                    contract!(b.kP, b.kS, b.eR, b.P, b.Q)
                    for i in ids
                        b.acc[1, i] += dV * redot(cT[i], b.kP); b.acc[2, i] += dV * redot(cT[i], b.kS)
                        if cfg.amplitude
                            b.acc[3, i] += dV * redot(cA[i], b.kP); b.acc[4, i] += dV * redot(cA[i], b.kS)
                        end
                    end
                end
            end
        end
        for i in 1:nd
            AT[iv, i] = b.acc[1, i]; AT[nv+iv, i] = b.acc[2, i]
            if cfg.amplitude
                AA[iv, i] = b.acc[3, i]; AA[nv+iv, i] = b.acc[4, i]
            end
        end
        put!(pool, b)
    end
    verbose && @printf("  %d data, %d voxels, %d frequencies: %.1f s on %d threads\n", nd, nv, nω, time() - t0, Threads.nthreads())
    return (AT=AT, AA=AA, refs=refs)
end

const WE_MAXLEVEL = 4

"Distance (km, lower bound) between a voxel and the point P."
function voxelDistance(box, P::PointGeo)
    r = (box[1] + box[2]) / 2; la = (box[3] + box[4]) / 2; lo = (box[5] + box[6]) / 2
    d² = r^2 + P.r^2 - 2r * P.r * clamp(dot(sphUnit(deg2rad(90 - la), deg2rad(lo)), sphUnit(P.θ, P.φ)), -1, 1)
    return max(sqrt(max(d², 0.0)) - 0.75r * deg2rad(box[4] - box[3]), 0.0)
end

"Gauss points per side of a voxel at distance `dist` from the source or receiver: n, 2n, 4n ... 2^WE_MAXLEVEL n."
function quadraturePoints(box, dist, quadKm)
    dh = box[2] * deg2rad(box[4] - box[3]); n = max(2, ceil(Int, dh / quadKm))
    return n * 2^clamp(ceil(Int, log2(dh / n / max(dist / 2, 15.0))), 0, WE_MAXLEVEL)
end

"P, Q[iω, c] such that K_dlnVp = Σ_c εR_c P_c and K_dlnVs = Σ_c εR_c Q_c (kernelDensities contracted)."
function sourceContraction!(P, Q, e, der)
    @inbounds for k in axes(e, 1)
        rr, tt, pp, rt, rp, tp = e[k, 1], e[k, 2], e[k, 3], e[k, 4], e[k, 5], e[k, 6]; h = tt + pp
        for (X, m) in ((P, der[k].Vp), (Q, der[k].Vs))
            X[k, 1] = -(m.C * rr + m.F * h)
            g = -(m.A * h + m.F * rr)
            X[k, 2] = g + 2m.N * pp
            X[k, 3] = g + 2m.N * tt
            X[k, 4] = -4m.L * rt; X[k, 5] = -4m.L * rp; X[k, 6] = -4m.N * tp
        end
    end
end

function contract!(kP, kS, e, P, Q)
    fill!(kP, 0); fill!(kS, 0)
    @inbounds for c in 1:6
        @simd for k in eachindex(kP)
            kS[k] += e[k, c] * Q[k, c]
        end
        c <= 3 && @simd for k in eachindex(kP)                    # dlnVp: normal strains only
            kP[k] += e[k, c] * P[k, c]
        end
    end
end

"Re Σ_k c_k v_k."
function redot(c, v)
    s = 0.0f0
    @inbounds @simd for k in eachindex(c)
        s += real(c[k]) * real(v[k]) - imag(c[k]) * imag(v[k])
    end
    return Float64(s)
end
