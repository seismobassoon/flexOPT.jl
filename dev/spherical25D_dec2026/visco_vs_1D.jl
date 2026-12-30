# dev/spherical25D_dec2026/visco_vs_1D.jl -- viscoelastic 2.5-D (m = 0, OPT5, PREM TI) in the time domain, with memory
# variables, against the 1-D DSM with Q (ref1D_fzQ.jl).
#
# Attenuation as in classic DSM: complex moduli M(ω) = M (1 + a(ω)/Q), a = (2/π) ln(ω/2π) + i (1 Hz reference),
# κ-parts with Qκ and μ-parts with Qμ (tipsv split). The operators are affine in the moduli, so
#     K(ω) = K + g(ω) KQ,    KQ = operator of the 1/Q-weighted moduli (one extra build).
# Time domain: L standard linear solids, g_SLS(ω) = c1 + Σ_l y_l iωτ_l/(1 + iωτ_l) fitted (least squares, real and
# imaginary parts) to a(ω) on the band; then with memory vectors q_l (one per mechanism, KQ x shared):
#     M ẍ + (K + (c1 + Σ y_l) KQ) x − Σ_l y_l q_l = b g(t),     τ_l q̇_l + q_l = KQ x      (Crank–Nicolson for q_l)
# which is K + g_SLS(ω) KQ in the frequency domain exactly.
#   SPH25_VMODE = time (march) | freqSLS (2.5-D spectra with g_SLS at the complex ω: what the march must reproduce)
#                | freqDSM (g = a(ω) at the real ω, as the 1-D code)
#   SPH25_DX (25), SPH25_GAUSS (1), SPH25_BAND (5), SPH25_NSLS (5), SPH25_TAU (15), SPH25_T0 (60), SPH25_TMAX (2500)
flexopt_root = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(flexopt_root, "dev", "cutCells", "env.jl"))
!@isdefined(planet1D) && include(joinpath(flexopt_root, "src", "planet1D.jl")); planet1D.configure_input!()
include(joinpath(@__DIR__, "lib", "spherical25DEquations.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DSystem.jl"))
include(joinpath(@__DIR__, "lib", "spherical25DLayered.jl"))
# 22 Dec 2026 (N. Fuji: the mantle discontinuities and the Moho, not only the CMB / ICB): SPH25_CUTDEPTHS = depths in km
# of solid–solid jumps cut on their exact circles and welded by Nitsche-OPT from the boundary moments (build25DLayered,
# weld = :bm, γ SPH25_GAMMA), e.g. "24.4,220,400,670"; empty = build25D (jumps sampled at the nodes). CMB / ICB of
# the layered builder: hat coupling (same results as bm within 0.005, README).
cutDepths = filter(!isnan, [parse(Float64, x) for x in split(get(ENV, "SPH25_CUTDEPTHS", ""), ",") if !isempty(strip(x))])
recvSys(sys) = haskey(sys, :NR) ? topView25D(sys) : sys
using JLD2, Printf, CairoMakie, LinearAlgebra, SparseArrays, Random
dir = joinpath(flexopt_root, "data", "dev", "spherical25D_dec2026"); mkpath(dir)
fmaxRef = parse(Float64, get(ENV, "SPH25_REF_FMAX", "0.05")); fsuf = fmaxRef == 0.05 ? "" : "_f$(fmaxRef)"
# 20 Dec 2026: order and source by ENV. SPH25_SRC = fz (old: Gaussian f_z, m = 0) | mt (point moment tensor through Γ_M,
# order SPH25_M, Cartesian M = SPH25_MCART "Mxx,Myy,Mzz,Mxz,Myz,Mxy" in N m, depth SPH25_SRCDEPTH km); receivers and
# frequencies from SPH25_REFFILE (a ref1D_mt file, key SPH25_REFKEY); u_r, u_θ, u_φ (order amplitudes) are stored.
srcKind = get(ENV, "SPH25_SRC", "fz"); mOrd = parse(Int, get(ENV, "SPH25_M", "0"))
if srcKind == "mt"
    # 23 Dec 2026: the time march needs only the receivers; if the reference is not computed yet (figure B), take
    # θ = SPH25_DTH:SPH25_DTH:180 (default 5) and compare later in compare3_mt.jl
    refQ = isfile(joinpath(dir, ENV["SPH25_REFFILE"])) ? JLD2.load(joinpath(dir, ENV["SPH25_REFFILE"]))[get(ENV, "SPH25_REFKEY", "thrust30")] :
        (θdeg = collect(parse(Float64, get(ENV, "SPH25_DTH", "5")):parse(Float64, get(ENV, "SPH25_DTH", "5")):180),); refE = refQ
    Mcart = Tuple(parse.(Float64, split(get(ENV, "SPH25_MCART", "-0.8660254e18,0,0.8660254e18,-0.5e18,0,0"), ",")))
    srcDepth = parse(Float64, get(ENV, "SPH25_SRCDEPTH", "590")) * 1e3
else
    R1 = JLD2.load(joinpath(dir, "ref1D_fz_Q$(fsuf).jld2")); refE, refQ = R1["elastic"], R1["anelastic"]
end
mode = get(ENV, "SPH25_VMODE", "time")
dx = 1e3 * parse(Float64, get(ENV, "SPH25_DX", "25")); σg = parse(Float64, get(ENV, "SPH25_GAUSS", "1"))
band = parse(Float64, get(ENV, "SPH25_BAND", "5")); nsls = parse(Int, get(ENV, "SPH25_NSLS", "5"))
τs = parse(Float64, get(ENV, "SPH25_TAU", "15")); t0 = parse(Float64, get(ENV, "SPH25_T0", "60"))
Tmax = parse(Float64, get(ENV, "SPH25_TMAX", "2500"))
R = planet1D.my1DDSMmodel.averagedPlanetRadiusInKilometer * 1e3
gsrc(t) = exp(-((t - t0) / τs)^2)
G(ω) = τs * sqrt(π) * exp(-(ω * τs / 2)^2 - im * ω * t0)

# ---- SLS fit of a(ω) on [fmin, fmax]
aDSM(ω) = 2 * log(ω / (2π)) / π + im
fmin, fmax = 1 / 1000, parse(Float64, get(ENV, "SPH25_SLS_FMAX", "0.06"))   # 0.15 (+1–2 mechanisms) for 12.5 s
τl = [1 / (2π * f) for f in exp.(range(log(fmax), log(fmin), length = nsls))]
ωf = 2π .* exp.(range(log(fmin), log(fmax), length = 200))
Bc = hcat(ones(ComplexF64, length(ωf)), [im * ω * τ / (1 + im * ω * τ) for ω in ωf, τ in τl])
sol = vcat(real(Bc), imag(Bc)) \ vcat(real(aDSM.(ωf)), imag(aDSM.(ωf)))
c1, yl = sol[1], sol[2:end]
gSLS(ω) = c1 + sum(yl[l] * im * ω * τl[l] / (1 + im * ω * τl[l]) for l in 1:nsls)
fitErr = maximum(abs(gSLS(ω) - aDSM(ω)) for ω in ωf)
@printf("SLS fit, %d mechanisms, τ = %s s: c1 = %.3f, y = %s; max |g_SLS − a| on %.4f–%.3f Hz = %.3f (|a| ~ %.1f)\n",
    nsls, join([@sprintf("%.1f", τ) for τ in τl], ", "), c1, join([@sprintf("%.3f", y) for y in yl], ", "), fmin, fmax, fitErr,
    maximum(abs.(aDSM.(ωf))))

massSolver = get(ENV, "SPH25_MASS", "lu")        # lu | jacobi (k Jacobi sweeps on M, warm start; for dx 6.25)
slsSuf = (fmax == 0.06 ? "" : "_sf$(fmax)") * fsuf
# SPH25_SRCTAG (30 Dec 2026): Base.hash changed with Julia 1.13 (989711 under 1.12 is 923304 under 1.13); pin the tag to keep the file names
srcTag = srcKind == "mt" ? "mt$(get(ENV, "SPH25_SRCTAG", string(hash((Mcart, srcDepth, ENV["SPH25_REFFILE"])) % 10^6)))_m$(mOrd)" : "m0"
# point source: regular = exact M:∇w at s = 0 read on the regular field (21 Dec 2026, default) | dirac = the old one
ptSrc = get(ENV, "SPH25_PTSRC", "regular")
# CMB / ICB: bm = Nitsche-OPT by boundary moments (the standard, N. Fuji 21 Dec 2026; default for mt runs) | hat = the old one
coreBC = Symbol(get(ENV, "SPH25_CORE", srcKind == "mt" ? "bm" : "hat"))
# SPH25_AXIS = signed | fold | mirror (prototype rows next to the axis, lib/axisRows.jl, lib/axisMirror.jl);
# SPH25_PTSRC may then be near (fold) or mirror (mirror)
axisBC = Symbol(get(ENV, "SPH25_AXIS", "signed")); axTrial = Symbol(get(ENV, "SPH25_AXTRIAL", "row"))
ptFun = Dict("regular" => momentRHS25DRegular, "near" => momentRHS25DNear, "mirror" => momentRHS25DMirror, "dirac" => momentRHS25DPoint)[ptSrc]
tag = "visco_$(mode)_$(srcTag)_dx$(dx / 1e3)_$(srcKind == "mt" ? Dict("regular" => "Greg", "near" => "Gnear", "mirror" => "Gmir", "dirac" => "Gpt")[ptSrc] * (coreBC === :bm ? "bm" : "") * (axisBC === :fold ? "fold" * (axTrial === :cell ? "c" : "") : axisBC === :mirror ? "mirror" : "") : "G$(σg)")_B$(band)_L$(nsls)$(slsSuf)" * (mode == "time" ? "_tau$(τs)_T$(Tmax)" :
      (haskey(ENV, "SPH25_KMAX") ? "_k" * ENV["SPH25_KMAX"] : ""))
# 30 Dec 2026 (N. Fuji, card "dx 12,5 km, isotrope"): PREM against Paul's sb11 in 2.5-D. SPH25_ISO=1 builds the TI path
# with the Voigt-isotropic PREM (build25D tiIso, Q kept); SPH25_ANOMALY = a StagYY section name (e.g. G1m20_sb11_03140)
# turns its right half about the source axis (data/dev/new_Paul_models/paul25D_anomaly_<name>.jld2, as paul25D.jl);
# SPH25_ANOMALY=zero = the zero anomaly (check: same system as SPH25_ISO=1 alone).
isoTI = get(ENV, "SPH25_ISO", "0") == "1"; anomName = get(ENV, "SPH25_ANOMALY", "")
!isempty(anomName) && !isoTI && error("SPH25_ANOMALY needs SPH25_ISO=1")
using Interpolations
function anomalyOf(name)
    isempty(name) && return nothing
    name == "zero" && return (r, θ) -> (0.0, 0.0, 0.0)
    d = JLD2.load(joinpath(flexopt_root, "data", "dev", "new_Paul_models", "paul25D_anomaly_$(name).jld2"))
    it(A) = extrapolate(interpolate((d["r"], d["θ"]), A, Gridded(Linear())), 0.0)
    a, b, c = it(d["δvp"]), it(d["δvs"]), it(d["δρ"]); rmin, rmax = first(d["r"]), last(d["r"])
    return (r, θ) -> (rmin <= r <= rmax ? (a(r, θ), b(r, θ), c(r, θ)) : (0.0, 0.0, 0.0))
end
isoTI && (tag *= "_iso" * (isempty(anomName) ? "" : "_" * anomName))
isempty(cutDepths) || (tag *= "_cut" * join(string.(cutDepths), "-") * "_g" * get(ENV, "SPH25_GAMMA", "20"))
file = joinpath(dir, tag * ".jld2")
# Jacobi solve of the (ghost-reduced, non-symmetric) mass system: x ← x + D⁻¹(b − M x), warm start from the last
# solution; the residual is checked every call (warning above 1e-6). Spectral radius ρ(I − D⁻¹M) ≈ 0.6 in ghostSrcCheck.
# 30 Dec 2026 (m = 1 at dx 12.5: libmalloc xzm crash right after the mass LU): SPH25_MASS_TOL > 0 sweeps until the
# relative residual is ≤ tol (at most SPH25_MASS_MAXSW sweeps); the largest residual and the sweep count are kept.
mutable struct JacobiMass; M::SparseMatrixCSC{Float64,Int}; dinv::Vector{Float64}; x::Vector{Float64}; sweeps::Int
    tol::Float64; maxsw::Int; rmax::Float64; nsolve::Int; nsweep::Int; end
JacobiMass(M; sweeps = 8, tol = 0.0, maxsw = 500) = JacobiMass(M, 1 ./ Vector(diag(M)), zeros(size(M, 1)), sweeps, tol, maxsw, 0.0, 0, 0)
function Base.:\(J::JacobiMass, b::AbstractVector)
    x = J.x; nb = max(norm(b), 1e-300); r = Inf; k = 0
    if J.tol > 0
        res = b .- J.M * x; r = norm(res) / nb
        while r > J.tol && k < J.maxsw; x .+= J.dinv .* res; res .= b .- J.M * x; r = norm(res) / nb; k += 1; end
    else
        for _ in 1:J.sweeps; x .+= J.dinv .* (b .- J.M * x); end; k = J.sweeps
        r = norm(b .- J.M * x) / nb
    end
    isfinite(r) || error("Jacobi mass diverged (residual $(r) after $(k) sweeps, solve $(J.nsolve + 1))")
    J.rmax = max(J.rmax, r); J.nsolve += 1; J.nsweep += k
    r > max(J.tol, 1e-6) && @warn "Jacobi mass residual $(r)" maxlog = 5
    return copy(x)
end
LinearAlgebra.ldiv!(y::AbstractVector, J::JacobiMass, b::AbstractVector) = (y .= J \ b)
function buildSys()
    if !isempty(cutDepths)
        srcKind == "mt" && ptSrc == "regular" || error("SPH25_CUTDEPTHS: moment tensor with the regular source only")
        sys = build25DLayered(mOrd; dx = dx, pts = 5, cuts = R .- 1e3 .* sort(cutDepths; rev = true), ti = true,
                              fit = flexOPT.GhostFit(band = band), weld = :bm, γN = parse(Float64, get(ENV, "SPH25_GAMMA", "20")),
                              anelastic = true)
        b = complex.(momentRHS25DRegular(sourceView25D(sys, R - srcDepth), Mcart ./ 1e18, R - srcDepth)) .* 1e18
        return sys, b
    end
    sys = build25D(srcKind == "mt" ? mOrd : 0; dx = dx, pts = 5, aniso = true, anelastic = true,
                   fit = flexOPT.GhostFit(band = band), momentOp = srcKind == "mt", core = coreBC, axis = axisBC, axisTrial = axTrial,
                   tiIso = isoTI, anomaly = anomalyOf(anomName))
    b = srcKind == "mt" ? complex.(ptFun(sys, Mcart ./ 1e18, R - srcDepth)) .* 1e18 : forceRHS25DGauss(sys, 1e15, R - 590e3; σ = σg)
    return sys, b
end
function runFreq()
    sys, b = buildSys(); n3 = (haskey(sys, :NR) ? sys.Ns : 3sys.Ns); ref = refQ; nk = length(ref.ω)
    pad(K) = blockdiag(K, spzeros(sys.Nf, sys.Nf))
    KQp = pad(sys.KQ); ur = zeros(ComplexF64, nk, length(ref.θdeg)); uθ = zero(ur); uφ = zero(ur); tw = time()
    fac = nothing
    kmax = parse(Int, get(ENV, "SPH25_KMAX", string(nk - 1)))      # frequencies above: left at zero (source spectrum)
    for k in 1:min(nk, kmax + 1)
        ωc = ref.ω[k] - im * ref.ωI
        g = mode == "freqSLS" ? gSLS(ωc) : srcKind == "mt" ? aDSM(ωc) :     # mt runs: a at the complex ω (fix of 20 Dec)
            (ref.ω[k] > 0 ? aDSM(ref.ω[k]) : im)    # old f_z runs: a at the real ω (x = 0 at ω = 0)
        A = matrix25D(sys, ωc) .+ g .* KQp
        fac === nothing ? (fac = lu(A)) : lu!(fac, A)
        o = surfaceU25D(recvSys(sys), fac \ b, ref.θdeg); ur[k, :] .= o[1] ./ 1e3; uθ[k, :] .= o[2] ./ 1e3; uφ[k, :] .= o[3] ./ 1e3
        k % 20 == 0 && (@printf("  k = %d/%d (%.0f s)\n", k, nk, time() - tw); flush(stdout))
    end
    srcKind == "mt" && (ur[1, :] .= 0; uθ[1, :] .= 0; uφ[1, :] .= 0)     # mt runs: ω = 0 term set to zero
    jldsave(file; ur, uθ, uφ); return ur
end
# 29 Dec 2026 (m = 2 at dx 8.3 km: the macOS allocator crashed three times, always after ~26–43 min, at the end of the
# build or in the first big factorisation): SPH25_STAGE = all (default, one process, as before) | build (build the
# system, save it to <tag>_sys.jld2, exit) | march (load that file in a fresh process and march). The operator is the
# same object, written and read back; GC.gc() and flush between the big steps release the intermediate arrays.
stage = get(ENV, "SPH25_STAGE", "all"); sysFile = replace(file, ".jld2" => "_sys.jld2")
# 30 Dec 2026: the Jacobi march gets its own file (tag _jac); SPH25_SYSFILE reads another run's saved system (march stage)
massSolver == "jacobi" && (file = replace(file, ".jld2" => "_jac.jld2"))
haskey(ENV, "SPH25_SYSFILE") && (sysFile = joinpath(dir, ENV["SPH25_SYSFILE"]))
stamp(msg) = (@printf("  [%s] %s (rss %.1f GB)\n", Libc.strftime("%H:%M:%S", time()), msg, Sys.maxrss() / 2^30); flush(stdout))
# read-back check: isequal on a SparseMatrixCSC falls back to the generic method in Julia 1.12 and visits
# every entry, zeros included (about a day per matrix at 2 M unknowns, 29 Dec): compare the stored arrays.
sameData(a::SparseMatrixCSC, b::SparseMatrixCSC) = size(a) == size(b) && a.colptr == b.colptr && a.rowval == b.rowval && isequal(a.nzval, b.nzval)
sameData(a::Union{Tuple, NamedTuple}, b::Union{Tuple, NamedTuple}) = typeof(a) == typeof(b) && all(sameData(x, y) for (x, y) in zip(a, b))
sameData(a::AbstractVector, b::AbstractVector) = length(a) == length(b) && (eltype(a) <: Number ? isequal(a, b) : all(sameData(x, y) for (x, y) in zip(a, b)))
sameData(a, b) = isequal(a, b)
function loadSys()
    stage == "march" || return buildSys()
    d = JLD2.load(sysFile); stamp("system read from " * basename(sysFile)); return d["sys"], d["b"]
end
function runTime()
    sys, bc = loadSys(); stamp("system ready"); GC.gc(); b = real.(bc); n3 = (haskey(sys, :NR) ? sys.Ns : 3sys.Ns); Nf = sys.Nf
    Mt = [sys.MS -sys.CE; spzeros(Nf, n3) sys.MF]
    KU = sys.KS .+ (c1 + sum(yl)) .* sys.KQ
    Kt = [KU spzeros(n3, Nf); sys.CF sys.KF]
    KU = nothing; GC.gc(); stamp("Mt, Kt assembled")
    Mf = massSolver == "lu" ? lu(Mt) : JacobiMass(Mt; sweeps = parse(Int, get(ENV, "SPH25_MASS_SWEEPS", "8")),
                                                tol = parse(Float64, get(ENV, "SPH25_MASS_TOL", "0")), maxsw = parse(Int, get(ENV, "SPH25_MASS_MAXSW", "500")))
    stamp("mass factorised")
    # SPH25_SEED (29 Dec 2026): fixed start vector of the power iteration, so that dt (and the traces) repeat exactly
    haskey(ENV, "SPH25_SEED") && (Random.seed!(parse(Int, ENV["SPH25_SEED"])))
    # 30 Dec 2026 (m = 1 at dx 12.5: libmalloc xzm crash in the GC free of big temporaries, right after the mass LU):
    # power iteration and march in preallocated buffers (mul!, ldiv!), same operations in the same order as before
    v = randn(size(Kt, 1)); λ = 0.0; kv = similar(v); w = similar(v)
    for it in 1:200
        mul!(kv, Kt, v); ldiv!(w, Mf, kv); λn = norm(w) / norm(v); v .= w ./ norm(w)
        abs(λn - λ) < 1e-4 * λn && (λ = λn; break); λ = λn
    end
    # SPH25_LAMBDA (30 Dec 2026): impose λmax (same dt for two mass solvers, to compare traces at the rounding level)
    haskey(ENV, "SPH25_LAMBDA") && (λ = parse(Float64, ENV["SPH25_LAMBDA"]))
    @printf("  λmax (full) = %.17g\n", λ)
    dtt = 0.9 * 2 / sqrt(λ); scale = sys.dx / sys.v0; dt = dtt * scale; nst = ceil(Int, Tmax / dt)
    τt = τl ./ scale                                       # scaled relaxation times
    α = [(1 - dtt / (2τ)) / (1 + dtt / (2τ)) for τ in τt]; β = [(dtt / (2τ)) / (1 + dtt / (2τ)) for τ in τt]
    @printf("  λmax = %.3e → dt = %.3f s, %d steps; τ/dt = %s\n", λ, dt, nst, join([@sprintf("%.1f", τ / dtt) for τ in τt], ", "))
    flush(stdout)
    N = size(Kt, 1); x0 = zeros(N); x1 = zeros(N); q = [zeros(n3) for _ in 1:nsls]; kq1 = zeros(n3)
    every = max(1, round(Int, 1.0 / dt)); ts = Float64[]; rows = Vector{Vector{Float64}}(); rowsT = similar(rows); rowsP = similar(rows); tw = time()
    f = zeros(N); kx = zeros(N); a = zeros(N); x2 = zeros(N); kq2 = zeros(n3)
    for n in 1:nst
        t = (n - 1) * dt
        mul!(kx, Kt, x1); f .= b .* gsrc(t) .- kx
        @views for l in 1:nsls; f[1:n3] .+= yl[l] .* q[l]; end
        ldiv!(a, Mf, f); x2 .= 2 .* x1 .- x0 .+ dtt^2 .* a
        mul!(kq2, sys.KQ, view(x2, 1:n3))
        for l in 1:nsls; q[l] .= α[l] .* q[l] .+ β[l] .* (kq1 .+ kq2); end
        kq1, kq2 = kq2, kq1; x0, x1, x2 = x1, x2, x0
        if n % every == 0
            o = surfaceU25D(recvSys(sys), complex.(x1), refQ.θdeg)
            push!(ts, n * dt); push!(rows, real.(o[1]) ./ 1e3); push!(rowsT, real.(o[2]) ./ 1e3); push!(rowsP, real.(o[3]) ./ 1e3)
        end
        n % 1000 == 0 && (@printf("   step %d/%d (%.0f s)\n", n, nst, time() - tw); flush(stdout))
    end
    ur = reduce(vcat, permutedims.(rows)); uθ = reduce(vcat, permutedims.(rowsT)); uφ = reduce(vcat, permutedims.(rowsP))
    Mf isa JacobiMass && @printf("  Jacobi mass: %d solves, %.1f sweeps per solve, largest residual %.3e\n", Mf.nsolve, Mf.nsweep / Mf.nsolve, Mf.rmax)
    jldsave(file; ts, ur, uθ, uφ, dt, massRes = Mf isa JacobiMass ? Mf.rmax : 0.0); return ts, ur
end
function series(ref, U, tt; taper = 0.2)
    nω = length(ref.ω); w = ones(nω); k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    Δω = 2π / ref.tlen
    return [(0.5 * real(w[1] * U[1, ir]) + sum(real(w[k] * U[k, ir] * cis(ref.ω[k] * t)) for k in 2:nω)) * Δω / π * exp(ref.ωI * t)
            for t in tt, ir in 1:size(U, 2)]
end
if srcKind == "mt"            # comparison and figures: compare3_mt.jl (orders summed, three components)
    if stage == "build"
        isfile(sysFile) || begin; sys, b = buildSys(); stamp("system built"); jldsave(sysFile; sys, b); stamp("system saved")
            d = JLD2.load(sysFile); same = all(sameData(getfield(sys, k), getfield(d["sys"], k)) for k in keys(sys)) && sameData(b, d["b"])
            println("  read back: identical to the built system = ", same); same || error("system file differs"); end
        println("system -> ", sysFile); exit()
    end
    mode == "time" ? (isfile(file) || runTime()) : (isfile(file) || runFreq()); println("saved -> ", file); exit()
end
Gs = [G(ω - im * refQ.ωI) for ω in refQ.ω]
if mode == "time"
    ts, c = isfile(file) ? (d = JLD2.load(file); (d["ts"], d["ur"])) : runTime()
else
    U = isfile(file) ? JLD2.load(file)["ur"] : runFreq()
    ts = collect(1.0:1.0:Tmax); c = series(refQ, U .* Gs, ts)
end
aQ = series(refQ, refQ.ur .* Gs, ts); aE = series(refE, refE.ur .* Gs, ts)
sel = ts .<= Tmax
rel(x, y) = norm(x[sel, :] .- y[sel, :]) / norm(y[sel, :])
@printf("%s: rel. L2 vs 1-D DSM+Q %.3f (per station %s); vs 1-D elastic %.3f; size of Q in 1-D: ‖Q − el‖/‖Q‖ = %.3f\n",
    mode, rel(c, aQ), join([@sprintf("%d°:%.2f", θ, norm(c[sel, j] .- aQ[sel, j]) / norm(aQ[sel, j])) for (j, θ) in enumerate(refQ.θdeg)], " "),
    rel(c, aE), rel(aE, aQ))
jldsave(joinpath(dir, tag * "_series.jld2"); ts, c, aQ, aE)
fig = Figure(size = (1000, 1100))
ax = Axis(fig[1, 1], xlabel = "time (s)", ylabel = "epicentral distance (°)",
    title = @sprintf("u_r, f_z at 590 km, PREM TI + Q: 1-D DSM+Q (black), 1-D elastic (grey), 2.5-D OPT5 %s dx %.1f km (red); raw, one scale", mode, dx / 1e3))
gn = 8.0 / maximum(abs, aQ[sel, :])
for (j, θ) in enumerate(refQ.θdeg)
    lines!(ax, ts[sel], θ .+ gn .* aE[sel, j], color = (:grey, 0.7), linewidth = 0.8)
    lines!(ax, ts[sel], θ .+ gn .* aQ[sel, j], color = :black, linewidth = 1.2)
    lines!(ax, ts[sel], θ .+ gn .* c[sel, j], color = :red, linewidth = 0.9)
end
out = joinpath(@__DIR__, "outputs"); mkpath(out)
save(joinpath(out, tag * ".png"), fig); println("figure -> ", joinpath(out, tag * ".png"))
