# dev/cmbSGT/lib/sgtRadial1D.jl   (Claude, 30 Dec 2026; "go" of N. Fuji, 30 Dec 2026)
#
# Strain Green's tensors in the l domain. Instead of summing over l on a stored (r, θ)
# disk (dev/spherical1DelasticKernel/lib/sgtDisk1D.jl, computeSGTDisk), keep the radial
# functions of every (ω, l) at the stored radii:
#     (U, U', V, V') for the 4 P-SV load columns,  (W, W') for the 2 SH load columns,
# i.e. 20 complex numbers per (ω, l, r), for all 6 moment (TSGT) or 3 force (RSGT)
# components. The strain at any (r, θ, φ) is synthesised when needed (radialToDisk).
#
# Differences with computeSGTDisk:
#   * banded LU in place (bandedSolve1D.jl) instead of a general sparse LU; the adjoint
#     problem (RSGT) uses the transposed triangular solves of the same factorisation;
#   * frequencies in parallel over Julia threads;
#   * the sum over l is cut by an explicit source–receiver rule (lcutSourceReceiver), never
#     by a silent cap.
# Conventions, units and source functionals are those of sgtDisk1D.jl.

using LinearAlgebra, SparseArrays, Printf

const RAD_NAMES = ("U", "dU", "V", "dV", "W", "dW")

"""
    lcutSourceReceiver(model, ω, rs, rtop; ε=1e-8, nr=400, lmin=20)

Smallest l whose field cannot travel between the source radius `rs` and the nearest stored
radius `rtop`: the WKB decay  E(l) = ∫ √max(0, (l+½)²/r² - ω²/v²) dr  over [rtop, rs]
(v = slowest wave speed: Vs in solids, Vp in fluids) reaches ln(1/ε). At ω = 0 this is the static rule
(rtop/rs)^l = ε. Errors if rs lies on a stored radius (no decay: no cut exists there).
"""
function lcutSourceReceiver(model, ω, rs, rtop; ε=1e-8, nr::Integer=400, lmin::Integer=20)
    a, b = minmax(float(rs), float(rtop))
    b - a > 1.0 || error("source radius $rs km is within 1 km of the stored radii: no source–receiver l cut")
    dr = (b - a) / nr; rr = [a + (i - 0.5) * dr for i in 1:nr]; R = model.averagedPlanetRadiusInKilometer
    s2 = map(rr) do r
        iz = findfirst(i -> model.bottomRadius[i] <= r <= model.topRadius[i], 1:model.nzone)
        ξ = r / R; fluid = model.solid_or_fluid[iz] == "F"
        v = fluid ? _poly(model.C_Vpv[iz, :], ξ) :
            min(_poly(model.C_Vsv[iz, :], ξ), _poly(model.C_Vsh[iz, :], ξ))
        (ω / v)^2
    end
    target = log(1 / ε)
    E(l) = sum(sqrt(max(0.0, ((l + 0.5) / r)^2 - s)) for (r, s) in zip(rr, s2)) * dr
    lo, hi = 0, 64
    while E(hi) < target; lo = hi; hi *= 2; end
    while hi - lo > 1; mid = (lo + hi) ÷ 2; E(mid) < target ? (lo = mid) : (hi = mid); end
    return max(hi, lmin)
end

"Evaluator rows in the banded (permuted) numbering, for allocation-free evaluation."
_permEvaluator(ev, B) = isnothing(ev) ? nothing : merge(ev, (dofs=B.iperm[ev.dofs],))

"""
    _gammaEvaluator(sys, r_km, p, gamma) -> evaluator or nothing

Evaluator with OPT's own source stencil Γ (value and derivative) instead of interpolation weights.
The adjoint fields (RSGT) are read as u(receiver) = Lᵀ(r) w, where L(r) is the LOAD of a source at r: for
order 4 it must be Γ, as for a forward source. `nothing` where Γ would cross an interface.
"""
function _gammaEvaluator(sys, r_km, p, gamma)
    w = try
        sourceRadialWeights(sys, r_km; method=:gamma, p=p, gamma=gamma)
    catch err
        err isa ErrorException && occursin("stencil leaves", err.msg) || rethrow()
        return nothing
    end
    nf = size(sys.dofmap[w.zone], 1)
    return (zone=w.zone, fluid=false, r=r_km, R=sys.R, dofs=[sys.dofmap[w.zone][f, i] for f in 1:nf, i in w.nodes], w0=w.w0, w1=w.w1)
end

"out[ir, off + (j-1)*nf + ...]: value and r-derivative of field `f` for the load columns."
@inline function _valder(ev, X, f, j)
    v = zero(ComplexF64); d = zero(ComplexF64)
    @inbounds for i in eachindex(ev.w0)
        x = X[ev.dofs[f, i], j]
        v += ev.w0[i] * x; d += ev.w1[i] * x
    end
    return v, d / ev.R
end

"The 20 radial functions at one radius (function barrier: evaluators may have different types)."
function _readRadius!(rad, ir, l, eP, X, eS, Y)
    @inbounds for j in 1:4
        v, d = _valder(eP, X, 1, j); rad[ir, j, l+1] = v; rad[ir, 4+j, l+1] = d
        v, d = _valder(eP, X, 2, j); rad[ir, 8+j, l+1] = v; rad[ir, 12+j, l+1] = d
    end
    isnothing(Y) && return
    @inbounds for j in 1:2
        v, d = _valder(eS, Y, 1, j); rad[ir, 16+j, l+1] = v; rad[ir, 18+j, l+1] = d
    end
end

"Banded solve of K X = L (or Kᵀ X = L), X in the permuted numbering (view of ws.rhs)."
function _bandedSolve!(ws, B::BandedSystem, c, Lp, trans::Char)
    fill!(ws.AB, 0)
    _fillBand!(ws.AB, B.V, B.bandIndex, c)
    copyto!(ws.rhs, Lp)
    _, ipiv = LAPACK.gbtrf!(B.kl, B.ku, B.n, ws.AB)
    LAPACK.gbtrs!(trans, B.kl, B.ku, B.n, ws.AB, ipiv, ws.rhs)
    return ws.rhs
end

"""
    computeSGTRadial(sys; family, rs_km, radii, ωs, ωI, lmaxOf, sink=nothing, T=ComplexF32,
                     adjoint=(family === :force), anelastic=true, verbose=true)

`sys` = sgtSystems(...). For every ω (threaded) an array rad[ir, k, l+1], k = 1:20 =
U(4 columns), dU(4), V(4), dV(4), W(2), dW(2). With `sink(iω, rad)` the array is handed over
(e.g. written to disk) and not kept. Returns (rad (or nothing), ω, ωI, lmax, r_km, family,
rs_km, nsys, tsolve, teval, wall): nsys = number of (ω, l), tsolve/teval = thread-seconds.
"""
function computeSGTRadial(sys; family::Symbol, rs_km, radii, ωs, ωI, lmaxOf, sink=nothing, T=ComplexF32,
                          adjoint=(family === :force), anelastic=true, gamma=nothing, verbose=true)
    psv, sh, model, p = sys.psv, sys.sh, sys.model, sys.p
    R = psv.R; r_km = collect(Float64, radii); nr = length(r_km)
    # OPT's own stencil Γ: on the source load (forward), on the reading at the stored radii (adjoint)
    meth = isnothing(gamma) || adjoint ? :lagrange : :gamma
    wP = sourceRadialWeights(psv, rs_km; method=meth, p=p, gamma=gamma)
    wS = sourceRadialWeights(sh, rs_km; method=meth, p=p, gamma=gamma)
    qP = anelastic ? sys.an.psv : nothing; qS = anelastic ? sys.an.sh : nothing
    BP = BandedSystem(psv, qP); BS = BandedSystem(sh, qS)
    LP = complex.(-(1 / R) .* hcat(wP.B0[:, 1], wP.B1[:, 1], wP.B0[:, 2], wP.B1[:, 2]))[BP.perm, :]
    LS = complex.(-(1 / R) .* hcat(wS.B0[:, 1], wS.B1[:, 1]))[BS.perm, :]
    ev0 = [radialEvaluator(psv, r; p=p, side=:upper) for r in r_km]
    any(isnothing, ev0) && error("a stored radius is outside the P-SV system")
    any(ev -> ev.fluid, ev0) && error("stored radii in the fluid core: not supported here (use computeSGTDisk)")
    evP = Any[_permEvaluator(ev, BP) for ev in ev0]
    evS = Any[_permEvaluator(radialEvaluator(sh, r; p=p, side=:upper), BS) for r in r_km]
    any(isnothing, evS) && error("a stored radius is outside the SH system")
    if adjoint && !isnothing(gamma)
        for (ir, r) in enumerate(r_km)
            gP = _gammaEvaluator(psv, r, p, gamma); gS = _gammaEvaluator(sh, r, p, gamma)
            if isnothing(gP) || isnothing(gS)
                @warn "Γ crosses an interface: Lagrange reading (order 2)" r
            else
                evP[ir] = _permEvaluator(gP, BP); evS[ir] = _permEvaluator(gS, BS)
            end
        end
    end
    tr = adjoint ? 'T' : 'N'
    nω = length(ωs); lmaxs = [lmaxOf(ω) for ω in ωs]
    keep = Vector{Any}(nothing, nω)
    pool = Channel{Any}(Threads.nthreads())
    for _ in 1:Threads.nthreads(); put!(pool, (P=bandedWorkspace(BP, 4), S=bandedWorkspace(BS, 2))); end
    ts = zeros(nω); te = zeros(nω); done = Threads.Atomic{Int}(0); t0 = time()
    Threads.@threads :greedy for iω in sortperm(lmaxs; rev=true)          # longest first
        ω = ωs[iω]; Ωc = (ω - im * ωI) * R
        ws = take!(pool); rad = zeros(T, nr, 20, lmaxs[iω] + 1)
        for l in 0:lmaxs[iω]
            a = time_ns()
            X = _bandedSolve!(ws.P, BP, _operatorCoefficients(qP, Ωc, ω, l), LP, tr)
            Y = l >= 1 ? _bandedSolve!(ws.S, BS, _operatorCoefficients(qS, Ωc, ω, l), LS, tr) : nothing
            b = time_ns()
            for ir in 1:nr; _readRadius!(rad, ir, l, evP[ir], X, evS[ir], Y); end
            ts[iω] += (b - a) * 1e-9; te[iω] += (time_ns() - b) * 1e-9
        end
        put!(pool, ws)
        isnothing(sink) ? (keep[iω] = rad) : sink(iω, rad)
        k = Threads.atomic_add!(done, 1) + 1
        verbose && (k % max(1, nω ÷ 10) == 0 || k == nω) &&
            (@printf("  radial %s rs=%.1f km: %d/%d frequencies, %.1f s\n", family, rs_km, k, nω, time() - t0); flush(stdout))
    end
    return (rad=isnothing(sink) ? keep : nothing, ω=collect(ωs), ωI=ωI, lmax=lmaxs, r_km=r_km, family=family,
            rs_km=float(rs_km), R=R, nsys=sum(lmaxs .+ 1), tsolve=sum(ts), teval=sum(te), wall=time() - t0,
            nP=BP.n, klP=BP.kl, kuP=BP.ku, nS=BS.n)
end

"""
    radialToDisk(rad, r_km, R, rs_km, family, θdeg; lmax=size(rad, 3)-1) -> (strain, disp)

Strain [ipair, ir, iθ] and displacement of one ω on φ = 0 from the radial functions (same
pairs, order and values as computeSGTDisk).
"""
function radialToDisk(rad, r_km, R, rs_km, family, θdeg; lmax=size(rad, 3) - 1)
    nr = length(r_km); nθ = length(θdeg); pairs = sgtPairs(family); nsrc = family === :moment ? 6 : 3
    ξs = rs_km / R; srcs = [unitSource(family, s) for s in 1:nsrc]
    tabs = [legendreTable2(lmax, 2, deg2rad(θ)) for θ in θdeg]
    A = zeros(ComplexF64, 6, 6, nθ); B = zeros(ComplexF64, 3, 3, nθ)
    strain = zeros(ComplexF64, length(pairs.strain), nr, nθ); disp = zeros(ComplexF64, length(pairs.disp), nr, nθ)
    g = zeros(ComplexF64, nr, 6); u = zeros(ComplexF64, nr, 3)
    comb!(o, k, s) = (o .= 0; for j in eachindex(s); @views o .+= s[j] .* rad[:, k+j, lcur[]+1]; end)
    lcur = Ref(0)
    tmp = zeros(ComplexF64, nr)
    for l in 0:lmax, m in -min(l, 2):min(l, 2)
        lcur[] = l; filled = false
        for s in 1:nsrc
            c = poleSourceCoefficients(l, m, srcs[s])
            sP = ComplexF64[c.P[1]+c.P[3]/(R*ξs), c.P[2]/R, c.B[1]+c.B[3]/(R*ξs), c.B[2]/R]
            sC = ComplexF64[c.C[1]+c.C[3]/(R*ξs), c.C[2]/R]
            all(iszero, sP) && all(iszero, sC) && continue
            filled || (angularMatrices!(A, B, tabs, l, m); filled = true)
            comb!(tmp, 0, sP); u[:, 1] .= tmp; g[:, 2] .= tmp ./ r_km
            comb!(tmp, 4, sP); g[:, 1] .= tmp
            comb!(tmp, 8, sP); u[:, 2] .= tmp; g[:, 3] .= tmp ./ r_km
            comb!(tmp, 12, sP); g[:, 5] .= tmp
            comb!(tmp, 16, sC); u[:, 3] .= tmp; g[:, 4] .= tmp ./ r_km
            comb!(tmp, 18, sC); g[:, 6] .= tmp
            for (ip, (ss, cc)) in enumerate(pairs.strain)
                ss == s && mul!(view(strain, ip, :, :), g, view(A, cc, :, :), true, true)
            end
            for (ip, (ss, cc)) in enumerate(pairs.disp)
                ss == s && mul!(view(disp, ip, :, :), u, view(B, cc, :, :), true, true)
            end
        end
    end
    return strain, disp
end
