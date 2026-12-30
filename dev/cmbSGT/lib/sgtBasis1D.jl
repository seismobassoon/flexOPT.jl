# dev/cmbSGT/lib/sgtBasis1D.jl   (Claude, 31 Dec 2026; N. Fuji: 1000 km above the CMB, 31 Dec 2026)
#
# Compact SGTs for all source depths. Below every source the field is a combination of 2 P-SV solutions and 1 SH
# solution per (ω, l). From ONE banded LU per (ω, l):
#   Q     basis at the stored radii: (U, U', V, V') of 2 orthonormal P-SV solutions, (W, W') of 1 SH solution   -> 10 numbers per r
#   C     coefficients of every source depth: 2 x 4 P-SV load columns, 1 x 2 SH load columns                      -> 10 numbers per z
#   rsgt  receiver at the surface (adjoint), the 20 radial functions of computeSGTRadial(family=:force)            -> 20 numbers per r
# TSGT of a source at depth z:  field(r) = Q(r) C(z), same 20 radial functions and conventions as computeSGTRadial
# (basisToRadial). C comes from the adjoint solution loaded at the highest stored radius `rtop`, read with Γ at z.

"Values and r-derivatives of nf fields for nc load columns: M[1:nf*2, 1:nc] rows (f1, f1', f2, f2')."
function _stateRows!(M, ev, X, nf, nc, j0=0)
    for j in 1:nc, f in 1:nf
        v, d = _valder(ev, X, f, j0 + j); M[2 * f - 1, j] = v; M[2 * f, j] = d
    end
    return M
end

function computeSGTBasis(sys; radii, depths, ωs, ωI, lmaxOf, gamma, sink, rb=maximum(radii) + 20.0, T=ComplexF32, verbose=true)
    psv, sh, p = sys.psv, sys.sh, sys.p; R = psv.R; r_km = collect(Float64, radii); z_km = collect(Float64, depths)
    nr = length(r_km); nz = length(z_km); rtop = maximum(r_km); r_km[end] == rtop || error("radii must increase")
    R - maximum(z_km) > rb || error("sources must lie above rb = $rb km")
    BP = BandedSystem(psv, sys.an.psv); BS = BandedSystem(sh, sys.an.sh)
    load(s, r, meth) = (w = sourceRadialWeights(s, r; method=meth, p=p, gamma=gamma); nf = size(w.B0, 2);
                        complex.(-(1 / R) .* reduce(hcat, [hcat(w.B0[:, f], w.B1[:, f]) for f in 1:nf])))
    FP = load(psv, rb, :gamma)[BP.perm, :]; FS = load(sh, rb, :gamma)[BS.perm, :]                                   # forward: basis
    AP = hcat(load(psv, rtop, :lagrange), load(psv, R, :lagrange))[BP.perm, :]                                      # adjoint: rtop | surface
    AS = hcat(load(sh, rtop, :lagrange), load(sh, R, :lagrange))[BS.perm, :]
    lag(s, B, r) = _permEvaluator(radialEvaluator(s, r; p=p, side=:upper), B)
    gam(s, B, r) = (g = _gammaEvaluator(s, r, p, gamma); isnothing(g) ? (lag(s, B, r), 1) : (_permEvaluator(g, B), 0))
    eP = [lag(psv, BP, r) for r in r_km]; eS = [lag(sh, BS, r) for r in r_km]
    any(ev -> ev.fluid, eP) && error("stored radii in the fluid core")
    small(ev) = (R=ev.R, dofs=ev.dofs, w0=ev.w0, w1=ev.w1)                                                          # one concrete type
    gP = [gam(psv, BP, r) for r in r_km]; gS = [gam(sh, BS, r) for r in r_km]; zP = [gam(psv, BP, R - z) for z in z_km]; zS = [gam(sh, BS, R - z) for z in z_km]
    nlag = (sum(last, gP), sum(last, zP))
    eP, eS = small.(eP), small.(eS); gP, gS, zP, zS = (small.(first.(g)) for g in (gP, gS, zP, zS))
    nω = length(ωs); lmaxs = [lmaxOf(ω) for ω in ωs]; pool = Channel{Any}(Threads.nthreads())
    for _ in 1:Threads.nthreads()
        put!(pool, (P=bandedWorkspace(BP, 4), S=bandedWorkspace(BS, 2), XP=zeros(ComplexF64, BP.n, 8), XS=zeros(ComplexF64, BS.n, 4)))
    end
    ts = zeros(nω); te = zeros(nω); done = Threads.Atomic{Int}(0); t0 = time()
    Threads.@threads :greedy for iω in sortperm(lmaxs; rev=true)
        ω = ωs[iω]; Ωc = (ω - im * ωI) * R; ws = take!(pool); L = lmaxs[iω]
        Q = zeros(T, nr, 10, L + 1); C = zeros(T, nz, 10, L + 1); rs = zeros(T, nr, 20, L + 1); cnd = zeros(Float32, L + 1)
        for l in 0:L
            _basisOneL!(Q, C, rs, cnd, l, ws, BP, BS, _operatorCoefficients(sys.an.psv, Ωc, ω, l), _operatorCoefficients(sys.an.sh, Ωc, ω, l),
                        FP, FS, AP, AS, eP, eS, gP, gS, zP, zS, R, ts, te, iω)
        end
        put!(pool, ws); sink(iω, (Q=Q, C=C, rsgt=rs, cond=cnd))
        k = Threads.atomic_add!(done, 1) + 1
        verbose && (@printf("  basis: %d/%d frequencies, %.0f s\n", k, nω, time() - t0); flush(stdout))
    end
    return (nsys=sum(lmaxs .+ 1), tsolve=sum(ts), teval=sum(te), wall=time() - t0, lmax=lmaxs, nlagrange=nlag, rb=rb)
end

"Orthonormal basis (rank rk) of the columns of M (rows alternate value, derivative; derivative scaled by 1/k)."
function _orthoBasis(M, rk, kr)
    @views M[2:2:end, :] ./= kr
    for c in eachcol(M); c ./= max(norm(c), 1e-300); end
    U = svd!(M).U[:, 1:rk]; @views U[2:2:end, :] .*= kr
    return U
end

"Factor once, then solve forward (F -> X) and adjoint (A -> XA) in place."
function _factorSolve!(ws, XA, B, c, F, A)
    fill!(ws.AB, 0); _fillBand!(ws.AB, B.V, B.bandIndex, c)
    _, ipiv = LAPACK.gbtrf!(B.kl, B.ku, B.n, ws.AB)
    copyto!(ws.rhs, F); LAPACK.gbtrs!('N', B.kl, B.ku, B.n, ws.AB, ipiv, ws.rhs)
    copyto!(XA, A); LAPACK.gbtrs!('T', B.kl, B.ku, B.n, ws.AB, ipiv, XA)
    return ws.rhs, XA
end

function _basisOneL!(Q, C, rs, cnd, l, ws, BP, BS, cP, cS, FP, FS, AP, AS, eP, eS, gP, gS, zP, zS, R, ts, te, iω)
    a = time_ns(); nr = length(eP); kr = max(l, 10) / 3700
    X, XA = _factorSolve!(ws.P, ws.XP, BP, cP, FP, AP)
    ts[iω] += (time_ns() - a) * 1e-9; a = time_ns()
    # P-SV: q0 = first column of the block, 2 fields, 4 load columns, rank 2
    _basisBlock!(Q, C, cnd, l, X, XA, eP, zP, 2, 2, 0, kr, R)
    for ir in 1:nr, j in 1:4
        v, d = _valder(gP[ir], XA, 1, 4 + j); rs[ir, j, l+1] = v; rs[ir, 4+j, l+1] = d
        v, d = _valder(gP[ir], XA, 2, 4 + j); rs[ir, 8+j, l+1] = v; rs[ir, 12+j, l+1] = d
    end
    te[iω] += (time_ns() - a) * 1e-9
    l == 0 && return
    a = time_ns(); Y, YA = _factorSolve!(ws.S, ws.XS, BS, cS, FS, AS)
    ts[iω] += (time_ns() - a) * 1e-9; a = time_ns()
    _basisBlock!(Q, C, nothing, l, Y, YA, eS, zS, 1, 1, 8, kr, R)
    for ir in 1:nr, j in 1:2
        v, d = _valder(gS[ir], YA, 1, 2 + j); rs[ir, 16+j, l+1] = v; rs[ir, 18+j, l+1] = d
    end
    te[iω] += (time_ns() - a) * 1e-9
end

"Q[:, q0 + (a-1)*2nf + s] (solution a, state s) and C[:, q0 + (j-1)*rk + a] (load column j) of one block."
function _basisBlock!(Q, C, cnd, l, X, XA, ev, ez, nf, rk, q0, kr, R)
    nr = length(ev); ns = 2nf; M = zeros(ComplexF64, ns * nr, ns)
    for ir in 1:nr; _stateRows!(view(M, ns*(ir-1)+1:ns*ir, :), ev[ir], X, nf, ns); end
    U = _orthoBasis(M, rk, kr)
    @inbounds for a in 1:rk, s in 1:ns, ir in 1:nr; Q[ir, q0+(a-1)*ns+s, l+1] = U[ns*(ir-1)+s, a]; end
    # state at rtop = U(rtop) c; rows scaled as the basis (derivatives by 1/k)
    sc = [isodd(s) ? 1.0 : 1 / kr for s in 1:ns]; Ut = sc .* U[ns*(nr-1)+1:ns*nr, :]; P = pinv(Ut)
    isnothing(cnd) || (cnd[l+1] = cond(Ut))
    G = zeros(ComplexF64, ns, ns)                         # G[state s at rtop, load column j at z]
    for iz in eachindex(ez)
        # adjoint loaded with state s (∂ξ for the derivatives: divide by R), read with (Γ, ∂rΓ): column 2 is X' in ∂ξ, times R
        for s in 1:ns, f in 1:nf
            v, d = _valder(ez[iz], XA, f, s); w = isodd(s) ? 1.0 : 1 / R
            G[s, 2 * f - 1] = w * v; G[s, 2 * f] = w * d * R
        end
        c = P * (sc .* G)
        for j in 1:ns, a in 1:rk; C[iz, q0+(j-1)*rk+a, l+1] = c[a, j]; end
    end
end

"The 20 radial functions [ir, 20, l+1] of the TSGT for source depth index iz (computeSGTRadial layout)."
function basisToRadial(Q, C, iz)
    rad = zeros(ComplexF64, size(Q, 1), 20, size(Q, 3))
    for l1 in axes(Q, 3)
        for j in 1:4, (s, o) in ((1, 0), (2, 4), (3, 8), (4, 12)), a in 1:2
            @views rad[:, o+j, l1] .+= Q[:, (a-1)*4+s, l1] .* C[iz, (j-1)*2+a, l1]
        end
        for j in 1:2, (s, o) in ((1, 16), (2, 18)); @views rad[:, o+j, l1] .+= Q[:, 8+s, l1] .* C[iz, 8+j, l1]; end
    end
    return rad
end
