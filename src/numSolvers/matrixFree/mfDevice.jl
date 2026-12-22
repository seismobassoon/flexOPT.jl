# src/numSolvers/matrixFree/mfDevice.jl  (Claude, 18 Dec 2026; owner: "CSCS en aura besoin";
# moved from dev/matrixFree3D on 20 Dec 2026, owner: "GPU doit être dans src/")
#
# The lumped march of dev/cutCells/run3D.jl with the matrix-free operators of mfOperator.jl, run
# entirely on a KernelAbstractions device: Metal (Apple GPU, Float32 only), CUDA (CSCS, Float64),
# or the KA CPU backend (Float64, to check the kernels against the threaded CPU march).
#   ENV FLEXOPT_GPU = cpu | metal | cuda,  FLEXOPT_GPU_FLOAT = auto | 64 | 32 (deviceFloat.jl, README.md)
# Kernels: stencil rows (A_r, L_r), CSR rows (E, irregular rows, near27, source, receivers),
# 3×3 inverse blocks (predictors). Per step only the source values (≤ 9 × source points) go to
# the device and the receiver values (3 × receivers) come back.
using KernelAbstractions
const KA = KernelAbstractions
# FLEXOPT_mfNear27Stencil() = 1 (default): near27 predictor rows of the uncut nodes as a 27-point stencil
mfNear27Stencil() = get(ENV, "FLEXOPT_mfNear27Stencil()", "1") == "1"   # read at run time

# ---------------------------------------------------------------- kernels
@kernel function _k_stencil!(y, @Const(x), @Const(C), @Const(level), @Const(pts), @Const(interior),
        @Const(irregular), @Const(linoff), @Const(co1), @Const(co2), @Const(co3),
        nx::Int32, ny::Int32, nz::Int32, NP::Int32, nq::Int32, nlev::Int32, α, β)
    k = @index(Global)
    @inbounds if irregular[k] == 0
        p = pts[k]; l = level[k]
        T = eltype(y)
        a1 = zero(T); a2 = zero(T); a3 = zero(T)
        pm = p - Int32(1)
        i0 = pm % nx; j0 = (pm ÷ nx) % ny; k0 = pm ÷ (nx * ny)
        inner = interior[k] != 0
        base = Int32(9) * nq * nlev * (l - Int32(1))
        for t in Int32(1):nlev
            tOff = (t - Int32(1)) * NP * Int32(3)
            for q in Int32(1):nq
                if !inner
                    ii = i0 + co1[q]; jj = j0 + co2[q]; kk = k0 + co3[q]
                    (ii < 0 || ii >= nx || jj < 0 || jj >= ny || kk < 0 || kk >= nz) && continue
                end
                j = p + linoff[q] + tOff
                u1 = x[j]; u2 = x[j+NP]; u3 = x[j+Int32(2)*NP]
                c = base + Int32(9) * ((t - Int32(1)) * nq + (q - Int32(1)))
                a1 += C[c+1] * u1 + C[c+4] * u2 + C[c+7] * u3
                a2 += C[c+2] * u1 + C[c+5] * u2 + C[c+8] * u3
                a3 += C[c+3] * u1 + C[c+6] * u2 + C[c+9] * u3
            end
        end
        r = Int32(3) * (k - Int32(1))
        if β == zero(T)
            y[r+1] = α * a1; y[r+2] = α * a2; y[r+3] = α * a3
        else
            y[r+1] = α * a1 + β * y[r+1]; y[r+2] = α * a2 + β * y[r+2]; y[r+3] = α * a3 + β * y[r+3]
        end
    end
end

# y[rowmap[i]] = α (M x)_i + β y[rowmap[i]]   (M in CSR: rowptr, colval, nzval)
@kernel function _k_csr!(y, @Const(rowptr), @Const(colval), @Const(nzval), @Const(x), @Const(rowmap), α, β)
    i = @index(Global)
    T = eltype(y)
    s = zero(T)
    @inbounds for kk in rowptr[i]:rowptr[i+1]-Int32(1)
        s += nzval[kk] * x[colval[kk]]
    end
    @inbounds begin
        r = rowmap[i]
        y[r] = β == zero(T) ? α * s : α * s + β * y[r]
    end
end

# sol[point + Ns (f-1)] = Σ_e B[f, e, point] rhs[e + 3 (point-1)]
@kernel function _k_blocks!(sol, @Const(B), @Const(rhs), Ns::Int32)
    p = @index(Global)
    @inbounds begin
        r = Int32(3) * (p - Int32(1)); b = Int32(9) * (p - Int32(1))
        r1 = rhs[r+1]; r2 = rhs[r+2]; r3 = rhs[r+3]
        sol[p] = B[b+1] * r1 + B[b+4] * r2 + B[b+7] * r3
        sol[p+Ns] = B[b+2] * r1 + B[b+5] * r2 + B[b+8] * r3
        sol[p+Int32(2)*Ns] = B[b+3] * r1 + B[b+6] * r2 + B[b+9] * r3
    end
end

# velocity sponge: ur[j] = urm1[j] + G (ur[j] − urm1[j]) on the padding nodes (field-major)
@kernel function _k_sponge!(ur, @Const(urm1), @Const(idx), @Const(G), Ns::Int32, n::Int32)
    i = @index(Global)
    @inbounds begin
        q = (i - Int32(1)) % n + Int32(1); f = (i - Int32(1)) ÷ n
        j = idx[q] + f * Ns
        ur[j] = urm1[j] + G[q] * (ur[j] - urm1[j])
    end
end

# x[idx[i]] = 0 (rows of the SPAI band, kept by the near27 sweeps)
@kernel function _k_zero_idx!(x, @Const(idx))
    i = @index(Global)
    @inbounds x[idx[i]] = zero(eltype(x))
end

@kernel function _k_weight!(kw, @Const(x), @Const(w), NP::Int32)
    j = @index(Global)
    @inbounds kw[j] = w[(j - Int32(1)) % NP + Int32(1)] * x[j]
end

# ---------------------------------------------------------------- device data
struct DevCSR{V,VI}
    rowptr::VI; colval::VI; nzval::V; rowmap::VI; n::Int
end
"CSR on the device from the rows of a CSC matrix (all rows; rowmap = identity or given)."
function devCSR(backend, T, M::SparseMatrixCSC; rowmap=nothing)
    Mt = sparse(transpose(M))                      # CSC of Mᵀ = CSR of M
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    rm = rowmap === nothing ? Int32.(1:size(M, 1)) : Int32.(rowmap)
    DevCSR(dev(Int32.(Mt.colptr)), dev(Int32.(Mt.rowval)), dev(T.(Mt.nzval)), dev(rm), size(M, 1))
end
"CSR whose rows are the columns of a CSC matrix S (as op.SA: column j = row rowmap[j])."
function devCSRfromTransposed(backend, T, S::SparseMatrixCSC, rowmap)
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    DevCSR(dev(Int32.(S.colptr)), dev(Int32.(S.rowval)), dev(T.(S.nzval)), dev(Int32.(rowmap)), size(S, 2))
end
function csr!(backend, y, M::DevCSR, x, α, β)
    M.n == 0 && return y
    _k_csr!(backend, 256)(y, M.rowptr, M.colval, M.nzval, x, M.rowmap, eltype(y)(α), eltype(y)(β); ndrange=M.n)
    y
end

"""
    near27Stencil(op, P27) -> (B27, safe)

18 Dec 2026 (CSCS item 3a): the near27 predictor rows of the uncut nodes are the A_r stencil of their
level folded onto the 27 neighbours, B27[e, f, o, level] = Σ_{q: clamp(offset_q) = o} A[e, f, q, level].
`safe[k]`: node k whose P27 rows equal that folding (checked entry by entry against the sparse P27, so
nodes near the surface, the box edges or aggregated columns keep their CSR rows).
"""
function near27Stencil(op, P27::SparseMatrixCSC)
    NF, Ns = op.NF, length(op.pts)
    nl = size(op.st.A, 4)
    off27 = [CartesianIndex(a, b, c) for c in -1:1 for b in -1:1 for a in -1:1]
    idx27(o) = 1 + (o[1] + 1) + 3 * (o[2] + 1) + 9 * (o[3] + 1)
    B27 = zeros(NF, NF, 27, nl)
    for l in 1:nl, (q, o) in enumerate(op.cioff)
        B27[:, :, idx27(CartesianIndex(clamp.(Tuple(o), -1, 1))), l] .+= op.st.A[:, :, q, l]
    end
    Pt = sparse(transpose(P27))                   # columns of Pt = rows of P27
    CI = CartesianIndices(op.shape); LI = LinearIndices(op.shape)
    red = zeros(Int, op.NP); red[op.pts] .= 1:Ns
    safe = falses(Ns)
    Threads.@threads for k in 1:Ns
        (op.irregular[k] || !op.interior[k]) && continue
        G = CI[op.pts[k]]; l = op.level[k]
        ok = true
        for e in 1:NF
            row = (k - 1) * NF + e
            want = Dict{Int,Float64}()
            for (i, o) in enumerate(off27), f in 1:NF
                J = G + o
                checkbounds(Bool, LI, J) || (ok = false; break)
                t = red[LI[J]]; t == 0 && (ok = false; break)
                v = B27[e, f, i, l]; v == 0 && continue
                want[t + Ns * (f - 1)] = v
            end
            ok || break
            rng = Pt.colptr[row]:Pt.colptr[row+1]-1
            scale = maximum(abs, values(want); init=0.0)
            for kk in rng
                c = Pt.rowval[kk]
                abs(get(want, c, 0.0) - Pt.nzval[kk]) <= 1e-12 * scale || (ok = false; break)
                delete!(want, c)
            end
            ok && all(v -> abs(v) <= 1e-12 * scale, values(want)) || (ok = false)
            ok || break
        end
        safe[k] = ok
    end
    B27, safe, off27
end

"""
    mfDeviceMarch(op, centre, P27, D27, Rsrc, srcVals, slotOf, sourceScale, wavelet, recNodes, steps, dt;
                  corrections, sweeps, near27, backend, T, freqs=Float64[]) -> (rec, marchTime, setupTime, …)

Same arithmetic as the CPU lumped march of run3D.jl (extrapolated start, `corrections` Richardson
corrections, near27: centre guess + `sweeps` block-Jacobi sweeps).
`freqs` (Hz): running DFT of the whole field u (deviceDFT.jl), returned as `spectrum` (NP NF, nf).
`spai` (22 Dec 2026, owner's OK; with `near27`): `(Q=SparseMatrixCSC, mask=BitVector)`, a sparse approximate
inverse for the nodes with `mask[k]` (a band around Γ, dev/cutCells/spaiPredictor.jl): rows field-major
(k + Ns (f-1)), columns point-major like the residual. These rows replace the centre guess, and the near27 sweeps
leave them unchanged (same arithmetic as `hybridPredictor` of spaiPredictor.jl).
"""
function mfDeviceMarch(op, centre, P27, D27, Rsrc, srcVals, slotOf, sourceScale, wavelet, recNodes, steps, dt;
        corrections=2, sweeps=2, near27=false, backend=KA.CPU(), T=Float64, sponge=(idx=Int[], G=Float64[]),
        freqs=Float64[], spai=nothing)
    NP, NF, Ns = op.NP, op.NF, length(op.pts)
    spai === nothing || near27 || error("device march: spai needs near27")
    NF == 3 || error("device march: NF = 3 only")
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    zer(n) = KA.zeros(backend, T, n)
    # device initialisation and compilation of the transfers (≈ 15 s on Metal, whatever the grid): like the
    # loading of the code, not part of the construction; timed apart
    tInit = @elapsed begin
        for TT in (T, Int32, UInt8)
            a = KA.allocate(backend, TT, 16); copyto!(a, ones(TT, 16)); Array(a); fill!(a, zero(TT))
            b = KA.zeros(backend, TT, 16); copyto!(b, 1, a, 1, 4); b .= a .+ b; maximum(abs, b)
        end
        _k_csr!(backend, 256); KA.synchronize(backend)
    end
    @printf("  device initialisation %.1f s\n", tInit)
    tSetup = @elapsed begin
        nq = length(op.linoff); nl = size(op.st.A, 4)
        CA = dev(T.(vec(op.st.A)))                                  # (3,3,nq,nl) = (3,3,nq,1,nl)
        CL = dev(T.(vec(op.st.L)))                                  # (3,3,nq,2,nl)
        lev = dev(Int32.(op.level)); pts = dev(Int32.(op.pts))
        inner = dev(UInt8.(op.interior)); irr = dev(UInt8.(op.irregular))
        lin = dev(Int32.(op.linoff))
        co = [dev(Int32[o[d] for o in op.cioff]) for d in 1:3]
        nx, ny, nz = Int32.(op.shape)
        E = devCSR(backend, T, op.E)
        SA = devCSRfromTransposed(backend, T, op.SA, op.irrRows)
        SL = devCSRfromTransposed(backend, T, op.SL, op.irrRows)
        # ghosts (transposed test): void rows on the device, sent back by gT (rows that receive only)
        nv = size(op.gT, 2)
        gA = devCSRfromTransposed(backend, T, op.gA, 1:nv); gL = devCSRfromTransposed(backend, T, op.gL, 1:nv)
        gRows = unique(rowvals(op.gT)); sort!(gRows)
        gT = devCSR(backend, T, op.gT[gRows, :]; rowmap=gRows); gv = zer(max(nv, 1))
        wC = dev(T.(op.wC))
        Bc = dev(T.(vec(centre.inverse_blocks)))
        if near27
            Bd = dev(T.(vec(D27.inverse_blocks)))
            if mfNear27Stencil()
                B27h, safe, off27 = near27Stencil(op, P27)
                unsafeRows = [(k - 1) * NF + e for k in findall(.!safe) for e in 1:NF]
                P = devCSR(backend, T, P27[unsafeRows, :]; rowmap=unsafeRows)
                B27 = dev(T.(vec(B27h))); mask27 = dev(UInt8.(.!safe)); ones27 = dev(ones(UInt8, Ns))
                lin27 = dev(Int32[o[1] + o[2] * op.shape[1] + o[3] * op.shape[1] * op.shape[2] for o in off27])
                co27 = [dev(Int32[o[d] for o in off27]) for d in 1:3]
                yfull = zer(NP * NF)
                @printf("  near27 as a 27-point stencil: %d of %d nodes (%.1f %%), %d rows kept in CSR\n",
                    count(safe), Ns, 100 * count(safe) / Ns, length(unsafeRows))
            else
                P = devCSR(backend, T, P27)
            end
        end
        if spai !== nothing
            bandRows = [k + (f - 1) * Ns for f in 1:NF for k in findall(spai.mask)]
            Qs = devCSR(backend, T, spai.Q[bandRows, :]; rowmap=bandRows); bandIdx = dev(Int32.(bandRows))
            kz = _k_zero_idx!(backend, 256)
            @printf("  SPAI rows on the device: %d nodes, nnz %.0f per row\n", count(spai.mask), nnz(spai.Q) / max(length(bandRows), 1))
        end
        R = devCSR(backend, T, Rsrc)
        keysRec = sort(collect(keys(recNodes)))
        Ri, Rj, Rv = Int[], Int[], Float64[]
        for (m, key) in enumerate(keysRec), c in 1:3
            lps, w = recNodes[key]
            for q in eachindex(lps); push!(Ri, 3(m - 1) + c); push!(Rj, lps[q] + (c - 1) * NP); push!(Rv, w[q]); end
        end
        Rec = devCSR(backend, T, sparse(Ri, Rj, Rv, 3 * length(keysRec), NP * NF))
        nr = Ns * NF
        ur, urm1, rhs, r, y, tmp, res, swap = zer(nr), zer(nr), zer(nr), zer(nr), zer(nr), zer(nr), zer(nr), zer(nr)
        known = zer(2 * NP * NF); kw = zer(2 * NP * NF); u = zer(NP * NF)
        dft = deviceDFT(backend, T, NP * NF, freqs, steps, dt)
        fv = zer(length(srcVals)); fvh = zeros(T, length(srcVals))
        recv = zer(3 * length(keysRec)); recvh = zeros(T, 3 * length(keysRec))
        nsp = length(sponge.idx); spI = dev(Int32.(sponge.idx)); spG = dev(T.(sponge.G)); ksp = _k_sponge!(backend, 256)
        kst = _k_stencil!(backend, 256); kbl = _k_blocks!(backend, 256); kwt = _k_weight!(backend, 256)
    end
    one_, zero_ = T(1), T(0)
    Ar!(yy, xx, α, β) = (csr!(backend, u, E, xx, one_, zero_);
        kst(yy, u, CA, lev, pts, inner, irr, lin, co[1], co[2], co[3], nx, ny, nz, Int32(NP), Int32(nq), Int32(1), T(α), T(β); ndrange=Ns);
        csr!(backend, yy, SA, u, α, β);
        nv > 0 && (csr!(backend, gv, gA, u, one_, zero_); csr!(backend, yy, gT, gv, α, one_)))
    function Lr!(yy, xx, α, β)
        kwt(kw, xx, wC, Int32(NP); ndrange=length(kw))
        kst(yy, mfCerjanVolume() ? kw : xx, CL, lev, pts, inner, irr, lin, co[1], co[2], co[3], nx, ny, nz,
            Int32(NP), Int32(nq), Int32(2), T(α), T(β); ndrange=Ns)
        csr!(backend, yy, SL, kw, α, β)
        nv > 0 && (csr!(backend, gv, gL, kw, one_, zero_); csr!(backend, yy, gT, gv, α, one_))
    end
    function Q!(yy, rr)
        kbl(yy, Bc, rr, Int32(Ns); ndrange=Ns)
        near27 || return yy
        spai === nothing || csr!(backend, yy, Qs, rr, one_, zero_)       # SPAI rows in the band
        for _ in 1:sweeps
            res .= rr
            if mfNear27Stencil()                                          # res -= P27 y: stencil + CSR rows
                csr!(backend, yfull, E, yy, one_, zero_)
                kst(res, yfull, B27, lev, pts, ones27, mask27, lin27, co27[1], co27[2], co27[3], nx, ny, nz,
                    Int32(NP), Int32(27), Int32(1), -one_, one_; ndrange=Ns)
            end
            csr!(backend, res, P, yy, -one_, one_)        # res = r - P27 y
            kbl(tmp, Bd, res, Int32(Ns); ndrange=Ns)
            spai === nothing || isempty(bandRows) || kz(tmp, bandIdx; ndrange=length(bandRows))   # band values kept
            yy .+= tmp
        end
        yy
    end
    rec = Dict(k => zeros(3, steps + 1) for k in keysRec)
    # 18 Dec 2026 (profiling: the kernels took 3 ms of a 31 ms step, the rest was waiting for the host):
    # source values of all steps uploaded once, receiver values kept on the device and read back at the
    # end, so that no step waits for the host (except the blow-up check, 20 times per run)
    nfv = length(fvh); nrc = length(recvh)
    fAll = zeros(T, nfv * steps)
    for nstep in 1:steps, q in 1:nfv
        fAll[(nstep - 1) * nfv + q] = T(sourceScale * srcVals[q] * wavelet((nstep - 3 + slotOf[q]) * dt))
    end
    fAllD = dev(fAll); recAll = zer(nrc * steps)
    # warm-up: compile every kernel and broadcast once (all fields are zero, so nothing changes);
    # the compilation is not part of the march, as for the CPU code
    tWarm = @elapsed begin
        Lr!(rhs, known, -one_, zero_); csr!(backend, rhs, R, fv, one_, one_)
        swap .= ur; ur .= 2 .* ur .- urm1; urm1 .= swap
        Ar!(r, ur, one_, zero_); r .= rhs .- r; Q!(y, r); ur .+= y
        nsp > 0 && ksp(ur, urm1, spI, spG, Int32(Ns), Int32(nsp); ndrange=NF * nsp)
        csr!(backend, u, E, ur, one_, zero_); maximum(abs, u)
        copyto!(view(known, 1:NP*NF), view(known, NP*NF+1:2NP*NF)); copyto!(view(known, NP*NF+1:2NP*NF), u)
        csr!(backend, recv, Rec, u, one_, zero_); copyto!(recAll, 1, recv, 1, nrc); copyto!(fv, 1, fAllD, 1, nfv)
        KA.synchronize(backend)
    end
    @printf("  device warm-up (compilation) %.1f s\n", tWarm)
    KA.synchronize(backend)
    t0 = time()
    for nstep in 1:steps
        copyto!(fv, 1, fAllD, (nstep - 1) * nfv + 1, nfv)
        Lr!(rhs, known, -one_, zero_)
        csr!(backend, rhs, R, fv, one_, one_)
        swap .= ur; ur .= 2 .* ur .- urm1; urm1 .= swap            # extrapolated start
        for _ in 1:corrections
            Ar!(r, ur, one_, zero_); r .= rhs .- r
            Q!(y, r); ur .+= y
        end
        nsp > 0 && ksp(ur, urm1, spI, spG, Int32(Ns), Int32(nsp); ndrange=NF * nsp)   # urm1 = u^n here
        csr!(backend, u, E, ur, one_, zero_)
        if nstep % max(1, steps ÷ 20) == 0
            amp = Float64(maximum(abs, u))
            (!isfinite(amp) || amp > 1e8) && error("device march: blow-up at step $nstep")
            @printf("  step %5d / %d  max|u| %.2e  (%.1f s)\n", nstep, steps, amp, time() - t0); flush(stdout)
        end
        copyto!(view(known, 1:NP*NF), view(known, NP*NF+1:2NP*NF))
        copyto!(view(known, NP*NF+1:2NP*NF), u)
        csr!(backend, recv, Rec, u, one_, zero_)
        copyto!(recAll, (nstep - 1) * nrc + 1, recv, 1, nrc)
        dftAccumulate!(backend, dft, u, 0, nstep)
    end
    recH = Array(recAll)
    KA.synchronize(backend)
    marchTime = time() - t0
    for nstep in 1:steps, (m, key) in enumerate(keysRec), c in 1:3
        rec[key][c, nstep+1] = Float64(recH[(nstep - 1) * nrc + 3(m - 1) + c])
    end
    if get(ENV, "FLEXOPT_GPU_PROFILE", "0") == "1"      # time of each operation (synchronised, 30 repetitions)
        tm(f) = (f(); KA.synchronize(backend); t = time(); for _ in 1:30; f(); end; KA.synchronize(backend); (time() - t) / 30 * 1e3)
        @printf("  PROFILE (ms per call): E %.2f | A_r stencil %.2f | A_r cut rows %.2f | L_r %.2f | centre blocks %.2f\n",
            tm(() -> csr!(backend, u, E, ur, one_, zero_)),
            tm(() -> kst(r, u, CA, lev, pts, inner, irr, lin, co[1], co[2], co[3], nx, ny, nz, Int32(NP), Int32(nq), Int32(1), one_, zero_; ndrange=Ns)),
            tm(() -> csr!(backend, r, SA, u, one_, one_)), tm(() -> Lr!(rhs, known, -one_, zero_)),
            tm(() -> kbl(y, Bc, r, Int32(Ns); ndrange=Ns)))
        if near27
            @printf("  PROFILE near27 (ms per sweep part): stencil %.2f | CSR rows %.2f | vectors %.2f\n",
                mfNear27Stencil() ? tm(() -> kst(res, yfull, B27, lev, pts, ones27, mask27, lin27, co27[1], co27[2], co27[3], nx, ny, nz,
                    Int32(NP), Int32(27), Int32(1), -one_, one_; ndrange=Ns)) : 0.0,
                tm(() -> csr!(backend, res, P, y, -one_, one_)), tm(() -> (res .= r; y .+= tmp)))
        end
        @printf("  PROFILE per step: %.2f ms (march %.1f s / %d steps)\n", 1e3 * marchTime / steps, marchTime, steps)
    end
    (rec=rec, marchTime=marchTime, setupTime=tSetup, initTime=tInit, spectrum=dftResult(dft), freqs=dft.freqs)
end
