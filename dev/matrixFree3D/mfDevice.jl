# dev/matrixFree3D/mfDevice.jl  (Claude, 18 Dec 2026; owner: "CSCS en aura besoin")
#
# The lumped march of dev/cutCells/run3D.jl with the matrix-free operators of mfOperator.jl, run
# entirely on a KernelAbstractions device: Metal (Apple GPU, Float32 only), CUDA (CSCS, Float64),
# or the KA CPU backend (Float64, to check the kernels against the threaded CPU march).
#   ENV FLEXOPT_GPU = cpu | metal | cuda,  FLEXOPT_GPU_FLOAT = 32 | 64 (default 64, 32 on Metal)
# Kernels: stencil rows (A_r, L_r), CSR rows (E, irregular rows, near27, source, receivers),
# 3×3 inverse blocks (predictors). Per step only the source values (≤ 9 × source points) go to
# the device and the receiver values (3 × receivers) come back.
using KernelAbstractions
const KA = KernelAbstractions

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
    mfDeviceMarch(op, centre, P27, D27, Rsrc, srcVals, slotOf, sourceScale, wavelet, recNodes, steps, dt;
                  corrections, sweeps, near27, backend, T) -> (rec, marchTime, setupTime)

Same arithmetic as the CPU lumped march of run3D.jl (extrapolated start, `corrections` Richardson
corrections, near27: centre guess + `sweeps` block-Jacobi sweeps).
"""
function mfDeviceMarch(op, centre, P27, D27, Rsrc, srcVals, slotOf, sourceScale, wavelet, recNodes, steps, dt;
        corrections=2, sweeps=2, near27=false, backend=KA.CPU(), T=Float64)
    NP, NF, Ns = op.NP, op.NF, length(op.pts)
    NF == 3 || error("device march: NF = 3 only")
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    zer(n) = KA.zeros(backend, T, n)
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
        wC = dev(T.(op.wC))
        Bc = dev(T.(vec(centre.inverse_blocks)))
        if near27
            P = devCSR(backend, T, P27); Bd = dev(T.(vec(D27.inverse_blocks)))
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
        fv = zer(length(srcVals)); fvh = zeros(T, length(srcVals))
        recv = zer(3 * length(keysRec)); recvh = zeros(T, 3 * length(keysRec))
        kst = _k_stencil!(backend, 256); kbl = _k_blocks!(backend, 256); kwt = _k_weight!(backend, 256)
    end
    one_, zero_ = T(1), T(0)
    Ar!(yy, xx, α, β) = (csr!(backend, u, E, xx, one_, zero_);
        kst(yy, u, CA, lev, pts, inner, irr, lin, co[1], co[2], co[3], nx, ny, nz, Int32(NP), Int32(nq), Int32(1), T(α), T(β); ndrange=Ns);
        csr!(backend, yy, SA, u, α, β))
    function Lr!(yy, xx, α, β)
        kwt(kw, xx, wC, Int32(NP); ndrange=length(kw))
        kst(yy, MF_CERJAN_VOLUME ? kw : xx, CL, lev, pts, inner, irr, lin, co[1], co[2], co[3], nx, ny, nz,
            Int32(NP), Int32(nq), Int32(2), T(α), T(β); ndrange=Ns)
        csr!(backend, yy, SL, kw, α, β)
    end
    function Q!(yy, rr)
        kbl(yy, Bc, rr, Int32(Ns); ndrange=Ns)
        near27 || return yy
        for _ in 1:sweeps
            res .= rr; csr!(backend, res, P, yy, -one_, one_)        # res = r - P27 y
            kbl(tmp, Bd, res, Int32(Ns); ndrange=Ns); yy .+= tmp
        end
        yy
    end
    rec = Dict(k => zeros(3, steps + 1) for k in keysRec)
    KA.synchronize(backend)
    t0 = time()
    for nstep in 1:steps
        for q in eachindex(fvh)
            fvh[q] = T(sourceScale * srcVals[q] * wavelet((nstep - 3 + slotOf[q]) * dt))
        end
        copyto!(fv, fvh)
        Lr!(rhs, known, -one_, zero_)
        csr!(backend, rhs, R, fv, one_, one_)
        swap .= ur; ur .= 2 .* ur .- urm1; urm1 .= swap            # extrapolated start
        for _ in 1:corrections
            Ar!(r, ur, one_, zero_); r .= rhs .- r
            Q!(y, r); ur .+= y
        end
        csr!(backend, u, E, ur, one_, zero_)
        if nstep % max(1, steps ÷ 20) == 0
            amp = Float64(maximum(abs, u))
            (!isfinite(amp) || amp > 1e8) && error("device march: blow-up at step $nstep")
            @printf("  step %5d / %d  max|u| %.2e  (%.1f s)\n", nstep, steps, amp, time() - t0); flush(stdout)
        end
        copyto!(view(known, 1:NP*NF), view(known, NP*NF+1:2NP*NF))
        copyto!(view(known, NP*NF+1:2NP*NF), u)
        csr!(backend, recv, Rec, u, one_, zero_)
        copyto!(recvh, recv)
        for (m, key) in enumerate(keysRec), c in 1:3
            rec[key][c, nstep+1] = recvh[3(m - 1) + c]
        end
    end
    KA.synchronize(backend)
    marchTime = time() - t0
    (rec=rec, marchTime=marchTime, setupTime=tSetup)
end
