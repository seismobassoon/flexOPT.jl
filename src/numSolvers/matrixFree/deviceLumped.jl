# src/numSolvers/matrixFree/deviceLumped.jl  (Claude, 20 Dec 2026; owner: "2-D sur GPU: oui")
#
# The condensed lumped predictor-corrector march (dev/stencilKernel/lumpedMarch.jl, any dimension)
# on a KernelAbstractions device (CPU threads, Metal, CUDA), with the ASSEMBLED condensed matrices:
#   A_r u_r = -L_r u_known + R_r f,   u = E u_r,
#   u_r ← 2u_r^n − u_r^{n−1}, then k corrections u_r += P (b − A_r u_r) [+ near-predictor sweeps].
# Every operator is a CSR product on the device; the source values of all steps are uploaded once,
# the requested snapshots stay on the device until the end of the march (no per-step host sync).
# Same arithmetic as the CPU march (to round-off; Float32 on Metal).

# y[i] = α Σ_k nz[k] x[off + col[k]] + β y[i]
@kernel function _k_csr_off!(y, @Const(rowptr), @Const(colval), @Const(nzval), @Const(x), off::Int32, α, β)
    i = @index(Global)
    T = eltype(y)
    s = zero(T)
    @inbounds for kk in rowptr[i]:rowptr[i+1]-Int32(1)
        s += nzval[kk] * x[off+colval[kk]]
    end
    @inbounds y[i] = β == zero(T) ? α * s : α * s + β * y[i]
end

# sol[p + Ns (f-1)] = Σ_e B[f, e, p] rhs[e + NF (p-1)]   (point-major rows, field-major unknowns)
@kernel function _k_blocksNF!(sol, @Const(B), @Const(rhs), Ns::Int32, NF::Int32)
    p = @index(Global)
    @inbounds for f in Int32(1):NF
        s = zero(eltype(sol))
        for e in Int32(1):NF
            s += B[f+NF*(e-Int32(1))+NF*NF*(p-Int32(1))] * rhs[e+NF*(p-Int32(1))]
        end
        sol[p+Ns*(f-Int32(1))] = s
    end
end

# fused kernels (fewer launches per step; 20 Dec 2026)
# rhs[i] = -Σ L[i,:] known + Σ R[i,:] vals[off + :]
@kernel function _k_rhs!(rhs, @Const(lp), @Const(lc), @Const(lv), @Const(known), @Const(rp), @Const(rc), @Const(rv), @Const(vals), off::Int32)
    i = @index(Global)
    s = zero(eltype(rhs))
    @inbounds for kk in lp[i]:lp[i+1]-Int32(1)
        s -= lv[kk] * known[lc[kk]]
    end
    @inbounds for kk in rp[i]:rp[i+1]-Int32(1)
        s += rv[kk] * vals[off+rc[kk]]
    end
    @inbounds rhs[i] = s
end
# r[i] = b[i] - Σ A[i,:] x
@kernel function _k_res!(r, @Const(ap), @Const(ac), @Const(av), @Const(x), @Const(b))
    i = @index(Global)
    s = zero(eltype(r))
    @inbounds for kk in ap[i]:ap[i+1]-Int32(1)
        s += av[kk] * x[ac[kk]]
    end
    @inbounds r[i] = b[i] - s
end
# y[yoff + i] = Σ M[i,:] x
@kernel function _k_csr_out!(y, yoff::Int32, @Const(mp), @Const(mc), @Const(mv), @Const(x))
    i = @index(Global)
    s = zero(eltype(y))
    @inbounds for kk in mp[i]:mp[i+1]-Int32(1)
        s += mv[kk] * x[mc[kk]]
    end
    @inbounds y[yoff+i] = s
end
# t = ur; ur = 2ur − urm1; urm1 = t
@kernel function _k_extrap!(ur, urm1)
    i = @index(Global)
    @inbounds begin
        t = ur[i]; ur[i] = 2 * t - urm1[i]; urm1[i] = t
    end
end
# sol (+)= blocks(B) rhs   (add = 1: sol += …)
@kernel function _k_blocksNFadd!(sol, @Const(B), @Const(rhs), Ns::Int32, NF::Int32, add::Int32)
    p = @index(Global)
    @inbounds for f in Int32(1):NF
        s = zero(eltype(sol))
        for e in Int32(1):NF
            s += B[f+NF*(e-Int32(1))+NF*NF*(p-Int32(1))] * rhs[e+NF*(p-Int32(1))]
        end
        j = p + Ns * (f - Int32(1))
        sol[j] = add == Int32(1) ? sol[j] + s : s
    end
end
@kernel function _k_axpy1!(y, @Const(x))
    i = @index(Global)
    @inbounds y[i] += x[i]
end

struct DevCSRo{V,VI}
    rowptr::VI; colval::VI; nzval::V; n::Int
end
function _devCSRo(backend, T, M::SparseMatrixCSC)
    Mt = sparse(transpose(M))
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    DevCSRo(dev(Int32.(Mt.colptr)), dev(Int32.(Mt.rowval)), dev(T.(Mt.nzval)), size(M, 1))
end
function _csro!(backend, y, M::DevCSRo, x, α, β; off=0)
    M.n == 0 && return y
    _k_csr_off!(backend, 256)(y, M.rowptr, M.colval, M.nzval, x, Int32(off), eltype(y)(α), eltype(y)(β); ndrange=M.n)
    y
end

"""
    deviceCondensedMarch(Ar, Lr, Rr, E, P, near, sourceFull, Nt, dt; NP, NF, Ns, T, output_stride,
                         corrections=2, sweeps=1, backend=KA.CPU(), FT=Float64, freqs=Float64[])
        -> (; snapshots, times, stored_steps, marchTime, setupTime, initTime, finite, spectrum, freqs)

`P`, `near.D`: inverse lumped blocks (NF, NF, Ns); `near === nothing` without the near predictor,
otherwise `near = (Pn=..., D=...)`. `sourceFull`: (NforcePoints, NForceField, Nt + T − 1).
`snapshots`: (NP NF, number of stored steps), the field u = E u_r after the requested steps
(output_stride and Nt), the initial zero field first.
`freqs` (Hz): running DFT of the whole field u during the march (deviceDFT.jl), returned as
`spectrum` (NP NF, length(freqs)), U(f) = Σ_n u^n e^{-i2πf nΔt} Δt.
"""
function deviceCondensedMarch(Ar::SparseMatrixCSC, Lr::SparseMatrixCSC, Rr::SparseMatrixCSC, E::SparseMatrixCSC,
        P::AbstractArray{<:Real,3}, near, sourceFull::AbstractArray{<:Real,3}, Nt::Integer, dt::Real;
        NP::Integer, NF::Integer, Ns::Integer, T::Integer, output_stride::Integer=1,
        corrections::Integer=2, sweeps::Integer=1, backend=KA.CPU(), FT=Float64, freqs=Float64[])
    dev(v) = (a = KA.allocate(backend, eltype(v), length(v)); copyto!(a, v); a)
    zer(n) = KA.zeros(backend, FT, n)
    # device initialisation (not counted, as in mfDeviceMarch)
    initTime = @elapsed begin
        a = dev(ones(FT, 16)); b = zer(16); b .= a .+ b; Array(b)
        KA.synchronize(backend)
    end
    setupTime = @elapsed begin
        nr = Ns * NF
        dA = _devCSRo(backend, FT, Ar); dL = _devCSRo(backend, FT, Lr); dE = _devCSRo(backend, FT, E)
        # source: only the columns of R_r that see a non-zero source value, all steps uploaded once
        NFP, NFF = size(sourceFull, 1), size(sourceFull, 2)
        active = [(p, f) for f in 1:NFF for p in 1:NFP if any(!iszero, @view sourceFull[p, f, :])]
        cols = [p + NFP * (f - 1) + NFP * NFF * (τ - 1) for τ in 1:T for (p, f) in active]
        dR = _devCSRo(backend, FT, Rr[:, cols])
        nc = length(cols)
        vals = zeros(FT, nc, Nt)
        for step in 1:Nt, (k, c) in enumerate(cols)
            τ = (c - 1) ÷ (NFP * NFF) + 1; pf = (c - 1) % (NFP * NFF); f = pf ÷ NFP + 1; p = pf % NFP + 1
            vals[k, step] = sourceFull[p, f, step + τ - 1]
        end
        dvals = dev(vec(vals))
        dP = dev(FT.(vec(P)))
        useNear = near !== nothing
        if useNear
            dPn = _devCSRo(backend, FT, near.Pn); dD = dev(FT.(vec(near.D)))
            resN = zer(nr); tmpN = zer(nr)
        end
        ur = zer(nr); urm1 = zer(nr); rhs = zer(nr); r = zer(nr); y = zer(nr)
        nk = NP * NF
        known = zer(nk * (T - 1))
        requested = sort(unique(vcat(collect(output_stride:output_stride:Nt), Nt)))
        slot = zeros(Int, Nt); slot[requested] .= 1:length(requested)
        hist = zer(nk * (length(requested) + 1))
        dft = deviceDFT(backend, FT, nk, freqs, Nt, dt)
        KA.synchronize(backend)
    end
    function step!(step)
        _k_rhs!(backend, 256)(rhs, dL.rowptr, dL.colval, dL.nzval, known, dR.rowptr, dR.colval, dR.nzval, dvals,
            Int32(nc * (step - 1)); ndrange=nr)
        _k_extrap!(backend, 256)(ur, urm1; ndrange=nr)
        for _ in 1:corrections
            _k_res!(backend, 256)(r, dA.rowptr, dA.colval, dA.nzval, ur, rhs; ndrange=nr)
            if useNear
                _k_blocksNFadd!(backend, 256)(y, dP, r, Int32(Ns), Int32(NF), Int32(0); ndrange=Ns)
                for _ in 1:sweeps
                    _k_res!(backend, 256)(resN, dPn.rowptr, dPn.colval, dPn.nzval, y, r; ndrange=nr)
                    _k_blocksNFadd!(backend, 256)(y, dD, resN, Int32(Ns), Int32(NF), Int32(1); ndrange=Ns)
                end
                _k_axpy1!(backend, 256)(ur, y; ndrange=nr)
            else
                _k_blocksNFadd!(backend, 256)(ur, dP, r, Int32(Ns), Int32(NF), Int32(1); ndrange=Ns)
            end
        end
        # known = [u^{n-T+2}, …, u^{n+1}]: shift, then u^{n+1} = E u_r written in the last slot
        T > 2 && copyto!(known, 1, known, nk + 1, nk * (T - 2))
        last = nk * (T - 2)
        _k_csr_out!(backend, 256)(known, Int32(last), dE.rowptr, dE.colval, dE.nzval, ur; ndrange=nk)
        slot[step] > 0 && copyto!(hist, nk * slot[step] + 1, known, last + 1, nk)
        dftAccumulate!(backend, dft, known, last, step)
        return nothing
    end
    # warm-up (compilation) on the zero fields, then reset
    warm = @elapsed begin
        step!(1); KA.synchronize(backend)
        fill!(ur, zero(FT)); fill!(urm1, zero(FT)); fill!(known, zero(FT)); fill!(hist, zero(FT))
        dftReset!(dft)
        KA.synchronize(backend)
    end
    @printf("  device warm-up (compilation) %.1f s\n", warm)
    marchTime = @elapsed begin
        for s in 1:Nt
            step!(s)
        end
        KA.synchronize(backend)
    end
    snapshots = reshape(Float64.(Array(hist)), nk, length(requested) + 1)
    finite = all(isfinite, snapshots)
    times = vcat(0.0, requested .* Float64(dt))
    (; snapshots, times, stored_steps=vcat(0, requested), marchTime, setupTime, initTime, finite,
       spectrum=dftResult(dft), freqs=dft.freqs)
end
