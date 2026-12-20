# src/numSolvers/matrixFree/deviceDFT.jl  (Claude, 20 Dec 2026; owner: "Oui pour Fourier")
#
# Running discrete Fourier transform of the whole field during a device time march: the frequency-
# domain wavefield at a few chosen frequencies from ONE time-domain run per source, without any
# factorisation (the alternative to LU for 3-D boxes; see README.md).
#   U(f_q) = Σ_{n=1}^{Nt} u^n e^{-i 2π f_q t_n} Δt,   t_n = n Δt   (u^0 = 0; convention e^{-iωt})
# Kept on the device as two real arrays (Metal has no complex kernels), accumulated in the march type;
# the phases are computed in Float64 on the host. Cost per step: one kernel over n × nf entries.
using KernelAbstractions

@kernel function _k_dft!(re, im, @Const(u), off::Int32, @Const(cs), @Const(sn), base::Int32, n::Int32)
    i = @index(Global)
    @inbounds begin
        j = (i - Int32(1)) % n + Int32(1); q = (i - Int32(1)) ÷ n + Int32(1)
        v = u[off+j]
        re[i] += cs[base+q] * v
        im[i] += sn[base+q] * v
    end
end

struct DeviceDFT{A}
    re::A; im::A; cs::A; sn::A
    n::Int; freqs::Vector{Float64}
end

"Running DFT of a field of length `n` at `freqs` (Hz) over the steps 1…Nt of size `dt`."
function deviceDFT(backend, FT, n::Integer, freqs::AbstractVector{<:Real}, Nt::Integer, dt::Real)
    nf = length(freqs)
    cs = zeros(FT, nf * Nt); sn = zeros(FT, nf * Nt)
    for s in 1:Nt, q in 1:nf
        φ = 2π * Float64(freqs[q]) * s * Float64(dt)
        cs[(s - 1) * nf + q] = FT(cos(φ) * dt); sn[(s - 1) * nf + q] = FT(-sin(φ) * dt)
    end
    dev(v) = (a = KernelAbstractions.allocate(backend, FT, length(v)); copyto!(a, v); a)
    DeviceDFT(KernelAbstractions.zeros(backend, FT, n * nf), KernelAbstractions.zeros(backend, FT, n * nf),
        dev(cs), dev(sn), Int(n), Float64.(collect(freqs)))
end

"Adds step `step` of the field `u[off+1 : off+n]` (device array) to the transform."
function dftAccumulate!(backend, D::DeviceDFT, u, off::Integer, step::Integer)
    nf = length(D.freqs)
    nf == 0 && return D
    _k_dft!(backend, 256)(D.re, D.im, u, Int32(off), D.cs, D.sn, Int32(nf * (step - 1)), Int32(D.n); ndrange=D.n * nf)
    D
end

dftReset!(D::DeviceDFT) = (fill!(D.re, 0); fill!(D.im, 0); D)

"The transform as an (n, nf) ComplexF64 matrix on the host."
dftResult(D::DeviceDFT) = isempty(D.freqs) ? zeros(ComplexF64, D.n, 0) :
    reshape(complex.(Float64.(Array(D.re)), Float64.(Array(D.im))), D.n, length(D.freqs))
