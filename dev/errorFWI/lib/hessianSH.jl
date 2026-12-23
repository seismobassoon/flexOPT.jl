# JᵀJ from one march per source and one adjoint march per receiver (instead of one linearised march per parameter and per source).
# The march is invariant in time, so the adjoint field of an impulse at the last sample gives those of all the other samples by a shift. With
# X̂(z) = Σ_t X(t) z^t, z = exp(-α - iω):   Ĵ_k(r, s; z) = z Σ_i λ̂_i(r; z) [(dA₊^k / z + dA₀^k + z dA₋^k) û(s; z)]_i.
#   exact:       period 2 nt, all frequencies, α = 0 (no wrap-around: same J as the linearised marches to rounding);
#   band-limited: period ≈ nt, frequencies up to fmax, damping α against the wrap-around (α t undone at the end).
struct Freqs; z::Vector{ComplexF64}; w::Vector{Float64}; P::Int; α::Float64; end
exactFreqs(nt) = (P = 2nt; Freqs([cispi(-2k / P) for k in 0:nt], [k in (0, nt) ? 1.0 : 2.0 for k in 0:nt], P, 0.0))
bandFreqs(nt, dt, fmax; pad=1.25, damp=log(1e3)) = (P = ceil(Int, pad * nt); α = damp / P; n = ceil(Int, fmax * P * dt); Freqs([exp(-α) * cispi(-2k / P) for k in 0:n], [k == 0 ? 1.0 : 2.0 for k in 0:n], P, α))
transformAt(U, times, F::Freqs) = (E = [z^t for t in times, z in F.z]; complex.(U * real.(E), U * imag.(E)))
"Û per source and λ̂ per receiver (reversed time), each nfree × nfreq."
receiverField(T, i, F) = (r = zeros(1, T.nt); r[1, end] = 1.0; transformAt(adjointStore(T, r, [i]), T.nt-2:-1:-1, F))   # λ(n) of the impulse at nt is the response at lag nt-1-n; column nt is zero
sourceField(T, f, ir, F) = transformAt(forwardStore(T, f, ir)[2], 1:T.nt, F)
"J[(r,s) , k, frequency] for all the sources and receivers."
function jacobianHat(dAs, Us, Ls, F::Freqs, K)
    ns, nr = length(Us), length(Ls); J = zeros(ComplexF64, nr, ns, K, length(F.z)); n = size(Us[1], 1)
    Threads.@threads for q in eachindex(F.z)
        z = F.z[q]; U = reduce(hcat, [u[:, q] for u in Us]); L = permutedims(reduce(hcat, [l[:, q] for l in Ls]))
        for ((a, b, c), own) in dAs; M = permutedims((a * U) ./ z .+ b * U .+ z .* (c * U)); for i in 1:n; k = own[i]; k == 0 && continue; @inbounds for s in 1:ns; m = z * M[s, i]; m == 0 && continue; @simd for r in 1:nr; J[r, s, k, q] += L[r, i] * m; end; end; end; end
    end
    return J
end
"Time traces of J at the samples ts: nr × ns × length(ts) rows, K columns."
function jacobianTime(J, F::Freqs, ts)
    nr, ns, K, nq = size(J); E = [F.w[q] * exp(F.α * t) * cispi(2(q - 1) * t / F.P) / F.P for q in 1:nq, t in ts]; out = zeros(nr * ns, length(ts), K)
    for k in 1:K; A = reshape(view(J, :, :, k, :), nr * ns, nq); out[:, :, k] = real(A) * real(E) .- imag(A) * imag(E); end
    return reshape(out, :, K)
end
