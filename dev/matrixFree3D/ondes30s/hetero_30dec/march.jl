# dev/matrixFree3D/hetero/march.jl  (Claude, 22 Dec 2026)
# Lumped march (extrapolated start, 2 Richardson corrections, velocity sponge) for a material varying in x, y, z.
#
# Same arithmetic as mfDeviceMarch, reorganised. With A = M + K₊ (future level), L = (M + K₋, -2M + K₀), K₊ = K₋:
#   x0 = 2uⁿ - uⁿ⁻¹            r0 = f - A x0 - L u = f - Ks uⁿ,   Ks = K₊ + K₋ + K₀   (the mass cancels)
#   y0 = Q r0, x1 = x0 + y0     r1 = r0 - A y0
#   x2 = x1 + Q r1
# so a step is TWO stencil products (Ks uⁿ and A y0) instead of the four level products of L (2 levels) and 2 × A.
# Centre predictor: Q = 1/ρ̄, ρ̄ = row sum of M (K of a constant = 0); r is not stored: Q r1 = y0 - Q A y0.
# near27 (OPT5): Q r = centre guess + `sweeps` block-Jacobi sweeps with P27, here of the LOCAL uniform material
# (value at the node), whose diagonal block is a scalar; it is only the approximate inverse, the operator is complete.
include("hetero.jl")

@inline sponge1(i, n, P, d, lo, hi) = (a = max(lo ? P + 1 - i : 0, hi ? i - (n - P) : 0, 0); d * a * a)
@inline function spongeG(i, j, k, n::NTuple{3,Int32}, P::Int32, d::T) where {T}
    # a side shorter than 2P has no sponge (periodic plane-wave columns)
    s = (n[1] > 2P ? sponge1(i, n[1], P, one(P), true, true) : zero(P)) + (n[2] > 2P ? sponge1(j, n[2], P, one(P), true, true) : zero(P)) +
        sponge1(k, n[3], P, one(P), true, true)
    s == 0 ? one(T) : exp(-d * T(s))
end
# y = -(Ks u) / ρ̄                                                     (centre)
@kernel function k_first!(y, @Const(u), @Const(m), @Const(ri), f::F, h::Int32, nx::Int32, nxy::Int32) where {F}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); a1, a2, a3 = f(u, m, p, nx, nxy); q = Int32(3) * (p - Int32(1))
    @inbounds begin; w = ri[p]; y[q+Int32(1)] = -a1 * w; y[q+Int32(2)] = -a2 * w; y[q+Int32(3)] = -a3 * w; end
end
# uⁿ⁻¹ <- uⁿ + G (2uⁿ - uⁿ⁻¹ + 2y - (A y)/ρ̄ - uⁿ)                      (centre)
@kernel function k_second!(um, @Const(u), @Const(y), @Const(m), @Const(ri), f::F, h::Int32, nx::Int32, nxy::Int32,
        n::NTuple{3,Int32}, P::Int32, d) where {F}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); a = f(y, m, p, nx, nxy); q = Int32(3) * (p - Int32(1))
    G = spongeG(Int32(i), Int32(j), Int32(k), n, P, d); T = eltype(um)
    @inbounds begin
        w = ri[p]
        um[q+Int32(1)] = u[q+Int32(1)] + G * (u[q+Int32(1)] - um[q+Int32(1)] + T(2) * y[q+Int32(1)] - a[1] * w)
        um[q+Int32(2)] = u[q+Int32(2)] + G * (u[q+Int32(2)] - um[q+Int32(2)] + T(2) * y[q+Int32(2)] - a[2] * w)
        um[q+Int32(3)] = u[q+Int32(3)] + G * (u[q+Int32(3)] - um[q+Int32(3)] + T(2) * y[q+Int32(3)] - a[3] * w)
    end
end
# near27: r = α r - row(x), z = r / ρ̄
@kernel function k_resid!(r, z, @Const(x), @Const(m), @Const(ri), f::F, α, h::Int32, nx::Int32, nxy::Int32) where {F}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); a = f(x, m, p, nx, nxy); q = Int32(3) * (p - Int32(1))
    @inbounds begin
        w = ri[p]
        b1 = α * r[q+Int32(1)] - a[1]; b2 = α * r[q+Int32(2)] - a[2]; b3 = α * r[q+Int32(3)] - a[3]
        r[q+Int32(1)] = b1; r[q+Int32(2)] = b2; r[q+Int32(3)] = b3
        z[q+Int32(1)] = b1 * w; z[q+Int32(2)] = b2 * w; z[q+Int32(3)] = b3 * w
    end
end
# block-Jacobi sweep: z2 = z + (r - P27 z)/D,  D = d1 ρ + d2 λ + d3 μ
@kernel function k_sweep!(z2, @Const(z), @Const(r), @Const(m), f::F, d1, d2, d3, h::Int32, nx::Int32, nxy::Int32) where {F}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); a = f(z, m, p, nx, nxy); q = Int32(3) * (p - Int32(1))
    @inbounds begin
        w = inv(d1 * m[q+Int32(1)] + d2 * m[q+Int32(2)] + d3 * m[q+Int32(3)])
        z2[q+Int32(1)] = z[q+Int32(1)] + (r[q+Int32(1)] - a[1]) * w
        z2[q+Int32(2)] = z[q+Int32(2)] + (r[q+Int32(2)] - a[2]) * w
        z2[q+Int32(3)] = z[q+Int32(3)] + (r[q+Int32(3)] - a[3]) * w
    end
end
# um = 2u - um + z   |   um = u + G (um + z - u)
@kernel function k_x1!(um, @Const(u), @Const(z))
    q = @index(Global); @inbounds um[q] = eltype(um)(2) * u[q] - um[q] + z[q]
end
@kernel function k_x2!(um, @Const(u), @Const(z), h::Int32, nx::Int32, nxy::Int32, n::NTuple{3,Int32}, P::Int32, d)
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); q = Int32(3) * (p - Int32(1)); G = spongeG(Int32(i), Int32(j), Int32(k), n, P, d)
    @inbounds for c in Int32(1):Int32(3); um[q+c] = u[q+c] + G * (um[q+c] + z[q+c] - u[q+c]); end
end
# source: y[idx] += s (V w)   (V: 3 time slots per entry); receivers: rec[slot] = u[idx]
@kernel function k_source!(y, @Const(idx), @Const(V), w1, w2, w3)
    i = @index(Global); @inbounds y[idx[i]] += V[1, i] * w1 + V[2, i] * w2 + V[3, i] * w3
end
@kernel function k_receive!(rec, @Const(u), @Const(idx), s::Int32)
    i = @index(Global); @inbounds rec[i, s] = u[idx[i]]
end

# attenuation: g = K_dev[μ/Q] uⁿ;  ζ_l <- a_l ζ_l + b_l g  (b_l = (1-a_l) y_l);  force += Σ ζ_l  (z: also the centre guess)
@kernel function k_memory!(r, z, ζ, @Const(u), @Const(mq), @Const(ri), f::F, a::NTuple{3,T}, b::NTuple{3,T}, h::Int32, nx::Int32, nxy::Int32, ::Val{BOTH}) where {F,T,BOTH}
    i, j, k = @index(Global, NTuple)
    p = padIndex(i, j, k, h, nx, nxy); g = f(u, mq, p, nx, nxy); q = Int32(3) * (p - Int32(1)); s = Int32(9) * (p - Int32(1))
    @inbounds begin
        w = ri[p]
        Base.Cartesian.@nexprs 3 c -> begin
            Base.Cartesian.@nexprs 3 l -> (v_l = a[l] * ζ[s+Int32(3)*(Int32(l)-Int32(1))+Int32(c)] + b[l] * g[c]; ζ[s+Int32(3)*(Int32(l)-Int32(1))+Int32(c)] = v_l)
            t = v_1 + v_2 + v_3
            if BOTH; r[q+Int32(c)] += t; z[q+Int32(c)] += t * w; else r[q+Int32(c)] += t * w; end
        end
    end
end
# periodic halo in x and y (plane-wave tests)
@kernel function k_wrap!(u, h::Int32, n1::Int32, n2::Int32, nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple)
    ii = mod(Int32(i) - h - Int32(1), n1) + h + Int32(1); jj = mod(Int32(j) - h - Int32(1), n2) + h + Int32(1)
    if ii != i || jj != j
        p = Int32(i) + (Int32(j) - Int32(1)) * nx + (Int32(k) - Int32(1)) * nxy; q = ii + (jj - Int32(1)) * nx + (Int32(k) - Int32(1)) * nxy
        @inbounds for c in Int32(1):Int32(3); u[Int32(3)*(p-Int32(1))+c] = u[Int32(3)*(q-Int32(1))+c]; end
    end
end
"Relaxation weights y_l (Σ over l of the DISCRETE recursion gives 1/Q = 1/Q0 in the band): θ = ω Δt."
function relaxation(θband; nl=3)
    θl = exp.(range(log(θband[1]), log(θband[2]), nl)); a = exp.(-θl); θ = exp.(range(log(θband[1]), log(θband[2]), 60))
    G = [-imag((1 - a[l]) / (1 - a[l] * cis(-t))) for t in θ, l in 1:nl]; y = G \ ones(60)
    S(t) = sum(y[l] * (1 - a[l]) / (1 - a[l] * cis(-t)) for l in 1:nl)
    (a=Tuple(a), b=Tuple((1 .- a) .* y), y=y, S=S, misfit=maximum(abs, G * y .- 1))
end

"Folded near27 table (local uniform material) as a W5 of n = 3 with all the material weight on the centre."
function foldedTable(A5, off, n)
    W = zeros(27, 3, 3, 3, 27); id(o) = 14 + clamp(o[1], -1, 1) + 3clamp(o[2], -1, 1) + 9clamp(o[3], -1, 1)
    for (q, o) in enumerate(off), f in 1:3, e in 1:3, v in 1:3; W[14, v, e, f, id(o)] += sum(@view A5[:, v, e, f, q]); end
    W
end

"Row functions and scalars of a scheme (generated once per process)."
function marchFunctions(sc, T; degree=-1, near27=(sc == "OPT5"))
    t = loadTables(sc); W = t.W; n = t.n; nq = n^3
    A5 = W[:, :, :, :, :, 3]; K5 = dropdims(sum(W; dims=6); dims=6)
    massLeft = maximum(abs, K5[:, 1, :, :, :]) / maximum(abs, A5[:, 1, :, :, :]); K5[:, 1, :, :, :] .= 0   # Σ_t mass = 0
    symm = maximum(abs, W[:, :, :, :, :, 1] - W[:, :, :, :, :, 3]) / maximum(abs, A5)
    fK, iK = bestRow(K5, n, T; degree); fA, iA = bestRow(A5, n, T; degree)
    wρ = vec(sum(A5[:, 1, 1, 1, :]; dims=2))                           # ρ̄ = Σ wρ[q1] ρ(q1)
    c = cld(nq, 2); d = ntuple(v -> sum(A5[:, v, 1, 1, c]), 3)
    # trace-free part for the attenuation: μ' on (μ, λ = -2μ/3), one scalar material μ/Q
    Kd = zero(K5); Kd[:, 1, :, :, :] .= K5[:, 3, :, :, :] .- (2 / 3) .* K5[:, 2, :, :, :]
    fD, iD = rowFunctionRot(Kd, n, T; degree=(degree < 0 ? 2 : degree), split=false, ms=1)
    fP = near27 ? bestRow(foldedTable(A5, t.off, n), 3, T; degree=0)[1] : nothing
    (; sc, T, n, fK, fA, fP, fD, nnzD=iD.nnz, wρ, d, near27, off=t.off, R=t.R, nnz=(iK.nnz, iA.nnz), massLeft, symm)
end

"""
    heteroMarch(F, mods, steps; backend, P, damping, source=(node, dir, values(steps, 3 slots)), receivers)

`mods` nodal (ρ, λ, μ) arrays. Returns traces (3, receivers, steps), seconds of the march, device bytes, last field.
"""
function heteroMarch(F, mods, steps; backend=KA.CPU(), P=10, damping=3.0 / P^2, source, receivers=CartesianIndex{3}[],
        sweeps=2, corrections=2, wg=(32, 4, 2), warm=true, repeats=1, keepField=false, atten=nothing, periodicXY=false)
    T = F.T; n = size(mods[1]); g = HGrid(n, (F.n - 1) ÷ 2)
    dev(v) = (a = KA.allocate(backend, eltype(v), size(v)); copyto!(a, v); a)
    mh = padMaterial(g, mods, T); Np = prod(g.N); ρp = reshape(mh, 3, g.N...)
    rih = zeros(T, g.N...); h = g.h
    Threads.@threads for k in h+1:h+n[3]
        for j in h+1:h+n[2], i in h+1:h+n[1]
            s = 0.0; for (q, o) in enumerate(F.off); s += F.wρ[q] * ρp[1, i+o[1], j+o[2], k+o[3]]; end
            rih[i, j, k] = T(1 / s)
        end
    end
    LI = LinearIndices(g.N); pad = CartesianIndex(h, h, h)
    # source rows R(node = s - o) for the point force `dir` at node s
    sI = Int32[]; sV = NTuple{3,T}[]
    wrapN(G) = periodicXY ? CartesianIndex(mod1(G[1], n[1]), mod1(G[2], n[2]), G[3]) : G
    for node in (source.node isa CartesianIndex ? (source.node,) : source.node), (q, o) in enumerate(F.off), e in 1:3
        G = wrapN(node - o); all(1 .<= Tuple(G) .<= n) || continue
        w = F.near27 ? 1.0 : Float64(rih[G+pad])
        push!(sI, 3(LI[G+pad] - 1) + e); push!(sV, ntuple(s -> T(w * sum(F.R[e, c, q, s] * source.dir[c] for c in 1:3)), 3))
    end
    sIdx = dev(sI); sVal = dev(reduce(hcat, [collect(v) for v in sV]))
    recIdx = dev(Int32[3(LI[I+pad] - 1) + c for I in receivers for c in 1:3])
    m, ri = dev(mh), dev(vec(rih)); mh = nothing
    z0() = KA.zeros(backend, T, 3Np)
    u, um, y = z0(), z0(), z0(); r, y2 = F.near27 ? (z0(), z0()) : (nothing, nothing)
    mq, ζ = nothing, nothing
    if atten !== nothing                                         # atten = (invQ nodal array, relax)
        mq = dev([(I = clamp.(Tuple(J) .- h, 1, n); T(mods[3][I...] * atten.invQ[I...])) for J in CartesianIndices(g.N)][:]); ζ = KA.zeros(backend, T, 9Np)
        aτ, bτ = T.(atten.relax.a), T.(atten.relax.b)
    end
    rec = KA.zeros(backend, T, max(1, length(recIdx)), steps)
    bytes = sum(a -> a === nothing ? 0 : sizeof(T) * length(a), (m, ri, u, um, y, r, y2, mq, ζ))
    h_, nx, nxy = Int32(h), Int32(g.N[1]), Int32(g.N[1] * g.N[2]); n32 = Int32.(n); P32 = Int32(P); dmp = T(damping)
    K1, K2, KR, KS = k_first!(backend, wg), k_second!(backend, wg), k_resid!(backend, wg), k_sweep!(backend, wg)
    X1, X2, Src, Rc = k_x1!(backend, 256), k_x2!(backend, wg), k_source!(backend, 64), k_receive!(backend, 64)
    Mem, Wr = k_memory!(backend, wg), k_wrap!(backend, wg)
    wrap!(v) = periodicXY && Wr(v, h_, n32[1], n32[2], nx, nxy; ndrange=g.N)
    sv = T.(source.values); fK, fA, fP = F.fK, F.fA, F.fP; d1, d2, d3 = T.(F.d)
    function step!(u, um, s)
        w = s == 0 ? (zero(T), zero(T), zero(T)) : (sv[s, 1], sv[s, 2], sv[s, 3])
        if !F.near27
            K1(y, u, m, ri, fK, h_, nx, nxy; ndrange=n)
            atten === nothing || Mem(y, y, ζ, u, mq, ri, F.fD, aτ, bτ, h_, nx, nxy, Val(false); ndrange=n)
            Src(y, sIdx, sVal, w...; ndrange=length(sI)); wrap!(y)
            K2(um, u, y, m, ri, fA, h_, nx, nxy, n32, P32, dmp; ndrange=n); wrap!(um)
        else
            a, b = y, y2
            KR(r, a, u, m, ri, fK, zero(T), h_, nx, nxy; ndrange=n)
            atten === nothing || Mem(r, a, ζ, u, mq, ri, F.fD, aτ, bτ, h_, nx, nxy, Val(true); ndrange=n)
            Src(r, sIdx, sVal, w...; ndrange=length(sI))
            # the centre guess of the source rows: z = r/ρ̄ was set before the source was added
            SrcZ(a, sIdx, sVal, ri, w...; ndrange=length(sI)); wrap!(a)
            for c in 1:corrections
                c > 1 && KR(r, b, a, m, ri, fA, one(T), h_, nx, nxy; ndrange=n)
                c > 1 && ((a, b) = (b, a); wrap!(a))
                for _ in 1:sweeps; KS(b, a, r, m, fP, d1, d2, d3, h_, nx, nxy; ndrange=n); (a, b) = (b, a); wrap!(a); end
                if c == 1; X1(um, u, a; ndrange=3Np)
                elseif c < corrections; XA(um, a; ndrange=3Np)
                else X2(um, u, a, h_, nx, nxy, n32, P32, dmp; ndrange=n); wrap!(um); end
            end
        end
    end
    SrcZ, XA = k_sourceZ!(backend, 64), k_add!(backend, 256)
    warm && (step!(u, um, 0); length(recIdx) > 0 && Rc(rec, u, recIdx, Int32(1); ndrange=length(recIdx)); KA.synchronize(backend))
    times = Float64[]; fin = nothing; traces = nothing
    for rep in 1:repeats
        for a in (u, um, y, r, y2, ζ); a === nothing || fill!(a, zero(T)); end
        KA.synchronize(backend); load = Sys.loadavg()[1]
        t0 = time(); a, b = u, um
        for s in 1:steps
            step!(a, b, s); a, b = b, a
            length(recIdx) > 0 && Rc(rec, a, recIdx, Int32(s); ndrange=length(recIdx))
            s % 50 == 0 && KA.synchronize(backend)             # keep the command queue short
        end
        KA.synchronize(backend); push!(times, time() - t0)
        @printf("    run %d: %.3f s, %.3f ms/step, %.1f M nodes*steps/s (load %.1f)\n", rep, times[end], 1e3times[end] / steps,
            prod(n) * steps / times[end] / 1e6, load); flush(stdout)
        fin = a
    end
    traces = reshape(Array(rec), 3, :, steps)
    amax = Float64(maximum(abs, fin)); isfinite(amax) || @warn "march not finite"
    (traces=traces, times=times, bytes=bytes, amax=amax, field=keepField ? unpadField(g, fin) : nothing)
end
@kernel function k_sourceZ!(z, @Const(idx), @Const(V), @Const(ri), w1, w2, w3)
    i = @index(Global)
    @inbounds begin; q = idx[i]; z[q] += (V[1, i] * w1 + V[2, i] * w2 + V[3, i] * w3) * ri[(q-Int32(1))÷Int32(3)+Int32(1)]; end
end
@kernel function k_add!(um, @Const(z)); q = @index(Global); @inbounds um[q] += z[q]; end

ricker(t, f0, t0) = (a = π * f0 * (t - t0); (1 - 2a^2) * exp(-a^2))
"values[step, slot] of the force at the 3 time levels of the step (as mfDeviceMarch), period `T0` in steps."
sourceValues(steps; T0=25.0) = [ricker(s - 3 + k, 1 / T0, 1.2T0) for s in 1:steps, k in 1:3]
