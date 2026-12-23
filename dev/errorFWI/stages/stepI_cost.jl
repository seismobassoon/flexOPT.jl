# Step I2 -- measured cost of the pieces of one gradient (one source, no inversion) in the simplified Marmousi-2: assembly, factorisation, march per step, adjoint, memory.
include(joinpath(EF_DIR, "stages", "stepI_adjoint.jl"))
function costRun(s, kind, h; n=40, q=s === :OPT5w ? 4 : 2)
    M = simplifiedModel(); D = mDisc(s, h); mSystem(M, mDisc(s, 1.0), s, kind, q); GC.gc(); ta = @elapsed T = mSystem(M, D, s, kind, q); tf = @elapsed F = lu(T.Ap); lnz = nnz(F.L) + nnz(F.U)
    T1 = CutSim(T.Ap, T.A0, T.Am, F, T.E, T.mask, T.free, n, T.dt, 0.0, 0); src = gammaSource(D, mSetup(), M_SRC[1]); ir = freeIndex(T1, [node(D, r) for r in M_REC]); f = srcRHS(T1, src)
    forwardStore(T1, f, ir); t1 = minimum((@elapsed forwardStore(T1, f, ir)) for _ in 1:3) / n; r = randn(length(ir), n); t2 = minimum((@elapsed adjointStore(T1, r, ir)) for _ in 1:3) / n
    println(@sprintf("cost %-8s %-5s h %.2f m: %d nodes, %d steps; assembly %.0f s, LU %.1f s and %.2f GB; per step: forward %.1f ms, adjoint %.1f ms; one source: %.1f + %.1f min, field %.1f GB in Float64", s, kind, 12.5h, length(T.free), D.nt, ta - tf, tf, 16lnz / 1e9, 1e3t1, 1e3t2, t1 * D.nt / 60, t2 * D.nt / 60, 8 * length(T.free) * D.nt / 1e9)); flush(stdout)
    return (; scheme=s, kind, h_m=12.5h, unknowns=length(T.free), steps=D.nt, assembly_s=ta - tf, lu_s=tf, lu_GB=16lnz / 1e9, forward_ms_per_step=1e3t1, adjoint_ms_per_step=1e3t2, field_GB=8 * length(T.free) * D.nt / 1e9)
end
function costTable(hs=(1.0, 0.5))
    rows = [costRun(s, k, h) for h in hs for (s, k) in ((:CONVcons, :none), (:CONVcons, :cond), (:OPT3w, :none), (:OPT3w, :cond), (:OPT3w, :ref), (:OPT5w, :cond), (:OPT5w, :ref))]
    open(io -> (println(io, join(keys(rows[1]), ",")); foreach(r -> println(io, join(values(r), ",")), rows)), joinpath(I_OUT, "cost_$(join(12.5 .* hs, "_")).csv"), "w")
end
"Time per step of the gradient sum (correlationGradient) on the pattern of A, random fields, n steps."
function gradientCost(s, kind, h; n=66, q=s === :OPT5w ? 4 : 2)
    T = mSystem(simplifiedModel(), mDisc(s, h), s, kind, q); N = length(T.free); U, Λ = randn(N, n), randn(N, n); C = [copy(X) for X in (T.Ap, T.A0, T.Am)]; f() = for (c, k) in zip(C, (1, 0, -1)); correlateBlock!(c, U, Λ, k, 2:n-1); end
    f(); t = minimum((@elapsed f()) for _ in 1:3) / (n - 2); println(@sprintf("gradient %-8s %-4s h %.2f m: %.1f ms per step with %d threads, %d nonzeros per matrix", s, kind, 12.5h, 1e3t, Threads.nthreads(), nnz(T.Ap)))
end
"Marmousi-2, fast J: time of the transform of one stored field (32 frequencies, 200 steps) and of the contraction for one frequency (8 sources, 42 receivers); random numbers on the pattern of A."
function jacobianCost(s, kind, h; q=s === :OPT5w ? 4 : 2, nf=60)
    D = mDisc(s, h); T = mSystem(simplifiedModel(), D, s, kind, q); N = length(T.free); B = Basis(mSetup(), 12.0); K = length(B.xs) * length(B.zs); dAs = [((T.Ap, T.A0, T.Am), own) for (_, own) in basisColours(B, D, T.free)]
    F = Freqs([cispi(-0.01k) for k in 1:1], ones(1), 200, 0.0); Us = [randn(ComplexF64, N, 1) for _ in 1:8]; Ls = [randn(ComplexF64, N, 1) for _ in 1:42]; jacobianHat(dAs[1:1], Us, Ls, F, K); t = @elapsed jacobianHat(dAs, Us, Ls, F, K)
    F2 = Freqs([cispi(-0.01k) for k in 1:nf], ones(nf), 200, 0.0); U = randn(N, 200); transformAt(U, 1:200, F2); t2 = (@elapsed transformAt(U, 1:200, F2)) / 200
    println(@sprintf("jacobian %-8s %-4s h %.2f m: %d parameters, contraction %.2f s per frequency and thread, transform %.2f ms per step for %d frequencies", s, kind, 12.5h, K, t, 1e3t2, nf)); flush(stdout)
end
