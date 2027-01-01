# restSH.jl (Claude, 30 dec. 2026) : N - L des intervalles ORDINAIRES (sans plan special), en volume. Les lignes ordinaires sont isotropes avec mu = L ; ici le reste, meme pochoir horizontal que anisoRow (a = ca D, b = cb D, n = D), concentre sur chaque plan.
# D[i, j, k] = moitie(s) d'intervalle ordinaire autour du plan k : 1/2 [moyenne de N - L entre k-1/2 et k] + 1/2 [entre k et k+1/2], memes unites que mods[3]. Nul dans les couches absorbantes laterales.
restPad(T, D, N, n, per) = vec([(1 < k <= n[3] + 1) ? T(per ? D[mod1(i - 1, n[1]), mod1(j - 1, n[2]), k-1] : (1 < i <= n[1] + 1 && 1 < j <= n[2] + 1) ? D[i-1, j-1, k-1] : zero(eltype(D))) : zero(T) for i in 1:N[1], j in 1:N[2], k in 1:N[3]])
@kernel function k_restSH!(y, @Const(u), @Const(D), @Const(ri), b, ca, cb, nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); T = eltype(y); p = Int32(i) + Int32(1) + Int32(j) * nx + Int32(k) * nxy; q = Int32(3) * (p - Int32(1)); f1 = zero(T); f2 = zero(T)
    @inbounds for ax in Int32(1):Int32(2)
        sa, sb, bx = ax == Int32(1) ? (Int32(1), nx, Int32(2)) : (nx, Int32(1), Int32(1)); r = zero(T)
        for t in Int32(-1):Int32(1); w = t == Int32(0) ? T(2 / 3) : T(1 / 6)
            for s in (Int32(-1), Int32(1)), (c, x, z) in ((ca, sa, sb), (one(T), sb, sa)); o = t * z; r += w * c * (D[p+o] + D[p+o+s*x]) * T(0.5) * (u[q+Int32(3)*o+ax] - u[q+Int32(3)*(o+s*x)+ax]); end; end
        for s in (Int32(-1), Int32(1)), t in (Int32(-1), Int32(1)); r -= T(0.25) * T(s * t) * (cb * D[p+s*sa] + D[p+t*sb]) * u[q+Int32(3)*(s*sa+t*sb)+bx]; end
        ax == Int32(1) ? (f1 = r) : (f2 = r)
    end
    @inbounds begin; w = b * ri[p]; y[q+Int32(1)] -= f1 * w; y[q+Int32(2)] -= f2 * w; end
end
