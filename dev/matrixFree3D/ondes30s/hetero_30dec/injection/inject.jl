# dev/matrixFree3D/hetero/injection/inject.jl  (Claude, 23 Dec 2026)
# Injection of an outer field in the box (Monteiller, Chevrot, Komatitsch & Fuji 2013: total field inside, diffracted field outside, absorbing layers on the diffracted field only).
# One step of layerMarch away from the layers: u+ = 2u - u- + B u, B = -(2 - D^-1 A) D^-1 K (reach: 2 nodes), with attenuation B also carries its memory. w = 1 in the window, 0 outside; v = u_total - (1 - w) u0 is marched. It obeys the same step with the force
#   f = w B u0 - B (w u0),   added to the new level, not zero only on the 2 nodes on each side of the edge of the window. Only u0 (displacement) is needed, no stress.
# B is not rewritten here: it is layerMarch itself, run on narrow strips along the edge with the imposed field (hook), so corrections, cut gaps, half rows and attenuation are those of the box.
# The model on the strips must be that of u0 (the anomaly stays inside the window, 2 nodes from its edge).
# The injection code already in the repo (dev/asama_dec2026/stages/injection.jl) radiates from a sheet of forces, total field everywhere: not reused.
using KernelAbstractions, LinearAlgebra, Printf
const LM = joinpath(@__DIR__, "..", "surface")
"strips of the window I x J (ranges of box nodes): rows (where f is needed) and grid (4 more nodes across)"
function strips(I, J)
    a, b, c, d = first(I), last(I), first(J), last(J); JJ = c-2:d+2; II = a+2:b-2
    [(rows=(r, JJ), grid=(first(r)-4:last(r)+4, c-6:d+6)) for r in (a-2:a+1, b-1:b+2)] |> v -> vcat(v, [(rows=(II, r), grid=(first(II)-4:last(II)+4, first(r)-4:last(r)+4)) for r in (c-2:c+1, d-1:d+2)])
end
# strip or box nodes (i0 = offset of the first node in the padded grid) <-> arrays (3, ni, nj, nz, sample); 4-point Lagrange in time
@kernel function k_impose!(u, @Const(S), a1::Int32, a2::Int32, a3::Int32, a4::Int32, c1, c2, c3, c4, nx::Int32, nxy::Int32, @Const(w), useW::Bool)
    i, j, k = @index(Global, NTuple); q = Int32(3) * (Int32(i) + Int32(j) * nx + Int32(k) * nxy); g = useW ? w[i, j] : one(eltype(u))
    @inbounds for c in Int32(1):Int32(3); u[q+c] = g * (c1 * S[c, i, j, k, a1] + c2 * S[c, i, j, k, a2] + c3 * S[c, i, j, k, a3] + c4 * S[c, i, j, k, a4]); end
end
@kernel function k_take!(f, @Const(un), @Const(u), i0::Int32, j0::Int32, nx::Int32, nxy::Int32, g, @Const(w), useW::Bool, s::Int32)     # f += g (w) (un - u)
    i, j, k = @index(Global, NTuple); ii, jj = Int32(i) + i0, Int32(j) + j0; q = Int32(3) * (ii + jj * nx + Int32(k) * nxy); a = useW ? g * w[ii, jj] : g
    @inbounds for c in Int32(1):Int32(3); f[c, i, j, k, s] += a * (un[q+c] - u[q+c]); end
end
@kernel function k_add!(um, @Const(f), i0::Int32, j0::Int32, a1::Int32, a2::Int32, a3::Int32, a4::Int32, c1, c2, c3, c4, nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); q = Int32(3) * (Int32(i) + i0 + (Int32(j) + j0) * nx + Int32(k) * nxy)
    @inbounds for c in Int32(1):Int32(3); um[q+c] += c1 * f[c, i, j, k, a1] + c2 * f[c, i, j, k, a2] + c3 * f[c, i, j, k, a3] + c4 * f[c, i, j, k, a4]; end
end
@kernel function k_store!(S, @Const(u), i0::Int32, j0::Int32, nx::Int32, nxy::Int32, s::Int32)
    i, j, k = @index(Global, NTuple); q = Int32(3) * (Int32(i) + i0 + (Int32(j) + j0) * nx + Int32(k) * nxy); @inbounds for c in Int32(1):Int32(3); S[c, i, j, k, s] = u[q+c]; end
end
"level n (time n dt) from samples kept every m steps (sample s = level (s - 1) m): 4 indices and weights"
function lag4(n, m, ns, T); m == 1 && return (Int32(clamp(n + 1, 1, ns)), Int32(1), Int32(1), Int32(1)), (T(1), T(0), T(0), T(0))
    x = n / m; b = clamp(floor(Int, x), 1, ns - 3); x -= b; (Int32(b), Int32(b + 1), Int32(b + 2), Int32(b + 3)), (T(-x * (x - 1) * (x - 2) / 6), T((x + 1) * (x - 1) * (x - 2) / 2), T(-(x + 1) * x * (x - 2) / 2), T((x + 1) * x * (x - 1) / 6)); end
padN(n) = (Int32(n[1] + 2), Int32((n[1] + 2) * (n[2] + 2)))
"hook that records the field at the grids of the strips, every m steps (u0 taken from another march; `at` = shift from the nodes of the small box to those of this march)"
function recorder(backend, T, st, at, n, nz, steps, m); ns = steps ÷ m + 1; S = [KA.zeros(backend, T, 3, length(s.grid[1]), length(s.grid[2]), nz, ns) for s in st]; nx, nxy = padN(n); K = k_store!(backend)
    S, (w, s, u, um) -> w == :after && s % m == 0 && for (q, x) in zip(st, S); K(x, um, Int32(first(q.grid[1]) - 1 + at[1]), Int32(first(q.grid[2]) - 1 + at[2]), nx, nxy, Int32(s ÷ m + 1); ndrange=size(x)[2:4]); end
end
"""forces(march, backend, T, st, S, I, J, nz, steps; m, mf): f of every strip from the samples S (every m steps), kept every mf steps. march(ni, nj, steps, hook) = layerMarch on a strip grid with the model of u0."""
function forces(march, backend, T, st, S, I, J, nz, steps; m=1, mf=1, memory=false)
    nf = (steps - 1) ÷ mf + (mf == 1 ? 1 : 4); map(zip(st, S)) do (q, X)
        gi, gj = q.grid; ri, rj = q.rows; f = KA.zeros(backend, T, 3, length(ri), length(rj), nz, nf); w = KA.allocate(backend, T, length(gi), length(gj)); copyto!(w, T[(i in I) && (j in J) for i in gi, j in gj]); nx, nxy = padN((length(gi), length(gj))); IM, TK = k_impose!(backend), k_take!(backend); ns = size(X, 5)
        stride = memory ? 1 : mf; count_ = memory ? (nf - 1) * mf + 1 : nf          # without memory the samples needed are enough
        for ww in (false, true)
            hook(when, s, u, um) = (lev = (s - 1) * stride; if when == :before; a, c = lag4(lev, m, ns, T); for v in (u, um); IM(v, X, a..., c..., nx, nxy, w, ww; ndrange=size(X)[2:4]); end
                elseif lev % mf == 0; TK(f, um, u, Int32(first(ri) - first(gi)), Int32(first(rj) - first(gj)), nx, nxy, ww ? -one(T) : one(T), w, !ww, Int32(lev ÷ mf + 1); ndrange=size(f)[2:4]); end; nothing)
            march(length(gi), length(gj), count_, hook); end; f
    end
end
"hook of the box: adds the forces"
function injector(backend, T, st, f, n; mf=1); nx, nxy = padN(n); A = k_add!(backend); (when, s, u, um) -> (when == :after && for (q, x) in zip(st, f); a, c = lag4(s - 1, mf, size(x, 5), T); A(um, x, Int32(first(q.rows[1]) - 1), Int32(first(q.rows[2]) - 1), a..., c..., nx, nxy; ndrange=size(x)[2:4]); end; nothing); end
bytes(v) = sum(sizeof, v)
