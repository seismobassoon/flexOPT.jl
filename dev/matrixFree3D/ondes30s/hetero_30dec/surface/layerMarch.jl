# dev/matrixFree3D/hetero/surface/layerMarch.jl  (Claude, 22 Dec 2026)
# OPT3 march for a material varying in x, y, z (../march.jl, centre predictor, 2 products per step) with flat free surfaces, flat interfaces at
# any height and a mass load (sea). Rows of layers.jl: a special plane = lower half (gap below) + upper half (gap above); the gap materials
# may vary along x, y. z up: plane nz = free surface, plane 1 = bottom (free if special, else the grid ends as before).
include("../march.jl")
using KernelAbstractions: Adapt
include("pml.jl")
include("atten.jl")
include("sphereTerms.jl")
include("crossCells.jl")
include("restSH.jl")
@kernel function k_wrapY!(u, h::Int32, n2::Int32, nx::Int32, nxy::Int32)
    i, j, k = @index(Global, NTuple); jj = mod(Int32(j) - h - Int32(1), n2) + h + Int32(1)
    if jj != j; p = Int32(i) + (Int32(j) - Int32(1)) * nx + (Int32(k) - Int32(1)) * nxy; q = Int32(i) + (jj - Int32(1)) * nx + (Int32(k) - Int32(1)) * nxy; @inbounds for c in Int32(1):Int32(3); u[Int32(3)*(p-Int32(1))+c] = u[Int32(3)*(q-Int32(1))+c]; end; end
end
# attenuation: g = -K[mu_q] u / mass from the kernels of the first product (ordinary rows, special planes, PML rows: the same time filters, so the matched layer stays matched), then zeta_l <- a_l zeta_l + b_l g, y -= sum zeta_l
@kernel function k_zeta!(y, z, @Const(g), a1, a2, a3, b1, b2, b3)
    q = @index(Global); s = Int32(3) * (Int32(q) - Int32(1))
    @inbounds begin; e = g[q]; v1 = a1 * z[s+Int32(1)] + b1 * e; v2 = a2 * z[s+Int32(2)] + b2 * e; v3 = a3 * z[s+Int32(3)] + b3 * e; z[s+Int32(1)] = v1; z[s+Int32(2)] = v2; z[s+Int32(3)] = v3; y[q] -= v1 + v2 + v3; end
end
struct PlaneMat{A}; a::A; off::Int32; end                          # three equal planes of a gap material, read with the index of the volume
Adapt.adapt_structure(to, m::PlaneMat) = PlaneMat(Adapt.adapt(to, m.a), m.off)
Base.@propagate_inbounds Base.getindex(m::PlaneMat, i) = m.a[i-m.off]
"half tables: side = -1 lower half (plane below + 1/2 own plane), +1 upper half"
halfTable(W5, side) = (H = copy(W5); for q in 1:27; dz = (q - 1) ÷ 9 - 1; H[:, :, :, :, q] .*= dz == 0 ? 0.5 : dz == side ? 1.0 : 0.0; end; H)
function halfFunctions(T)
    W = loadTables("OPT3").W; A5 = W[:, :, :, :, :, 3]; K5 = dropdims(sum(W; dims=6); dims=6); K5[:, 1, :, :, :] .= 0
    wxy = [sum(A5[q1, 1, 1, 1, q] for q in 1:27, q1 in 1:27 if (q1 - 1) % 9 + 1 == a) for a in 1:9]
    (; wxy, Kl=rowFunction(halfTable(K5, -1), 3, T; degree=2)[1], Ku=rowFunction(halfTable(K5, 1), 3, T; degree=2)[1],
        Al=rowFunction(halfTable(A5, -1), 3, T; degree=2)[1], Au=rowFunction(halfTable(A5, 1), 3, T; degree=2)[1])
end
# B (lower half; the upper half takes -B): row x: [mu d_x u_z - d_x(lam u_z)]/2, row z: [lam d_x u_x - d_x(mu u_x)]/2, same for y.
# Uniform gap: (mu - lam)/2 d_x u_z and (lam - mu)/2 d_x u_x (layers.jl). Coefficient (x at q, z at j) = (z at j, x at q): symmetric for any mu, lam.
@inline function bterm(u::AbstractArray{T}, m, p::Int32, nx::Int32) where {T}
    a1 = zero(T); a2 = zero(T); a3 = zero(T); q = Int32(3) * (p - Int32(1)); s1 = Int32(3); s2 = Int32(3) * nx
    @inbounds begin
        l0 = m[q+Int32(2)]; m0 = m[q+Int32(3)]
        for (sa, sb, ax) in ((s1, s2, Int32(1)), (s2, s1, Int32(2))), s in (Int32(-1), Int32(1)), r in Int32(-1):Int32(1)
            j = q + s * sa + r * sb; w = T(0.25) * (r == Int32(0) ? T(2 / 3) : T(1 / 6)) * T(s)
            dz = w * (m0 - m[j+Int32(2)]) * u[j+Int32(3)]
            ax == Int32(1) ? (a1 += dz) : (a2 += dz); a3 += w * (l0 - m[j+Int32(3)]) * u[j+ax]
        end
    end
    (a1, a2, a3)
end
# anisotropic rest of a cut or shortened gap (backus, layers.jl): d = (a, b, n, l, f, x) per column, lumped on the two planes; side = -1: gap below p, +1: above
@inline function anisoRow(u::AbstractArray{T}, d, p::Int32, nx::Int32, nxy::Int32, k0::Int32, side::Int32) where {T}
    a1 = zero(T); a2 = zero(T); a3 = zero(T); q = Int32(3) * (p - Int32(1)); D6 = Int32(6); e = D6 * (p - k0 - Int32(1)); lo = side < 0 ? p - nxy : p; up = Int32(3) * nxy
    @inbounds for ax in Int32(1):Int32(2)
        sa, sb, bx = ax == Int32(1) ? (Int32(1), nx, Int32(2)) : (nx, Int32(1), Int32(1)); r = zero(T)
        for t in Int32(-1):Int32(1); w = t == Int32(0) ? T(2 / 3) : T(1 / 6)
            for s in (Int32(-1), Int32(1)), (g, x, y) in ((Int32(1), sa, sb), (Int32(3), sb, sa))
                o = t * y; ed = (d[e+D6*o+g] + d[e+D6*(o+s*x)+g]) * T(0.5)                # a on the ax edges, n on the others
                r += w * ed * (u[q+Int32(3)*o+ax] - u[q+Int32(3)*(o+s*x)+ax])
            end
            for s in (Int32(-1), Int32(1)); o = s * sa + t * sb; c = T(0.5) * T(s) * w; j = Int32(3) * (lo + o - Int32(1)); ot = t * sb
                a3 += T(0.5) * w * (d[e+D6*ot+Int32(4)] + d[e+D6*o+Int32(4)]) * T(0.5) * (u[q+Int32(3)*ot+Int32(3)] - u[q+Int32(3)*o+Int32(3)])
                r -= c * d[e+D6*o+Int32(5)] * (u[j+up+Int32(3)] - u[j+Int32(3)])
                a3 -= T(side) * c * d[e+Int32(5)] * (u[j+ax] + u[j+up+ax]) * T(0.5)
                a3 -= T(0.5) * c * d[e+D6*o+Int32(6)] * (u[j+up+ax] - u[j+ax])
                r -= T(side) * c * d[e+Int32(6)] * (u[j+Int32(3)] + u[j+up+Int32(3)])
            end
        end
        for s in (Int32(-1), Int32(1)), t in (Int32(-1), Int32(1)); o = s * sa + t * sb
            r -= T(0.25) * T(s * t) * (d[e+D6*s*sa+Int32(2)] + d[e+D6*t*sb+Int32(3)]) * u[q+Int32(3)*o+bx]
        end
        ax == Int32(1) ? (a1 += r) : (a2 += r)
    end
    (a1 * T(0.5), a2 * T(0.5), a3)
end
@inline function planeRow(u, fl::F1, fu::F2, ml, mu_, b, p::Int32, nx::Int32, nxy::Int32, dl, du, k0::Int32, has::NTuple{2,Bool}) where {F1,F2}
    r = planeRow(u, fl, fu, ml, mu_, b, p, nx, nxy)
    if has[1]; c = anisoRow(u, dl, p, nx, nxy, k0, Int32(-1)); r = (r[1] + b * c[1], r[2] + b * c[2], r[3] + b * c[3]); end
    if has[2]; c = anisoRow(u, du, p, nx, nxy, k0, Int32(1)); r = (r[1] + b * c[1], r[2] + b * c[2], r[3] + b * c[3]); end
    r
end
@inline function planeRow(u, fl::F1, fu::F2, ml, mu_, b, p::Int32, nx::Int32, nxy::Int32) where {F1,F2}
    l = fl(u, ml, p, nx, nxy); h = fu(u, mu_, p, nx, nxy); bl = bterm(u, ml, p, nx); bu = bterm(u, mu_, p, nx)
    (l[1] + h[1] + b * (bl[1] - bu[1]), l[2] + h[2] + b * (bl[2] - bu[2]), l[3] + h[3] + b * (bl[3] - bu[3]))
end
@inline pindex(i, j, h::Int32, nx::Int32, k0::Int32) = Int32(i) + h + (Int32(j) + h - Int32(1)) * nx + k0     # k0 = (k + h - 1) nxy
@kernel function k_firstZ!(y, @Const(u), @Const(m), @Const(ri), f::F, h::Int32, nx::Int32, nxy::Int32, koff::Int32) where {F}
    i, j, k = @index(Global, NTuple); p = padIndex(i, j, Int32(k) + koff, h, nx, nxy); a = f(u, m, p, nx, nxy); q = Int32(3) * (p - Int32(1))
    @inbounds begin; w = ri[p]; y[q+Int32(1)] = -a[1] * w; y[q+Int32(2)] = -a[2] * w; y[q+Int32(3)] = -a[3] * w; end
end
@inline function second!(um, u, y, a, q, g::NTuple{3}, w, wz)            # g = (factor of u - um, factor of the acceleration, zeta_x zeta_y dt^2 term)
    T = eltype(um); G1, G2, G3 = g
    @inbounds begin
        um[q+Int32(1)] = u[q+Int32(1)] + G1 * (u[q+Int32(1)] - um[q+Int32(1)]) - G3 * u[q+Int32(1)] + G2 * (T(2) * y[q+Int32(1)] - a[1] * w)
        um[q+Int32(2)] = u[q+Int32(2)] + G1 * (u[q+Int32(2)] - um[q+Int32(2)]) - G3 * u[q+Int32(2)] + G2 * (T(2) * y[q+Int32(2)] - a[2] * w)
        um[q+Int32(3)] = u[q+Int32(3)] + G1 * (u[q+Int32(3)] - um[q+Int32(3)]) - G3 * u[q+Int32(3)] + G2 * (T(2) * y[q+Int32(3)] - a[3] * wz)
    end
end
@inline function spongeSides(i, j, k, n::NTuple{3,Int32}, P::NTuple{4,Int32}, d::T) where {T}     # P: x, y, bottom, top (0 = none)
    e(a, na, P1, P2) = (x = max(P1 > 0 ? P1 + Int32(1) - a : Int32(0), P2 > 0 ? a - (na - P2) : Int32(0), Int32(0)); x == 0 ? zero(T) : T(x * x) / T(max(P1, P2))^2)
    s = e(Int32(i), n[1], P[1], P[1]) + e(Int32(j), n[2], P[2], P[2]) + e(Int32(k), n[3], P[3], P[4]); s == zero(T) ? one(T) : exp(-d * s)
end
@inline function edgeFactors(i, j, k, n, P, d::T, L::NTuple{2,Int32}, Z::NTuple{3,T}) where {T}                # sponge and PML
    G = spongeSides(i, j, k, n, P, d); zx, zy = zetaP(Int32(i), n[1], L[1], Z[1]), zetaP(Int32(j), n[2], L[2], Z[1]); s = T(0.5) * (one(T) + Z[3]) * (zx + zy); G2 = G / (one(T) + s); (G2 * (one(T) - s), G2, G2 * zx * zy)
end
@kernel function k_secondZ!(um, @Const(u), @Const(y), @Const(m), @Const(ri), f::F, h::Int32, nx::Int32, nxy::Int32, koff::Int32, n::NTuple{3,Int32}, P, d, L, Z) where {F}
    i, j, k = @index(Global, NTuple); kk = Int32(k) + koff; p = padIndex(i, j, kk, h, nx, nxy); a = f(y, m, p, nx, nxy)
    @inbounds second!(um, u, y, a, Int32(3) * (p - Int32(1)), edgeFactors(i, j, kk, n, P, d, L, Z), ri[p], ri[p])
end
@kernel function k_firstPlane!(y, @Const(u), ml, mu_, @Const(r2), @Const(dl), @Const(du), has, fl::F1, fu::F2, h::Int32, nx::Int32, nxy::Int32, k0::Int32) where {F1,F2}
    i, j = @index(Global, NTuple); p = pindex(i, j, h, nx, k0); a = planeRow(u, fl, fu, ml, mu_, one(eltype(y)), p, nx, nxy, dl, du, k0, has); q = Int32(3) * (p - Int32(1))
    @inbounds begin; y[q+Int32(1)] = -a[1] * r2[1, i, j]; y[q+Int32(2)] = -a[2] * r2[1, i, j]; y[q+Int32(3)] = -a[3] * r2[2, i, j]; end
end
@kernel function k_secondPlane!(um, @Const(u), @Const(y), ml, mu_, @Const(r2), @Const(dl), @Const(du), has, fl::F1, fu::F2, h::Int32, nx::Int32, nxy::Int32, k0::Int32, k::Int32, n::NTuple{3,Int32}, P, d, L, Z) where {F1,F2}
    i, j = @index(Global, NTuple); T = eltype(um); p = pindex(i, j, h, nx, k0); a = planeRow(y, fl, fu, ml, mu_, T(1 / 12), p, nx, nxy, dl, du, k0, has); q = Int32(3) * (p - Int32(1))
    up = Int32(3) * nxy; cp(v) = @inbounds (has[1] ? r2[5, i, j] * (y[q-up+v] - y[q+v]) : zero(T)) + (has[2] ? r2[6, i, j] * (y[q+up+v] - y[q+v]) : zero(T)); a = (a[1] + cp(Int32(1)), a[2] + cp(Int32(2)), a[3] + cp(Int32(3)))
    @inbounds second!(um, u, y, (a[1] + r2[4, i, j] * y[q+Int32(1)], a[2] + r2[4, i, j] * y[q+Int32(2)], a[3] + (r2[3, i, j] + r2[4, i, j]) * y[q+Int32(3)]), q, edgeFactors(i, j, k, n, P, d, L, Z), r2[1, i, j], r2[2, i, j])
end
# water column on the top plane, first mode: eta'' = -w1^2 (eta - u_z), force on the solid -kw (u_z - eta); c2 = [kw, (w1 dt)^2] per point; centred in time (level n)
@kernel function k_water!(y, e, eo, @Const(u), @Const(c2), @Const(r2), h::Int32, nx::Int32, k0::Int32, k::Int32, n::NTuple{3,Int32}, P, d, L, Z)
    i, j = @index(Global, NTuple); q = Int32(3) * (pindex(i, j, h, nx, k0) - Int32(1)) + Int32(3); G = edgeFactors(i, j, k, n, P, d, L, Z)[1]
    @inbounds begin; et = e[i, j]; g = u[q] - et; y[q] -= c2[1, i, j] * g * r2[2, i, j]; eo[i, j] = et + G * (et - eo[i, j] + c2[2, i, j] * g); end
end
"""
water(mode, H; dt, h, rho0, c = 1.5, rho = 1.03, p0 = 0) -> (load, osc) for layerMarch: mode :none | :mass | :osc (first mode of the column, 81 % of the mass, and the rest as load).
H: number or nx x ny (km). p0 (s/km): nominal slowness put in the resonance; water too thin for the step (w1 dt > 0.5): mass load only, w1 = pi c / (2 H sqrt(1 - (p0 c)^2))."""
function water(mode, H; dt, h, rho0, c=1.5, rho=1.03, p0=0.0)
    m = rho .* H ./ (rho0 * h); mode == :none && return (0.0 .* m, nothing); mode == :mass && return (m, nothing); g = 1 - (p0 * c)^2
    w2 = @. (π * c * dt / (2 * max(H, 1e-3)))^2 / g; on = w2 .< 0.25; (m .* ifelse.(on, 1 - 8 / π^2, 1.0), (8 / π^2 .* m .* w2 .* (H .> 0.05), w2 .* (H .> 0.05)))     # H < 50 m: no oscillator
end
"""
    layerMarch(F, H, mods, steps; gaps, special, load, ...) : `gaps[k]` = (rho, lam, mu) of the gap between planes k and k+1 (numbers or nx x ny arrays),
`special` planes, `load` mass per area / (rho0 h) on u_z of the top plane. `init = (u, um)` starting fields (n..., 3). `P` = sponge (x, y, bottom, top).
`atten` = (relax = relaxFit(dt), mq = nodal mu_q, gaps, aniso = the anelastic gaps of backusQ, same keys as `gaps`, `aniso`), all scaled like the moduli.
`relief` = operator of relief.jl: seafloor across several cells above plane kb (kb special, nothing special above; the planes above the floor are empty); in the layers and 3 columns beside them the floor is flat and on a node plane.
`sphere` = (a, hR): spherical terms of sphereTerms.jl (a per gap and column, hR = h / R); `core` = fluid below plane 1 (sphereTerms.jl).
`pml` = nodes of matched layer on the x and y sides (pml.jl; then P[1:2] = 0), `zmax` = largest zeta dt (quadratic profile). `shift` = al dt, frequency shift of the layers (0.05 1/s advised for 10 to 50 s), `mix`: velocity damping mix * zeta in them; both needed for P-SV (pml.jl; shift = mix = 0: plain PML, unstable for P-SV).
"""
function layerMarch(F, H, mods, steps; gaps=Dict(), aniso=Dict(), special=Int[], load=0.0, osc=nothing, backend=KA.CPU(), P=(10, 10, 10, 0), damping=3.0, source=nothing, receivers=CartesianIndex{3}[],
        init=nothing, periodicXY=false, wg=(32, 4, 2), report=0, keepField=false, pml=(0, 0), zmax=0.0, shift=0.0, mix=0.003, atten=nothing, relief=nothing, hook=nothing, sphere=nothing, core=nothing, cross=nothing, rest=nothing)      # cross: the two extra terms of OPT3 (crossCells.jl): true, or a taper w(i, j)
    T = F.T; n = size(mods[1]); g = HGrid(n, 1); h = 1; dev(v) = (a = KA.allocate(backend, eltype(v), size(v)); copyto!(a, v); a)
    mh = padMaterial(g, mods, T); ρp = reshape(mh, 3, g.N...); Np = prod(g.N); nxy = g.N[1] * g.N[2]
    if periodicXY; mm = reshape(mh, 3, g.N...); for k in 1:g.N[3], j in 1:g.N[2], i in 1:g.N[1]; mm[:, i, j, k] .= [T(m[mod1(i - 1, n[1]), mod1(j - 1, n[2]), clamp(k - 1, 1, n[3])]) for m in mods]; end; end
    rih = zeros(T, g.N...)
    Threads.@threads for k in 2:n[3]+1; for j in 2:n[2]+1, i in 2:n[1]+1; s = 0.0; for (q, o) in enumerate(F.off); s += F.wρ[q] * ρp[1, i+o[1], j+o[2], k+o[3]]; end; rih[i, j, k] = T(1 / s); end; end
    all(k -> k in special && k + 1 in special, keys(aniso)) || error("aniso gap between ordinary planes"); special = sort(unique(special)); LI = LinearIndices(g.N)
    val(v, i, j) = v isa Number ? v : periodicXY ? v[mod1(i, n[1]), mod1(j, n[2])] : v[clamp(i, 1, n[1]), clamp(j, 1, n[2])]
    gapOf(k) = haskey(gaps, k) ? gaps[k] : 1 <= k < n[3] ? ntuple(v -> (mods[v][:, :, k] .+ mods[v][:, :, k+1]) ./ 2, 3) : (0.0, 0.0, 0.0)
    pad3(gm) = [T(val(gm[v], i - 1, j - 1)) for v in 1:3, i in 1:g.N[1], j in 1:g.N[2], _ in 1:3]
    padD(k, o) = haskey(aniso, k) ? vec([T(val(aniso[k][v > 4 ? v : v + o], i - 1, j - 1)) for v in 1:6, i in 1:g.N[1], j in 1:g.N[2]]) : zeros(T, 6)
    planes = map(special) do k
        gl, gu = gapOf(k - 1), relief !== nothing && k == relief.kb ? (0.0, 0.0, 0.0) : gapOf(k); L = k == n[3] ? load : 0.0; r = zeros(T, 6, n[1], n[2])
        for j in 1:n[2], i in 1:n[1]
            s = sum(H.wxy[a] * (val(gl[1], i + (a - 1) % 3 - 1, j + (a - 1) ÷ 3 - 1) + val(gu[1], i + (a - 1) % 3 - 1, j + (a - 1) ÷ 3 - 1)) / 2 for a in 1:9); l = val(L, i, j); mv = (haskey(aniso, k) ? val(aniso[k][11], i, j) : 0.0) - (haskey(aniso, k - 1) ? val(aniso[k-1][11], i, j) : 0.0); s += mv; r[4, i, j] = mv; haskey(aniso, k - 1) && (r[5, i, j] = val(aniso[k-1][12], i, j)); haskey(aniso, k) && (r[6, i, j] = val(aniso[k][12], i, j))
            r[1, i, j] = 1 / s; r[2, i, j] = 1 / (s + l); r[3, i, j] = l; rih[i+1, j+1, k+1] = 1 / s
        end
        off = Int32(3 * (k - 1) * nxy); (k=Int32(k), k0=Int32(k * nxy), ml=PlaneMat(dev(vec(pad3(gl))), off), mu=PlaneMat(dev(vec(pad3(gu))), off), r2=dev(r), dl=dev(padD(k - 1, 6)), du=dev(padD(k, 0)), has=(haskey(aniso, k - 1), haskey(aniso, k)))
    end
    RL = relief; kb = RL === nothing ? n[3] : RL.kb                      # relief.jl: rows of the planes above kb and the upper half of plane kb
    if RL !== nothing; (kb in special && all(<=(kb), special) && RL.kb + RL.nl - 1 == n[3] && load == 0 && osc === nothing) || error("relief: kb special, nothing special above it, planes up to nz, water given to relief()"); (periodicXY ? (pml[1] == 0, pml[2] == 0) : (false, false)) == RL.per || periodicXY || error("relief: per")
        for (d, Ld) in enumerate(pml); Ld > 0 || continue; for s in (1, 2), a in 1:Ld+3; v = selectdim(RL.zs, d, s == 1 ? a : n[d] + 1 - a); w = selectdim(RL.zs, d, s == 1 ? 1 : n[d]); (v == w && all(x -> abs(x - round(x)) < 1e-6, v)) || error("relief: flat along the normal and on a node plane in the layers and 3 columns beside them"); end; end
        Di = zeros(T, 3, 3, n[1], n[2], RL.nl); Dl, e0, e1, nch = massBlocks(RL; low=[1.0 / rih[i+1, j+1, kb+1] for i in 1:n[1], j in 1:n[2]]); e0 > 1.6 && println("relief: D^-1 A $(round(e0; digits=2)) -> $(round(e1; digits=2)) (< 2), $nch nodes with a larger mass block"); for l in 1:RL.nl, j in 1:n[2], i in 1:n[1]; RL.ext[i, j, l] == 0 || continue; Di[:, :, i, j, l] .= inv(Symmetric(Dl[:, :, i, j, l])); end
        for l in 1:RL.nl, j in 1:n[2], i in 1:n[1]; rih[i+1, j+1, kb+l] = Di[1, 1, i, j, l]; end; end
    rizh = copy(rih); RL === nothing ? (n[3] in special && for j in 1:n[2], i in 1:n[1]; rizh[i+1, j+1, n[3]+1] = 1 / (1 / rih[i+1, j+1, n[3]+1] + val(load, i, j)); end) : (for l in 1:RL.nl, j in 1:n[2], i in 1:n[1]; rizh[i+1, j+1, kb+l] = Di[3, 3, i, j, l]; end)
    segs = Tuple{Int,Int}[]; a0 = 0; for k in vcat(special, n[3] + 1); k - 1 - a0 > 0 && push!(segs, (a0, k - 1 - a0)); a0 = k; end; RL === nothing || filter!(q -> q[1] < kb, segs)
    m, ri = dev(mh), dev(vec(rih)); z0() = KA.zeros(backend, T, 3Np); y = z0(); u = init === nothing ? z0() : dev(padField(g, init[1], T)); um = init === nothing ? z0() : dev(padField(g, init[2], T))
    sI = Int32[]; sV = Vector{T}[]
    source === nothing || for (node, amp) in source.nodes, (q, o) in enumerate(F.off), e in 1:3          # nodes: node => force vector
        G = node - o; G[3] in special && error("source next to a special plane")
        push!(sI, 3(LI[G+CartesianIndex(1, 1, 1)] - 1) + e); push!(sV, [T(rih[G+CartesianIndex(1, 1, 1)] * sum(F.R[e, c, q, s] * amp[c] for c in 1:3)) for s in 1:3])
    end
    length(unique(sI)) == length(sI) || (d = Dict{Int32,Vector{T}}(); for (i, v) in zip(sI, sV); d[i] = get(d, i, zeros(T, 3)) .+ v; end; sI = collect(keys(d)); sV = [d[i] for i in sI])
    sIdx, sVal = isempty(sI) ? (nothing, nothing) : (dev(sI), dev(reduce(hcat, sV))); recIdx = dev(Int32[3(LI[I+CartesianIndex(1, 1, 1)] - 1) + c for I in receivers for c in 1:3]); nrc = 3length(receivers)
    rec = KA.zeros(backend, T, max(1, nrc), steps); nx, nxy32, n32, P32, dmp = Int32(g.N[1]), Int32(nxy), Int32.(n), Int32.(P), T(damping)
    K1, K2, P1, P2, Src, Rc, Wr = k_firstZ!(backend, wg), k_secondZ!(backend, wg), k_firstPlane!(backend, (32, 4)), k_secondPlane!(backend, (32, 4)), k_source!(backend, 64), k_receive!(backend, 64), k_wrap!(backend, wg)
    WrY = k_wrapY!(backend, wg)
    wrap!(v) = periodicXY && (pml[1] > 0 ? WrY(v, Int32(1), n32[2], nx, nxy32; ndrange=g.N) : Wr(v, Int32(1), n32[1], n32[2], nx, nxy32; ndrange=g.N))      # a layer on x: fixed ends, periodic in y only
    wrap!(u); wrap!(um)
    amps = Float64[]; t0 = 0.0; WK = k_water!(backend, (32, 4)); tp = isempty(planes) ? nothing : planes[end]; osc === nothing || tp.k == n[3] || error("water needs the top plane special")
    c2, et, eo = osc === nothing ? (nothing, nothing, nothing) : (dev([T(val(osc[v], i, j)) for v in 1:2, i in 1:n[1], j in 1:n[2]]), KA.zeros(backend, T, n[1], n[2]), KA.zeros(backend, T, n[1], n[2]))
    any(>(0), pml) && periodicXY && all(>(0), pml) && error("pml: periodic in one direction at most")
    restOf(an) = (rd = Dict{Int,Function}(); for k in special; (haskey(an, k - 1) || haskey(an, k)) || continue; rd[k] = (v, i, j) -> (e = (1, 3, 4, 2)[v]; 0.5 * ((haskey(an, k) ? val(an[k][e], i, j) : 0.0) + (haskey(an, k - 1) ? val(an[k-1][e+6], i, j) : 0.0))); end; rd); restA = restOf(aniso)
    slabs = any(>(0), pml) ? pmlSlabs(backend, T, n, pml, (v, i, j, k) -> RL !== nothing && k >= RL.zs[i, j] - 1e-6 ? 0.0 : v > 2 ? (haskey(aniso, k) ? val(aniso[k][v+2], i, j) : 0.0) : haskey(gaps, k) ? val(gaps[k][v+1], i, j) : (mods[v+1][i, j, k] + mods[v+1][i, j, k+1]) / 2, restA, special;
        Cq=atten === nothing ? nothing : (v, i, j, k) -> v > 2 ? (haskey(aniso, k) ? val(atten.aniso[k][v+2], i, j) : 0.0) : haskey(gaps, k) ? val(atten.gaps[k][v+1], i, j) : (v == 1 ? -2 / 3 : 1.0) * (atten.mq[i, j, k] + atten.mq[i, j, k+1]) / 2, restq=atten === nothing ? restA : restOf(atten.aniso)) : []
    if atten !== nothing                                             # same layout as the elastic planes
        (keys(atten.gaps) == keys(gaps) && keys(atten.aniso) == keys(aniso)) || error("atten: gaps and aniso need the same keys")
        gq(k) = haskey(gaps, k) ? atten.gaps[k] : 1 <= k < n[3] ? (a = (atten.mq[:, :, k] .+ atten.mq[:, :, k+1]) ./ 2; (0.0, -2 / 3 .* a, a)) : (0.0, 0.0, 0.0)
        padQ(k, o) = haskey(aniso, k) ? vec([T(val(atten.aniso[k][v > 4 ? v : v + o], i - 1, j - 1)) for v in 1:6, i in 1:g.N[1], j in 1:g.N[2]]) : zeros(T, 6)
        mq = dev(vec([T(periodicXY ? atten.mq[mod1(i - 1, n[1]), mod1(j - 1, n[2]), clamp(k - 1, 1, n[3])] : atten.mq[clamp(i - 1, 1, n[1]), clamp(j - 1, 1, n[2]), clamp(k - 1, 1, n[3])]) for i in 1:g.N[1], j in 1:g.N[2], k in 1:g.N[3]]))
        pq = [(ml=PlaneMat(dev(vec(pad3(gq(q.k - 1)))), Int32(3 * (q.k - 1) * nxy)), mu=PlaneMat(dev(vec(pad3(gq(q.k)))), Int32(3 * (q.k - 1) * nxy)), dl=dev(padQ(q.k - 1, 6)), du=dev(padQ(q.k, 0))) for q in planes]
        gm = z0(); zt = KA.zeros(backend, T, 9Np); ab = T.((atten.relax.a..., atten.relax.b...)); KZ = k_zeta!(backend, 256)
    end

    PM, PF, PR = k_pmlMemory!(backend, (32, 4, 2)), k_pmlForce!(backend, (32, 4, 2)), k_pmlRest!(backend, (32, 4, 2)); Lp, Zp = Int32.(pml), (T(zmax), T(shift), T(mix))
    riz = isempty(slabs) && sphere === nothing && core === nothing && cross === nothing ? nothing : dev(vec(rizh)); (sphere === nothing && core === nothing) || (atten === nothing && RL === nothing) || error("spherical terms with attenuation or relief: not written")
    if sphere !== nothing; sa, SP, c3 = dev(T.(sphere.a)), k_sphere!(backend, (32, 4, 2)), T(3sphere.hR); end
    if cross !== nothing; (atten === nothing && RL === nothing && all(==(0), P)) || error("cross: attenuation, relief and sponge not written"); CC = dev(vec(crossCoef(T, n, g.N, gapOf, val, cross === true ? ((i, j) -> 1.0) : cross, periodicXY))); CS = KA.zeros(backend, T, 6Np); X1, X2, X3, X4 = k_crossK!(backend, wg), k_crossKF!(backend, wg), k_crossM!(backend, wg), k_crossMF!(backend, wg); nc = (g.N[1] - 1, g.N[2] - 1, g.N[3] - 1); end
    if core !== nothing; 1 in special || error("core: plane 1 must be special"); nf = core.nf; z3() = KA.zeros(backend, T, n[1], n[2], nf); ff, fo, fr = z3(), z3(), z3(); dc = KA.zeros(backend, T, n[1], n[2]); mk(g) = (g > 0 ? core.mf[g] : 0.0); fD = dev([T(2 / (mk(k - 1) + (k < nf ? core.mf[k] : 0.0))) for k in 1:nf])
        fk, fmm, fwc, fwt, nf32, cLs, cLb, cd = dev(T.(core.kf)), dev(T.(core.mf)), T(core.wc), dev([T(val(core.wt, i, j)) for i in 1:n[1], j in 1:n[2]]), Int32(nf), Int32(core.Ls), Int32(core.Lb), T(core.damping); F1, F2, FC = k_fluid1!(backend, (32, 4, 2)), k_fluid2!(backend, (32, 4, 2)), k_cmb!(backend, (32, 4)); end
    if RL !== nothing; kb32, nl32, nr = Int32(kb), Int32(RL.nl), (n[1], n[2], RL.nl); Kr, Ar, ext, Dr = dev(RL.K), dev(T.(RL.M .+ RL.K ./ 12)), dev(RL.ext), dev(Di); tb, tw = KA.zeros(backend, T, 3, nr...), KA.zeros(backend, T, 3, nr...); yl = KA.zeros(backend, T, 3, n[1], n[2]); qb = only(filter(q -> q.k == kb, planes))
        sea = dev([T(RL.sea[i, j][v]) for v in 1:4, i in 1:n[1], j in 1:n[2]]); oc = RL.osc === nothing ? nothing : dev([T(RL.osc[v][i, j]) for v in 1:2, i in 1:n[1], j in 1:n[2]]); er, eq = KA.zeros(backend, T, n[1], n[2]), KA.zeros(backend, T, n[1], n[2])
        TI, ST, GA, RW, RF, R2, LP = k_tie!(backend, (32, 4, 2)), k_stencil!(backend, (32, 4, 2)), k_gather!(backend, (32, 4)), k_reliefWater!(backend, (32, 4)), k_reliefForce!(backend, (32, 4, 2)), k_reliefSecond!(backend, (32, 4, 2)), k_lowPlane!(backend, (32, 4)); one2 = dev(ones(T, size(qb.r2)))
        for v in (u, um); TI(v, ext, kb32, nx, nxy32; ndrange=nr); wrap!(v); end; end
    if rest !== nothing; (relief === nothing && cross === nothing) || error("rest: relief and cross not written"); rD, rQ = dev(restPad(T, rest.D, g.N, n, periodicXY)), atten === nothing ? nothing : dev(restPad(T, rest.Dq, g.N, n, periodicXY)); KR = k_restSH!(backend, wg); end      # restSH.jl: N - L of the ordinary gaps
    for s in 1:steps
        s == 6 && (KA.synchronize(backend); t0 = time())                  # the first steps compile
        hook === nothing || hook(:before, s, u, um)                       # ../injection/inject.jl: imposed field, force on the edge of the window
        for (o, l) in segs; K1(y, u, m, ri, F.fK, Int32(1), nx, nxy32, Int32(o); ndrange=(n[1], n[2], l)); end
        for q in planes; P1(y, u, q.ml, q.mu, RL !== nothing && q.k == kb ? one2 : q.r2, q.dl, q.du, q.has, H.Kl, H.Ku, Int32(1), nx, nxy32, q.k0; ndrange=n[1:2]); end
        rest === nothing || KR(y, u, rD, ri, T(1), T(2), T(0), nx, nxy32; ndrange=n)
        for q in slabs; PM(q.U, q.V, q.fx, q.fy, u, um, q.i0, q.j0, n32, Lp, Zp, nx, nxy32, q.corner; ndrange=size(q.U)[2:4]); end
        for q in slabs; PF(y, u, q.U, q.V, q.fx, q.fy, q.C, q.R, q.ks, ri, riz, q.i0, q.j0, n32, Lp, Zp, nx, nxy32, q.corner, q.cut; ndrange=(length(q.I), length(q.J), n[3])); end
        sphere === nothing || SP(y, u, sa, c3, ri, riz, n32..., nx, nxy32, periodicXY; ndrange=n)
        if cross !== nothing; X1(CS, u, CC, nx, nxy32; ndrange=nc); X2(y, CS, ri, riz, nx, nxy32; ndrange=n); end
        if core !== nothing; F1(fr, ff, u, fk, fmm, fD, fwc, fwt, n32[1], n32[2], nf32, nx, nxy32, periodicXY; ndrange=(n[1], n[2], nf)); F2(fo, dc, ff, fr, fk, fmm, fD, n32[1], n32[2], nf32, periodicXY, cLs, cLb, cd; ndrange=(n[1], n[2], nf)); ff, fo = fo, ff; FC(y, dc, riz, fwc, fwt, n32[1], n32[2], nx, nxy32, periodicXY; ndrange=n[1:2]); end
        if RL !== nothing
            ST(tb, Kr, u, nl32, kb32, nx, nxy32; ndrange=nr); GA(tb, ext, nl32; ndrange=n[1:2])
            if oc !== nothing; fill!(tw, zero(T)); RW(tw, er, eq, u, sea, oc, kb32, nx, nxy32, Int32(n[3]), n32, P32, dmp, Lp, Zp; ndrange=n[1:2]); GA(tw, ext, nl32; ndrange=n[1:2]); er, eq = eq, er; end
            RF(y, tb, Dr, kb32, nx, nxy32, n32, Lp, tw; ndrange=nr)
        end
        if atten !== nothing
            RL === nothing || error("relief with attenuation: not written (the cells would be elastic)")
            for (o, l) in segs; K1(gm, u, mq, ri, F.fD, Int32(1), nx, nxy32, Int32(o); ndrange=(n[1], n[2], l)); end
            for (q, e) in zip(planes, pq); P1(gm, u, e.ml, e.mu, q.r2, e.dl, e.du, q.has, H.Kl, H.Ku, Int32(1), nx, nxy32, q.k0; ndrange=n[1:2]); end
            rest === nothing || KR(gm, u, rQ, ri, T(1), T(4 / 3), T(-2 / 3), nx, nxy32; ndrange=n)
            for q in slabs; PF(gm, u, q.U, q.V, q.fx, q.fy, q.Cq, q.Rq, q.ks, ri, riz, q.i0, q.j0, n32, Lp, Zp, nx, nxy32, q.corner, q.cut; ndrange=(length(q.I), length(q.J), n[3])); end
            KZ(y, zt, gm, ab...; ndrange=3Np)
        end
        if osc !== nothing; WK(y, et, eo, u, c2, tp.r2, Int32(1), nx, tp.k0, tp.k, n32, P32, dmp, Lp, Zp; ndrange=n[1:2]); et, eo = eo, et; end
        sIdx === nothing || Src(y, sIdx, sVal, T(source.values[s, 1]), T(source.values[s, 2]), T(source.values[s, 3]); ndrange=length(sI)); RL === nothing || TI(y, ext, kb32, nx, nxy32; ndrange=nr); wrap!(y)
        for (o, l) in segs; K2(um, u, y, m, ri, F.fA, Int32(1), nx, nxy32, Int32(o), n32, P32, dmp, Lp, Zp; ndrange=(n[1], n[2], l)); end
        if RL !== nothing; ST(tb, Ar, y, nl32, kb32, nx, nxy32; ndrange=nr); GA(tb, ext, nl32; ndrange=n[1:2]); LP(yl, y, qb.ml, qb.mu, H.Al, H.Au, Int32(1), nx, nxy32, qb.k0, qb.has, qb.dl, qb.du; ndrange=n[1:2])
            R2(um, u, y, tb, yl, Dr, kb32, nx, nxy32, n32, P32, dmp, Lp, Zp; ndrange=nr); TI(um, ext, kb32, nx, nxy32; ndrange=nr); end
        for q in planes; RL !== nothing && q.k == kb && continue; P2(um, u, y, q.ml, q.mu, q.r2, q.dl, q.du, q.has, H.Al, H.Au, Int32(1), nx, nxy32, q.k0, q.k, n32, P32, dmp, Lp, Zp; ndrange=n[1:2]); end
        rest === nothing || KR(um, y, rD, ri, T(1 / 12), T(2), T(0), nx, nxy32; ndrange=n)
        if cross !== nothing; X3(CS, y, CC, nx, nxy32; ndrange=nc); X4(um, CS, ri, riz, nx, nxy32; ndrange=n); end
        shift > 0 && for q in slabs; PR(um, u, q.U, q.V, q.i0, q.j0, n32, Lp, Zp, nx, nxy32, q.corner; ndrange=(length(q.I), length(q.J), n[3])); end
        RL !== nothing && shift > 0 && TI(um, ext, kb32, nx, nxy32; ndrange=nr)
        hook === nothing || hook(:after, s, u, um); wrap!(um); u, um = um, u
        nrc > 0 && Rc(rec, u, recIdx, Int32(s); ndrange=nrc); s % 50 == 0 && KA.synchronize(backend)
        report > 0 && s % report == 0 && (push!(amps, (a = Float64(sum(abs2, u)); isfinite(a) ? Float64(maximum(abs, u)) : NaN)); isfinite(amps[end]) || break)
    end
    KA.synchronize(backend); sec = time() - t0
    (traces=reshape(Array(rec), max(1, nrc) == nrc ? 3 : 1, :, steps), seconds=sec, rate=prod(n) * (steps - 5) / sec / 1e6, amps=amps, field=keepField ? unpadField(g, u) : nothing, bytes=sizeof(T) * (3Np * 4 + Np + (atten === nothing ? 0 : 13Np)), pmlBytes=pmlBytes(slabs))
end
