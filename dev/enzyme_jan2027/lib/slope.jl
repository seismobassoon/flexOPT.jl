# Richards equation under a real surface z = h(x): OPT3 rows cut by the surface (src/cutCells), 2-D.
#   ∂θ(ψ)/∂t = ∇·(K(ψ) ∇H) ,  H = ψ + z ,  K = Ks Kr(ψ);   on the surface: inflow K ∂H/∂n = rain n_z - κ max(ψ, 0)
# Weak form: the flux through the surface is the line integral ∫_Γ W (...) ds, W = test function (bilinear hat).
# The last term lets the water out where the ground is saturated (springs, and rain that cannot enter).
# Void nodes read by the stencils: H_ghost = polynomial through the ground nodes around the foot point, H_all = E H_ground.
# K and θ of a ghost are taken at a ψ extrapolated linearly (map F), no further from the mean of the ground nodes (map T, positive weights)
# than a slope |∇ψ| = `limit`: 1 is the largest slope of a steady rain or of water at rest; in a dry ground a steeper front would overshoot.
# The rows of the void nodes are added to the ground rows with the weights of T. With polynomial weights, of both signs, the rain
# would be taken out of some dry nodes and Newton would not converge. Other walls: no flow by mirror symmetry.
struct Slope{S<:Soil}
    soil::S; shape::NTuple{2,Int}; Δ::Float64; x::Vector{Float64}; zlevels::Vector{Float64}
    nbr::Matrix{Int32}; m::Vector{Int32}; j::Vector{Int32}
    w::Matrix{Float64}; Γ::Matrix{Float64}      # [product, row], [slot, row]: integrals over the ground part of each test function, m² / Δ² and m²
    rows::Vector{Int}; z::Vector{Float64}; Ks::Vector{Float64}
    E::SparseMatrixCSC{Float64,Int}; F::SparseMatrixCSC{Float64,Int}; T::SparseMatrixCSC{Float64,Int}; reach::Vector{Float64}; Sm::SparseMatrixCSC{Float64,Int}; P::SparseMatrixCSC{Float64,Int}; own::Vector{Int}
    B::SparseMatrixCSC{Float64,Int}             # hat functions at the points of the surface (node, point)
    xq::Matrix{Float64}; nq::Matrix{Float64}; ds::Vector{Float64}; κ::Float64
    fixed::Vector{Int}; Hfixed::Vector{Float64} # ground unknowns with a fixed head
    fraction::Matrix{Float64}; selfcheck::Float64
end

"Points, normals and lengths of the surface inside the grid cells (same simplices as the cell moments), 2 Gauss points per segment."
function surfacePoints(φ, Δ, columns)
    X = NTuple{2,Float64}[]; N = NTuple{2,Float64}[]; S = Float64[]                    # X in cells, node (1, 1) at (1, 1)
    for k in 1:size(φ, 2)-1, i in columns, tri in (((0, 0), (1, 0), (1, 1)), ((0, 0), (0, 1), (1, 1)))
        f = [φ[i + a, k + b] for (a, b) in tri]; any(<=(0), f) && any(>(0), f) || continue
        P = [(i + a, k + b) for (a, b) in tri]; c = NTuple{2,Float64}[]
        for (a, b) in ((1, 2), (2, 3), (1, 3))
            (f[a] <= 0) != (f[b] <= 0) && push!(c, P[a] .+ f[a] / (f[a] - f[b]) .* (P[b] .- P[a]))
        end
        g = [P[2][1]-P[1][1] P[2][2]-P[1][2]; P[3][1]-P[1][1] P[3][2]-P[1][2]] \ [f[2] - f[1], f[3] - f[1]]
        n = Tuple(g ./ norm(g)); len = hypot((c[2] .- c[1])...)
        for t in (0.5 - sqrt(1 / 12), 0.5 + sqrt(1 / 12)); push!(X, c[1] .+ t .* (c[2] .- c[1])); push!(N, n); push!(S, len * Δ / 2); end
    end
    return X, N, S
end

"H_all = E H_ground on the needed void nodes: degree `q`, Gaussian weights around the foot point."
function headMap(own, needed, foot, q; sigma=2.0, radius=3.5)
    LI = LinearIndices(own); rank = zeros(Int, size(own)); list = findall(own); rank[list] .= eachindex(list); n1 = size(own, 1)
    I_, J_, V_ = [LI[I] for I in list], collect(eachindex(list)), ones(length(list))
    ex = flexOPT._ghostExponents(q)
    for I in needed
        xb = foot(I); r = radius; pts = NTuple{2,Int}[]
        while length(pts) < 2length(ex)
            empty!(pts); c = ceil(Int, r) + 1; i0, k0 = round.(Int, xb)
            for i in i0-c:i0+c, k in max(1, k0 - c):min(size(own, 2), k0 + c)
                ii = i < 1 ? 2 - i : i > n1 ? 2n1 - i : i                               # mirror at the walls
                own[ii, k] && hypot(i - xb[1], k - xb[2]) <= r && push!(pts, (i, k))
            end
            r += 1
        end
        V = reduce(vcat, [flexOPT._gMono(p, xb, ex)' for p in pts])
        W = Diagonal([exp(-(hypot((p .- xb)...) / sigma)^2 / 2) for p in pts])
        c = flexOPT._gMono(Tuple(I), xb, ex)' * (pinv(W * V) * W)
        for (p, v) in zip(pts, c)
            ii = p[1] < 1 ? 2 - p[1] : p[1] > n1 ? 2n1 - p[1] : p[1]
            push!(I_, LI[I]); push!(J_, rank[ii, p[2]]); push!(V_, v)
        end
    end
    return sparse(I_, J_, V_, length(own), length(list)), [LI[I] for I in list]
end

"""
Water balance. The sum of the rows should be zero (divergence), but each OPT row has its own Taylor polynomials of K and H: near the surface,
where K varies fast, a part remains, D_a = K_a Σ_c Sm[a, c] H_c for the node a. It is given back to the ground nodes around (weights P, sum 1).
For smooth fields the D_a of neighbours cancel, so that the order is kept.
"""
function balanceMaps(w, nbr, rows, tm, tj, own, φ, balance; depth=5.0)
    N = length(own); near = [I for I in CartesianIndices(own) if φ(Tuple(I)...) > -depth]; isnear = falses(size(own)); isnear[near] .= true
    balance || return spzeros(N, N), spzeros(count(own), N)
    I_, J_, V_ = Int[], Int[], Float64[]
    for i in rows, t in eachindex(tm)
        a = nbr[tm[t], i]; isnear[a] && (push!(I_, a); push!(J_, nbr[tj[t], i]); push!(V_, w[t, i]))
    end
    used = sort(unique(I_)); CI = CartesianIndices(own)
    M, ownIndex = headMap(own, CI[used], Tuple, 0)
    return sparse(I_, J_, V_, N, N), sparse((M - sparse(ownIndex, eachindex(ownIndex), 1.0, N, length(ownIndex)))')
end

"""
    Slope(tab, soil, h, L, Δ; Ks, κ, bottomHead, q, qlaw, qtest, limit, balance)
Section 0 ≤ x ≤ L, 0 ≤ z ≤ h(x) (`h` of zero slope at both ends). `Ks(x, z)`; `bottomHead(x)` or `nothing` (closed bottom).
"""
function Slope(tab::PoissonTables{2}, soil, h, L, Δ; Ks, κ=0.0, bottomHead=nothing, q=2, qlaw=1, qtest=0, limit=1.0, balance=true)
    nx, nz = round(Int, L / Δ) + 1, ceil(Int, maximum(h, 0:Δ/4:L) / Δ) + 5; pad = 3
    isapprox((nx - 1) * Δ, L) || error("L must be a multiple of Δ")
    mirrored(x) = (x = abs(x); x > L ? 2L - x : x)
    height(x) = h(mirrored(x))
    ax = ([(i - 1 - pad) * Δ for i in 1:nx+2pad], [(k - 1) * Δ for k in 1:nz])
    level = flexOPT.levelSetFromFunction(p -> (v = (p[2] - height(p[1])) / Δ; abs(v) < 1e-6 ? 0.0 : v), ax)
    scheme = redirect_stdout(() -> flexOPT.CutCellScheme(poissonParameters(2)), devnull)
    geom = flexOPT.CutCellGeometry(level; maxDegree=scheme.maxDegree)
    # cut rows: the recipe is linear in κ, so 9 colourings of κ give every product κ_m u_j of every row
    full = size(level.φ); NP = prod(full)
    shape = (timePointsUsedForOneStep=1, NpointsSpace=NP, NField=1, NForceField=1, spaceShape=full)
    inside = [I for I in flexOPT.cutNodes(geom) if pad < I[1] <= pad + nx]; probe = CartesianIndex(pad + nx ÷ 2, 4)
    slot = Dict(o => s for (s, o) in pairs(tab.offsets)); CI = CartesianIndices(full)
    product = Dict((m, j) => t for (t, (m, j)) in enumerate(Iterators.product(1:9, 1:9)))
    cut = Dict(I => (zeros(81), zeros(9)) for I in [inside; probe])
    for c in CartesianIndices((0:2, 0:2))
        κs = [Float64(mod(i, 3) == c[1] && mod(k, 3) == c[2]) for i in 1:full[1], k in 1:full[2]]
        out = flexOPT.cutCellRows(scheme, geom, [inside; probe], [κs], shape)
        for (row, entries) in out.A
            I = CI[row]; o = ntuple(d -> mod(c[d] - I[d] + 1, 3) - 1, 2)
            for (col, v) in entries; cut[I][1][product[(slot[o], slot[Tuple(CI[col] - I)])]] += v; end
        end
        c == CartesianIndex(0, 0) && for (row, entries) in out.R, (col, v) in entries
            I = CI[row]; cut[I][2][slot[Tuple(CI[col] - I)]] += v
        end
    end
    w0 = zeros(81); for t in eachindex(tab.w); w0[product[(tab.m[t], tab.j[t])]] += tab.w[t]; end
    selfcheck = max(norm(cut[probe][1] - w0, Inf), norm(cut[probe][2] - tab.Γ, Inf))

    LI = LinearIndices((nx, nz)); N = nx * nz; reflect(i, n) = i < 1 ? 2 - i : i > n ? 2n - i : i
    mask = reshape(flexOPT.supportRowMask(geom), full)[pad+1:pad+nx, :] .> 0
    own = level.φ[pad+1:pad+nx, :] .<= 0
    nbr = zeros(Int32, 9, N); w = zeros(81, N); Γ = zeros(9, N); needed = falses(nx, nz)
    for I in CartesianIndices((nx, nz))
        mask[I] || continue
        i = LI[I]; half = (I[1] in (1, nx) ? 0.5 : 1.0) * (I[2] == 1 ? 0.5 : 1.0)       # half test functions at the walls
        a, b = get(cut, I + CartesianIndex(pad, 0), (w0, tab.Γ))
        w[:, i] = half .* a; Γ[:, i] = half * Δ^2 .* b
        for (s, o) in pairs(tab.offsets)
            J = CartesianIndex(reflect(I[1] + o[1], nx), reflect(I[2] + o[2], nz)); nbr[s, i] = LI[J]; own[J] || (needed[J] = true)
        end
    end
    φ(i, k) = ((k - 1) * Δ - height((i - 1) * Δ)) / Δ
    function foot(I)                                                                    # closest point of the surface, in cells
        t = Float64(I[1]); for _ in 1:30
            s = (φ(t - 1e-4, 1) - φ(t + 1e-4, 1)) / 2e-4; y = 1 - φ(t, 1)
            t += 0.7 * ((I[1] - t) + s * (I[2] - y)) / (1 + s^2)
        end
        return (t, 1 - φ(t, 1))
    end
    tab_m = [m for j in 1:9 for m in 1:9]; tab_j = [j for j in 1:9 for m in 1:9]
    E, ownIndex = headMap(own, findall(needed), foot, q); F, _ = headMap(own, findall(needed), foot, qlaw); T, _ = headMap(own, findall(needed), foot, qtest)
    d1 = T * [(i - 1) % nx for i in ownIndex] .- [(i - 1) % nx for i in 1:N]
    d2 = T * [(i - 1) ÷ nx for i in ownIndex] .- [(i - 1) ÷ nx for i in 1:N]; reach = limit * Δ .* hypot.(d1, d2)
    Sm, P = balanceMaps(w, nbr, findall(vec(mask)), tab_m, tab_j, own, φ, balance)
    X, n, ds = surfacePoints(level.φ[pad+1:pad+nx, :], Δ, 1:nx-1)
    Bi, Bj, Bv = Int[], Int[], Float64[]
    for (p, (a, b)) in pairs(X)
        i, k = min(floor(Int, a), nx - 1), floor(Int, b); u, v = a - i, b - k
        for (di, dk, c) in ((0, 0, (1-u)*(1-v)), (1, 0, u*(1-v)), (0, 1, (1-u)*v), (1, 1, u*v))
            c == 0 || (push!(Bi, LI[i+di, k+dk]); push!(Bj, p); push!(Bv, c); own[i+di, k+dk] || needed[i+di, k+dk] || error("surface node without ghost"))
        end
    end
    z = vec([(k - 1) * Δ for i in 1:nx, k in 1:nz])
    fixed = bottomHead === nothing ? Int[] : [r for (r, i) in pairs(ownIndex) if i <= nx]
    return Slope{typeof(soil)}(soil, (nx, nz), Δ, ax[1][pad+1:pad+nx], ax[2], nbr, tab_m, tab_j, w, Γ,
        findall(vec(mask)), z, vec([Float64(Ks((i - 1) * Δ, (k - 1) * Δ)) for i in 1:nx, k in 1:nz]), E, F, T, reach, Sm, P, ownIndex,
        sparse(Bi, Bj, Bv, N, length(X)), [(X[p][d] - 1) * Δ for d in 1:2, p in eachindex(X)], [n[p][d] for d in 1:2, p in eachindex(X)], ds, κ,
        fixed, [bottomHead((ownIndex[r] - 1) * Δ) for r in fixed], geom.fraction[pad+1:pad+nx-1, :], selfcheck)
end

@inline seep(κ, ψ) = κ * max(ψ, 0.0)
@inline dseep(κ, ψ) = Enzyme.autodiff(Enzyme.Forward, seep, Enzyme.Const(κ), Enzyme.Duplicated(ψ, 1.0))[1]

"Water in the ground [m²]: same integral as in the residual."
function storage(p::Slope, H)
    th = waterContent(p, H)
    return sum(p.Γ[s, i] * th[p.nbr[s, i]] for i in p.rows for s in 1:9)
end
"Outflow through the surface [m²/h] at each point, and head there."
function surfaceOut(p::Slope, H)
    ψ = p.B' * (p.E * H .- p.z); return seep.(p.κ, ψ) .* p.ds, ψ
end

"Residual and Jacobian on the ground unknowns; `inflow`: flux entering at each surface point, per length of surface [m/h]; `θold` at every node."
function system(p::Slope, H, θold, inflow, dt; jacobian=true)
    Ha = p.E * H; ψ, linear = lawHeads(p, H); N = length(ψ)            # ψ: for the laws
    K = p.Ks .* Kr.(Ref(p.soil), ψ); ψθ = p.T * (H .- p.z[p.own]); dth = (θ.(Ref(p.soil), ψθ) .- θold) ./ dt; R = zeros(N)
    nr = length(p.rows); nt = length(p.m)
    Threads.@threads for i in p.rows
        sum_ = 0.0
        @inbounds for s in 1:9; sum_ += p.Γ[s, i] * dth[p.nbr[s, i]]; end
        @inbounds for t in 1:nt; sum_ += p.w[t, i] * K[p.nbr[p.m[t], i]] * Ha[p.nbr[p.j[t], i]]; end
        R[i] = sum_
    end
    ψq = p.B' * (Ha .- p.z)
    R .-= p.B * ((inflow .- seep.(p.κ, ψq)) .* p.ds)
    SH = p.Sm * Ha
    r = p.T' * R .- p.P * (K .* SH); r[p.fixed] = H[p.fixed] .- p.Hfixed
    jacobian || return r, nothing
    dK = p.Ks .* dKr_enzyme.(Ref(p.soil), ψ); C = dθ_enzyme.(Ref(p.soil), ψθ) ./ dt
    I_ = Matrix{Int}(undef, 9, nr); J_ = similar(I_); V_ = zeros(9, nr); Vψ = zeros(9, nr); Vθ = zeros(9, nr)
    Threads.@threads for a in 1:nr
        i = p.rows[a]
        @inbounds for s in 1:9; c = p.nbr[s, i]; I_[s, a] = i; J_[s, a] = c; Vθ[s, a] = p.Γ[s, i] * C[c]; end
        @inbounds for t in 1:nt
            k = p.nbr[p.m[t], i]; c = p.nbr[p.j[t], i]
            V_[p.j[t], a] += p.w[t, i] * K[k]; Vψ[p.m[t], a] += p.w[t, i] * dK[k] * Ha[c]
        end
    end
    A = sparse(vec(I_), vec(J_), vec(V_), N, N) + p.B * Diagonal(dseep.(p.κ, ψq) .* p.ds) * p.B'
    L = Diagonal(linear) * p.F + Diagonal(1 .- linear) * p.T                              # ∂ψ/∂H
    A = p.T' * (A * p.E + sparse(vec(I_), vec(J_), vec(Vψ), N, N) * L + sparse(vec(I_), vec(J_), vec(Vθ), N, N) * p.T) - p.P * (Diagonal(K) * p.Sm * p.E + Diagonal(dK .* SH) * L)
    if !isempty(p.fixed)
        keep = ones(length(H)); keep[p.fixed] .= 0; A = Diagonal(keep) * A + Diagonal(1 .- keep)
    end
    return r, A
end

"One implicit Euler step (Newton, line search). `tol` (norm) in m²/h. Returns the number of iterations, or -1."
function slopeStep!(H, θold, p, inflow, dt; tol=1e-10, maxit=40)
    r, _ = system(p, H, θold, inflow, dt; jacobian=false); e = norm(r)
    for it in 1:maxit
        e <= tol && return it - 1
        _, A = system(p, H, θold, inflow, dt); δ = A \ r; s = 1.0; local Hn, rn, en
        while true
            Hn = H .- s .* δ; rn, _ = system(p, Hn, θold, inflow, dt; jacobian=false); en = norm(rn)
            (en < e || s < 1 / 64) && break
            s /= 2
        end
        H .= Hn; r = rn; e = en
    end
    return e <= tol ? maxit : -1
end
waterContent(p::Slope, H) = θ.(Ref(p.soil), p.T * (H .- p.z[p.own]))
"ψ used by the soil laws at every node: linear in the ghosts, within ±`reach` of the mean of the ground around; and which ghosts are linear."
function lawHeads(p::Slope, H)
    ψ = H .- p.z[p.own]; mean = p.T * ψ; d = p.F * ψ .- mean
    return mean .+ clamp.(d, -p.reach, p.reach), Float64.(abs.(d) .<= p.reach)
end

"March over [0, T], the step adapts to Newton; `record(t, H, out)` after each step, `out` = outflow through the surface."
function slopeMarch!(H, p, inflow, T, dt; tol=1e-10, dtmax=Inf, record=(a...) -> nothing)
    t = 0.0; its = 0; n = 0
    while t < T * (1 - 1e-12)
        dt = min(dt, dtmax, T - t); Hn = copy(H); k = slopeStep!(Hn, waterContent(p, H), p, inflow(t + dt), dt; tol)
        its += max(k, 0)
        if k < 0; dt /= 4; dt < 1e-9 && error("the step becomes too small at t = $t"); continue; end
        H .= Hn; t += dt; n += 1; record(t, dt, H, sum(surfaceOut(p, H)[1]))
        k <= 6 && (dt *= 1.5); k > 12 && (dt /= 2)
    end
    return n, its
end
