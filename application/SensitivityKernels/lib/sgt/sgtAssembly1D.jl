# dev/cmbSGT/lib/sgtAssembly1D.jl   (Claude, 30 Dec 2026)
#
# elasticGlobalSystem (dev/spherical1Delastic/lib/elastic1D.jl) builds dense nf·n × nf·n
# matrices per zone: memory ∝ n², tens of GB for the lower mantle at h ≈ 0.1 km. The operators
# are local (stencils of a few nodes), so the same rows are obtained from overlapping windows
# of the zone: flexOPTZoneBasis on nodes a:b, keeping only the rows at least `margin` nodes away
# from an artificial window end. Memory ∝ n. Stage `assembly` of run.jl compares both.

"Sparse basis matrices of one zone, assembled by windows of `width` nodes."
function windowedZoneBasis(zk, config, recipes, model, seg; configs, nearRows, materials, width=400, margin=16)
    nf = _nfields(zk); n = length(seg.ξ)
    trip = Dict(key => (Int[], Int[], Float64[]) for key in (:T, :H0, :Hk, :HΛ))
    first_ = 1                                           # first row still to be produced
    while first_ <= n
        a = max(1, first_ - margin); b = min(n, a + width - 1)
        n - b < margin && (b = n)                        # no tiny last window
        last_ = b == n ? n : b - margin
        sub = merge(seg, (r=seg.r[a:b], ξ=seg.ξ[a:b])); nw = b - a + 1
        Bz = flexOPTZoneBasis(zk, config, recipes, model, sub; configs=configs, nearRows=nearRows, materials=materials)
        for key in keys(trip), jj in 1:nf*nw, f in 1:nf, i in first_:last_
            v = Bz[key][(f-1)*nw+i-a+1, jj]
            v == 0 && continue
            fj, ij = divrem(jj - 1, nw)
            push!(trip[key][1], (f - 1) * n + i); push!(trip[key][2], fj * n + a + ij); push!(trip[key][3], v)
        end
        first_ = last_ + 1
    end
    return Dict(key => sparse(t..., nf * n, nf * n) for (key, t) in trip)
end

"Same system as elasticGlobalSystem(kind, model, grid; scheme, ...), windowed assembly (flexOPT schemes only)."
function windowedGlobalSystem(kind::Symbol, model, grid; scheme, configs, recipes, nearRows=:fallback,
                              label=scheme, materials=elasticMaterials, width=400)
    segs = grid.segments; config = only(filter(c -> c.name == scheme, configs))
    dofmap = Matrix{Int}[]; kinds = Symbol[]; nd = 0; prevFluid = nothing; prevLast = Int[]
    for seg in segs
        zk = seg.fluid ? :fluid : kind
        kind === :SH && seg.fluid && error("SH grids must contain solid zones only")
        nf = _nfields(zk); n = length(seg.ξ); D = zeros(Int, nf, n)
        for i in 1:n, f in 1:nf
            i == 1 && prevFluid === seg.fluid && !isempty(prevLast) ? (D[f, i] = prevLast[f]) : (nd += 1; D[f, i] = nd)
        end
        push!(dofmap, D); push!(kinds, zk); prevFluid = seg.fluid; prevLast = D[:, n]
    end
    trip = Dict(key => (Int[], Int[], Float64[]) for key in (:T, :H0, :Hk, :HΛ, :Cpl))
    for (iz, seg) in enumerate(segs)
        Bz = windowedZoneBasis(kinds[iz], config, recipes, model, seg; configs=configs, nearRows=nearRows, materials=materials, width=width)
        g = vec(permutedims(dofmap[iz]))
        for key in (:T, :H0, :Hk, :HΛ)
            I, J, V = findnz(Bz[key])
            append!(trip[key][1], g[I]); append!(trip[key][2], g[J]); append!(trip[key][3], V)
        end
    end
    for iz in 2:length(segs)                             # solid–fluid coupling, as in elasticGlobalSystem
        lo, up = segs[iz-1], segs[iz]
        (lo.fluid == up.fluid || kind !== :PSV) && continue
        ξa = up.ξ[1]
        if lo.fluid
            q = dofmap[iz-1][1, end]; u = dofmap[iz][1, 1]; s = -ξa^2
        else
            u = dofmap[iz-1][1, end]; q = dofmap[iz][1, 1]; s = ξa^2
        end
        push!(trip[:Cpl][1], u, q); push!(trip[:Cpl][2], q, u); push!(trip[:Cpl][3], s, s)
    end
    mk(key) = sparse(trip[key]..., nd, nd)
    return ElasticGlobalSystem(kind, mk(:T), mk(:H0), mk(:Hk), mk(:HΛ), mk(:Cpl), dofmap, collect(segs), grid.R, label)
end
