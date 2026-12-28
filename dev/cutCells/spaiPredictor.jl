# dev/cutCells/spaiPredictor.jl   (Claude, 21 Dec 2026, asked by N. Fuji)
# Hybrid predictor Q for the corrections u <- u + Q (b - A u) of the 3-D hill with ghosts: near27 inside and, for the
# nodes within `band` Δx of Γ, a local sparse approximate inverse (SPAI). For each unknown i of a band node, the row q_i,
# supported by the equations of the (2r+1)³ patch around the node (r = 1, 2), minimises ‖q A[patch, :] - e_i‖₂ over ALL
# the columns these rows touch. A is the complete condensed operator (ghosts, transposed void rows).
# Application with s Jacobi sweeps: start = centre (lumped) blocks inside, SPAI in the band; the sweeps update the
# inside nodes with near27, the band values being kept. Prints ρ(I - QA) (power iteration), the time of the q, and the
# number of distinct patches (rows equal up to translation, 10 digits).
#   FLEXOPT_DUMP_MF=<file> ... run3D.jl hill3D --tiny ;  julia --project=. -t 4 dev/cutCells/spaiPredictor.jl <file>
using JLD2, SparseArrays, LinearAlgebra, Printf, Random

"y = B r blockwise (r point-major, y field-major)."
function blocksField!(y, B, r, Ns, NF)
    Threads.@threads for k in 1:Ns
        for f in 1:NF
            v = 0.0; for e in 1:NF; v += B[f, e, k] * r[(k-1)*NF+e]; end; y[k+(f-1)*Ns] = v
        end
    end
    y
end
"Hybrid predictor (y, r) -> y ≈ A⁻¹ r; `spai` = nothing: near27 everywhere."
function hybridPredictor(C, D, P27, spai, isBand, s, Ns, NF)
    t1 = zeros(Ns * NF); t2 = zeros(Ns * NF); dy = zeros(Ns * NF)
    inside = [k + (f-1)*Ns for f in 1:NF for k in 1:Ns if isBand[k]]
    (y, r) -> begin
        blocksField!(y, C, r, Ns, NF)
        spai === nothing || (mul!(t2, spai, r); y[inside] .= @view t2[inside])
        for _ in 1:s
            mul!(t1, P27, y); t1 .= r .- t1; blocksField!(dy, D, t1, Ns, NF)
            spai === nothing || (dy[inside] .= 0)
            y .+= dy
        end
        y
    end
end
"SPAI rows of the nodes within bw Δx of Γ as a sparse matrix, with the band mask and statistics."
function spaiMatrix(A, nodes, dist, Ns, NF, bw, r)
    nb = BLAS.get_num_threads(); BLAS.set_num_threads(1)
    index = Dict(I => k for (k, I) in enumerate(nodes)); At = sparse(transpose(A))
    band = findall(<(bw), abs.(dist)); isBand = falses(Ns); isBand[band] .= true
    t = @elapsed out = spaiBand(At, nodes, index, Ns, NF, band, r)
    I_, J_, V_ = Int[], Int[], Float64[]
    for (b, k) in enumerate(band); eqs, q = out[b][1], out[b][2]
        for f in 1:NF, (jj, j) in enumerate(eqs); push!(I_, k + (f-1)*Ns); push!(J_, j); push!(V_, q[jj, f]); end
    end
    BLAS.set_num_threads(nb)
    res = [o[3] for o in out]
    @printf("  SPAI band %.0f Δx, patch %d³: %d nodes, %d distinct patches, %.1f s (%d threads); local residual mean %.3f max %.3f\n",
        bw, 2r + 1, length(band), length(unique(o[4] for o in out)), t, Threads.nthreads(), sum(res) / length(res), maximum(res))
    sparse(I_, J_, V_, Ns * NF, Ns * NF), isBand
end

function spaiBand(At, nodes, index, Ns, NF, bandNodes, r)
    # At = Aᵀ (columns = equations, point-major; its rows = unknowns, field-major)
    rv, nz = rowvals(At), nonzeros(At)
    out = Vector{Tuple{Vector{Int},Matrix{Float64},Float64,UInt64}}(undef, length(bandNodes))
    Threads.@threads :dynamic for b in eachindex(bandNodes)
        k = bandNodes[b]; I0 = nodes[k]
        eqs = Int[]; key = UInt64(0)
        for dz in -r:r, dy in -r:r, dx in -r:r
            q = get(index, (I0[1] + dx, I0[2] + dy, I0[3] + dz), 0); q == 0 && continue
            append!(eqs, (q - 1) * NF .+ (1:NF)); key = hash((dx, dy, dz), key)
        end
        cols = Dict{Int,Int}()
        for j in eqs, p in nzrange(At, j); get!(cols, rv[p], length(cols) + 1); end
        M = zeros(length(cols), length(eqs)); scale = 0.0
        for (jj, j) in enumerate(eqs), p in nzrange(At, j); M[cols[rv[p]], jj] = nz[p]; scale = max(scale, abs(nz[p])); end
        for (jj, j) in enumerate(eqs), p in nzrange(At, j)          # translation-invariant content of the patch
            abs(nz[p]) > 1e-12scale || continue
            c = rv[p]; kc = (c - 1) % Ns + 1; d = nodes[kc] .- I0
            key += hash((jj, d, (c - 1) ÷ Ns, round(Int, nz[p] / scale * 1e10)))
        end
        rhs = zeros(length(cols), NF)
        for f in 1:NF; c = get(cols, k + (f - 1) * Ns, 0); c > 0 && (rhs[c, f] = 1.0); end
        q = qr(M, ColumnNorm()) \ rhs
        out[b] = (eqs, q, norm(M * q - rhs) / sqrt(NF), key)
    end
    out
end

function spaiRho(applyQ!, A, n; its=300)
    Random.seed!(1); x = randn(n); x ./= norm(x); y = similar(x); q = similar(x); logs = Float64[]
    for it in 1:its
        mul!(y, A, x); applyQ!(q, y); x .-= q; s = norm(x); x ./= s; push!(logs, log(s))
    end
    exp(sum(@view logs[end-99:end]) / 100), x               # mean over 100 iterations: also for complex pairs
end

function spaiStudy(file)
    d = load(file); A = d["A"]; P27 = d["P27"]; D = d["D27"].inverse_blocks; C = d["centre"]
    nodes = d["nodes"]; NF = d["NF"]; Ns = d["Ns"]; dist = d["dist"]; n = Ns * NF
    @printf("%s: %d nodes, nnz(A) %.0f per row, %d threads\n", basename(file), Ns, nnz(A) / n, Threads.nthreads())
    for s in 0:2
        @printf("  near27 everywhere (no SPAI), sweeps %d: rho = %.3f\n", s, spaiRho(hybridPredictor(C, D, P27, nothing, falses(Ns), s, Ns, NF), A, n)[1])
    end
    for bw in (2.0, 3.0), r in (1, 2)
        Q, isBand = spaiMatrix(A, nodes, dist, Ns, NF, bw, r)
        for s in 0:2
            ρ, x = spaiRho(hybridPredictor(C, D, P27, Q, isBand, s, Ns, NF), A, n)
            en = sum(x[k+(f-1)*Ns]^2 for k in 1:Ns if isBand[k] for f in 1:NF)
            @printf("      sweeps %d: rho = %.3f (%.0f %% of the dominant mode in the band)\n", s, ρ, 100en); flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE) == abspath(@__FILE__) && foreach(spaiStudy, ARGS)
