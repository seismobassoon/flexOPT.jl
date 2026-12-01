# dev/japanTrench_nov2026/stages/f_grid.jl
# Frequency-domain grid = the physical box padded with `spongeCells` on the four
# sides and the bottom (nothing on top: free surface). The padding takes the
# model of the nearest physical node (edge values extended), so the sponge sees
# no new contrast; inside it the mass damping γ(d) = γ0 (d/L)² grows towards the
# outer faces (d = distance into the sponge, L = spongeCells·dx,
# γ0 = 3 Vp_max ln(1/R) / (2L), the usual damping-profile formula).

spg = spongeCells
NxE, NyE, NzE = Nx + 2spg, Ny + 2spg, Nz + spg
freqIndex = [CartesianIndex(clamp(i - spg, 1, Nx), clamp(j - spg, 1, Ny), max(k - spg, 1))
             for i in 1:NxE, j in 1:NyE, k in 1:NzE]
padToFreqGrid(A) = A[freqIndex]
xE = collect(xBox[1] .+ ((1:NxE) .- 1 .- spg) .* dx)
yE = collect(yBox[1] .+ ((1:NyE) .- 1 .- spg) .* dx)
zE = collect(zBox[1] .+ ((1:NzE) .- 1 .- spg) .* dx)
@assert isapprox(xE[spg+1], xBox[1]) && isapprox(zE[spg+1], zBox[1])
solidE = padToFreqGrid(materialFS)
LIE = LinearIndices((NxE, NyE, NzE))
"linear index on the frequency grid of physical node (i, j, k)"
freqLinear(i, j, k) = LIE[i+spg, j+spg, k+spg]

spongeLength = spg * dx
spongeγ0 = 3 * vpMaximum * 1e3 * log(1 / FREQ.spongeR) / (2spongeLength)
spongeCellsInto(i, j, k) = max(spg + 1 - i, i - (Nx + spg), spg + 1 - j, j - (Ny + spg), spg + 1 - k, 0)
γE = [spongeγ0 * (spongeCellsInto(i, j, k) * dx / spongeLength)^2 for i in 1:NxE, j in 1:NyE, k in 1:NzE]

nFreqUnknowns = 3 * NxE * NyE * NzE
@printf("frequency grid: %d x %d x %d (%.2f M points, %.2f M complex unknowns), sponge %d cells = %.0f km, γ0 = %.3f 1/s\n",
    NxE, NyE, NzE, NxE * NyE * NzE / 1e6, nFreqUnknowns / 1e6, spg, spongeLength / 1e3, spongeγ0)
