# dev/geodynamica_dec2026/stages/check2dfreq.jl -- new famousEquations entry 2DsismoFreqIsoHetero (P-SV,
# frequency domain): OPT3 recipe, assembly, and plane-wave residuals (P and S, oblique) in a homogeneous medium:
# |A u| / |K u| at interior nodes for 4, 8, 16 points per wavelength (OPT3: should fall fast with ppw).
let
    recipe = geoRecipe("2DsismoFreqIsoHetero")
    N = 64; ρ = 1.0; λ = 2.0; μ = 1.0; vp = sqrt((λ + 2μ) / ρ); vs = sqrt(μ / ρ)
    o = ones(N, N); z = zeros(N, N)
    M = geoAssemble(recipe, [o .* ρ, z, z]; name="c2f_M").A
    kk = geoAssemble(recipe, [z, o .* λ, o .* μ]; name="c2f_K"); K = kk.A
    @printf("  2DsismoFreqIsoHetero: NField = %d, grid %s, %d × %d operator\n", kk.NField, kk.shape, size(K)...)
    Np = N * N; LI = LinearIndices((N, N)); θ = deg2rad(30); n̂ = (cos(θ), sin(θ))
    inner = [3 <= i <= N - 2 && 3 <= j <= N - 2 for i in 1:N, j in 1:N]
    rowsIn = [2(LI[i, j] - 1) + f for j in 1:N, i in 1:N, f in 1:2 if inner[i, j]]
    for (wave, c, d) in (("P", vp, n̂), ("S", vs, (-n̂[2], n̂[1]))), ppw in (4, 8, 16)
        k = 2π / ppw; ω = c * k
        u = zeros(ComplexF64, 2Np)
        for j in 1:N, i in 1:N
            ph = exp(-im * k * (n̂[1] * (i - 1) + n̂[2] * (j - 1)))
            u[LI[i, j]] = d[1] * ph; u[LI[i, j]+Np] = d[2] * ph
        end
        r = (-(ω^2) .* M .+ K) * u; ku = K * u
        @printf("  %s wave, %2d points per wavelength: |A u| / |K u| = %.2e\n", wave, ppw, norm(r[rowsIn]) / norm(ku[rowsIn]))
    end
end
