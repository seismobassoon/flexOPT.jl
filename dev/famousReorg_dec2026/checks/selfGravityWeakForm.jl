# dev/famousReorg_dec2026/checks/selfGravityWeakForm.jl -- A5 check (28 Dec 2026, Claude-authored)
# The natural weak form flexOPT derives from the entry 1DsphericalElasticPSVFreqIsoSelfGravityHetero must be −(the
# element integrand of dev/pegs_dec2026/lib/selfGravSphere.jl sgSystem/sgOperator), block by block (test U, V, P ×
# trial U, V, P), at random values of r, materials, g, ω, l and of the test/trial values and slopes Xi, dXi, Xj, dXj.
ROOT = ENV["FLEXOPT_ROOT"]
Sys.isapple() && (using Metal)
include(joinpath(ROOT, "src", "batchFiles", "batchGPU.jl")); include(joinpath(ROOT, "src", "commonBatchs.jl"))
include(joinpath(ROOT, "src", "flexOPT.jl"))
using .commonBatchs, .flexOPT, Symbolics, Random, Printf
const F = flexOPT
const G = 6.674e-11
eq, _ = F.famousEquations("1DsphericalElasticPSVFreqIsoSelfGravityHetero")
g = F.weakTermGroups(F.naturalWeakForm(eq))
g0 = g[(0,)]; g1 = g[(1,)]
X = F.x
Uf, Vf, Pf = eq.fields
names(v) = string(Symbolics.tosymbol(v; escape = false))
rng = MersenneTwister(3); worst = 0.0
for trial in 1:5
    x = 3e6 + 3e6rand(rng); ρ = 3000 + 3000rand(rng); λ = 1e11 * (1 + rand(rng)); μ = 5e10 * (1 + rand(rng))
    A = C = λ + 2μ; Fm = λ; L = N = μ; gx = 5 + 5rand(rng); ω = 0.01 + 0.05rand(rng); l = rand(rng, 1:50)
    Λ = l * (l + 1); k = sqrt(Λ); c4 = 1 / (4π * G)
    val = Dict("ρω²r²" => -ω^2 * ρ * x^2, "Cr²" => x^2 * C, "Fr" => x * Fm, "Lr²" => x^2 * L, "Lr" => x * L,
        "kFr" => k * x * Fm, "kLr" => k * x * L, "mUU" => -4A + 4N - Λ * L, "mVV" => -Λ * A - L + 2N,
        "mUV" => k * (2A + L - 2N), "gUU" => -ρ * (4π * G * ρ * x^2 - 4gx * x), "kgr" => -k * ρ * gx * x,
        "ρr²" => ρ * x^2, "kρr" => k * ρ * x, "Gr²" => c4 * x^2, "GΛ" => Λ * c4)
    Xi, dXi, Xj, dXj = randn(rng, 4)
    # sgSystem integrand (weight wt = 1), K = ω²T + H0 + k Hk + Λ HΛ + G0 + k Gk + C0 + k Ck + P0 + Λ PΛ
    sg = zeros(3, 3)
    sg[1, 1] = ω^2 * ρ * x^2 * Xi * Xj + (-dXi * (x^2 * C * dXj + 2x * Fm * Xj) + Xi * (-2x * Fm * dXj + (-4A + 4N) * Xj)) +
               Λ * (-L * Xi * Xj) + (-ρ * (4π * G * ρ * x^2 - 4gx * x)) * Xi * Xj
    sg[1, 2] = k * (dXi * x * Fm * Xj + Xi * (-x * L * dXj + (2A + L - 2N) * Xj)) + k * (-ρ * gx * x) * Xi * Xj
    sg[2, 2] = ω^2 * ρ * x^2 * Xi * Xj + (-dXi * (x^2 * L * dXj - x * L * Xj) + Xi * (x * L * dXj + (-L + 2N) * Xj)) + Λ * (-A * Xi * Xj)
    sg[2, 1] = k * (-dXi * x * L * Xj + Xi * (x * Fm * dXj + (2A + L - 2N) * Xj)) + k * (-ρ * gx * x) * Xi * Xj
    sg[1, 3] = (-ρ * x^2) * Xi * dXj; sg[3, 1] = (-ρ * x^2) * dXi * Xj
    sg[2, 3] = k * (-ρ * x) * Xi * Xj; sg[3, 2] = k * (-ρ * x) * Xi * Xj
    sg[3, 3] = (-c4 * x^2) * dXi * dXj + Λ * (-c4) * Xi * Xj
    fo = zeros(3, 3)
    for row in 1:3, (col, fld) in enumerate((Uf, Vf, Pf))
        sub = Dict{Any,Any}()
        for (c2, f2) in enumerate((Uf, Vf, Pf))
            sub[Differential(X)(f2)] = c2 == col ? dXj : 0.0
        end
        for (c2, f2) in enumerate((Uf, Vf, Pf)); sub[f2] = c2 == col ? Xj : 0.0; end
        for v in Symbolics.get_variables(g0[row] + g1[row])
            nm = names(v); haskey(val, nm) && (sub[v] = val[nm])
        end
        e0 = Symbolics.value(Symbolics.substitute(Symbolics.substitute(g0[row], sub), sub))
        e1 = Symbolics.value(Symbolics.substitute(Symbolics.substitute(g1[row], sub), sub))
        fo[row, col] = Float64(Xi * e0 + dXi * e1)
    end
    rel = maximum(abs(fo[i] + sg[i]) / max(abs(sg[i]), 1e-300) for i in eachindex(sg) if sg[i] != 0 || fo[i] != 0)   # per block
    @printf("trial %d (l = %d): max over the 9 blocks of |weak(flexOPT) + sgSystem| / |sgSystem| = %.1e\n", trial, l, rel)
    global worst = max(worst, rel)
end
println("A5 weak-form check: worst ", worst)
p = Dict{String,Any}("famousEquationType" => "1DsphericalElasticPSVFreqIsoSelfGravityHetero", "Δ" => 1.0, "orderBtime" => 1,
    "orderBspace" => 1, "pointsInSpace" => 5, "pointsInTime" => 1, "supplementaryOrder" => 2, "variationalForm" => :weak,
    "recipe_backend" => :cpu, "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1),
    "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=2.0, offsetTime=1, YorderBspace=-1, YorderBtime=1))
t = @elapsed r = F.makeOPTsemiSymbolic(p)["recette"]
println("OPT5 recipe: ", round(t, digits = 1), " s, lhs types ", unique(typeof.(vec(r.lhs.Ajiννᶜ))))
