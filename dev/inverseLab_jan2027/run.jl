# dev/inverseLab_jan2027/run.jl -- operators of the M2 "Problème inverse" lab (Claude-authored)
#
#   julia --project=. dev/inverseLab_jan2027/run.jl equations   # the 21 lab PDEs parse
#   julia --project=. dev/inverseLab_jan2027/run.jl operators   # build + store famous operators (once)
#   julia --project=. dev/inverseLab_jan2027/run.jl status      # size, date, engine changed?
#   julia --project=. dev/inverseLab_jan2027/run.jl verify      # rebuild + compare (from time to time)
#   julia --project=. dev/inverseLab_jan2027/run.jl export      # JSON for the web lab
#   julia --project=. dev/inverseLab_jan2027/run.jl check       # exported stencils: polynomial + adjoint tests
#
# ENV FLEXOPT_LAB_ONLY="SH,helmholtz" restricts operators/export/check to some PDEs.

include(joinpath(@__DIR__, "..", "common", "devBootstrap.jl"))
!@isdefined(commonBatchs) && include(joinpath(flexopt_root, "src", "commonBatchs.jl"))
using .commonBatchs
!@isdefined(backend) && include(joinpath(flexopt_root, "src", "batchFiles", "batchGPU.jl"))
!@isdefined(flexOPT) && include(joinpath(flexopt_root, "src", "flexOPT.jl"))
using .flexOPT
flexOPT.set_default_form!(:weak)

include(joinpath(flexopt_root, "helpers", "labEquations.jl"))
include(joinpath(flexopt_root, "helpers", "famousOperators.jl"))
include(joinpath(flexopt_root, "helpers", "exportRecipeJSON.jl"))

const ONLY = split(get(ENV, "FLEXOPT_LAB_ONLY", ""), ",", keepempty=false)
labNames() = sort!([n for n in keys(FAMOUS_OPERATOR_CATALOGUE) if startswith(n, "lab2D_") &&
                    (isempty(ONLY) || any(p -> occursin("_$(p)_", n), ONLY))])

function stepEquations()
    for name in labEquationNames()
        ch, _ = flexOPT.famousEquations(name)
        ex = ch.exprs isa Tuple ? ch.exprs : (ch.exprs,)
        println(rpad(name, 28), length(ex), " expression(s), coordinates ", ch.coordinates)
    end
end

function stepOperators()
    for name in labNames()
        t = @elapsed famousOperator(name)
        println(rpad(name, 40), round(t; digits=1), " s")
    end
    famousOperatorsStatus()
end

stepExport() = foreach(exportRecipeJSON, labNames())

# ---- check 1: ∇·(μ∇u) on polynomials (Helmholtz recipe with ω = 0, ρ = 1)
#   u = (x²+z²)/4, μ = 1      -> exact 1 : gives the scale s of the row (integrals of W)
#   u = x,         μ = 1+0.1x -> exact 0.1 for :div and :expanded, 0 for :frozen (∇μ·∇u dropped)
# ---- check 2: self-adjointness of the assembled operator for a random smooth μ
#   w(r, o) = coefficient of u(r+o) in the row of node r.  Self-adjoint  <=>  w(0, e) == w(e, -e)
function stepCheck()
    dicts = Dict{String,Any}()
    for form in ("div", "expanded", "frozen")
        name = "lab2D_helmholtz_$(form)_OPT3"
        (isempty(ONLY) || "helmholtz" in ONLY) || continue
        d = recipeToDict(famousOperator(name), _famousParams(FAMOUS_OPERATOR_CATALOGUE[name]...); name=name)
        dicts[form] = d
        one_(o) = 1.0
        mat(μ) = Dict("ρ" => one_, "μ" => μ, "ω" => (o -> 0.0))
        s = applyStencilDict(d, 1; field=(f, o) -> (o[1]^2 + o[2]^2) / 4, material=mat(one_))
        g = applyStencilDict(d, 1; field=(f, o) -> o[1], material=mat(o -> 1 + 0.1 * o[1])) / s
        println(rpad(name, 32), "scale s = ", round(s; sigdigits=6),
                "   ∇·(μ∇x) with μ = 1+0.1x : ", round(g; sigdigits=6), "  (exact 0.1; frozen form gives 0)")
        # symmetry of the assembled operator for a smooth μ of wavenumber k:
        #   w(r, o) = coefficient of u(r+o) in the row of node r;  symmetric  <=>  w(0, e) == w(e, -e)
        # exact symmetry is not expected from OPT (μ is Taylor-expanded around each row's centre);
        # what matters is how the asymmetry shrinks when μ gets smoother (k/2): ×4 = 2nd order, ×2 = 1st order
        function asym(k)
            μfield(p) = 1 + 0.3 * sin(k * p[1] + 0.2) + 0.2 * cos(0.7 * k * p[2])
            w(r, o) = applyStencilDict(d, 1; field=(f, q) -> (q == o ? 1.0 : 0.0), material=mat(q -> μfield(r .+ q)))
            maximum(abs(w([0.0, 0.0], e) - w(e, -e)) for e in ([1.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, -1.0])) / abs(s)
        end
        a1, a2, a3 = asym(0.7), asym(0.35), asym(0.175)
        println(" "^32, "relative asymmetry  k=0.7: ", round(a1; sigdigits=4), "   k/2: ", round(a2; sigdigits=4),
                "   k/4: ", round(a3; sigdigits=4), "   observed order ≈ ", round(log2(a2 / a3); digits=2))
    end
    if haskey(dicts, "div") && haskey(dicts, "expanded")
        # are the div and expanded recipes the same operator? compare rows for a random smooth μ
        μr(p) = 1 + 0.3 * sin(0.7 * p[1] + 0.2) + 0.2 * cos(0.5 * p[2])
        mat2 = Dict("ρ" => (o -> 1.0), "μ" => μr, "ω" => (o -> 0.0))
        offs = unique([e["offset"] for e in dicts["div"]["lhs"]])
        dmax = maximum(abs(applyStencilDict(dicts["div"], 1; field=(f, q) -> (q == Float64.(o) ? 1.0 : 0.0), material=mat2) -
                           applyStencilDict(dicts["expanded"], 1; field=(f, q) -> (q == Float64.(o) ? 1.0 : 0.0), material=mat2)) for o in offs)
        println("max |w_div − w_expanded| over the stencil = ", round(dmax; sigdigits=4),
                dmax < 1e-12 ? "   → identical recipes: the outer divergence was not kept for the weak form" : "   → different recipes")
        nw = flexOPT.naturalWeakForm(flexOPT.famousEquations("lab2D_helmholtz_div")[1])
        println("naturalWeakForm(lab2D_helmholtz_div): test-derivative orders of the volume terms = ",
                [t.test_derivative_orders for t in nw.volume_terms[1]])
    end
end

step = isempty(ARGS) ? "equations" : ARGS[1]
step == "equations" ? stepEquations() :
step == "operators" ? stepOperators() :
step == "status"    ? famousOperatorsStatus() :
step == "verify"    ? verifyFamousOperators(labNames()) :
step == "export"    ? stepExport() :
step == "check"     ? stepCheck() :
error("unknown step $step")
