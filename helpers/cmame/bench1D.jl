#!/usr/bin/env julia
#
# helpers/cmame/bench1D.jl   (Claude-authored, Dec 2026; does not modify src/)
#
# 1-D benchmarks for the CMAME paper, periodic manufactured solutions:
#   (κT')' = f              (1DpoissonHetero)
#   ρω²u + (μu')' = f       (1DsismoFreqHetero, SH frequency domain)
# Schemes FD3, FD5, OPT2..OPT5, OPT7 (hat), OPT5/OPT7 with mixed W.
# For every grid: (a) truncation residual RMS[(A u_exact − Γ f)/Σ|Γ|];
# (b) solution error of A u = Γ f on the periodic grid (Poisson: constant fixed
# by a Lagrange multiplier, means removed); (c) cost of one sparse operator
# application and of the solve.
# Stages: conv (1 + 5), scaling (2), dispersion (3).
#
# Usage (repository root):
#   julia --project=. helpers/cmame/bench1D.jl              # all stages
#   CMAME_QUICK=1 julia --project=. helpers/cmame/bench1D.jl
#   CMAME_STAGES=conv,scaling,dispersion  CMAME_SCHEMES=OPT3,OPT5mix
# Outputs: helpers/cmame/outputs/bench1D_*.csv, *.jld2

include(joinpath(@__DIR__, "cmame_common.jl"))

const QUICK = get(ENV, "CMAME_QUICK", "0") == "1"
const STAGES = tf_list("CMAME_STAGES", "conv,scaling,dispersion")
const TAG = (QUICK ? "_quick" : "") * get(ENV, "CMAME_TAG", "")

const SCHEMES_1D = filter(!isnothing, [
    cm_scheme("FD3", 3, :FD),
    cm_scheme("FD5", 5, :FD),
    cm_scheme("OPT2", 2, :OPT),
    cm_scheme("OPT3", 3, :OPT),
    cm_scheme("OPT4", 4, :OPT),
    cm_scheme("OPT5", 5, :OPT),
    cm_scheme("OPT5mix", 5, :OPT; parts=cm_mixture_parts(5, 1)),
    cm_scheme("OPT7", 7, :OPT),
    cm_scheme("OPT7mix", 7, :OPT; parts=cm_mixture_parts(7, 1)),
])
const SELECTED = let req = tf_list("CMAME_SCHEMES", "")
    isempty(req) ? SCHEMES_1D : filter(s -> s.name in req, SCHEMES_1D)
end
const SIZES_1D = haskey(ENV, "CMAME_SIZES") ? parse.(Int, split(ENV["CMAME_SIZES"], ",")) :
    QUICK ? [16, 32, 64] : [16, 24, 32, 48, 64, 96, 128, 192, 256]
const SCEN_1D = ["homogeneous", "same_wave_phase0", "same_wave_phase_pi2",
    "short_material_phase0", "short_material_phase_pi2"]
const EQ_1D = ["1DpoissonHetero", "1DsismoFreqHetero"]

cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
cm_scenario(name) = only(filter(s -> s.name == name, MATERIAL_SCENARIOS))

# ---------------------------------------------------------------- global periodic system

function assemble_1d(numeric, equation, scenario, n, dx)
    I = Int[]; J = Int[]; V = Float64[]
    b = zeros(n); ue = zeros(n)
    gam = [real(evaluate_coefficient(numeric.rhs[j, 1, 1, 1], Dict{Any,Any}()))
           for j in eachindex(numeric.offsets)]
    for i in 1:n
        centre = [(i - 1) * dx]
        mapping = cm_mapping(numeric, equation, scenario, centre, dx, nothing)
        for (j, off) in pairs(numeric.offsets)
            col = mod1(i + off[1], n)
            a = evaluate_coefficient(numeric.lhs[j, 1, 1, 1], mapping)
            abs(imag(a)) > 1e-10 * max(abs(a), 1) && error("complex coefficient")
            push!(I, i); push!(J, col); push!(V, real(a))
            _, f = manufactured(equation, scenario, [(col - 1) * dx])
            b[i] += gam[j] * f[1]
        end
        u, _ = manufactured(equation, scenario, centre)
        ue[i] = u[1]
    end
    return sparse(I, J, V, n, n), b, ue
end

function solve_1d(A, b, ue, equation)
    n = length(b)
    if equation.physics == :poisson
        K = [Matrix(A) ones(n); ones(1, n) 0.0]
        sol = K \ vcat(b, 0.0)
        u = sol[1:n]
        u .-= sum(u) / n
        ref = ue .- sum(ue) / n
    else
        u = Matrix(A) \ b
        ref = ue
    end
    return norm(u - ref) / norm(ref), maximum(abs, u - ref) / maximum(abs, ref)
end

function apply_seconds(A; repeats=2000)
    x = randn(size(A, 2)); y = similar(x)
    mul!(y, A, x)
    t = @elapsed for _ in 1:repeats
        mul!(y, A, x)
    end
    return t / repeats
end

# ---------------------------------------------------------------- stage conv

function run_conv()
    file = joinpath(CM_OUT, "bench1D_conv$(TAG).jld2")
    rows = NamedTuple[]
    if isfile(file) && get(ENV, "CMAME_RESUME", "1") == "1"
        try
            append!(rows, load(file)["rows"])
            cm_log("resume: $(length(rows)) rows")
        catch err
            cm_log("resume failed: $(short_err(err))")
        end
    end
    done = Set((r.equation, r.scheme, r.n) for r in rows)
    for eqid in EQ_1D, scheme in SELECTED, n in SIZES_1D
        (eqid, scheme.name, n) in done && continue
        equation = cm_equation(eqid)
        dx = 2pi / n
        status = "ok"; numeric = nothing
        t_recipe = @elapsed try
            numeric = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, dx)))
        catch err
            err isa InterruptException && rethrow()
            status = "recipe failed: " * short_err(err)
        end
        cm_log("$(eqid) $(scheme.name) n=$n recipe $(round(t_recipe; digits=1)) s  $status")
        for scname in SCEN_1D
            scenario = cm_scenario(scname)
            res = NaN; sol2 = NaN; solmax = NaN; tap = NaN; tsolve = NaN; nnzA = 0
            st = status
            if numeric !== nothing
                try
                    res, _, _ = residual_error(numeric, equation, scenario, n, dx, nothing)
                catch err
                    err isa InterruptException && rethrow()
                    st = "residual failed: " * short_err(err)
                end
                try
                    A, b, ue = assemble_1d(numeric, equation, scenario, n, dx)
                    nnzA = nnz(A)
                    tsolve = @elapsed (sol2, solmax) = solve_1d(A, b, ue, equation)
                    tap = apply_seconds(A)
                catch err
                    err isa InterruptException && rethrow()
                    st *= "; solve failed: " * short_err(err)
                end
            end
            push!(rows, (; equation=eqid, scheme=scheme.name, P=scheme.P,
                kind=String(scheme.kind), scenario=scname, n, dx,
                residual=Float64(res), solution_l2=Float64(sol2),
                solution_max=Float64(solmax), nnz=nnzA,
                apply_seconds=Float64(tap), solve_seconds=Float64(tsolve),
                recipe_seconds=t_recipe, status=st))
        end
        jldsave(file; rows)
    end
    ro = cm_orders(rows, (:equation, :scheme, :scenario), :residual)
    so = cm_orders(rows, (:equation, :scheme, :scenario), :solution_l2)
    rows = [merge(r, (; order_residual=ro[i], order_solution=so[i])) for (i, r) in pairs(rows)]
    jldsave(file; rows)
    cm_write_csv(joinpath(CM_OUT, "bench1D_conv$(TAG).csv"), rows)

    # summary table: median of the last three observed orders, predictions
    summary = NamedTuple[]
    for eqid in EQ_1D, scheme in SELECTED, scname in SCEN_1D
        rs = sort(filter(r -> r.equation == eqid && r.scheme == scheme.name &&
            r.scenario == scname, rows); by=r -> r.n)
        isempty(rs) && continue
        tail(v) = (f = filter(isfinite, v); isempty(f) ? NaN : median(f[max(1, end-2):end]))
        pc, pv = cm_prediction_label(scheme; mass=eqid == "1DsismoFreqHetero")
        push!(summary, (; equation=eqid, scheme=scheme.name, scenario=scname,
            order_residual=tail([r.order_residual for r in rs]),
            order_solution=tail([r.order_solution for r in rs]),
            predicted=scname == "homogeneous" ? pc : pv,
            residual_finest=rs[end].residual, solution_finest=rs[end].solution_l2,
            n_finest=rs[end].n,
            failures=count(r -> r.status != "ok", rs)))
    end
    cm_write_csv(joinpath(CM_OUT, "bench1D_orders$(TAG).csv"), summary)
    return rows, summary
end

# ---------------------------------------------------------------- stage scaling (Δ=1 vs Δx)

function run_scaling()
    rows = NamedTuple[]
    equation = cm_equation("1DpoissonHetero")
    scenario = cm_scenario("homogeneous")
    for scheme in filter(s -> s.name in ("FD3", "OPT3", "OPT4", "OPT5", "OPT5mix"), SELECTED)
        try
            r1 = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, 1.0)))
            m1 = cm_mapping(r1, equation, scenario, [0.0], 1.0, nothing)
            a1 = [real(evaluate_coefficient(r1.lhs[j, 1, 1, 1], m1)) for j in eachindex(r1.offsets)]
            g1 = [real(evaluate_coefficient(r1.rhs[j, 1, 1, 1], Dict{Any,Any}())) for j in eachindex(r1.offsets)]
            for n in (16, 64)
                h = 2pi / n
                rh = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, h)))
                mh = cm_mapping(rh, equation, scenario, [0.0], h, nothing)
                ah = [real(evaluate_coefficient(rh.lhs[j, 1, 1, 1], mh)) for j in eachindex(rh.offsets)]
                gh = [real(evaluate_coefficient(rh.rhs[j, 1, 1, 1], Dict{Any,Any}())) for j in eachindex(rh.offsets)]
                ka = log.(abs.(ah[abs.(a1) .> 1e-12] ./ a1[abs.(a1) .> 1e-12])) ./ log(h)
                kg = log.(abs.(gh[abs.(g1) .> 1e-12] ./ g1[abs.(g1) .> 1e-12])) ./ log(h)
                # residual from the Δ=1 recipe rescaled: A_h = h^pa A_1, Γ_h = h^pg Γ_1
                pa = median(ka); pg = median(kg)
                dev_a = maximum(abs, ah .- h^round(pa) .* a1) / maximum(abs, ah)
                dev_g = maximum(abs, gh .- h^round(pg) .* g1) / maximum(abs, gh)
                push!(rows, (; scheme=scheme.name, n, h,
                    A_exponent_min=minimum(ka), A_exponent_max=maximum(ka),
                    Gamma_exponent_min=minimum(kg), Gamma_exponent_max=maximum(kg),
                    A_rel_deviation_from_rescaled=dev_a,
                    Gamma_rel_deviation_from_rescaled=dev_g,
                    A_h=join(round.(ah; sigdigits=8), " "),
                    A_1=join(round.(a1; sigdigits=8), " "),
                    Gamma_h=join(round.(gh; sigdigits=8), " "),
                    Gamma_1=join(round.(g1; sigdigits=8), " ")))
                cm_log("scaling $(scheme.name) n=$n: A ∝ h^$(round(pa; digits=4)) Γ ∝ h^$(round(pg; digits=4)) dev $(dev_a) $(dev_g)")
            end
        catch err
            err isa InterruptException && rethrow()
            cm_log("scaling failed $(scheme.name): $(short_err(err))")
        end
    end
    cm_write_csv(joinpath(CM_OUT, "bench1D_scaling$(TAG).csv"), rows)
    return rows
end

# ---------------------------------------------------------------- stage dispersion

"Roots z = e^{iθ} of Σ_j a_j z^{o_j} (companion matrix)."
function stencil_roots(offsets, coeffs)
    o = [off[1] for off in offsets]
    lo, hi = minimum(o), maximum(o)
    c = zeros(ComplexF64, hi - lo + 1)          # c[k] multiplies z^(k-1)
    for (oj, aj) in zip(o, coeffs)
        c[oj - lo + 1] += aj
    end
    while abs(c[end]) < 1e-14 * maximum(abs, c)
        pop!(c)
    end
    deg = length(c) - 1
    deg < 1 && return ComplexF64[]
    C = zeros(ComplexF64, deg, deg)
    C[1, :] .= -c[end-1:-1:1] ./ c[end]
    for k in 2:deg
        C[k, k-1] = 1
    end
    return eigvals(C)
end

function run_dispersion()
    rows = NamedTuple[]
    equation = cm_equation("1DsismoFreqHetero")
    scenario = cm_scenario("homogeneous")
    c = sqrt(BASE.mu / BASE.rho)
    ppws = QUICK ? [3.0, 5.0, 10.0, 20.0] : collect(2.5:0.25:20.0)
    for scheme in SELECTED
        try
            numeric = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, 1.0)))
            for G in ppws
                θ = 2pi / G               # exact k h
                ω = c * θ                 # h = 1
                m = cm_mapping(numeric, equation, scenario, [0.0], 1.0, nothing; omega=ω)
                a = [evaluate_coefficient(numeric.lhs[j, 1, 1, 1], m) for j in eachindex(numeric.offsets)]
                z = stencil_roots(numeric.offsets, a)
                cand = filter(r -> abs(log(abs(r))) < 0.5 && angle(r) > 0, z)
                if isempty(cand)
                    push!(rows, (; scheme=scheme.name, P=scheme.P, ppw=G,
                        phase_velocity_error=NaN, attenuation_per_wavelength=NaN, status="no root"))
                    continue
                end
                # prefer propagating roots (|z| = 1); evanescent ones only if none
                onunit = filter(r -> abs(log(abs(r))) < 1e-8, cand)
                pool = isempty(onunit) ? cand : onunit
                r = pool[argmin(abs.(angle.(pool) .- θ))]
                θn = angle(r)
                push!(rows, (; scheme=scheme.name, P=scheme.P, ppw=G,
                    phase_velocity_error=θ / θn - 1,             # c_num/c - 1 = k/k_num - 1
                    attenuation_per_wavelength=abs(log(abs(r))) * G,
                    status="ok"))
            end
            cm_log("dispersion $(scheme.name) done")
        catch err
            err isa InterruptException && rethrow()
            cm_log("dispersion failed $(scheme.name): $(short_err(err))")
            push!(rows, (; scheme=scheme.name, P=scheme.P, ppw=NaN,
                phase_velocity_error=NaN, attenuation_per_wavelength=NaN,
                status="failed: " * short_err(err)))
        end
    end
    cm_write_csv(joinpath(CM_OUT, "bench1D_dispersion$(TAG).csv"), rows)
    jldsave(joinpath(CM_OUT, "bench1D_dispersion$(TAG).jld2"); rows)
    return rows
end

# ---------------------------------------------------------------- main

function main()
    cm_log("bench1D start; stages $(STAGES); schemes $(join([s.name for s in SELECTED], ","))")
    for P in sort(collect(keys(TF_WEIGHTS)))
        cm_log("mixture P=$P weights $(TF_WEIGHTS[P].w) predicted $(TF_WEIGHTS[P].order)")
    end
    for s in SELECTED
        cm_log("prediction $(s.name): Poisson $(cm_prediction_label(s)) SH $(cm_prediction_label(s; mass=true))")
    end
    for (stage, f) in (("conv", run_conv), ("scaling", run_scaling), ("dispersion", run_dispersion))
        stage in STAGES || continue
        t = @elapsed try
            f()
        catch err
            err isa InterruptException && rethrow()
            cm_log("STAGE $stage FAILED: $(short_err(err))")
            Base.show_backtrace(stderr, catch_backtrace())
        end
        cm_log("stage $stage finished in $(round(t; digits=1)) s")
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
