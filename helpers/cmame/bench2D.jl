#!/usr/bin/env julia
#
# helpers/cmame/bench2D.jl   (Claude-authored, Dec 2026; does not modify src/)
#
# 2-D benchmarks for the CMAME paper, periodic manufactured solutions:
#   2DpoissonHetero              (∇·κ∇T = f)
#   2DacousticTime               (3 time points)
#   2DsismoTimeIsoHeteroForce    (isotropic elastic, 3 time points; P and S plane waves combined)
# Schemes FD3, OPT3, OPT5, OPT5mix (tensor product w(x)w(y) of the 1-D mixture).
# Measure: periodic residual RMS[(A u − Γ f)/Σ|Γ|] (768 sampled stencils), observed
# orders; time domain: dt = 0.18 Δx / c, so the observed order is min(space, time).
# Stage cfl: max stable CFL (von Neumann, homogeneous medium) for each scheme.
#
# Usage: julia --project=. helpers/cmame/bench2D.jl
#   CMAME_QUICK=1  CMAME_STAGES=conv,cfl  CMAME_EQUATIONS=2DpoissonHetero  CMAME_MAX_N=48
# Outputs: helpers/cmame/outputs/bench2D_*.csv, *.jld2

include(joinpath(@__DIR__, "cmame_common.jl"))

const QUICK = get(ENV, "CMAME_QUICK", "0") == "1"
const STAGES = tf_list("CMAME_STAGES", "conv,cfl")
const TAG = (QUICK ? "_quick" : "") * get(ENV, "CMAME_TAG", "")   # e.g. _lambdaMinusMu

const SCHEMES_2D = [
    cm_scheme("FD3", 3, :FD),
    cm_scheme("OPT3", 3, :OPT),
    cm_scheme("OPT5", 5, :OPT),
    cm_scheme("OPT5mix", 5, :OPT; parts=cm_mixture_parts(5, 2)),
]
const SELECTED = let req = tf_list("CMAME_SCHEMES", "")
    isempty(req) ? SCHEMES_2D : filter(s -> s.name in req, SCHEMES_2D)
end
const MAX_N = parse(Int, get(ENV, "CMAME_MAX_N", "64"))
const SIZES_2D = QUICK ? [8, 16] : filter(<=(MAX_N), [8, 12, 16, 24, 32, 48, 64])
const SCEN_2D = ["homogeneous", "same_wave_phase0", "short_material_phase0"]
const EQ_2D = tf_list("CMAME_EQUATIONS", "2DpoissonHetero,2DacousticTime,2DsismoTimeIsoHeteroForce")

cm_equation(id) = only(filter(e -> e.equation == id, EQUATIONS))
cm_scenario(name) = only(filter(s -> s.name == name, MATERIAL_SCENARIOS))

function run_conv()
    file = joinpath(CM_OUT, "bench2D_conv$(TAG).jld2")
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
    for eqid in EQ_2D, scheme in SELECTED
        equation = cm_equation(eqid)
        slow = false
        for n in SIZES_2D
            (eqid, scheme.name, n) in done && continue
            if slow
                push!(rows, (; equation=eqid, scheme=scheme.name, scenario="-", n,
                    dx=2pi / n, dt=NaN, residual=NaN, relative=NaN, recipe_seconds=NaN,
                    residual_seconds=NaN, status="skipped: previous recipe too slow"))
                continue
            end
            dx = 2pi / n
            dt = equation.has_time ? CFL_RUN * dx / characteristic_speed(equation) : nothing
            status = "ok"; numeric = nothing
            t_recipe = @elapsed try
                numeric = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, dx; dt)))
            catch err
                err isa InterruptException && rethrow()
                status = "recipe failed: " * short_err(err)
            end
            cm_log("$(eqid) $(scheme.name) n=$n recipe $(round(t_recipe; digits=1)) s  $status")
            t_recipe > 1800 && (slow = true)
            for scname in SCEN_2D
                scenario = cm_scenario(scname)
                res = NaN; rel = NaN; st = status; tres = NaN
                if numeric !== nothing
                    tres = @elapsed try
                        if equation.physics == :elastic
                            vals = [residual_error(numeric, equation, scenario, n, dx, dt; branch)
                                    for branch in equation.branches]
                            res = sqrt(mean(v[1]^2 for v in vals))
                            rel = sqrt(mean(v[2]^2 for v in vals))
                        else
                            res, rel, _ = residual_error(numeric, equation, scenario, n, dx, dt)
                        end
                    catch err
                        err isa InterruptException && rethrow()
                        st = "residual failed: " * short_err(err)
                    end
                end
                push!(rows, (; equation=eqid, scheme=scheme.name, scenario=scname, n, dx,
                    dt=dt === nothing ? NaN : dt, residual=Float64(res), relative=Float64(rel),
                    recipe_seconds=t_recipe, residual_seconds=Float64(tres), status=st))
            end
            jldsave(file; rows)
        end
    end
    rows = filter(r -> r.scenario != "-" || true, rows)
    ord = cm_orders(rows, (:equation, :scheme, :scenario), :residual)
    rows = [merge(r, (; order_residual=ord[i])) for (i, r) in pairs(rows)]
    jldsave(file; rows)
    cm_write_csv(joinpath(CM_OUT, "bench2D_conv$(TAG).csv"), rows)
    summary = NamedTuple[]
    for eqid in EQ_2D, scheme in SELECTED, scname in SCEN_2D
        rs = sort(filter(r -> r.equation == eqid && r.scheme == scheme.name &&
            r.scenario == scname && isfinite(r.residual), rows); by=r -> r.n)
        isempty(rs) && continue
        o = filter(isfinite, [r.order_residual for r in rs])
        pc, pv = cm_prediction_label(scheme)
        push!(summary, (; equation=eqid, scheme=scheme.name, scenario=scname,
            order_last=isempty(o) ? NaN : o[end],
            order_median_last3=isempty(o) ? NaN : median(o[max(1, end-2):end]),
            predicted_space_1D=scname == "homogeneous" ? pc : pv,
            residual_finest=rs[end].residual, n_finest=rs[end].n))
    end
    cm_write_csv(joinpath(CM_OUT, "bench2D_orders$(TAG).csv"), summary)
    return rows
end

function cm_cfl(equation, scheme)
    stable_at(cfl) = begin
        dt = cfl / characteristic_speed(equation)
        numeric = compile_recipe(cm_quiet(() -> cm_recipe(equation, scheme, 1.0; dt)))
        amp = max_amplification(numeric, equation; samples=QUICK ? 7 : 13)
        (amp <= 1 + 2e-7, amp)
    end
    scan = NamedTuple[]
    last_stable = 0.0; first_unstable = Inf
    for cfl in (QUICK ? (0.2, 0.5, 0.8, 1.1) : 0.1:0.1:1.5)
        ok, amp = stable_at(cfl)
        push!(scan, (; cfl, amp, stable=ok))
        if ok
            last_stable = cfl
        else
            first_unstable = cfl
            break
        end
    end
    if isfinite(first_unstable)
        for _ in 1:(QUICK ? 2 : 6)
            cfl = (last_stable + first_unstable) / 2
            ok, amp = stable_at(cfl)
            push!(scan, (; cfl, amp, stable=ok))
            ok ? (last_stable = cfl) : (first_unstable = cfl)
        end
    end
    return last_stable, first_unstable, scan
end

function run_cfl()
    rows = NamedTuple[]; scans = NamedTuple[]
    for eqid in filter(e -> cm_equation(e).has_time, EQ_2D), scheme in SELECTED
        equation = cm_equation(eqid)
        t = @elapsed try
            lo, hi, scan = cm_cfl(equation, scheme)
            push!(rows, (; equation=eqid, scheme=scheme.name, cfl_stable=lo,
                cfl_unstable=hi, speed=characteristic_speed(equation),
                definition="c_max dt/dx, von Neumann on homogeneous medium", status="ok"))
            append!(scans, [merge((; equation=eqid, scheme=scheme.name), s) for s in scan])
        catch err
            err isa InterruptException && rethrow()
            push!(rows, (; equation=eqid, scheme=scheme.name, cfl_stable=NaN,
                cfl_unstable=NaN, speed=characteristic_speed(equation),
                definition="", status="failed: " * short_err(err)))
        end
        cm_log("cfl $(eqid) $(scheme.name): $(rows[end].cfl_stable) ($(round(t; digits=1)) s) $(rows[end].status)")
        cm_write_csv(joinpath(CM_OUT, "bench2D_cfl$(TAG).csv"), rows)
        cm_write_csv(joinpath(CM_OUT, "bench2D_cfl_scan$(TAG).csv"), scans)
    end
    return rows
end

function main()
    cm_log("bench2D start; stages $(STAGES); equations $(EQ_2D); sizes $(SIZES_2D)")
    for (stage, f) in (("conv", run_conv), ("cfl", run_cfl))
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
