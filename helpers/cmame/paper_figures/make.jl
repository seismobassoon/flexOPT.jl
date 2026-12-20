#!/usr/bin/env julia
#
# helpers/cmame/paper_figures/make.jl   (Claude-authored, Dec 2026; reads outputs only, no computation)
#
# Paper-quality figures and tables for the CMAME paper (Fuji & Duretz), from the CSV/JLD2
# written by helpers/cmame/{bench1D,bench2D,costAnalysis}.jl and from two copied files in
# paper_figures/data/ (spherical p8.log, paper1D_table.csv).
# Widths: single column 8.5 cm, double column 17.5 cm; fonts 8 pt; no titles, panel letters.
# Same colour and line style per scheme in every figure (SCHEME_STYLE below).
#
# Usage (repository root):  julia --project=. helpers/cmame/paper_figures/make.jl
# Output: helpers/cmame/paper_figures/*.pdf, *.png, *.csv, *.tex

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using CairoMakie, Printf, Statistics, JLD2
CairoMakie.activate!()

const HERE = @__DIR__
const OUT = joinpath(HERE, "..", "outputs")
const DATA = joinpath(HERE, "data")
const CM = 72 / 2.54                       # points per cm
const W1 = 8.5CM
const W2 = 17.5CM
const FS = 8

# Okabe–Ito palette; box test function dashed, OPT hat solid, mixtures solid + filled markers
# 17 Dec 2026 (owner): the "FD3/FD5" schemes of the benchmarks are the same construction with the box
# (indicator) test function over the stencil, strong form (dev/numericRecipe/fdStencil.jl:
# A = 2(1,-2,1), Γ = (1/3, 4/3, 1/3) for P = 3), not the conventional finite differences: labelled
# "OPT3 box", "OPT5 box" (keys unchanged in the CSV files)
const SCHEME_STYLE = Dict(
    "FD3"     => (color=colorant"#7f7f7f", ls=:dash,  marker=:rect,     label="OPT3 box"),
    "FD5"     => (color=colorant"#000000", ls=:dash,  marker=:rect,     label="OPT5 box"),
    "OPT3"    => (color=colorant"#009E73", ls=:solid, marker=:circle,   label="OPT3"),
    "OPT4"    => (color=colorant"#CC79A7", ls=:dot,   marker=:diamond,  label="OPT4"),
    "OPT5"    => (color=colorant"#0072B2", ls=:solid, marker=:circle,   label="OPT5"),
    "OPT5mix" => (color=colorant"#D55E00", ls=:solid, marker=:utriangle, label="OPT5 mixed"),
    "OPT7"    => (color=colorant"#56B4E9", ls=:solid, marker=:circle,   label="OPT7"),
    "OPT7mix" => (color=colorant"#E69F00", ls=:solid, marker=:utriangle, label="OPT7 mixed"),
)
const ORDER = ["FD3", "FD5", "OPT3", "OPT4", "OPT5", "OPT5mix", "OPT7", "OPT7mix"]
const SC3 = ["homogeneous", "same_wave_phase0", "short_material_phase0"]
const SCNAME = Dict("homogeneous" => "homogeneous", "same_wave_phase0" => "material, same λ",
    "short_material_phase0" => "material, λ/3")
const EQNAME = Dict("1DpoissonHetero" => "Poisson", "1DsismoFreqHetero" => "SH (frequency)",
    "2DpoissonHetero" => "2-D Poisson", "2DacousticTime" => "2-D acoustic",
    "2DsismoTimeIsoHeteroForce" => "2-D elastic")

set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6, xtickwidth=0.6, ytickwidth=0.6,
          xminorticksvisible=false, yminorticksvisible=false),
    Lines=(linewidth=1.0,), Scatter=(markersize=4,), Legend=(framevisible=false, labelsize=FS,
          patchsize=(14, 6), rowgap=0, padding=(2, 2, 2, 2))))

function savefig(fig, name)
    save(joinpath(HERE, "$(name).pdf"), fig; pt_per_unit=1)
    save(joinpath(HERE, "$(name).png"), fig; px_per_unit=600 / 72)
    println("saved ", name)
end

letter!(fig, pos, s) = Label(fig[pos..., TopLeft()], "($s)"; fontsize=FS + 1, font=:bold,
    padding=(0, 4, 2, 0), halign=:left)

# ---------------------------------------------------------------- CSV reading (no extra package)
function readcsv(path)
    lines = readlines(path)
    head = Symbol.(strip.(split(lines[1], ","), '"'))
    parseval(s) = (s = strip(s, '"'); v = tryparse(Float64, s); v === nothing ? String(s) : v)
    [NamedTuple{Tuple(head)}(Tuple(parseval.(split(l, ",")))) for l in lines[2:end] if !isempty(l)]
end

function conv1D()
    rows = readcsv(joinpath(OUT, "bench1D_conv.csv"))
    f = joinpath(OUT, "bench1D_conv_ppw.csv")
    isfile(f) && append!(rows, readcsv(f))
    filter(r -> r.status == "ok", rows)
end
ppw1D(n) = n / 2                     # field wave k = 2 on [0, 2π)
ppw2D(n) = n / sqrt(5)               # field wave (2, 1)

function series(rows, eq, sc, scheme, col)
    rs = sort(filter(r -> r.equation == eq && r.scenario == sc && r.scheme == scheme &&
        r[col] isa Float64 && isfinite(r[col]) && r[col] > 0, rows); by=r -> r.n)
    [r.n for r in rs], [r[col] for r in rs]
end

function slope_guides!(ax, xs, y0, ps; xlabelpos=:right)
    x0, x1 = extrema(xs)
    for p in ps
        lines!(ax, [x0, x1], y0 .* [1.0, (x0 / x1)^p]; color=(:black, 0.4), linestyle=:dot, linewidth=0.6)
        text!(ax, x1, y0 * (x0 / x1)^p; text="$p", fontsize=FS - 1, align=(:left, :center),
            color=(:black, 0.6))
    end
end

# ---------------------------------------------------------------- (1) fig_conv1D
function fig_conv1D(rows)
    fig = Figure(size=(W2, 0.95W2))
    schemes = ["FD3", "FD5", "OPT3", "OPT4", "OPT5", "OPT5mix", "OPT7", "OPT7mix"]
    panels = [("1DpoissonHetero", :residual, "residual"), ("1DpoissonHetero", :solution_l2, "solution error"),
              ("1DsismoFreqHetero", :residual, "residual"), ("1DsismoFreqHetero", :solution_l2, "solution error")]
    k = 0
    for (i, (eq, col, ylab)) in enumerate(panels), (j, sc) in enumerate(SC3)
        ax = Axis(fig[i, j]; xscale=log10, yscale=log10,
            xlabel=i == length(panels) ? "points per wavelength" : "",
            ylabel=j == 1 ? "$(EQNAME[eq])\n$(ylab)" : "",
            xticks=[5, 10, 20, 50, 100], xticklabelsvisible=i == length(panels),
            yticks=LogTicks(-14:2:0))
        for s in schemes
            n, e = series(rows, eq, sc, s, col)
            isempty(n) && continue
            st = SCHEME_STYLE[s]
            scatterlines!(ax, ppw1D.(n), e; color=st.color, linestyle=st.ls, marker=st.marker,
                markersize=4, linewidth=1.0, label=st.label)
        end
        slope_guides!(ax, [5.0, 15.0], 1e-8, (2, 4, 6, 8))
        ylims!(ax, 1e-14, 10)
        i == 1 && Label(fig[0, j], SCNAME[sc]; fontsize=FS, tellwidth=false)
        k += 1
        letter!(fig, (i, j), 'a' + k - 1)
    end
    Legend(fig[length(panels) + 1, 1:3], [LineElement(color=SCHEME_STYLE[s].color, linestyle=SCHEME_STYLE[s].ls)
        for s in schemes], [SCHEME_STYLE[s].label for s in schemes]; orientation=:horizontal, nbanks=2)
    rowgap!(fig.layout, 4); colgap!(fig.layout, 6)
    savefig(fig, "fig_conv1D")
end

# ---------------------------------------------------------------- (2) fig_errorratio1D
function fig_errorratio1D(rows)
    pairs = [("FD3", "OPT3"), ("FD5", "OPT5"), ("FD5", "OPT5mix"), ("FD5", "OPT7mix")]
    pairstyle = Dict(("FD3", "OPT3") => SCHEME_STYLE["OPT3"], ("FD5", "OPT5") => SCHEME_STYLE["OPT5"],
        ("FD5", "OPT5mix") => SCHEME_STYLE["OPT5mix"], ("FD5", "OPT7mix") => SCHEME_STYLE["OPT7mix"])
    fig = Figure(size=(W2, 0.46W2))
    k = 0
    for (j, (eq, sc)) in enumerate([("1DpoissonHetero", "homogeneous"), ("1DpoissonHetero", "short_material_phase0"),
                                    ("1DsismoFreqHetero", "homogeneous"), ("1DsismoFreqHetero", "short_material_phase0")])
        ax = Axis(fig[1, j]; xscale=log10, yscale=log10, xlabel="points per wavelength",
            ylabel=j == 1 ? "error(box) / error(hat or mixed)" : "", xticks=[5, 10, 20, 50, 100],
            yticks=LogTicks(0:2:10))
        hlines!(ax, [1.0]; color=(:black, 0.4), linewidth=0.6)
        for (a, b) in pairs
            na, ea = series(rows, eq, sc, a, :solution_l2)
            nb, eb = series(rows, eq, sc, b, :solution_l2)
            common = intersect(na, nb)
            isempty(common) && continue
            ra = [ea[findfirst(==(n), na)] / eb[findfirst(==(n), nb)] for n in common]
            # stop where the OPT error reaches round-off
            keep = [eb[findfirst(==(n), nb)] > 1e-12 for n in common]
            st = pairstyle[(a, b)]
            scatterlines!(ax, ppw1D.(common[keep]), ra[keep]; color=st.color, marker=st.marker, markersize=4,
                label="$(SCHEME_STYLE[a].label) / $(st.label)")
        end
        Label(fig[0, j], "$(EQNAME[eq]), $(SCNAME[sc])"; fontsize=FS, tellwidth=false)
        k += 1; letter!(fig, (1, j), 'a' + k - 1)
    end
    Legend(fig[2, 1:4], [MarkerElement(color=pairstyle[p].color, marker=pairstyle[p].marker) for p in pairs],
        ["$(SCHEME_STYLE[a].label) / $(pairstyle[(a, b)].label)" for (a, b) in pairs]; orientation=:horizontal)
    colgap!(fig.layout, 6); rowgap!(fig.layout, 4)
    savefig(fig, "fig_errorratio1D")
end

# ---------------------------------------------------------------- (3) tables
function loginterp(ns, es, n)
    i = findfirst(==(n), ns)
    i === nothing || return es[i]
    j = findfirst(>(n), ns)
    (j === nothing || j == 1) && return NaN
    t = log(n / ns[j-1]) / log(ns[j] / ns[j-1])
    exp(log(es[j-1]) + t * (log(es[j]) - log(es[j-1])))
end

fmt(x) = isfinite(x) ? @sprintf("%.1e", x) : "--"
function texnum(x)
    isfinite(x) || return "--"
    m, e = split(@sprintf("%.1e", x), "e")
    "\$$(m)\\times10^{$(parse(Int, e))}\$"
end

function tables(rows)
    G = (5, 10, 20)
    csv = ["equation,scenario,quantity,scheme," * join(("G$(g)" for g in G), ",")]
    tex = String[]
    push!(tex, "% generated by helpers/cmame/paper_figures/make.jl -- do not edit by hand")
    push!(tex, "\\begin{tabular}{ll" * "rrr"^2 * "}", "\\toprule",
        " & & \\multicolumn{3}{c}{homogeneous} & \\multicolumn{3}{c}{material, \$\\lambda/3\$} \\\\",
        "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
        "equation & scheme & " * join(("\$G=$g\$" for g in G), " & ") * " & " * join(("\$G=$g\$" for g in G), " & ") * " \\\\",
        "\\midrule")
    for eq in ("1DpoissonHetero", "1DsismoFreqHetero")
        for (is, s) in enumerate(ORDER)
            vals = Float64[]
            for sc in ("homogeneous", "short_material_phase0")
                n, e = series(rows, eq, sc, s, :solution_l2)
                v = [loginterp(n, e, 2g) for g in G]
                append!(vals, v)
                push!(csv, "$eq,$sc,solution_l2,$s," * join(fmt.(v), ","))
                nr, er = series(rows, eq, sc, s, :residual)
                push!(csv, "$eq,$sc,residual,$s," * join(fmt.([loginterp(nr, er, 2g) for g in G]), ","))
            end
            push!(tex, (is == 1 ? EQNAME[eq] : "") * " & $(SCHEME_STYLE[s].label) & " * join(texnum.(vals), " & ") * " \\\\")
        end
        eq == "1DpoissonHetero" && push!(tex, "\\midrule")
    end
    push!(tex, "\\bottomrule", "\\end{tabular}")
    write(joinpath(HERE, "table_abs_errors_1D.csv"), join(csv, "\n") * "\n")
    write(joinpath(HERE, "table_abs_errors_1D.tex"), join(tex, "\n") * "\n")

    # observed orders (median of the last 3 pairs above the round-off floor; summarize.jl)
    ord = readcsv(joinpath(OUT, "orders_floor_1D.csv"))
    pred = readcsv(joinpath(OUT, "bench1D_orders.csv"))
    tex = ["% generated by helpers/cmame/paper_figures/make.jl -- do not edit by hand",
        "\\begin{tabular}{lc" * "cc"^2 * "}", "\\toprule",
        " & predicted & \\multicolumn{2}{c}{Poisson} & \\multicolumn{2}{c}{SH} \\\\",
        "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}",
        "scheme & const./var. & const. & var. (\$\\lambda/3\$) & const. & var. (\$\\lambda/3\$) \\\\", "\\midrule"]
    fo(x) = x isa Float64 && isfinite(x) ? @sprintf("%.2f", x) : "--"
    cols = propertynames(ord[1])
    rescol = :order_solution in cols ? :order_solution : cols[end]
    for s in ORDER
        get1(eq, sc) = (r = filter(r -> r.equation == eq && r.scheme == s && r.scenario == sc, ord);
            isempty(r) ? NaN : r[1][rescol])
        pc = filter(r -> r.scheme == s && r.scenario == "homogeneous", pred)
        pv = filter(r -> r.scheme == s && r.scenario == "short_material_phase0", pred)
        pstr = isempty(pc) ? "--" : "$(Int(pc[1].predicted))/$(Int(pv[1].predicted))"
        push!(tex, "$(SCHEME_STYLE[s].label) & $pstr & " * join(fo.([get1("1DpoissonHetero", "homogeneous"),
            get1("1DpoissonHetero", "short_material_phase0"), get1("1DsismoFreqHetero", "homogeneous"),
            get1("1DsismoFreqHetero", "short_material_phase0")]), " & ") * " \\\\")
    end
    push!(tex, "\\bottomrule", "\\end{tabular}")
    write(joinpath(HERE, "table_orders_1D.tex"), join(tex, "\n") * "\n")
    println("saved tables (orders from column $(rescol) of orders_floor_1D.csv)")
end

# ---------------------------------------------------------------- (4) fig_dispersion
function fig_dispersion()
    rows = filter(r -> r.status == "ok", readcsv(joinpath(OUT, "bench1D_dispersion.csv")))
    fig = Figure(size=(W1, 0.8W1))
    ax = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="points per wavelength",
        ylabel="|phase-velocity error|", xticks=[2.5, 5, 10, 20], yticks=LogTicks(-8:2:0))
    for s in ORDER
        rs = sort(filter(r -> r.scheme == s && r.phase_velocity_error isa Float64 &&
            abs(r.phase_velocity_error) > 0, rows); by=r -> r.ppw)
        isempty(rs) && continue
        st = SCHEME_STYLE[s]
        lines!(ax, [r.ppw for r in rs], [abs(r.phase_velocity_error) for r in rs];
            color=st.color, linestyle=st.ls, label=st.label)
    end
    ylims!(ax, 1e-8, 1)
    axislegend(ax; position=:lb, nbanks=2)
    savefig(fig, "fig_dispersion")
end

# ---------------------------------------------------------------- (5) fig_conv2D
function fig_conv2D()
    rows = filter(r -> r.status == "ok" && r.residual isa Float64 && isfinite(r.residual),
        readcsv(joinpath(OUT, "bench2D_conv.csv")))
    eqs = ["2DpoissonHetero", "2DacousticTime", "2DsismoTimeIsoHeteroForce"]
    schemes = ["FD3", "OPT3", "OPT5", "OPT5mix"]
    fig = Figure(size=(W2, 0.75W2))
    k = 0
    for (i, eq) in enumerate(eqs), (j, sc) in enumerate(SC3)
        ax = Axis(fig[i, j]; xscale=log10, yscale=log10,
            xlabel=i == length(eqs) ? "points per wavelength" : "",
            ylabel=j == 1 ? "$(EQNAME[eq])\nresidual" : "", xticks=[4, 8, 16, 32],
            xticklabelsvisible=i == length(eqs), yticks=LogTicks(-12:2:0))
        for s in schemes
            n, e = series(rows, eq, sc, s, :residual)
            isempty(n) && continue
            st = SCHEME_STYLE[s]
            scatterlines!(ax, ppw2D.(n), e; color=st.color, linestyle=st.ls, marker=st.marker,
                markersize=4, label=st.label)
        end
        slope_guides!(ax, [3.5, 7.0], 1e-8, (2, 4, 6))
        i == 1 && Label(fig[0, j], SCNAME[sc]; fontsize=FS, tellwidth=false)
        k += 1; letter!(fig, (i, j), 'a' + k - 1)
    end
    Legend(fig[length(eqs) + 1, 1:3], [LineElement(color=SCHEME_STYLE[s].color, linestyle=SCHEME_STYLE[s].ls)
        for s in schemes], [SCHEME_STYLE[s].label for s in schemes]; orientation=:horizontal)
    rowgap!(fig.layout, 4); colgap!(fig.layout, 6)
    savefig(fig, "fig_conv2D")
end

# ---------------------------------------------------------------- (6) fig_cost
function fig_cost()
    f = joinpath(OUT, "cost", "cost_table.csv")
    isfile(f) || return
    rows = readcsv(f)
    splitRows = readcsv(joinpath(@__DIR__, "table_cost_split.csv"))
    fig = Figure(size=(W2, 0.48W2))
    groups = [("SPECFEM2D (NGLL 5)", "lu", colorant"#000000", :rect, "SPECFEM2D (1 core)"),
              # 20 Dec 2026: implicit LU march no longer shown (no longer used; see Table 7 history)
              ("flexOPT OPT3 cut-cell", "lumped", SCHEME_STYLE["OPT3"].color, :utriangle, "OPT3, explicit, 8 threads"),
              ("flexOPT OPT5 cut-cell", "lumped", SCHEME_STYLE["OPT5"].color, :utriangle, "OPT5, explicit, 8 threads"),
              # 20 Dec 2026: same lumped march on the GPU of the laptop (Metal, Float32)
              ("flexOPT OPT3 cut-cell", "gpu", SCHEME_STYLE["OPT3"].color, :diamond, "OPT3, explicit, GPU"),
              ("flexOPT OPT5 cut-cell", "gpu", SCHEME_STYLE["OPT5"].color, :diamond, "OPT5, explicit, GPU")]
    # lumped = predictor-corrector with k >= 2 corrections; k = 1 (16 Dec runs) is stable but not converged: not plotted
    # 20 Dec 2026: final version only (σ·n = 0 ghosts, cubic receivers, corrected source, k = 2, CFL 0.6)
    marchof(r) = startswith(r.code, "SPECFEM") ? "lu" : r.march == "lumped2-cubic-ghost-srcmom" ? "lumped" :
        r.march == "lumped2-gpu-cubic-ghost-srcmom" ? "gpu" : "other"
    # times from the solver lines of the logs (without loading and compilation), as costSplitCompact.jl / Table 7
    lognum(s, rx) = (m = match(rx, s); m === nothing ? NaN : parse(Float64, m.captures[1]))
    function logT(r, dev)
        sc = split(r.code)[2]; h = round(Int, r.h_m)
        f = joinpath(@__DIR__, "..", "outputs", "cost", "logs", "gt_$(r.case)_$(sc)_dx$(h)_$(dev).log")
        isfile(f) || return (NaN, NaN)
        s = read(f, String)
        c = lognum(s, r"cut-cell rows: ([0-9.]+) s") + lognum(s, r"ghosts \(σ·n = 0[^\n]*, ([0-9.]+) s\n") +
            lognum(s, r"corrections, setup ([0-9.]+) s") + lognum(s, r"volume operator: ([0-9.]+) s")
        (c, dev == "cpu" ? lognum(s, r"lumped march ([0-9.]+) s") : lognum(s, r"device march: ([0-9.]+) s"))
    end
    for (j, (xcol, xlab)) in enumerate(((:march_s, "time-marching wall time (s)"), (:total_s, "construction + march wall time (s)"),
                                       (:dof, "degrees of freedom")))
        ax = Axis(fig[1, j]; xscale=log10, yscale=log10, xlabel=xlab,
            ylabel=j == 1 ? "rel. L2 error, raw traces" : "", yticks=LogTicks(-4:1:0))
        ylims!(ax, 6e-5, 0.3)    # same error axis in the three panels
        for (code, march, col, mk, lab) in groups
            rs = filter(r -> r.case == "tilt0" && r.code == code && marchof(r) == march && !(r.threads == 1 && startswith(code, "flexOPT")) &&
                r.err_deep isa Float64 && r.err_deep > 0 &&
                r.err_shallow < 1 && r.err_deep < 1, rows)   # drops runs that grew without blowing up
            isempty(rs) && continue
            # explicit march: one point per Δx, at CFL 0.6 as in Table 7 when the CPU run at 0.6 exists,
            # otherwise the fastest stable run (OPT3 375/250 m and OPT5 375 m: CFL 0.9; GPU OPT5 375 m: 0.75)
            # (20 Dec 2026; before: always the fastest stable run, which mixed CFL 0.9 with the table's 0.6)
            if march in ("lumped", "gpu")
                cpu06(h) = any(q -> q.case == "tilt0" && q.code == code && q.march == "lumped2" && q.h_m == h &&
                    isapprox(Float64(q.cfl), 0.6; atol=1e-6), rows)
                pick(h) = (c = filter(r -> r.h_m == h, rs); c6 = filter(r -> isapprox(Float64(r.cfl), 0.6; atol=1e-6), c);
                    cpu06(h) && !isempty(c6) ? c6[1] : argmin(r -> r.march_s, c))
                rs = [pick(h) for h in unique(r.h_m for r in rs)]
                println("fig_cost ", code, " ", march, ": ", [(r.h_m, r.cfl, round(r.march_s; digits=2)) for r in rs])
            end
            rs = sort(rs; by=r -> r.h_m)
            xs = Float64[r[xcol] for r in rs]
            if startswith(code, "flexOPT") && xcol in (:march_s, :total_s)
                for (i, r) in enumerate(rs)
                    cc, mc = logT(r, "cpu"); _, mg = logT(r, "metal")
                    xs[i] = xcol == :march_s ? (march == "gpu" ? mg : mc) : cc + (march == "gpu" ? mg : mc)
                end
            end
            if false && startswith(code, "flexOPT") && xcol == :total_s
                # total = operators (cut-cell rows + assembly) + march, without the loading and compilation
                # of the code and without the recipe (computed once per equation and scheme, dimensionless)
                for (i, r) in enumerate(rs)
                    m = filter(q -> q.case == r.case && q.code == r.code && q.march == r.march &&
                        q.resolution == r.resolution && isapprox(Float64(q.cfl), Float64(r.cfl); rtol=1e-3), splitRows)
                    if march == "gpu"
                        # GPU: the construction is the same CPU code as the CPU lumped run of this grid
                        # (taken from it: the GPU runs started a new process per grid, with JIT in it)
                        c = filter(q -> q.case == r.case && q.code == r.code && q.march == "lumped2" &&
                            q.resolution == r.resolution, splitRows)
                        xs[i] = (isempty(m) || isempty(c)) ? NaN :
                            Float64(minimum(q -> q.rows_s + q.assembly_s, c) + m[1].march_s)
                    else
                        xs[i] = isempty(m) ? NaN : Float64(m[1].rows_s + m[1].assembly_s + m[1].march_s)
                    end
                end
            end
            if startswith(code, "SPECFEM")   # march time and dof of the 1 km run are only in table_cost_split
                for (i, r) in enumerate(rs)
                    isnan(xs[i]) || continue
                    m = filter(q -> q.case == "tilt0" && startswith(q.code, "SPECFEM") && q.resolution == r.resolution, splitRows)
                    isempty(m) || (xs[i] = Float64(m[1][xcol]))
                end
            end
            scatterlines!(ax, xs, [(r.err_deep + r.err_shallow) / 2 for r in rs];
                color=col, marker=mk, markersize=5, linestyle=march == "lumped" ? :dash : march == "gpu" ? :dot : :solid, label=lab)
        end
        ref = filter(r -> r.case == "tilt0" && r.resolution == "element 0.5 km", rows)
        isempty(ref) || vlines!(ax, [Float64(ref[1][xcol])]; color=(:black, 0.5), linestyle=:dot, linewidth=0.8)
        letter!(fig, (1, j), 'a' + j - 1)
    end
    Legend(fig[2, 1:3], vcat([[LineElement(color=g[3], linestyle=g[2] == "lumped" ? :dash : g[2] == "gpu" ? :dot : :solid),
            MarkerElement(color=g[3], marker=g[4])] for g in groups],
            [[LineElement(color=(:black, 0.5), linestyle=:dot)]]),
        vcat([g[5] for g in groups], ["SPECFEM2D 0.5 km (reference)"]); orientation=:horizontal, nbanks=3)
    colgap!(fig.layout, 6); rowgap!(fig.layout, 2)
    savefig(fig, "fig_cost")
end

# ---------------------------------------------------------------- (7a) free-end 1-D (panels b-d of paper1D)
function fig_freeEnd1D()
    f = joinpath(DATA, "paper1D_table.csv")
    isfile(f) || return
    rows = readcsv(f)
    variants = ["OPT3 zigzag", "OPT3 cut cell", "OPT5 zigzag", "OPT5 cut cell"]
    vs = Dict("OPT3 zigzag" => (SCHEME_STYLE["OPT3"].color, :dash), "OPT3 cut cell" => (SCHEME_STYLE["OPT3"].color, :solid),
        "OPT5 zigzag" => (SCHEME_STYLE["OPT5"].color, :dash), "OPT5 cut cell" => (SCHEME_STYLE["OPT5"].color, :solid))
    fig = Figure(size=(W2, 0.40W2))
    ppw16 = filter(r -> r.ppw == 16, rows)
    axs = [Axis(fig[1, 1]; xlabel="η (end position / Δx)", ylabel="reflection lag (Δx / c)"),
           Axis(fig[1, 2]; xlabel="η (end position / Δx)", ylabel="rel. L2 error", yscale=log10),
           Axis(fig[1, 3]; xlabel="points per wavelength", ylabel="rel. L2 error", xscale=log10, yscale=log10,
                xticks=[8, 16, 32])]
    lines!(axs[1], [0, 1], [0, -2]; color=(:black, 0.4), linestyle=:dot, linewidth=0.6)
    for v in variants
        col, ls = vs[v]
        r1 = sort(filter(r -> r.variant == v, ppw16); by=r -> r.eta)
        scatterlines!(axs[1], [r.eta for r in r1], [r.lag for r in r1]; color=col, linestyle=ls, markersize=3, label=v)
        scatterlines!(axs[2], [r.eta for r in r1], [max(r.relL2, 1e-8) for r in r1]; color=col, linestyle=ls, markersize=3)
        r2 = sort(filter(r -> r.variant == v && r.eta == 0.37, rows); by=r -> r.ppw)
        isempty(r2) || scatterlines!(axs[3], [r.ppw for r in r2], [r.relL2 for r in r2]; color=col, linestyle=ls, markersize=3)
    end
    Legend(fig[2, 1:3], [LineElement(color=vs[v][1], linestyle=vs[v][2]) for v in variants], variants;
        orientation=:horizontal)
    rowgap!(fig.layout, 2)
    for j in 1:3
        letter!(fig, (1, j), 'a' + j - 1)
    end
    colgap!(fig.layout, 8)
    savefig(fig, "fig_freeEnd1D")
end

# ---------------------------------------------------------------- (7b) spherical 1-D vs DSM
function fig_spherical()
    f = joinpath(DATA, "spherical_p8.log")
    isfile(f) || return
    rx = r"^\s+(psv|sh)\s+(DSMconv|OPT3|OPT5|classic DSM|dsmti)\s+(\S+)\s+([0-9.]+) s\s+misfit ([0-9.eE+-]+)"
    rows = NamedTuple[]
    for l in readlines(f)
        m = match(rx, l)
        m === nothing && continue
        push!(rows, (part=m[1], scheme=m[2], setting=m[3], t=parse(Float64, m[4]), err=parse(Float64, m[5])))
    end
    # banded solver (Dec 2026, dev/spherical1Delastic/lib/bandedSolve1D.jl): one-core times of our
    # schemes from timing_ours_banded.csv (stage p8t with SPH_SOLVER=banded; same spectra to 1e-12),
    # instead of the sparse-LU times of the log
    fb = joinpath(DATA, "spherical_timing_banded.csv")
    if isfile(fb)
        tb = Dict{Tuple{String,String},Float64}()
        for l in readlines(fb)[2:end]
            sc, h, th, ts, tsp = split(l, ",")
            th == "1" && (tb[(sc, string(parse(Float64, h)))] = parse(Float64, ts) + parse(Float64, tsp))
        end
        rows = [haskey(tb, (r.scheme, r.setting)) ? merge(r, (t=tb[(r.scheme, r.setting)],)) : r for r in rows]
    end
    # radial spacing of the classic codes (mean h; SUMMARY.md section 6)
    hclassic = Dict("re=1e-2" => 4.4, "re=1e-3" => 1.4, "re=1e-4" => 0.44, "re=1e-5" => 0.14)
    hof(r) = r.scheme in ("DSMconv", "OPT3", "OPT5") ? parse(Float64, r.setting) :
        r.scheme == "dsmti" ? 6371 / parse(Float64, split(r.setting, "=")[2]) : get(hclassic, r.setting, NaN)
    st = Dict("DSMconv" => (colorant"#7f7f7f", :dash, :rect, "DSM operator, our grid"),
        "OPT3" => (SCHEME_STYLE["OPT3"].color, :solid, :circle, "OPT3"),
        "OPT5" => (SCHEME_STYLE["OPT5"].color, :solid, :circle, "OPT5"),
        "classic DSM" => (colorant"#000000", :solid, :rect, "tipsv / tish"),
        "dsmti" => (colorant"#CC79A7", :solid, :diamond, "DSM-TI"))
    fig = Figure(size=(W2, 0.66W2))
    k = 0
    for (i, (xf, xlab)) in enumerate(((hof, "radial spacing h (km)"), (r -> r.t, "CPU time, one core (s)"))),
        (j, part) in enumerate(("psv", "sh"))
        ax = Axis(fig[i, j]; xscale=log10, yscale=log10, xlabel=xlab,
            ylabel=j == 1 ? "relative misfit" : "", yticks=LogTicks(-6:1:0), xreversed=i == 1)
        for sc in ("DSMconv", "OPT3", "OPT5", "classic DSM", "dsmti")
            rr = sort(filter(r -> r.part == part && r.scheme == sc && isfinite(xf(r)), rows); by=xf)
            isempty(rr) && continue
            c, ls, mk, lab = st[sc]
            scatterlines!(ax, xf.(rr), [r.err for r in rr]; color=c, linestyle=ls, marker=mk, markersize=4, label=lab)
        end
        # 20 Dec 2026: tish recompiled in quadruple precision (gfortran -freal-8-real-16), same inputs:
        # the double-precision kink is round-off (data/spherical_tish_quad.csv; CPU time = user time of
        # the single-threaded run, gfortran -O2 with software quadruple precision)
        fq = joinpath(DATA, "spherical_tish_quad.csv")
        if part == "sh" && isfile(fq)
            q = [split(l, ",") for l in readlines(fq)[2:end]]
            hq = i == 1 ? [get(hclassic, String(l[1]), NaN) for l in q] : [parse(Float64, l[4]) for l in q]
            eq = [parse(Float64, l[2]) for l in q]
            o = sortperm(hq)
            scatterlines!(ax, hq[o], eq[o]; color=colorant"#000000", linestyle=:dot, marker=:rect,
                markersize=4, strokecolor=:black, label="tish, quadruple precision")
        end
        i == 1 && Label(fig[0, j], part == "psv" ? "P-SV (reference tipsv re = 1e-5)" : "SH (reference OPT5, h = 2.5 km)";
            fontsize=FS, tellwidth=false)
        k += 1; letter!(fig, (i, j), 'a' + k - 1)
    end
    scs = ("DSMconv", "OPT3", "OPT5", "classic DSM", "dsmti")
    els = [[LineElement(color=st[c][1], linestyle=st[c][2]), MarkerElement(color=st[c][1], marker=st[c][3])] for c in scs]
    labs = [st[c][4] for c in scs]
    if isfile(joinpath(DATA, "spherical_tish_quad.csv"))
        push!(els, [LineElement(color=:black, linestyle=:dot), MarkerElement(color=:black, marker=:rect)])
        push!(labs, "tish, quadruple precision")
    end
    Legend(fig[3, 1:2], els, labs; orientation=:horizontal, nbanks=2)
    rowgap!(fig.layout, 4); colgap!(fig.layout, 8)
    savefig(fig, "fig_spherical1D")
end

rows1 = conv1D()
fig_conv1D(rows1)
fig_errorratio1D(rows1)
tables(rows1)
fig_dispersion()
fig_conv2D()
fig_cost()
fig_freeEnd1D()
fig_spherical()
