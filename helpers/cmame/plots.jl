#!/usr/bin/env julia
#
# helpers/cmame/plots.jl   (Claude-authored, Dec 2026)
# Figures (PNG + PDF) from the CSV/JLD2 outputs of bench1D.jl and bench2D.jl.
# Usage: julia --project=. helpers/cmame/plots.jl   (CMAME_QUICK=1 for the quick outputs)

import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..")))
using JLD2, CairoMakie, Statistics, Printf
CairoMakie.activate!()

const OUT = joinpath(@__DIR__, "outputs")
const TAG = get(ENV, "CMAME_QUICK", "0") == "1" ? "_quick" : ""

const COLORS = Dict(
    "FD3" => :gray55, "FD5" => :black, "OPT2" => :orange, "OPT3" => :seagreen,
    "OPT4" => :purple, "OPT5" => :royalblue, "OPT5mix" => :crimson,
    "OPT7" => :teal, "OPT7mix" => :magenta)
const STYLES = Dict("FD3" => :dash, "FD5" => :dash, "OPT5mix" => :solid,
    "OPT7mix" => :solid)
const EQLABEL = Dict(
    "1DpoissonHetero" => "1-D Poisson (κT')' = f",
    "1DsismoFreqHetero" => "1-D SH frequency ρω²u + (μu')' = f",
    "2DpoissonHetero" => "2-D Poisson",
    "2DacousticTime" => "2-D acoustic (time, 3 levels)",
    "2DsismoTimeIsoHeteroForce" => "2-D isotropic elastic (time, 3 levels)")
const SCLABEL = Dict(
    "homogeneous" => "homogeneous",
    "same_wave_phase0" => "material same λ, phase 0",
    "same_wave_phase_pi2" => "material same λ, phase π/2",
    "short_material_phase0" => "material λ/3, phase 0",
    "short_material_phase_pi2" => "material λ/3, phase π/2")

function guides!(ax, hs, yref)
    h0 = maximum(hs)
    for p in (2, 4, 6)
        lines!(ax, [h0, minimum(hs)], yref .* [1.0, (minimum(hs) / h0)^p];
            color=(:black, 0.35), linestyle=:dot, linewidth=1)
        text!(ax, minimum(hs), yref * (minimum(hs) / h0)^p; text="O(Δx^$p)",
            fontsize=9, align=(:right, :center), color=(:black, 0.6))
    end
end

function savefig(fig, name)
    for ext in ("png", "pdf")
        save(joinpath(OUT, "$(name)$(TAG).$(ext)"), fig)
    end
    println("saved ", name)
end

function conv_figure(rows, equations, scenarios, errcol, ylabel, name; schemes=nothing)
    # OPT2 is inconsistent (order 0, singular Poisson system): left out of the plots, see SUMMARY.md
    sel_schemes = schemes === nothing ? filter(!=("OPT2"), unique(r.scheme for r in rows)) : schemes
    fig = Figure(size=(270 * length(scenarios) + 140, 250 * length(equations) + 40))
    local ax
    for (i, eq) in enumerate(equations), (j, sc) in enumerate(scenarios)
        ax = Axis(fig[i, j]; xscale=log10, yscale=log10,
            title=j == 1 ? "$(get(EQLABEL, eq, eq))\n$(get(SCLABEL, sc, sc))" : get(SCLABEL, sc, sc),
            titlesize=10, xlabel=i == length(equations) ? "Δx" : "",
            ylabel=j == 1 ? ylabel : "", xreversed=true,
            xticks=([0.025, 0.05, 0.1, 0.2, 0.4, 0.8], ["0.025", "0.05", "0.1", "0.2", "0.4", "0.8"]),
            xticklabelsize=9)
        ymax = 0.0
        hs_all = Float64[]
        for s in sel_schemes
            rs = sort(filter(r -> r.equation == eq && r.scenario == sc && r.scheme == s &&
                isfinite(getproperty(r, errcol)) && getproperty(r, errcol) > 0, rows); by=r -> r.dx)
            isempty(rs) && continue
            hs = [r.dx for r in rs]; es = [getproperty(r, errcol) for r in rs]
            append!(hs_all, hs); ymax = max(ymax, maximum(es))
            scatterlines!(ax, hs, es; color=get(COLORS, s, :black), markersize=5,
                linestyle=get(STYLES, s, :solid), label=s)
        end
        isempty(hs_all) || guides!(ax, unique(hs_all), ymax * 3)
    end
    Legend(fig[1:length(equations), length(scenarios) + 1], ax; framevisible=false, labelsize=10)
    savefig(fig, name)
end

function main()
    f1 = joinpath(OUT, "bench1D_conv$(TAG).jld2")
    if isfile(f1)
        rows = load(f1)["rows"]
        eqs = unique(r.equation for r in rows)
        scs = unique(r.scenario for r in rows)
        conv_figure(rows, eqs, scs, :residual, "RMS[(Au−Γf)/Σ|Γ|]", "fig1D_residual")
        conv_figure(rows, eqs, scs, :solution_l2, "‖u−u_exact‖₂/‖u_exact‖₂", "fig1D_solution")
        # accuracy vs cost (solution error vs apply time per unknown and nnz)
        fig = Figure(size=(900, 380))
        for (j, (col, lab)) in enumerate(((:apply_seconds, "wall time of one A·x [s]"), (:nnz, "nnz(A)")))
            ax = Axis(fig[1, j]; xscale=log10, yscale=log10, xlabel=lab,
                ylabel="‖u−u_exact‖₂/‖u_exact‖₂", title="1-D Poisson, κ λ/3 phase 0", titlesize=11)
            for s in filter(!=("OPT2"), unique(r.scheme for r in rows))
                rs = sort(filter(r -> r.equation == "1DpoissonHetero" && r.scenario == "short_material_phase0" &&
                    r.scheme == s && isfinite(r.solution_l2) && isfinite(Float64(getproperty(r, col))), rows); by=r -> r.n)
                isempty(rs) && continue
                scatterlines!(ax, Float64[getproperty(r, col) for r in rs], [r.solution_l2 for r in rs];
                    color=get(COLORS, s, :black), linestyle=get(STYLES, s, :solid), markersize=5, label=s)
            end
            j == 2 && Legend(fig[1, 3], ax; framevisible=false, labelsize=10)
        end
        savefig(fig, "fig1D_cost")
    end
    fd = joinpath(OUT, "bench1D_dispersion$(TAG).jld2")
    if isfile(fd)
        rows = filter(r -> r.status == "ok", load(fd)["rows"])
        fig = Figure(size=(900, 380))
        ax1 = Axis(fig[1, 1]; yscale=log10, xlabel="points per wavelength G",
            ylabel="|c_num/c − 1|", title="1-D SH frequency domain, homogeneous", titlesize=11)
        ax2 = Axis(fig[1, 2]; xlabel="points per wavelength G", ylabel="c_num/c − 1",
            title="signed (zoom)", titlesize=11)
        for s in unique(r.scheme for r in rows)
            rs = sort(filter(r -> r.scheme == s, rows); by=r -> r.ppw)
            G = [r.ppw for r in rs]; e = [r.phase_velocity_error for r in rs]
            m = abs.(e) .> 0
            lines!(ax1, G[m], abs.(e[m]); color=get(COLORS, s, :black), linestyle=get(STYLES, s, :solid), label=s)
            lines!(ax2, G, e; color=get(COLORS, s, :black), linestyle=get(STYLES, s, :solid))
        end
        # textbook collocation FD (lumped mass) for reference: S(θn) = θ²
        function classic(G, S)
            θ = 2pi / G
            S(pi) < θ^2 && return NaN
            a, b = 0.0, pi
            for _ in 1:200
                m = (a + b) / 2
                S(m) < θ^2 ? (a = m) : (b = m)
            end
            return θ / ((a + b) / 2) - 1
        end
        Gs = collect(2.5:0.05:20.0)
        for (lab, S, col) in (("FD2 textbook", t -> 2 - 2cos(t), :gray55),
                              ("FD4 textbook", t -> (30 - 32cos(t) + 2cos(2t)) / 12, :black))
            e = [classic(G, S) for G in Gs]
            m = isfinite.(e) .& (abs.(e) .> 0)
            lines!(ax1, Gs[m], abs.(e[m]); color=col, linestyle=:dot, linewidth=1, label=lab)
            lines!(ax2, Gs[m], e[m]; color=col, linestyle=:dot, linewidth=1)
        end
        ylims!(ax2, -0.02, 0.02)
        Legend(fig[1, 3], ax1; framevisible=false, labelsize=10)
        savefig(fig, "fig1D_dispersion")
    end
    f2 = joinpath(OUT, "bench2D_conv$(TAG).jld2")
    if isfile(f2)
        rows = filter(r -> r.scenario != "-", load(f2)["rows"])
        eqs = unique(r.equation for r in rows)
        scs = unique(r.scenario for r in rows)
        conv_figure(rows, eqs, scs, :residual, "RMS[(Au−Γf)/Σ|Γ|]", "fig2D_residual")
    end
end

main()
