#!/usr/bin/env julia
# helpers/cmame/timeW/timeW_figure.jl  (Claude-authored, 18 Dec 2026; reads the CSV files of
# timeW_study.jl, no computation). Writes ../paper_figures/fig_timeW.{pdf,png}.
import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")); io=devnull)
using CairoMakie, Printf
CairoMakie.activate!()

const HERE = @__DIR__
const PF = normpath(joinpath(HERE, "..", "paper_figures"))
const CM = 72 / 2.54
const FS = 8
set_theme!(Theme(fontsize=FS, font="Helvetica",
    Axis=(xgridvisible=false, ygridvisible=false, xticklabelsize=FS, yticklabelsize=FS,
          xlabelsize=FS, ylabelsize=FS, spinewidth=0.6, xtickwidth=0.6, ytickwidth=0.6,
          xminorticksvisible=false, yminorticksvisible=false),
    Lines=(linewidth=1.0,), Scatter=(markersize=4,), ScatterLines=(markersize=5,), Legend=(framevisible=false, labelsize=FS,
          patchsize=(14, 6), rowgap=0, padding=(2, 2, 2, 2))))

readcsv(f) = (l = readlines(joinpath(HERE, f)); h = split(l[1], ","); [Dict(zip(h, split(x, ","))) for x in l[2:end]])
num(r, k) = parse(Float64, r[k])
res = readcsv("timeW_results.csv"); trc = readcsv("timeW_traces.csv"); dsp = readcsv("timeW_telegraph_dispersion.csv")

const COL = Dict("hat_hat" => colorant"#009E73", "box_box" => colorant"#7f7f7f",
                 "box_hat" => colorant"#0072B2", "hat_box" => colorant"#D55E00")
const LAB = Dict("hat_hat" => "hat in x and t", "box_box" => "box in x and t",
                 "box_hat" => "box in x, hat in t", "hat_box" => "hat in x, box in t")
const LS = Dict("hat_hat" => :solid, "box_box" => :dash, "box_hat" => :dot, "hat_box" => :dashdot)

fig = Figure(size=(17CM, 12CM))
letter(pos, c) = Label(fig[pos..., TopLeft()], "($c)"; font=:bold, fontsize=FS + 1, padding=(0, 6, 4, 0), halign=:left)

# (a) 1-D advection
ax = Axis(fig[1, 1]; xscale=log10, yscale=log10, xlabel="points per wavelength", ylabel="max. error / max. |u|",
    title="1-D advection, ν = 0.5", titlesize=FS, titlefont=:regular, xticks=[4, 8, 16, 32, 64])
for key in ("hat_hat", "hat_box", "box_hat", "box_box")
    rs = sort(filter(r -> r["case"] == "adv1D" && r["Wspace"] * "_" * r["Wtime"] == key, res); by=r -> num(r, "ppw"))
    scatterlines!(ax, num.(rs, "ppw"), num.(rs, "error"); color=COL[key], linestyle=LS[key], label=LAB[key])
end
p = [16.0, 64.0]; lines!(ax, p, 2.0 .* (p ./ 16) .^ -2; color=:black, linewidth=0.5); text!(ax, 32, 0.6; text="2", fontsize=FS - 1)
lines!(ax, p, 1.5e-3 .* (p ./ 16) .^ -4; color=:black, linewidth=0.5); text!(ax, 30, 3e-5; text="4", fontsize=FS - 1)
axislegend(ax; position=:lb)
letter((1, 1), 'a')

# (b) 2-D advection
ax = Axis(fig[1, 2]; xscale=log10, yscale=log10, xlabel="points per wavelength", ylabel="",
    title="2-D advection at 30°, ν = 0.5", titlesize=FS, titlefont=:regular, xticks=[4, 8, 16, 24])
for w in ("hat", "box")
    rs = sort(filter(r -> r["case"] == "adv2D" && r["Wspace"] == w, res); by=r -> num(r, "ppw"))
    scatterlines!(ax, num.(rs, "ppw"), num.(rs, "error"); color=COL["$(w)_$(w)"], linestyle=LS["$(w)_$(w)"], label=LAB["$(w)_$(w)"])
end
axislegend(ax; position=:lb)
letter((1, 2), 'b')

# (c) 2-D section at 6 ppw (raw)
ax = Axis(fig[2, 1]; xlabel="distance along the direction of propagation / λ", ylabel="u",
    title="2-D advection, 6 ppw, after 3λ", titlesize=FS, titlefont=:regular)
for (i, w) in enumerate(("hat", "box"))
    rs = sort(filter(r -> r["case"] == "adv2D" && r["scheme"] == "$(w)_$(w)", trc); by=r -> num(r, "x_over_lambda"))
    i == 1 && lines!(ax, num.(rs, "x_over_lambda"), num.(rs, "u_exact"); color=:black, linewidth=1.4, label="exact")
    lines!(ax, num.(rs, "x_over_lambda"), num.(rs, "u"); color=COL["$(w)_$(w)"], linestyle=LS["$(w)_$(w)"], label=LAB["$(w)_$(w)"])
end
xlims!(ax, 0, 4.5)
axislegend(ax; position=:lt)
letter((2, 1), 'c')

# (d) telegraph, error of the least-damped mode vs β, 16 ppw
ax = Axis(fig[2, 2]; yscale=log10, xlabel="β   (W in time = (1−β) hat + β box)", ylabel="rel. error of s",
    title="damped wave ∂²u/∂t² + γ ∂u/∂t = c² ∂²u/∂x², 16 ppw", titlesize=FS, titlefont=:regular)
cols = cgrad(:viridis, 6; categorical=true)
for (i, ζ) in enumerate((0.0, 0.1, 0.3, 0.5, 0.7, 3.0))
    rs = sort(filter(r -> num(r, "zeta") == ζ && num(r, "ppw") == 16, dsp); by=r -> num(r, "beta"))
    lines!(ax, num.(rs, "beta"), num.(rs, "error"); color=cols[i], label=@sprintf("ζ = %.1f", ζ))
    b = min(2ζ^2, 1.0); j = argmin(abs.(num.(rs, "beta") .- b))
    scatter!(ax, [b], [num(rs[j], "error")]; color=cols[i], marker=:circle, markersize=6)
end
Legend(fig[2, 3], ax)
letter((2, 2), 'd')

save(joinpath(PF, "fig_timeW.pdf"), fig); save(joinpath(PF, "fig_timeW.png"), fig; px_per_unit=3)
println("saved fig_timeW")
