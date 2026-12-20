#!/usr/bin/env julia
# helpers/cmame/opt2/opt2_figure.jl  (Claude-authored, 16 Dec 2026; reads opt2_results.csv and
# opt2_dispersion.csv written by opt2_study.jl, no computation)
# Writes ../paper_figures/fig_opt2.{pdf,png}, table_opt2.{tex,csv}. Style of paper_figures/make.jl.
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
    Lines=(linewidth=1.0,), Scatter=(markersize=4,), Legend=(framevisible=false, labelsize=FS,
          patchsize=(14, 6), rowgap=0, padding=(2, 2, 2, 2))))

const STYLE = Dict(
    "FD2"          => (color=colorant"#000000", ls=:dashdot, marker=:rect,      label="OPT2 box"),
    "OPT2-nu"      => (color=colorant"#D55E00", ls=:dot,     marker=:xcross,    label="OPT2, W on ν (clipped, current)"),
    "OPT2-nu-full" => (color=colorant"#CC79A7", ls=:dash,    marker=:diamond,   label="OPT2, W on ν (full hat)"),
    "OPT2-mu"      => (color=colorant"#0072B2", ls=:solid,   marker=:circle,    label="OPT2, W on ν+½"),
    "FD3"          => (color=colorant"#7f7f7f", ls=:dash,    marker=:rect,      label="OPT3 box"),
    "OPT3"         => (color=colorant"#009E73", ls=:solid,   marker=:utriangle, label="OPT3"),
)
const ORDER = ["FD2", "OPT2-nu", "OPT2-nu-full", "OPT2-mu", "FD3", "OPT3"]
const CASES = [("adv_homog", "u′ = f"), ("adv_smooth", "(a u)′ = f, a same λ"),
    ("adv_lambda3", "(a u)′ = f, a with λ/3"), ("acou_homog", "acoustics, homogeneous"),
    ("acou_het", "acoustics, heterogeneous")]

function readcsv(file)
    lines = readlines(file)
    head = split(lines[1], ",")
    return [Dict(zip(head, split(l, ","))) for l in lines[2:end]]
end
res = readcsv(joinpath(HERE, "opt2_results.csv"))
dsp = readcsv(joinpath(HERE, "opt2_dispersion.csv"))
pf(s) = parse(Float64, s)

fig = Figure(size=(17.5CM, 10.5CM))
letters = "abcdef"
for (i, (case, title)) in enumerate(CASES)
    r, c = divrem(i - 1, 3)
    ax = Axis(fig[r+1, c+1]; xscale=log10, yscale=log10, xlabel=r == 1 ? "points per wavelength N" : "",
        ylabel=c == 0 ? "max |U − u|" : "", title=title, titlesize=FS, titlefont=:regular,
        xticks=[16, 64, 256, 1024])
    for s in ORDER
        sel = filter(d -> d["case"] == case && d["scheme"] == s, res)
        n = pf.(getindex.(sel, "N")); e = pf.(getindex.(sel, "solution_error_max"))
        st = STYLE[s]
        if s == "OPT2-mu"   # coincides with FD2 (and OPT3) in several panels: open, larger marker
            lines!(ax, n, e; color=st.color, linestyle=st.ls)
            scatter!(ax, n, e; color=:transparent, strokecolor=st.color, strokewidth=0.8, marker=:circle, markersize=8)
        else
            scatterlines!(ax, n, e; color=st.color, linestyle=st.ls, marker=st.marker, markersize=4)
        end
    end
    for (p, y0) in ((1, 3e-2), (2, 2e-4), (4, 3e-8))
        lines!(ax, [64.0, 512.0], y0 .* [1.0, 8.0^-p]; color=(:black, 0.4), linestyle=:dot, linewidth=0.6)
        text!(ax, 512.0, y0 * 8.0^-p; text="$p", fontsize=FS - 1, align=(:left, :center), color=(:black, 0.6))
    end
    ylims!(ax, 1e-12, 1e1)
    Label(fig[r+1, c+1, TopLeft()], "($(letters[i]))"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
end
ax = Axis(fig[2, 3]; xscale=log10, yscale=log10, xlabel="points per wavelength", ylabel="|c̃/c − 1|",
    title="acoustics, phase velocity", titlesize=FS, titlefont=:regular, xticks=[2.5, 5, 10, 20])
for s in ORDER
    sel = filter(d -> d["scheme"] == s && 2.5 <= pf(d["ppw"]) <= 20, dsp)
    g = pf.(getindex.(sel, "ppw"))
    e = [abs(complex(pf(d["cratio_re"]), pf(d["cratio_im"])) - 1) for d in sel]
    st = STYLE[s]
    lines!(ax, g, max.(e, 1e-12); color=st.color, linestyle=st.ls, linewidth=s == "OPT2-mu" ? 2.2 : 1.0)
end
ylims!(ax, 1e-6, 1e2)
Label(fig[2, 3, TopLeft()], "(f)"; fontsize=FS + 1, font=:bold, padding=(0, 4, 2, 0), halign=:left)
Legend(fig[3, 1:3], [[LineElement(color=STYLE[s].color, linestyle=STYLE[s].ls),
        s == "OPT2-mu" ? MarkerElement(color=:transparent, strokecolor=STYLE[s].color, strokewidth=0.8, marker=:circle, markersize=8) :
        MarkerElement(color=STYLE[s].color, marker=STYLE[s].marker, markersize=4)] for s in ORDER],
    [STYLE[s].label for s in ORDER]; orientation=:horizontal, nbanks=2)
save(joinpath(PF, "fig_opt2.pdf"), fig; pt_per_unit=1)
save(joinpath(PF, "fig_opt2.png"), fig; px_per_unit=600 / 72)
println("saved fig_opt2")

# ------------------------------------------------------------------ table
RECIPE = Dict(   # homogeneous u' = f, from recipes.log (exact, Δ = 1): A on offsets | Γ on offsets
    "FD2" => ("box \$[\\nu,\\nu+1]\$", "\$(-1,1)\$", "\$(\\tfrac12,\\tfrac12)\$"),
    "OPT2-nu" => ("hat on \$\\nu\$, clipped", "\$(\\tfrac12,\\tfrac12)\$", "\$(\\tfrac13,\\tfrac16)\$"),
    "OPT2-nu-full" => ("hat on \$\\nu\$, full", "\$(-1,1)\$", "\$(1,0)\$"),
    "OPT2-mu" => ("hat on \$\\nu+\\tfrac12\$", "\$(-1,1)\$", "\$(\\tfrac12,\\tfrac12)\$"),
    "FD3" => ("box \$[\\nu-1,\\nu+1]\$", "\$(-1,0,1)\$", "\$(\\tfrac13,\\tfrac43,\\tfrac13)\$"),
    "OPT3" => ("hat on \$\\nu\$", "\$(-\\tfrac12,0,\\tfrac12)\$", "\$(\\tfrac1{12},\\tfrac56,\\tfrac1{12})\$"),
)
PLAIN = Dict("FD2" => ["OPT2 box", "box [nu,nu+1]", "(-1,1)", "(1/2,1/2)"],
    "OPT2-nu" => ["OPT2-nu", "hat on nu clipped to stencil", "(1/2,1/2)", "(1/3,1/6)"],
    "OPT2-nu-full" => ["OPT2-nu-full", "hat on nu full support", "(-1,1)", "(1,0)"],
    "OPT2-mu" => ["OPT2-mu", "hat on nu+1/2", "(-1,1)", "(1/2,1/2)"],
    "FD3" => ["OPT3 box", "box [nu-1,nu+1]", "(-1,0,1)", "(1/3,4/3,1/3)"],
    "OPT3" => ["OPT3", "hat on nu", "(-1/2,0,1/2)", "(1/12,5/6,1/12)"])
NAME = Dict("FD2" => "OPT2 box", "OPT2-nu" => "OPT2\$_\\nu\$", "OPT2-nu-full" => "OPT2\$_\\nu^{\\rm full}\$",
    "OPT2-mu" => "OPT2\$_{\\nu+1/2}\$", "FD3" => "OPT3 box", "OPT3" => "OPT3")
getv(case, s, N, col) = pf(only(filter(d -> d["case"] == case && d["scheme"] == s && d["N"] == string(N), res))[col])
order(case, s) = (e1 = getv(case, s, 256, "solution_error_max"); e2 = getv(case, s, 1024, "solution_error_max");
    e2 > 0.5 ? NaN : log2(e1 / e2) / 2)
cerr(s, g) = (d = argmin(d -> abs(pf(d["ppw"]) - g), filter(d -> d["scheme"] == s, dsp));
    abs(complex(pf(d["cratio_re"]), pf(d["cratio_im"])) - 1))
ostr(o) = isnan(o) ? "--" : @sprintf("%.2f", o)
sci(x) = (x == 0 ? "0" : (e = floor(Int, log10(x)); @sprintf("\$%.1f\\times10^{%d}\$", x / 10.0^e, e)))
csv = open(joinpath(PF, "table_opt2.csv"), "w")
println(csv, "scheme,test,A_homog,Gamma_homog,order_adv_homog,order_adv_smooth,order_adv_lambda3,order_acou_homog,order_acou_het,err_N1024_adv_lambda3,err_N1024_acou_het,nullity_adv_N64,cerr_5ppw,cerr_10ppw")
tex = IOBuffer()
println(tex, "% generated by helpers/cmame/opt2/opt2_figure.jl from opt2/opt2_results.csv (", Base.Libc.strftime("%d %b %Y", time()), ")")
println(tex, "\\begin{table}[!htbp]\\centering\\small")
println(tex, "\\caption{First-order equations on a periodic 1-D grid, 2- and 3-point stencils, supplementary order 0, recipes built in exact arithmetic at \$\\Delta x=1\$ and scaled (\$A\\,U=h\\,\\Gamma F\$). Columns: test function; homogeneous recipe of \$u'=f\$ on the stencil offsets (\$A\$ multiplies \$u\$, \$\\Gamma\$ multiplies \$f\$); observed order of the maximum nodal error between \$N=256\$ and \$1024\$ for \$u'=f\$, \$(a u)'=f\$ (coefficient of same wavelength and of wavelength \$\\lambda/3\$) and the first-order acoustic system in the frequency domain (homogeneous, heterogeneous); dimension of the null space of the periodic advection operator (\$N=64\$; 1 = constants, 2 = constants and the odd--even mode); phase-velocity error of the acoustic system at 5 and 10 points per wavelength. -- : no convergence. OPT2\$_\\nu^{\\rm full}\$ and OPT2\$_{\\nu+1/2}\$ come from an independent implementation that reproduces every flexOPT recipe of the table exactly.}")
println(tex, "\\label{tab:opt2}")
println(tex, "\\resizebox{\\textwidth}{!}{\\begin{tabular}{lllrrrrrrrrr}\\hline")   # fits the text width (20 Dec 2026)
println(tex, " & & & \\multicolumn{5}{c}{observed order} & & \\multicolumn{2}{c}{\$|\\tilde c/c-1|\$}\\\\")
println(tex, "scheme & test function & \$A\\;|\\;\\Gamma\$ & \$u'\$ & \$(au)'\$ & \$(au)'\$, \$\\lambda/3\$ & ac.\\ hom. & ac.\\ het. & null & 5 ppw & 10 ppw\\\\\\hline")
for s in ORDER
    os = [order(c, s) for (c, _) in CASES]
    nul = round(Int, getv("adv_homog", s, 64, "nullity"))
    c5, c10 = cerr(s, 5.0), cerr(s, 10.0)
    t, A, G = RECIPE[s]
    q(x) = "\"" * string(x) * "\""
    println(csv, join(vcat(q.(PLAIN[s]), ostr.(os), [@sprintf("%.3e", getv("adv_lambda3", s, 1024, "solution_error_max")),
        @sprintf("%.3e", getv("acou_het", s, 1024, "solution_error_max")), nul, @sprintf("%.3e", c5), @sprintf("%.3e", c10)]), ","))
    println(tex, NAME[s], " & ", t, " & ", A, "\$\\;|\\;\$", G, " & ", join(ostr.(os), " & "), " & ", nul, " & ", sci(c5), " & ", sci(c10), "\\\\")
end
println(tex, "\\hline\\end{tabular}}\n\\end{table}")
close(csv)
write(joinpath(PF, "table_opt2.tex"), String(take!(tex)))
println("saved table_opt2")
