#!/usr/bin/env julia
# helpers/cmame/deepSource/analyse.jl  (Claude-authored, 16 Dec 2026)
# Reads data/deepSource/deep590_OPT5_h2.5.jld2 (deepSource.jl) and the classic DSM runs of
# tmp/classicDSM_out/deep590 (main checkout), writes the misfit table and the wiggle figure
# to helpers/cmame/paper_figures/ (table_deepSource.{csv,tex}, fig_deepSource.{pdf,png}).
# Raw traces (no normalisation between codes): one gain per trace, shared by every code on that trace;
# its peak amplitude is printed at the right of the trace.
import Pkg; Pkg.activate(normpath(joinpath(@__DIR__, "..", "..", "..")))
using JLD2, Printf, LinearAlgebra, CairoMakie
const ROOT = normpath(joinpath(@__DIR__, "..", "..", ".."))
const DEPTH = get(ENV, "DS_DEPTH", "635")
const CLASSIC = get(ENV, "DS_CLASSIC", "/Users/nobuaki/Documents/Github/flexOPT/tmp/classicDSM_out/deep$(DEPTH)")
const PF = joinpath(ROOT, "helpers", "cmame", "paper_figures")
H = get(ENV, "DS_H", "2.5")
r = load(joinpath(ROOT, "data", "deepSource", "deep$(DEPTH)_OPT5_h$(H).jld2"), "res")
θdeg = 10:10:170

function readSpc(path)   # tish / tipsv VERSION172 (u_r, u_θ, u_φ per frequency)
    L = readlines(path); tlen = parse(Float64, strip(L[2])); ωI = parse(Float64, split(L[4])[1])
    idx = Int[]; rows = Vector{ComplexF64}[]; k = 6
    while k + 2 <= length(L) && !isempty(strip(L[k]))
        a = split(L[k]); b = split(L[k+1]); c = split(L[k+2])
        push!(idx, parse(Int, a[1]))
        push!(rows, [complex(parse(Float64, a[2]), parse(Float64, a[3])),
                     complex(parse(Float64, b[1]), parse(Float64, b[2])),
                     complex(parse(Float64, c[1]), parse(Float64, c[2]))])
        k += 3
    end
    return (tlen=tlen, ωI=ωI, idx=idx, u=permutedims(reduce(hcat, rows)))
end
function classic(dirs)   # dirs: [(dir, part)] summed (P-SV + SH)
    s1 = readSpc(joinpath(dirs[1][1], "out", @sprintf("%s_%03d.spc", dirs[1][2], 10)))
    nω = length(s1.idx); nr = length(θdeg)
    U = [zeros(ComplexF64, nω, nr) for _ in 1:3]
    for (ir, θ) in enumerate(θdeg), (d, p) in dirs
        s = readSpc(joinpath(d, "out", @sprintf("%s_%03d.spc", p, θ)))
        for c in 1:3; U[c][:, ir] .+= s.u[:, c]; end
    end
    return (ω=2π .* s1.idx ./ s1.tlen, ωI=s1.ωI, tlen=s1.tlen, ur=U[1], uθ=U[2], uφ=U[3])
end
function dsmti(dir)
    rows = [readlines(joinpath(dir, "out", @sprintf("S%03d.spc", θ))) for θ in θdeg]
    hdr = split(rows[1][1]); tlen = parse(Float64, hdr[1]); ωI = parse(Float64, hdr[3])
    nω = length(rows[1]) - 1; U = [zeros(ComplexF64, nω, length(θdeg)) for _ in 1:3]
    for (ir, L) in enumerate(rows), k in 1:nω
        v = parse.(Float64, split(L[k+1])[2:7])
        for c in 1:3; U[c][k, ir] = complex(v[2c-1], v[2c]); end
    end
    return (ω=2π .* (0:nω-1) ./ tlen, ωI=ωI, tlen=tlen, ur=U[1], uθ=U[2], uφ=U[3])
end
"relative L2 misfit over Z, R, T, stations and frequencies k ≥ kmin (k = 0: zero frequency)"
function misfit(A, B; kmin=0)
    n = min(size(A.ur, 1), size(B.ur, 1)); ks = (kmin+1):n
    num = sum(sum(abs2, getfield(A, c)[ks, :] .- getfield(B, c)[ks, :]) for c in (:ur, :uθ, :uφ))
    den = sum(sum(abs2, getfield(B, c)[ks, :]) for c in (:ur, :uθ, :uφ))
    return sqrt(num / den)
end
function timeSeries(spec, comp; np=4096, taper=0.2)   # as shTimeSeries (dev/spherical1Delastic)
    U = getfield(spec, comp); nω = size(U, 1); w = ones(nω)
    k0 = floor(Int, (1 - taper) * (nω - 1))
    for k in k0:nω-1; w[k+1] = 0.5 * (1 + cos(π * (k - k0) / max(1, nω - 1 - k0))); end
    dt = spec.tlen / np; t = collect(0:np-1) .* dt; ωs = 2π .* (0:nω-1) ./ spec.tlen
    tr = zeros(np, size(U, 2))
    for ir in 1:size(U, 2), (it, tt) in enumerate(t)
        acc = 0.5 * real(w[1] * U[1, ir])
        for k in 2:nω; acc += real(w[k] * U[k, ir] * cis(ωs[k] * tt)); end
        tr[it, ir] = acc * (2π / spec.tlen) / π * exp(spec.ωI * tt)
    end
    return t, tr
end

depths = r["recDepths"]
rows = NamedTuple[]
meanL(key) = (a = r[key]; round(sum(a) / length(a), digits=0))
for (id, d) in enumerate(depths), rule in ("dsm", "depth")
    push!(rows, (receiver_depth_km=d, code="OPT5 + $(rule == "dsm" ? "tish/tipsv l-rule (ratl 1e-5, surface amplitude)" : "depth-aware l-rule (eps 1e-6)")",
        misfit=misfit(r["$(rule)_$(id)"], r["ref_$(id)"]), misfit_noZeroFreq=misfit(r["$(rule)_$(id)"], r["ref_$(id)"]; kmin=1),
        meanL_psv=meanL("L_$(rule)_$(id)_psv"), meanL_sh=meanL("L_$(rule)_$(id)_sh"),
        refL_psv=meanL("L_ref_$(id)_psv")))
end
ref0 = r["ref_1"]
cl = Dict(
    "tish+tipsv ratl=1e-5 (re 1e-5)" => classic([(joinpath(CLASSIC, "psv_ratl1e-5"), "psv"), (joinpath(CLASSIC, "sh_ratl1e-5"), "sh")]),
    "tish+tipsv ratl=1e-12 (re 1e-5)" => classic([(joinpath(CLASSIC, "psv_ratl1e-12"), "psv"), (joinpath(CLASSIC, "sh_ratl1e-12"), "sh")]),
    "dsmti ngrid_r=8000 (lmax 1200)" => dsmti(joinpath(CLASSIC, "dsmti_ng8000")))
for name in sort(collect(keys(cl))); s = cl[name]
    push!(rows, (receiver_depth_km=0.0, code=name, misfit=misfit(s, ref0), misfit_noZeroFreq=misfit(s, ref0; kmin=1),
        meanL_psv=NaN, meanL_sh=NaN, refL_psv=meanL("L_ref_1_psv")))
end
a5 = cl["tish+tipsv ratl=1e-5 (re 1e-5)"]; a12 = cl["tish+tipsv ratl=1e-12 (re 1e-5)"]
push!(rows, (receiver_depth_km=0.0, code="tish+tipsv ratl=1e-5 vs ratl=1e-12", misfit=misfit(a5, a12),
    misfit_noZeroFreq=misfit(a5, a12; kmin=1), meanL_psv=NaN, meanL_sh=NaN, refL_psv=NaN))
# zero frequency: dropping it in one code only
dropZ(s) = merge(s, (ur=vcat(zero(s.ur[1:1, :]), s.ur[2:end, :]), uθ=vcat(zero(s.uθ[1:1, :]), s.uθ[2:end, :]),
                     uφ=vcat(zero(s.uφ[1:1, :]), s.uφ[2:end, :])))
push!(rows, (receiver_depth_km=0.0, code="OPT5 ref with i=0 dropped (as distributed tish/tipsv)", misfit=misfit(dropZ(ref0), ref0),
    misfit_noZeroFreq=0.0, meanL_psv=NaN, meanL_sh=NaN, refL_psv=NaN))

println(@sprintf("%-8s %-58s %-12s %-12s %-8s %-8s %-8s", "depth", "code / rule", "misfit", "no i=0", "L psv", "L sh", "Lref"))
for x in rows
    println(@sprintf("%-8.1f %-58s %-12.3e %-12.3e %-8.0f %-8.0f %-8.0f", x.receiver_depth_km, x.code, x.misfit, x.misfit_noZeroFreq, x.meanL_psv, x.meanL_sh, x.refL_psv))
end
open(joinpath(PF, "table_deepSource.csv"), "w") do io
    println(io, "receiver_depth_km,code,misfit_vs_OPT5ref,misfit_without_zero_frequency,mean_lmax_psv,mean_lmax_sh,mean_lmax_ref_psv")
    for x in rows
        println(io, join([x.receiver_depth_km, "\"$(x.code)\"", x.misfit, x.misfit_noZeroFreq, x.meanL_psv, x.meanL_sh, x.refL_psv], ","))
    end
end
sci(x) = isnan(x) ? "--" : x == 0 ? "0" : (e = floor(Int, log10(x)); @sprintf("\$%.1f\\times10^{%d}\$", x / 10.0^e, e))
num(x) = isnan(x) ? "--" : @sprintf("%.0f", x)
open(joinpath(PF, "table_deepSource.tex"), "w") do io
    println(io, "% generated by helpers/cmame/deepSource/analyse.jl")
    println(io, "\\begin{table}[ht]\\centering\\small")
    println(io, "\\caption{Moment tensor at $(DEPTH) km depth in PREM (elastic, \$f\\le0.05\$ Hz, 17 stations 10--170\$^\\circ\$, Z, R, T). Relative \$L^2\$ spectral misfit to OPT5 (\$h=2.5\$ km) summed to \$l_{\\max}=\\omega R/2.5+\\ln(10^{10})/|\\ln(r_r/r_s)|\$, with and without the zero frequency, and mean \$l_{\\max}\$ used. The l-truncation of tish/tipsv (stop when the surface amplitude falls below \$\\mathrm{ratl}\\cdot\\max\$) is emulated inside OPT5 for receivers at depth; the classic codes themselves only have surface receivers.}")
    println(io, "\\label{tab:deepSource}")
    println(io, "\\begin{tabular}{rlrrrr}\\hline")
    println(io, "receiver depth & code / truncation & misfit & without \$i=0\$ & mean \$l_{\\max}\$ P-SV & SH\\\\\\hline")
    for x in rows
        println(io, @sprintf("%.0f km", x.receiver_depth_km), " & ", replace(x.code, "_" => "\\_"), " & ", sci(x.misfit), " & ", sci(x.misfit_noZeroFreq),
            " & ", num(x.meanL_psv), " & ", num(x.meanL_sh), "\\\\")
    end
    println(io, "\\hline\\end{tabular}\\end{table}")
end

# ---------------- figure: wiggles, raw traces, one gain per trace (shared by the codes)
θplot = 10:20:170; iθ = [findfirst(==(θ), collect(θdeg)) for θ in θplot]
fig = Figure(size=(1500, 1500), fontsize=13)
comps = ((:ur, "Z"), (:uφ, "T"), (:ur, "Z residual"))
for (row, (c, cname)) in enumerate(comps), (id, d) in enumerate(depths)
    t, tref = timeSeries(r["ref_$(id)"], c); _, tdsm = timeSeries(r["dsm_$(id)"], c)
    resid = row == 3
    mf = misfit(r["dsm_$(id)"], r["ref_$(id)"])
    sel = t .<= 2000
    gains = [7.0 / maximum(abs, tref[sel, j]) for j in iθ]   # degrees per unit displacement, one per trace
    ax = Axis(fig[row, id]; xlabel="time (s)", ylabel=row == 1 && id == 1 ? "epicentral distance (°)" : "",
        title=resid ? @sprintf("Z: (l-cut − full), same gains as Z above, %.0f km (spectral misfit %.1e)", d, mf) :
                      @sprintf("%s, receivers at %.0f km depth", cname, d), yticks=collect(θplot))
    for (k, j) in enumerate(iθ)
        θ = θplot[k]; scale = gains[k]
        text!(ax, 2020, θ; text=@sprintf("%.1e", 1 / scale * 7), align=(:left, :center), fontsize=9, color=:gray30)
        if resid
            lines!(ax, t[sel], θ .+ scale .* (tdsm[sel, j] .- tref[sel, j]); color=:red, linewidth=0.9)
            continue
        end
        lines!(ax, t[sel], θ .+ scale .* tref[sel, j]; color=:black, linewidth=1.0, label=k == 1 ? "OPT5, full l-sum" : nothing)
        lines!(ax, t[sel], θ .+ scale .* tdsm[sel, j]; color=:red, linewidth=0.9, linestyle=:dash,
            label=k == 1 ? "OPT5, tish/tipsv l-cut (ratl 1e-5)" : nothing)
        if id == 1 && !resid
            _, tcl = timeSeries(cl["tish+tipsv ratl=1e-5 (re 1e-5)"], c)
            lines!(ax, t[sel], θ .+ scale .* tcl[sel, j]; color=:dodgerblue, linewidth=0.8, linestyle=:dot,
                label=k == 1 ? "tish+tipsv (ratl 1e-5, i=0 restored)" : nothing)
        end
    end
    ylims!(ax, 0, 180)
    xlims!(ax, -50, 2330)
    (row == 1) && axislegend(ax; position=:rb, labelsize=10)
end
Label(fig[0, :], "PREM, moment tensor at $(DEPTH) km depth, f ≤ 0.05 Hz: l-truncation by surface amplitude (tish/tipsv) vs full sum (one gain per trace; peak of the full sum in m at right)", fontsize=15)
save(joinpath(PF, "fig_deepSource.pdf"), fig); save(joinpath(PF, "fig_deepSource.png"), fig; px_per_unit=2)
println("wrote table_deepSource.{csv,tex}, fig_deepSource.{pdf,png}")
