# dev/paleoCMT/lib/paleoPlots.jl — misfit maps, waveform fits, beach balls (CairoMakie)

using CairoMakie, Printf

"Lower-hemisphere beach ball of a moment tensor (code order) drawn in `ax` at (x0, y0), radius r."
function beachball!(ax, M; x0=0.0, y0=0.0, r=1.0, n=161, color=:black)
    Mrr, Mrt, Mrp, Mtt, Mtp, Mpp = M
    T = [Mrr Mrt Mrp; Mrt Mtt Mtp; Mrp Mtp Mpp]          # (r, θ, φ) = (up, south, east)
    xs = range(-1, 1; length=n); z = fill(NaN, n, n)
    for (i, x) in enumerate(xs), (j, y) in enumerate(xs)
        ρ = hypot(x, y); ρ > 1 && continue
        inc = 2asin(ρ / sqrt(2)); az = atan(x, y)          # x east, y north, equal-area
        v = [-cos(inc), -sin(inc) * cos(az), sin(inc) * sin(az)]
        z[i, j] = dot(v, T * v) > 0 ? 1.0 : 0.0
    end
    heatmap!(ax, x0 .+ r .* xs, y0 .+ r .* xs, z; colormap=[:white, color], colorrange=(0, 1))
    θ = range(0, 2π; length=200); lines!(ax, x0 .+ r .* cos.(θ), y0 .+ r .* sin.(θ); color=:black)
end

function plotMisfitMaps(res, file; title="")
    ih = findfirst(==(res.best.halfDuration), res.halfDurations)
    nd = length(res.depths)
    fig = Figure(size=(320 * nd + 120, 360))
    lo, hi = extrema(filter(!isnan, res.misfit[:, :, :, ih]))
    local hm
    for k in 1:nd
        ax = Axis(fig[1, k]; title=@sprintf("%g km", res.depths[k]), xlabel="lon (°E)", ylabel=k == 1 ? "lat (°N)" : "",
                  aspect=DataAspect())
        hm = heatmap!(ax, res.lons, res.lats, permutedims(res.misfit[k, :, :, ih]); colormap=Reverse(:viridis), colorrange=(lo, hi))
        for (ia, la) in enumerate(res.lats), (io, l) in enumerate(res.lons)
            m = res.mech[k, ia, io, ih, :]
            text!(ax, l, la; text=@sprintf("%d/%d/%d", m...), fontsize=7, align=(:center, :center), color=:white)
        end
        res.depths[k] == res.best.depth && scatter!(ax, [res.best.lon], [res.best.lat]; marker=:star5, color=:red, markersize=18)
    end
    Colorbar(fig[1, nd+1], hm; label="1 − cc moyen")
    Label(fig[0, :], title; fontsize=15)
    save(file, fig)
end

function plotFits(res, traces, file; title="")
    b = res.best; n = length(traces)
    fig = Figure(size=(1100, 170 * n + 260))
    for (it, tr) in enumerate(traces)
        ck, Gl, lags, seg = b.E[it]; d = res.dats[it]; L = (size(seg, 2) - d.n) ÷ 2; s0 = b.lags[it] + L
        syn = vec(b.Mdc' * seg[:, s0+1:s0+d.n])
        c = dot(syn, d.xn) / (norm(syn) + 1e-30)
        sgn = (tr.polarityFree && c < 0) ? -1 : 1
        ax = Axis(fig[it, 1]; ylabel=tr.name, ylabelsize=9, xlabel=it == n ? "temps dans la fenêtre (s)" : "")
        tt = (0:d.n-1) .* 1.0
        lines!(ax, tt, d.xn; color=:black, label="données")
        lines!(ax, tt, sgn .* syn ./ (norm(syn) + 1e-30); color=:red, label="synthétique")
        text!(ax, 0.01, 0.9; text=@sprintf("cc = %.2f, décalage %+d s%s", b.cc[it], b.lags[it], sgn < 0 ? ", polarité inversée" : ""),
              space=:relative, fontsize=10)
        hidedecorations!(ax; label=false, ticklabels=it != n, ticks=it != n)
    end
    ax = Axis(fig[n+1, 1]; aspect=DataAspect(), title="DC (rouge)" * (isnothing(res.linear.M) ? "" : " et MT linéaire (bleu)"))
    hidedecorations!(ax); hidespines!(ax)
    beachball!(ax, b.Mdc; x0=-1.3, color=:red)
    isnothing(res.linear.M) || beachball!(ax, res.linear.M; x0=1.3, color=:steelblue)
    Label(fig[0, :], title; fontsize=14)
    save(file, fig)
end
