# dev/japanTrench_nov2026/stages/f_compare.jl
# Benchmark of the frequency-domain run (Q off) against the time-domain run
# (step2, same box, model, ocean load and sheet): raw traces on the rock top
# along y = 0 and x = 0, u_x and u_z, time domain black, frequency domain red
# dashed, no normalisation. Before the boundary returns the two should agree;
# later they differ by design (Cerjan vs sponge + complex frequency).

@assert !freqResult["useQ"] "fcomp needs the Q-off frequency run"
fdSurface = freqToTime(freqResult["specSurface"], tdTimes)
function compareFigure(along)
    idx = 1:2:(along == :x ? Nx : Ny)
    offsets = along == :x ? xBox[idx] ./ 1e3 : yBox[idx] ./ 1e3
    pick(U, c) = Float64.(along == :x ? U[c, idx, jc, :] : U[c, ic, idx, :])
    amax = maximum(maximum(abs, pick(tdSurfaceU, c)) for c in (1, 3))
    scale = 1.5 * 2dx / 1e3 / max(amax, eps())
    fig = Figure(size=(1300, 850))
    for (n, c) in enumerate((1, 3))
        td, fd = pick(tdSurfaceU, c), pick(fdSurface, c)
        misfit = norm(fd .- td) / max(norm(td), eps())
        ax = Axis(fig[1, n]; xlabel="time (s)", ylabel=(along == :x ? "x, east (km)" : "y, north (km)"),
            title=@sprintf("%s — rel. L2 difference %.3f", componentName[c], misfit))
        for (k, o) in enumerate(offsets)
            lines!(ax, tdTimes, o .+ scale .* td[k, :]; color=:black, linewidth=0.8)
            lines!(ax, tdTimes, o .+ scale .* fd[k, :]; color=:red, linewidth=0.8, linestyle=:dash)
        end
        xlims!(ax, 0, last(tdTimes))
        @printf("  %s line, %s: rel. L2 difference (frequency vs time) = %.3f over 0-%.0f s\n",
            along == :x ? "E-W" : "N-S", componentName[c], misfit, last(tdTimes))
        # the same difference over growing windows [0, T]: early arrivals must agree,
        # the boundary returns (Cerjan vs sponge + ω_I) and the wrap-around come later
        for T in 50.0:25.0:last(tdTimes)
            keep = tdTimes .<= T
            @printf("      0-%3.0f s: %.3f\n", T,
                norm((fd .- td)[:, keep]) / max(norm(td[:, keep]), eps()))
        end
    end
    Label(fig[0, :], (along == :x ? "E-W line (y = 0)" : "N-S line (x = 0)") *
        @sprintf(": time domain (black, Cerjan, march %s) vs frequency domain (red, sponge + ω_I), Q off, common scale (max %.2e m)\n",
            optMarchTag, amax) * planeWaveLabel(PLANE_WAVE, sheet) * " — " * japanTrenchCase; fontsize=13)
    return fig
end
fcompTag = "$(optMarchTag)_T$(round(Int, FREQ.window))"
@printf("time domain march %s, frequency window %.0f s (Δf = 1/%.0f s, ω_I = %.4f 1/s)\n",
    optMarchTag, FREQ.window, FREQ.window, freqResult["omegaI"])
devSave(compareFigure(:x), "compare_time_freq_EW_$(fcompTag)")
devSave(compareFigure(:y), "compare_time_freq_NS_$(fcompTag)")
nothing
