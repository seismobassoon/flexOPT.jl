# helpers/cmame/plotDFT.jl  (Claude, 20 Dec 2026; owner: "si on peut plotter ça comme une option")
#
# Maps of the frequency-domain field obtained by the running DFT of the device march
# (FLEXOPT_DFT_FREQS, src/numSolvers/matrixFree/deviceDFT.jl): one row per frequency,
# Re u_x, Re u_z and |u| on the grid, the void (above the free surface) blank.
# Called by costFlexOPT.jl when FLEXOPT_DFT_FREQS is set; alone:
#   julia --project=. helpers/cmame/plotDFT.jl helpers/cmame/outputs/cost/dft_<...>.jld2
using JLD2, CairoMakie, Printf

function plotDFT(file::AbstractString; out=replace(file, ".jld2" => ".png"))
    d = load(file)
    U, f, x, z, solid = d["spectrum"], d["freqs"], d["x"] ./ 1e3, d["z"] ./ 1e3, d["solid"]
    nf = length(f)
    fig = Figure(size=(1100, 300 * nf))
    for q in 1:nf
        ux = U[:, :, 1, q]; uz = U[:, :, 2, q]
        amp = sqrt.(abs2.(ux) .+ abs2.(uz))
        m = maximum(amp[solid])
        mask(A) = [solid[I] ? A[I] : NaN for I in CartesianIndices(A)]
        for (j, (A, lab, cm, lim)) in enumerate(((real.(ux), "Re u_x", :RdBu, (-m, m)),
                (real.(uz), "Re u_z", :RdBu, (-m, m)), (amp, "|u|", :viridis, (0, m))))
            ax = Axis(fig[q, 2j-1]; aspect=DataAspect(), xlabel="x (km)", ylabel=j == 1 ? "z (km)" : "",
                title=@sprintf("%s, f = %.3g Hz", lab, f[q]))
            hm = heatmap!(ax, x, z, mask(A); colormap=cm, colorrange=lim, nan_color=:white)
            Colorbar(fig[q, 2j], hm; width=8)
        end
    end
    save(out, fig; px_per_unit=2)
    out
end

if abspath(PROGRAM_FILE) == @__FILE__
    for f in ARGS
        println(plotDFT(f))
    end
end
