# dev/asama_dec2026/stages/wiggles.jl -- record sections as wiggles (raw traces, one common scale)
#
# wiggles!(ax, t, traces, offsets; scale, color, label) draws trace k at y = offsets[k] + scale * u_k(t).
# The scale is ONE number for the whole section (no per-trace normalisation): by default half the
# trace spacing divided by the largest |u| of all the sections that share it.

function wiggleScale(spacing, sections...)
    peak = maximum(maximum(abs, s) for s in sections)
    peak > 0 ? 0.5 * spacing / peak : 1.0
end

function wiggles!(ax, t, traces::AbstractMatrix, offsets; scale, color=:black, linewidth=0.8, label=nothing)
    for k in axes(traces, 2)
        lines!(ax, t, offsets[k] .+ scale .* traces[:, k]; color=color, linewidth=linewidth,
            label=(k == 1 ? label : nothing))
    end
    nothing
end

# traces of the receivers `ks`, component c of r.R * u (u in box x, y, z); U is (nt, 3, nrec)
function receiverComponent(U, ks, c)
    hcat([(receivers[k].R * U[:, :, k]')[c, :] for k in ks]...)
end
