# dev/paleoCMT/lib/paleoGreen.jl
#
# Elementary seismograms from an RSGT catalogue (reciprocity: ONE disk per 1-D model,
# all stations equivalent), seen through each paleo-instrument and the common band-pass.
#
# Catalogue files: those of digitisation/rsgt_mongolia.jl (rsgt_<MODEL>.jld2: catalogue, R, …)
# or of dev/moonRSGT (catalogue, info, maxDepth).  Reading needs only JLD2 + the geometry /
# interpolation code of dev/spherical1DelasticKernel/lib, through dev/moonRSGT/lib/moonSynthetics.jl.

using JLD2
isdefined(@__MODULE__, :moonSpectra) ||
    include(joinpath(@__DIR__, "..", "..", "moonRSGT", "lib", "moonSynthetics.jl"))

"Load an RSGT catalogue as the NamedTuple moonSpectra expects."
function loadRSGT(file)
    d = JLD2.load(file)
    disk = d["catalogue"]
    R = haskey(d, "R") ? d["R"] : d["info"].R
    maxDepth = haskey(d, "maxDepth") ? d["maxDepth"] : (haskey(d, "depths") ? maximum(d["depths"]) : R - minimum(disk.r_km))
    depths = haskey(d, "depths") ? collect(Float64, d["depths"]) : sort(R .- disk.r_km)
    return (disk=disk, info=(R=R, file=file), maxDepth=maxDepth, depths=depths, file=file)
end

# unit moment tensors, THIS code's order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ); 1e18 N·m each
const UNIT_MT = [ntuple(j -> j == k ? 1e18 : 0.0, 6) for k in 1:6]
const MT_NAMES = ["Mrr", "Mrθ", "Mrφ", "Mθθ", "Mθφ", "Mφφ"]
const _DFT_CACHE = Dict{Any,Matrix{ComplexF64}}()

"Real time series of a one-sided spectrum on the catalogue frequencies (as moonTimeSeries), on t = 0:dt:(nt-1)dt."
function spectrumToTime(cat, A::AbstractMatrix; dt=1.0, nt=2400, taper=0.2)
    ω = cat.disk.ω; ωI = cat.disk.ωI; tlen = cat.disk.tlen
    abs(ω[1]) < 1e-12 || error("the catalogue must start at f = 0")
    w = _taperWeights(length(ω), taper); w = copy(w); w[1] *= 0.5
    t = collect(0:nt-1) .* dt
    E = get!(_DFT_CACHE, (nt, dt, length(ω), ω[end])) do
        cis.(t * ω')                                    # nt × nω, built once
    end
    u = real.(E * (w .* A)) .* (2 / tlen)              # (Δω/π) = 2/tlen
    u .*= exp.(ωI .* t)
    return t, u
end

"""
    elementary(cat, tr::PaleoTrace, src; halfDurations, fmin, fmax, dt=1.0, nt=2400) -> Vector of (t, G::Matrix nt×6)

Pen displacement (mm on the paper, for a moment of 1e18 N·m in each component) of the 6 unit
moment tensors at `src = (lat, lon, depth_km)`, recorded by `tr`'s instrument, for each
triangle source time function of half-duration in `halfDurations` (s), band-passed like the data.
The RSGT spectra are evaluated once per source point and station.
"""
function elementary(cat, tr, src; halfDurations=[0.0], fmin, fmax, dt=1.0, nt=2400)
    ω = cat.disk.ω; ωc = ω .- im * cat.disk.ωI
    instr = [pendulumResponse(w, tr.T0, tr.h, tr.V) for w in ω]
    A0 = zeros(ComplexF64, length(ω), 6)
    for k in 1:6
        sp = moonSpectra(cat; station=(tr.lat, tr.lon), source=src, M=UNIT_MT[k], comps=(tr.comp,))
        s = sp.spec[tr.comp] ./ (im .* ωc)             # step moment -> displacement (m)
        s[1] = 0
        A0[:, k] .= s .* instr .* 1e3                   # pen displacement, mm
    end
    out = Tuple{Vector{Float64},Matrix{Float64}}[]
    for hd in halfDurations
        stf = hd > 0 ? [x == 0 ? 1.0 : (sin(x) / x)^2 for x in ω .* hd ./ 2] : ones(length(ω))
        t, G = spectrumToTime(cat, A0 .* stf; dt=dt, nt=nt)
        for k in 1:6
            G[:, k] .= bandpass(G[:, k], dt; fmin=fmin, fmax=fmax)
        end
        push!(out, (t, G))
    end
    return out
end
