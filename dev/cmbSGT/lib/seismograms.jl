# dev/cmbSGT/lib/seismograms.jl   (Claude, 30 Dec 2026)
# Surface spectra (u_r, u_θ, u_φ) of a moment tensor at azimuth φ from the l-domain SGTs, by both routes:
#   TSGT: source at the pole, displacement read at the surface;
#   RSGT: unit forces at the receiver (pole), strain read at the source radius, u = M : ε.
# Moment order (Mrr, Mrθ, Mrφ, Mθθ, Mθφ, Mφφ); same tensor as the classic DSM runs of the repository.
const SEIS_M = (1.0, 0.6, -0.8, -0.3, 0.4, -0.7)

"Moment tensor in the frame (r, x', y') of the meridian at azimuth φ (x' towards the station)."
function rotateMoment(M, φ)
    c, s = cos(φ), sin(φ); Q = [1 0 0; 0 c s; 0 -s c]
    return mtVector(Q * mtMatrix(M) * Q')
end

"Spectra[iω, iθ, component]."
function surfaceSpectra(a, family, rs, r1, R, θ, M, φ)
    Mp = rotateMoment(M, φ); pairs = sgtPairs(family); U = zeros(ComplexF64, length(a.ω), length(θ), 3)
    Threads.@threads :greedy for iω in eachindex(a.ω)
        strain, disp = radialToDisk(a.rad[iω], a.r_km, R, rs, family, θ)
        if family === :moment
            for (ip, (s, c)) in enumerate(pairs.disp); U[iω, :, c] .+= Mp[s] .* disp[ip, 1, :]; end
        else
            # seen from the receiver, the frame at the source is turned by π about r: (rθ, rφ) change sign, and so do
            # the θ and φ components of the receiver
            for (ip, (s, c)) in enumerate(pairs.strain)
                # strain order (rr, θθ, φφ, rθ, rφ, θφ), each off-diagonal term counted twice in M : ε
                m = (Mp[1], Mp[4], Mp[6], -2Mp[2], -2Mp[3], 2Mp[5])[c]
                U[iω, :, s] .+= (s == 1 ? 1 : -1) * m .* strain[ip, 1, :]
            end
        end
    end
    return U
end
