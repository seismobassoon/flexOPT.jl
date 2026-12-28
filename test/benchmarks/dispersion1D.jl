# Numerical dispersion: relative error of the phase velocity of an SH wave, 5 and 10 points per wavelength.
for scheme in ("FD3", "OPT3", "OPT5mix")
    op = operator("1DsismoFreqHetero", scheme, 1.0)
    for pointsPerWavelength in (5, 10)
        θ = 2π / pointsPerWavelength
        values = materialsAt(op, 1, "homogeneous", [0.0], 1.0; ω=sqrt(BASE.μ / BASE.ρ) * θ)
        a = Dict(o[1] => real(evaluate(op.A[j, 1, 1, 1], values)) for (j, o) in pairs(op.offsets))
        # symmetric stencil: a₀ + 2 Σ aₘ cos(mφ) = 0 at the numerical wavenumber φ, solved by Newton's method
        m = maximum(keys(a)); φ = θ
        for _ in 1:50
            φ += (a[0] + 2sum(a[l] * cos(l * φ) for l in 1:m)) / (2sum(l * a[l] * sin(l * φ) for l in 1:m))
        end
        check("dispersion $scheme $pointsPerWavelength points/wavelength", θ / φ - 1)
    end
end
