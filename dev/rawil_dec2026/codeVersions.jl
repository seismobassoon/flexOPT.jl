# dev/rawil_dec2026/codeVersions.jl
# One version string per cached stage (enters its myProduceOrLoad key).
# Changing a parameter already gives a new cache file; changing the CODE of a
# stage (or src/ behind it) is not seen -> bump the string, or --redo=<stage>.
CODE_VERSION = Dict(
    "freq" => "v1-2026-12-08",  # frequency domain, cut / zigzag rows of the dummy-time equation (helpers/cutCellElasticFreq3D.jl)
    "opt" => "v3-2026-12-08",   # v3: exact source moments (no net force) -- v2 (4 Dec) had a net force 4e-5 M0/m along x
             # v2-2026-12-04:   # dev/cutCells chain (helpers/cutCellElastic3D.jl): cut | zigzag, true topography, BiCGStab;
                                # v1 (1 Dec): Dietrich mirror of greenlandIceWater.jl + 8-iteration P-C (wrong horizontals)
)
