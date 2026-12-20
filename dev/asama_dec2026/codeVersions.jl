# dev/asama_dec2026/codeVersions.jl
# One version string per cached stage (enters its myProduceOrLoad key).
# Changing a parameter already gives a new cache file; changing the CODE of a
# stage (or src/ behind it) is not seen -> bump the string, or --redo=<stage>.
CODE_VERSION = Dict(
    "model"   => "v1-2026-12-09",   # iasp91 (getParamsAndTopo) + CRUST1.0 overlay + NIED overlay
    "surface" => "v1-2026-12-09",   # DEM -> h(x, y) in the box frame
    "wave"    => "v1-2026-12-09",   # OPT3 cut-cell 3-D, sheet plane waves P and SV
    "freq"    => "v1-2026-12-09",   # frequency domain cube, constant Q, anomalies, gradient
    "injection" => "v1-2026-12-10", # injected wavefield from 4 Hi-net stations (marches per θ)
)
