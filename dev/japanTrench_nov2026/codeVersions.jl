# dev/japanTrench_nov2026/codeVersions.jl
# One version string per cached stage (enters its myProduceOrLoad key).
# Changing a parameter already gives a new cache file; changing the CODE of a
# stage (or src/ behind it) is not seen -> bump the string, or --redo=<stage>.
CODE_VERSION = Dict(
    "model" => "v1-2026-11-16",   # getParamsAndTopo: NIED + planet1D fallback, earth_relief, water, air
    "opt"   => "v2-2026-12-01",   # OPT3 3-D time domain; v2: shared sheet geometry (planewave_sheet.jl), slowness
    "fsol"  => "v1-2026-12-01",   # frequency domain: K0/K1/M/Mg, sponge, complex frequency, LU per frequency
)
