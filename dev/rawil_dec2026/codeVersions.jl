# dev/rawil_dec2026/codeVersions.jl
# One version string per cached stage (enters its myProduceOrLoad key).
# Changing a parameter already gives a new cache file; changing the CODE of a
# stage (or src/ behind it) is not seen -> bump the string, or --redo=<stage>.
CODE_VERSION = Dict(
    "opt" => "v1-2026-12-01",   # OPT3 3-D elastic, Cerjan outside the box, 3-D free surface, moment-tensor source
)
