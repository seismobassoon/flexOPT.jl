# dev/rawil_dec2026/codeVersions.jl
# One version string per cached stage (enters its myProduceOrLoad key).
# Changing a parameter already gives a new cache file; changing the CODE of a
# stage (or src/ behind it) is not seen -> bump the string, or --redo=<stage>.
CODE_VERSION = Dict(
    "opt" => "v2-2026-12-04",   # dev/cutCells chain (helpers/cutCellElastic3D.jl): cut | zigzag, true topography, BiCGStab;
                                # v1 (1 Dec): Dietrich mirror of greenlandIceWater.jl + 8-iteration P-C (wrong horizontals)
)
