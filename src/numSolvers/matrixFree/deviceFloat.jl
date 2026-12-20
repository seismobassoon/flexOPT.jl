# src/numSolvers/matrixFree/deviceFloat.jl  (Claude, 20 Dec 2026; owner: "le code peut regarder la
# disponibilité float64 ... le choix float32/64 se fera selon tels facteurs")
#
# Choice of the floating-point type of the device march (deviceCondensedMarch, mfDeviceMarch).
# The construction (recipe, operators, cut cells) is always Float64 on the CPU; only the march runs
# in the type chosen here. See src/numSolvers/matrixFree/README.md for the factors.
#   ENV FLEXOPT_GPU_FLOAT = auto (default) | 64 | 32
#     auto: Float64 if the device runs a Float64 kernel, Float32 otherwise (with a note);
#     64:   Float64, error if the device cannot;      32: Float32.
using KernelAbstractions

@kernel function _k_probe64!(y, @Const(x))
    i = @index(Global)
    @inbounds y[i] = muladd(x[i], x[i], one(eltype(y)))
end

const _FLOAT64_SUPPORT = Dict{String,Bool}()

"""
    deviceSupportsFloat64(backend) -> Bool

Runs a tiny Float64 kernel on `backend` and checks its result (cached per backend type). True on the
KernelAbstractions CPU backend and on CUDA; false on Metal as long as Metal.jl refuses Float64 (it
does with Metal.jl 1.9 / Julia 1.12); the probe follows the installed packages, so a later Metal.jl
that accepts (or emulates) Float64 is picked up without changing this code.
"""
function deviceSupportsFloat64(backend)
    key = string(typeof(backend))
    get!(_FLOAT64_SUPPORT, key) do
        try
            x = KernelAbstractions.zeros(backend, Float64, 4); x .= 2.0
            y = KernelAbstractions.zeros(backend, Float64, 4)
            _k_probe64!(backend, 4)(y, x; ndrange=4)
            KernelAbstractions.synchronize(backend)
            all(==(5.0), Array(y))
        catch
            false
        end
    end
end

"""
    deviceFloatType(backend; request=get(ENV, "FLEXOPT_GPU_FLOAT", "auto"), verbose=true) -> Float64 | Float32

Floating-point type of the device march: `request` = "auto" (Float64 where the device supports it),
"64" or "32" (also accepted: "Float64", "Float32").
"""
function deviceFloatType(backend; request::AbstractString=get(ENV, "FLEXOPT_GPU_FLOAT", "auto"), verbose::Bool=true)
    r = lowercase(replace(request, "float" => ""))
    r == "32" && return Float32
    has64 = deviceSupportsFloat64(backend)
    if r == "64"
        has64 || error("FLEXOPT_GPU_FLOAT=64 but $(typeof(backend)) does not run Float64 kernels; use 32 or auto")
        return Float64
    end
    r == "auto" || error("FLEXOPT_GPU_FLOAT must be auto, 64 or 32 (got \"$request\")")
    has64 && return Float64
    verbose && @info "device march in Float32: $(typeof(backend)) does not run Float64 kernels " *
        "(see src/numSolvers/matrixFree/README.md: CFL <= 0.75 for OPT5 in Float32)"
    return Float32
end
