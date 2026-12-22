# dev/spherical1Delastic/lib/stiffnessMass1D.jl   (Claude, 22 Dec 2026, plan of N. Fuji)
#
# ω² out of the recipes: stiffness K and mass M as two separate famousEquation entries, each
# affine in its own materials (no ω), so that both recipes are numerical end to end
# (recipeForm = :affine).  The operator is assembled per frequency as in the DSM,
#     A(Ω, l) = Ω² T + H0 + k Hk + Λ HΛ   (lib/elastic1D.jl, elasticOperator),
# T from the mass recipe, H0/Hk/HΛ from the stiffness recipe (flexOPTZoneBasis).  The full
# entries with ω (lib/sphericalTI_SH.jl, lib/sphericalTI_PSV.jl) stay as the symbolic reference
# (and for the SH-only legacy stages).

# --- SH: K = ∂x(Lr² ∂xW) - ∂x(Lr W) + Lr ∂xW - Nₗ W ;  M = ρr² W
function flexOPT.famousEquation(::Val{:eq_1DsphericalSH_TI_K})
    @variables W(x) Lr²(x) Lr(x) Nₗ(x) fr²(x)
    expr = ∂x(Lr² * ∂x(W)) - ∂x(Lr * W) + Lr * ∂x(W) - Nₗ * W
    ∂, ∂² = usefulPartials((x,))
    return expr, W, (Lr², Lr, Nₗ), fr², fr², fr², (x,), ∂, ∂²
end
function flexOPT.famousEquation(::Val{:eq_1DsphericalSH_TI_M})
    @variables W(x) ρr²(x) fr²(x)
    ∂, ∂² = usefulPartials((x,))
    return ρr² * W, W, (ρr²,), fr², fr², fr², (x,), ∂, ∂²
end

# --- P-SV: K = the operator of eq_1DsphericalPSV_TI_Freq without ω²ρr² ;  M = (ρr² U, ρr² V)
function flexOPT.famousEquation(::Val{:eq_1DsphericalPSV_TI_K})
    @variables U(x) V(x) Cr²(x) Fr(x) Lr²(x) Lr(x) kFr(x) kLr(x)
    @variables mUU(x) mVV(x) mUV(x) fUr²(x) fVr²(x)
    eqU = ∂x(Cr² * ∂x(U)) + ∂x(2 * Fr * U) - ∂x(kFr * V) - 2 * Fr * ∂x(U) -
          kLr * ∂x(V) + mUU * U + mUV * V
    eqV = ∂x(Lr² * ∂x(V)) - ∂x(Lr * V) + ∂x(kLr * U) + kFr * ∂x(U) + Lr * ∂x(V) +
          mVV * V + mUV * U
    ∂, ∂² = usefulPartials((x,))
    return (eqU, eqV), (U, V), (Cr², Fr, Lr², Lr, kFr, kLr, mUU, mVV, mUV),
           (fUr², fVr²), (fUr², fVr²), (fUr², fVr²), (x,), ∂, ∂²
end
function flexOPT.famousEquation(::Val{:eq_1DsphericalPSV_TI_M})
    @variables U(x) V(x) ρr²(x) fUr²(x) fVr²(x)
    ∂, ∂² = usefulPartials((x,))
    return (ρr² * U, ρr² * V), (U, V), (ρr²,), (fUr², fVr²), (fUr², fVr²), (fUr², fVr²), (x,), ∂, ∂²
end

# --- fluid (q = P/ω): K = ∂x(Pr² ∂x q) - Mₗ q ;  M = κr² q
function flexOPT.famousEquation(::Val{:eq_1DsphericalFluidQ_K})
    @variables qf(x) Pr²(x) Mₗ(x) gr²(x)
    ∂, ∂² = usefulPartials((x,))
    return ∂x(Pr² * ∂x(qf)) - Mₗ * qf, qf, (Pr², Mₗ), gr², gr², gr², (x,), ∂, ∂²
end
function flexOPT.famousEquation(::Val{:eq_1DsphericalFluidQ_M})
    @variables qf(x) κr²(x) gr²(x)
    ∂, ∂² = usefulPartials((x,))
    return κr² * qf, qf, (κr²,), gr², gr², gr², (x,), ∂, ∂²
end

"Stiffness and mass equations of a zone kind."
stiffnessMassEquations(kind) =
    kind === :SH ? ("1DsphericalSH_TI_K", "1DsphericalSH_TI_M") :
    kind === :PSV ? ("1DsphericalPSV_TI_K", "1DsphericalPSV_TI_M") :
    kind === :fluid ? ("1DsphericalFluidQ_K", "1DsphericalFluidQ_M") : error("kind must be :SH, :PSV or :fluid")

"Full (ω-containing) entries: symbolic reference only (their ω²ρr² node is not affine)."
const OMEGA_EQUATIONS = ("1DsphericalSH_TI_Freq", "1DsphericalPSV_TI_Freq", "1DsphericalFluidQ_Freq",
                         "1DsphericalSH_TI_Freq_src")

"""
    stiffnessMassSets(sets, kind) -> (K = (H0, Hk, HΛ) material sets, M = T set, firstIdx of K)

Splits the full-equation material sets of `zoneModelSets` (vars with ω last) into the sets of the
K and M equations: M keeps only the mass material (ρr², or κr² for the fluid), K drops it and ω.
"""
function stiffnessMassSets(sets, kind)
    iMass = kind === :fluid ? 2 : 1                      # ρr² (SH, P-SV) or κr² (fluid)
    nv = length(sets.T)                                  # ω is the last var
    keepK = [i for i in 1:nv-1 if i != iMass]
    K(m) = isnothing(m) ? nothing : Any[m[i] for i in keepK]
    return (T=Any[sets.T[iMass]], H0=K(sets.H0), Hk=K(sets.Hk), HΛ=K(sets.HΛ)), keepK
end
