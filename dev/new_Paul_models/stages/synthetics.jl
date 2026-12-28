# dev/new_Paul_models/stages/synthetics.jl
# Synthetics of PREM and PREM×(1+δ) (Paul's StagYY models) for the sources SEISMO_POLES, computed with OPT5
# (stages/synthetics_opt5.jl: surface, CMB and ICB cut on their exact circles, outer core in u–χ; runs cached in
# data/dev/new_Paul_models/opt5_<model>_<pole>_<hash>.jld2, --redo=opt5). The FD3 engine that this stage ran until
# 20 Dec 2026 is removed. The names below (seismoResults, seismoModels, seismoDiskGrid, …) are those the phases,
# features and neutrinos stages read.
PAUL_OPT5_AS_MAIN = true
include(joinpath(PAUL_STAGES, "synthetics_opt5.jl"))
SEISMO_MODEL_NAMES = opt5ModelNames
seismoResults = opt5Results
seismoModels = opt5ModelSet
seismoAnomalies = opt5Anomalies
seismoDiskGrid = optDisk
prem = premOPT
seismoDt = opt5Dt
all(p -> p in O.poles, SEISMO_POLES) || error("PAUL_OPT5_POLES must contain every SEISMO_POLES entry for the downstream stages")
for key in keys(seismoResults), comp in ("uVert", "uHoriz")
    seismoResults[key][comp][1, :] .= 0
end

# ---- all synthetics in one file (outputs/synthetics/synthetics.jld2)
let dir = joinpath(DEV_OUTPUT_DIR[], "synthetics")
    mkpath(dir)
    file = joinpath(dir, "synthetics.jld2")
    jldopen(file, "w") do f
        f["README"] = "u (m) at stations every $(S.receiverStepDeg)°; phi: 0 = north pole, 90 = +x, " *
            "180 = south pole; uVert = u·e_r (up), uHoriz = u·e_phi (phi increasing); " *
            "rows = time samples, columns = stations; moment $(S.M0) N m/m, $(S.dip)° $(S.slip), " *
            "depth $(S.sourceDepth / 1e3) km, smooth step, period $(S.period) s"
        f["phi"] = seismoReceivers.φ
        f["models"] = SEISMO_MODEL_NAMES
        for name in SEISMO_MODEL_NAMES, pole in SEISMO_POLES
            r = seismoResults[(name, pole)]
            f["$(name)/$(pole)/time"] = r["time"]
            f["$(name)/$(pole)/uVert"] = r["uVert"]
            f["$(name)/$(pole)/uHoriz"] = r["uHoriz"]
        end
    end
    println("synthetics -> ", file)
end

# ---- figures (PREM travel-time curves from dev/raytheory, same PREM polynomials)
SEISMO_RAY_PREM = readDSMModel(joinpath(flexopt_root, "dataInput", "model", "earth", "PREM.psv.model"))
SEISMO_DEPTH_KM = S.sourceDepth / 1e3
DEV_STEP[] = "synthetics"
if !@isdefined(PAUL_SYNTH_FIGURES) || PAUL_SYNTH_FIGURES
    paulSave(seismoModelFigure(seismoAnomalies, seismoDiskGrid, seismoSources, planetRadius, cmbRadius), "models")
    for pole in SEISMO_POLES, comp in (:vert, :horiz)
        paulSave(anrSectionFigure(seismoResults, SEISMO_MODEL_NAMES, pole, comp), "section_$(pole)_$(comp)")
        paulSave(recordSectionFigure(seismoResults, SEISMO_MODEL_NAMES, pole, comp), "section_overlay_$(pole)_$(comp)")
    end
    for pole in SEISMO_POLES
        paulSave(snapshotFigure(seismoResults, SEISMO_MODEL_NAMES, pole, seismoDiskGrid), "snapshots_$(pole)")
    end
end
