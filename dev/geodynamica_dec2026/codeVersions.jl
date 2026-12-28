# dev/geodynamica_dec2026/codeVersions.jl
# One version string per cached stage (enters its myProduceOrLoad key).
# Changing a parameter already gives a new cache file; changing the CODE of a
# stage (or src/ behind it) is not seen -> bump the string, or --redo=<stage>.
CODE_VERSION = Dict(
    "ert"    => "v2-2026-12-17",   # images; 2.5-D ERT dipole-dipole pseudosection, OPT3 "2p5DresistivityERT"
    "radar"  => "v1-2026-12-17",   # 2-D TM radargram, OPT3 "2DradarTMFreq" + inverse FFT
    "insar"  => "v3-2026-12-17",   # Mogi: full / half (traction rows) / half (mirror closure), dx 300 m, OPT3 fringes
    "aniso"  => "v2-2026-12-17",   # f0 2 Hz, Gaussian force; rotated olivine, OPT3 "3DsismoTimeAnisoHetero", predictor-corrector
    "geopoints" => "v3-2026-12-17",   # Japan Trench section box, PREM/NIED, planet1D, StagYY, image
    "ertinv" => "v1-2026-12-17",   # adjoint via probe matrices, L-BFGS
    "radarimg" => "v1-2026-12-17", # RTM + truncated Gauss-Newton FWI, probe-matrix adjoint
    "flutetune" => "v1-2026-12-19", # calibrated chimneys (embouchure + each hole) to ET A440
    "flutetime" => "v3-2026-12-19", # v3: tuned resonator (flute_tune) by default; # v2: d/dt tanh, sgn, 2*f1 fix; jet-drive model on the OPT resonator, .wav per note
    "flutenotes" => "v1-2026-12-18", # tone holes (Boehm schema), C4–C5 scale, rigid, u + P
    "flute"    => "v7-2026-12-18", # v7: src/fluidSolid module (same maths); v6: mic in the bore at 0.45 m; v5: u + P (pressure in the air); source+mic at the cork; hoop spring; parametric concert flute, 2DsismoFreqIsoHetero, rigid vs coupled silver wall, .wav
)
