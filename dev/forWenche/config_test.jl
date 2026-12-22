# dev/forWenche/config_test.jl -- long-period configuration of the test w3 (minutes on 4 cores)
(pairsFile = joinpath(@__DIR__, "pairs_template.csv"),        # not used by w3
 outDir = joinpath(@__DIR__, "..", "..", "data", "dev", "forWenche", "test_h10_" * get(ENV, "WE_SCHEME", "OPT5")),
 model = "PREM", attenuation = true, scheme = get(ENV, "WE_SCHEME", "OPT5"), h = 10.0,
 filter = (kind = :bandpass, fmin = 0.005, fmax = 0.02, poles = 4, zerophase = true, dt = 0.0),
 sgtFmax = 0.0, tlen = 2048.0, omegaiTlen = 1e-3,
 stf = (kind = :triangle, halfDuration = 5.0), record = :displacement, ramp = 15.0, amplitude = true,
 layers = [3480.0, 3630, 3830, 4030, 4230, 4430, 4630, 4830, 5030, 5230, 5430, 5600, 5701, 5771, 5971, 6151, 6291, 6346.6],
 dlat = 5.0, quadR = 2, quadKm = 180.0, θstep = 0.5, depthStep = 0.0)
