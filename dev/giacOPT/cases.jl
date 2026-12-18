# dev/giacOPT/cases.jl: test cases, shared by run.jl (Giac env) and reference.jl (root env).
# Each case: src famousEquationType + stencil, and (only in the Giac env) the same PDE
# in flux form (paper eq. 10). Materials are listed in the order of `vars` in
# src/motorsOPT/famousEquations.jl, so that material k means the same thing on both sides.

const CASES = [
    # name                 src equation                         points      supp
    ("GT95",               "1DsismoFreqHomo",                    [3],        0),
    ("GT95_s2",            "1DsismoFreqHomo",                    [3],        2),
    ("GT98",               "1DsismoTimeHomo",                    [3, 3],     0),
    ("TG2000",             "2DacousticHomoTime",                 [3, 3, 3],  0),
    ("poisson1D_OPT3",     "1DpoissonHetero",                    [3],        0),
    ("poisson1D_OPT3_s2",  "1DpoissonHetero",                    [3],        2),
    ("poisson1D_OPT5",     "1DpoissonHetero",                    [5],        0),
    ("SHfreq1D_OPT3",      "1DsismoFreqHetero",                  [3],        0),
    ("SHtime1D_OPT5_s2",   "1DsismoTime",                        [5, 3],     2),
    ("elastic2D_OPT3",     "2DsismoTimeIsoHeteroSingleForceExplicit", [3, 3, 3], 0),
]

"Deterministic exact material values (material k, collapsed node idx), assignment `a` = 1, 2."
materialValue(k, idx, a) = Rational{BigInt}(3 + 5k + 7a + sum(c^2 * (d + 1) for (d, c) in enumerate(idx)),
                                            4 + k + a + idx[1])
