# dev/errorFWI/run.jl <step>   (from the repository root)
#   recipes [1D|2D]  build and cache the recipes (the only step that loads flexOPT; ~1-2 min)
#   stepA    1-D homogeneous, inversion of c, CONV and OPT3 against the exact solution
#   stepB1 [scheme]  2-D SH: stability, adjoint gradient vs finite differences, reciprocity, accuracy
#   stepB2 data <homog|anomaly>          reference traces on the grid h/3 (and h/2 to measure their error)
#   stepB2 fwi <homog|anomaly> <scheme>  FWI, bias vs the bias predicted from e
#   stepB2 plot                          figures and summary table
#   stepC <homog|anomaly> <synthetic> <kernel>   separate the synthetic and the kernel errors (after stepB2 fwi)
#   stepC plot
#   stepD lin <synthetic> <kernel>              noise: first-order operator (after stepC homog)
#   stepD newton <synthetic> <kernel>           exact derivative of the inversion (needed by mc)
#   stepD mc <synthetic> <kernel> <draws> [S/N,...]   nonlinear inversions of noisy data, e.g. 1:16
#   stepD plot
#   stepE model | fwd <scheme> <q> | checks <scheme> | conv     2-D SH in smoothed Marmousi-2: model and checks
#   stepF ref <q> | lin | fwi <scheme> <ridge> [ε] | compare   same at h and h/2 (EF_PPW=20): which e predicts the bias
#   stepG interfaces | seafloor [tilts] | plot | stability    SH: known interfaces of Marmousi-2; traction-free sea floor vs exact
#   stepH interface <tilt> [h...] | plot | layer <scheme> <q> | fade <scheme> <q> | fadecompare | water | image | vs0 | consinterface      Nitsche-OPT 2-D SH and CONV variants
#   stepH marmousi <scheme>:<ref|cond|none>:<h> ... | compare | shiftcompare      simplified Marmousi-2 (h = 1 is 12.5 m; 2/3 allowed; optional :<shift of the rock>:<shift of the sea floor>, in cells of 12.5 m); set OPENBLAS_NUM_THREADS=1, julia -t 3
#   stepI adjoint [<scheme>:<none|cond|ref> ...]      discrete adjoint on a small box against finite differences
#   stepK cases | contrast | smooth | options | h | pairs      why Ã e = Aũ - Γf fails at sharp interfaces (small box)
#   stepJ data | check | hessian OPT3w:cond | fwi CONVcons:cond | report      FWI in the simplified Marmousi-2, resumable slices < 30 min
#   stepI cost 1.0 0.5            measured cost of one gradient per operator (no inversion)
include(joinpath(@__DIR__, "lib", "bootstrap.jl"))
include(joinpath(@__DIR__, "lib", "recipes.jl"))
step = isempty(ARGS) ? "stepA" : ARGS[1]
if step == "recipes"
    include(joinpath(@__DIR__, "lib", "loadFlexOPT.jl"))
    which = length(ARGS) > 1 ? ARGS[2:end] : ["1D", "2D"]
    for s in (:CONVbox, :CONVfd, :OPT3, :OPT3w)
        "1D" in which && foreach(eq -> efRecipe(eq, s, (1.0, 0.2); build=true), ("1DsismoTime", "1DsismoTimeHomo"))
        "2D" in which && efRecipe("lab2D_SH_div", s, (1.0, 1.0, 0.5); build=true)
        println("recipes ", which, " ", s, " cached")
    end
elseif step == "stepA"
    include(joinpath(@__DIR__, "stages", "stepA_1D.jl")); runStepA()
elseif step in ("stepB1", "stepB2", "stepC", "stepD", "stepE", "stepF")
    include(joinpath(@__DIR__, "lib", "sh2D.jl"))
    include(joinpath(@__DIR__, "stages", "$(step).jl"))
    step == "stepF" ? runStepF(ARGS[2:end]) : step == "stepE" ? runStepE(ARGS[2:end]) : step == "stepD" ? runStepD(ARGS[2:end]) : step == "stepC" ? runStepC(ARGS[2:end]) : step == "stepB1" ? (length(ARGS) > 1 ? runStepB1(Tuple(Symbol.(ARGS[2:end]))) : runStepB1()) : runStepB2(ARGS[2:end])
elseif step == "stepG"
    foreach(f -> include(joinpath(@__DIR__, f)), ("lib/loadFlexOPT.jl", "lib/sh2D.jl", "stages/stepG_seafloor.jl", "stages/stepG_interfaces.jl"))
    foreach(s -> efRecipe("lab2D_SH_div", s, (1.0, 1.0, 0.5); build=true), (:CONVfd, :OPT3w, :OPT5w))
    ARGS[2] == "interfaces" ? interfaces() : ARGS[2] == "stability" ? seaStability() : ARGS[2] == "seafloor" ? (length(ARGS) > 2 ? seafloor(parse.(Float64, ARGS[3:end])) : seafloor()) : ARGS[2] == "plot" ? seafloorPlot() : error("stepG: unknown $(ARGS[2])")
elseif step == "stepH"
    foreach(f -> include(joinpath(@__DIR__, f)), ("lib/loadFlexOPT.jl", "lib/sh2D.jl", "stages/stepG_seafloor.jl", "stages/stepH_marmousi.jl", "stages/stepH_water.jl"))
    c, a = ARGS[2], ARGS[3:end]; num(x) = x == "2/3" ? 2 / 3 : parse(Float64, x)
    if c == "interface"; interfaceTilt(num(a[1]); hs=length(a) > 1 ? Tuple(num.(a[2:end])) : (1.0, 0.5, 0.25))
    elseif c == "plot"; interfacePlot()
    elseif c == "layer"; layerTest(Symbol(a[1]), parse(Int, a[2]))
    elseif c == "fade"; fadeTest(Symbol(a[1]), parse(Int, a[2]))
    elseif c == "fadecompare"; fadeCompare()
    elseif c == "water"; waterSpectra()
    elseif c == "image"; imageTest()
    elseif c == "vs0"; vsZeroTest()
    elseif c == "consinterface"; consInterface()
    elseif c == "marmousi"; for r in a; s, k, h = split(r, ":")[1:3]; sh = split(r, ":")[4:end]; M_SH .= isempty(sh) ? 0.0 : num.(sh); mRun(Symbol(s), Symbol(k), num(h)); end
    elseif c == "compare"; marmousiCompare()
    elseif c == "shiftcompare"; shiftCompare()
    else; error("unknown stepH command $c"); end
elseif step == "stepI"
    foreach(f -> include(joinpath(@__DIR__, f)), ("lib/loadFlexOPT.jl", "lib/sh2D.jl", "stages/stepI_cost.jl", "stages/stepI_hessian.jl"))
    ARGS[2] == "adjoint" ? (length(ARGS) > 2 ? adjointTests([Tuple(Symbol.(split(a, ":"))) for a in ARGS[3:end]]) : adjointTests()) : ARGS[2] == "cost" ? Base.invokelatest(costTable, Tuple(parse.(Float64, ARGS[3:end]))) : ARGS[2] == "hessian" ? (length(ARGS) > 3 ? Base.invokelatest(vsZeroLong, ARGS[4]) : length(ARGS) > 2 ? Base.invokelatest(inversionTest, Symbol.(split(ARGS[3], ":"))...) : Base.invokelatest(hessianTest)) : ARGS[2] == "jacobian" ? foreach(a -> (x = split(a, ":"); Base.invokelatest(jacobianCost, Symbol(x[1]), Symbol(x[2]), parse(Float64, x[3]))), ARGS[3:end]) : ARGS[2] == "gradient" ? foreach(h -> foreach(c -> Base.invokelatest(gradientCost, c..., h), ((:CONVcons, :cond), (:OPT3w, :cond), (:OPT3w, :ref), (:OPT5w, :cond), (:OPT5w, :ref))), parse.(Float64, ARGS[3:end])) : error("unknown stepI command")
elseif step == "stepJ"
    foreach(f -> include(joinpath(@__DIR__, f)), ("lib/loadFlexOPT.jl", "lib/sh2D.jl", "stages/stepJ_fwi.jl")); Base.invokelatest(runStepJ, ARGS[2:end])
elseif step == "stepK"
    foreach(f -> include(joinpath(@__DIR__, f)), ("lib/loadFlexOPT.jl", "lib/sh2D.jl", "stages/stepK_replacement.jl")); ARGS[2] == "control" ? Base.invokelatest(kControl) : ARGS[2] == "local" ? Base.invokelatest(kLocal) : ARGS[2] == "kernel" ? Base.invokelatest(kKernel) : ARGS[2] == "fix" ? Base.invokelatest(kFixes, ARGS[3]) : Base.invokelatest(kTest, ARGS[2])
else
    error("unknown step $step")
end
