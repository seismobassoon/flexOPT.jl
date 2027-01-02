module flexOPT

    using Symbolics,UnPack,Tullio
    using Dates
    using LinearAlgebra
    using KernelAbstractions
    using Adapt

    # Two ways to load flexOPT:
    #  * as a package (`using flexOPT`, precompiled): flexOPT is a top-level module and
    #    carries its own copy of commonBatchs (flexOPT.commonBatchs);
    #  * by `include("src/flexOPT.jl")` after `include("src/commonBatchs.jl")` (the dev/
    #    scripts): commonBatchs is the one of the including module.
    if parentmodule(@__MODULE__) === @__MODULE__
        include("commonBatchs.jl")
    end
    using ..commonBatchs

    # Use the backend selected by batchFiles/batchGPU.jl when the caller has loaded it
    # (before loading flexOPT); otherwise the KernelAbstractions CPU. Read when the module
    # is loaded (__init__), not when it is precompiled.
    backend = KernelAbstractions.CPU()
    makeGPUarray = (selected_backend, array) -> Adapt.adapt(selected_backend, array)
    function __init__()
        isdefined(Main, :backend) && (global backend = getfield(Main, :backend))
        isdefined(Main, :makeGPUarray) && (global makeGPUarray = getfield(Main, :makeGPUarray))
        VERSION < v"1.13-" && @warn "flexOPT is moving to Julia 1.13: Julia $(VERSION.major).$(VERSION.minor) still works for now but will no longer be supported. To update safely, run: julia scripts/update_julia.jl"
        return nothing
    end

    """
    Global default formulation used by `makeOPTsemiSymbolic` when the recipe
    parameters do not contain `variationalForm`.

    Use `set_default_form!` rather than assigning a new value to this constant.
    """
    const DEFAULT_FORM = Ref{Symbol}(:weak)

    function set_default_form!(form::Symbol)
        normalised = Symbol(lowercase(String(form)))
        normalised in (:weak, :strong) ||
            throw(ArgumentError("form must be :weak or :strong"))
        DEFAULT_FORM[] = normalised
        return normalised
    end

    set_default_form!(form::AbstractString) = set_default_form!(Symbol(form))
    export DEFAULT_FORM, set_default_form!


    # wrapping functions

    include("../src/motorsOPT/makeOPTrecette.jl")
    export TaylorOptions,makeOPTsemiSymbolic
    
    # deriving symbolic and semi-symbolic OPT operators
    include("../src/compactSymbolicFunctions/compactFunctionsArray.jl")
    include("../src/compactSymbolicFunctions/BsplineHelpers.jl")
    include("../src/compactSymbolicFunctions/TaylorExpansionHelpers.jl")
    include("../src/compactSymbolicFunctions/integralWYYKK.jl")


    # famous equations etc.

    include("../src/motorsOPT/others.jl")
    export timeDimensionString, WeakTerm, BoundaryFlux
    export naturalWeakForm, weakTermGroups
    include("../src/motorsOPT/nondimensionalisation.jl")
    export opt_nondimensionalization, isotropic_elasticity_tensor
    export nondimensionalize_elasticity_tensor, nondimensionalize_body_force
    export nondimensionalize_moment_tensor, prepare_nondimensional_recipe
    export prepare_nondimensional_elasticity, elasticity_component_models
    include("../src/motorsOPT/famousEquations.jl")
    include("../src/motorsOPT/famousSourceFunctions.jl")
    include("../src/motorsOPT/famousBoundaryConditions.jl")
    export CerjanBoundarySpec, BoundaryConditionSet, boundary_geometry
    export cerjan_padding, famousBoundaryConditions
    export velocitySponge, applyVelocitySponge!, operator_cerjan_damping
    # moment theory of the test function W (Claude-authored, Nov 2026)
    include("../src/motorsOPT/testFunctionMoments.jl")
    include("../src/motorsOPT/crossTermOPT3.jl")     # CrossTermOPT3: fourth-order cross terms of OPT3, elastic 2-D and 3-D (on request only)
    using .TestFunctionMoments
    export bsplineTestFunction, hatTestFunction, centredBspline, mixTestFunctions,
           testFunctionMoments, predictedOrder, optimalTestFunctionWeights, flexOPTRefPoints

    # cut-cell volume integrals: free surface / discontinuities cutting the grid (Claude-authored, Nov 2026)
    include("../src/cutCells/cutCells.jl")

    # semi-symbolics operators to fully numerical operators
    #include("fullyNumericalOPT/makeCostFunctions.jl")
    include("fullyNumericalOPT/makeCostFunctions.jl")
    include("fullyNumericalOPT/others.jl")
    export numericalOperatorConstruction,getModelPoints

    include("../src/numSolvers/linearSolution.jl")
    include("../src/numSolvers/sparseJacobian.jl")   # replaces SparseDiffTools (Dec 2026)
    include("../src/numSolvers/timeMarchingSchemes.jl")
    include("../src/numSolvers/diffTools.jl")
    # cache of prepared volume operators on disk (Claude-authored, Nov 2026)
    include("../src/numSolvers/operatorCache.jl")
    export cachedVolumeOperator, volumeOperatorKey
    # fast threaded / stencil sparse products for time marching (Claude-authored, Nov 2026)
    include("../src/numSolvers/stencilOperator.jl")
    export ThreadedCSR, StencilOperator, fastSpMV, spmvKind
    # matrix-free 3-D operators and the lumped march on a KernelAbstractions device (CPU threads,
    # Metal, CUDA) -- Claude-authored, Dec 2026, moved from dev/matrixFree3D on 20 Dec 2026
    include("../src/numSolvers/matrixFree/mfOperator.jl")
    include("../src/numSolvers/matrixFree/deviceFloat.jl")
    include("../src/numSolvers/matrixFree/deviceDFT.jl")     # running DFT of the field during a device march   # Float64/Float32 choice of the device march
    include("../src/numSolvers/matrixFree/mfDevice.jl")
    include("../src/numSolvers/matrixFree/deviceLumped.jl")   # assembled condensed march on a device (any dimension)
    export MFStencils, MFOperator, MFAr, MFLr, mfPreparedStub, mfStencils, mfCerjanWeights, mfBuild,
           mfPredictors, mfSourceMatrix, mfCondensation, mfDeviceMarch, near27Stencil, deviceCondensedMarch,
           deviceSupportsFloat64, deviceFloatType, deviceDFT, dftAccumulate!, dftResult
    export prepareNumericalOperators,timeMarchingSchemePrepared,prepareLinearSystem,evaluateLinearSystem!,evaluateLinearSystem,timeMarchingSchemeLinear,propagateLinearSystem,overlapBoundaryLinearSystem
    export prepareLumpedFuturePredictor,applyLumpedFuturePredictor!


    export quasiNumericalOperatorConstruction,constructingNumericalDiscretisedEquations

    export famousEquations, Ricker

    # frequency-domain fluid–solid coupling, pressure in the fluid and displacement in the solid ("u + P"),
    # built from the 2DsismoFreqIsoHetero / 3DsismoFreqIsoHetero recipes (added 2026-12-18 with Nobuaki Fuji's OK)
    include("fluidSolid/fluidSolidUP.jl")
    using .FluidSolidUP
    export FluidSolidUP, UPGrid, scalarBlocks, elasticBlocks, upOperator, upIndex, UPSolver, upSolve!
    include("fluidSolid/fluidSolidCut.jl")      # sea floor (fluid–solid interface) as cut cells, needs cutCells
    using .FluidSolidCut
    export FluidSolidCut, CutUPParts, cutUPParts, cutUPOperator, interfaceMatrix
    include("motorsOPT/famousProblems.jl")   # problems composed of gallery entries (28 Dec 2026, N. Fuji's OK)

    # Precompilation workload (only run while the package is precompiled; a no-op when
    # this file is include'd): the symbolic preparation of the OPT3 cut-cell scheme of the
    # 2-D elastic equation, which is ~90 % compilation the first time it runs.
    using PrecompileTools
    @setup_workload begin
        workloadParameters = Dict{String,Any}(
            "famousEquationType" => "2DsismoTimeIsoHeteroSingleForce",
            "Δ" => (1.0, 1.0, 1.0), "orderBtime" => 1, "orderBspace" => 1,
            "pointsInSpace" => 3, "pointsInTime" => 3, "supplementaryOrder" => 2,
            "variationalForm" => :weak,
            "taylor_inverse_mode" => :weak_operator_optimized,
            "fieldItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
            "materItpl" => (ptsSpace=1, ptsTime=1, offsetSpace=1.0, offsetTime=1, YorderBspace=-1, YorderBtime=-1),
            "recipe_backend" => KernelAbstractions.CPU(),
        )
        @compile_workload begin
            commonBatchs.CACHE_ENABLED[] = false          # nothing read from or written to data/
            try
                redirect_stdout(devnull) do
                    # recipe, volume operator, cut-cell geometry and rows on a 12 x 12 grid
                    recipe = makeOPTsemiSymbolic(workloadParameters)
                    n = 12
                    models = [fill(1.0, n, n), fill(0.1, n, n), fill(0.05, n, n)]
                    marching = recipe["recette"].numbersOfTheSystem.numbersOfTheSystemL.timeMarching
                    family = (models=models, modelPoints=getModelPoints(models[1], 3, marching),
                        Δ=(1.0, 1.0, 1.0), modelName="precompileWorkload")
                    numerical = numericalOperatorConstruction(Dict{String,Any}("optRec" => recipe,
                        "modelFam" => family, "absorbingBoundaries" => nothing,
                        "maskedRegionInSpace" => nothing, "boundaryConditions" => nothing,
                        "representation" => "matrixfree"))["numOperators"]
                    volume = prepareLinearSystem(numerical)
                    scheme = CutCellScheme(workloadParameters)
                    coordinates = collect(0.0:1.0:n-1)
                    levelSet = levelSetFromFunction(r -> r[2] - 7.3 - 0.2r[1], (coordinates, coordinates))
                    geometry = CutCellGeometry(levelSet; maxDegree=scheme.maxDegree)
                    cut = cutNodes(geometry)
                    supportRowMask(geometry)     # (20 Dec 2026: the legacy aggregation is no longer loaded by default)
                    installRows(volume, cutCellRows(scheme, geometry, cut, models, volume))
                end
            finally
                commonBatchs.CACHE_ENABLED[] = true
            end
        end
    end

end
