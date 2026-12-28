# Theory of the test function (exact rational arithmetic): moments, predicted orders, optimal weights.
let TM = flexOPT.TestFunctionMoments
    M = TM.testFunctionMoments(TM.hatTestFunction(1); mmax=6)
    @test M[1] == 1 && M[2] == 0 && M[3] == 1 // 6 && M[5] == 1 // 15 && M[7] == 1 // 28
    hats = [TM.hatTestFunction(1), TM.hatTestFunction(2)]
    for (P, hatOrder, mixedOrder, weights) in ((3, 2, 2, nothing), (5, 4, 6, [4 // 15, 11 // 15]), (7, 6, 8, [40 // 231, 191 // 231]))
        nodes = TM.defaultStencilNodes(P)
        @test TM.predictedOrder(nodes, hats[1]).order == hatOrder
        best = TM.optimalTestFunctionWeights(nodes, hats; mass=true)
        @test best.order == mixedOrder
        weights === nothing || @test best.weights == weights
        println("   OPT$P: order $hatOrder with one hat, $(best.order) with the best mixture (heterogeneous medium)")
    end
end
