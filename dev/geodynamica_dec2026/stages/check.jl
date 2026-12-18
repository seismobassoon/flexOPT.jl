# dev/geodynamica_dec2026/stages/check.jl -- the five gallery entries of src/motorsOPT/famousEquations.jl
# 1. famousEquations(name) parses;  2. an OPT3 recipe builds (cached in data/semiSymbolic);
# 3. the recipe assembles on a tiny grid (square sparse operator, no NaN).
checkNames = [("3DresistivityERT", false), ("2p5DresistivityERT", false), ("2DradarTMTime", true),
    ("2DradarTMFreq", false), ("3DelastostaticIsoHetero", false), ("3DsismoTimeAnisoHetero", true)]
checkOnly = split(get(ENV, "GEO_CHECK_ONLY", ""), ",", keepempty=false)
checkRows = []
for (name, timeDomain) in checkNames
    (isempty(checkOnly) || name in checkOnly) || continue
    println("\n---- ", name)
    status = "ok"; tParse = tRecipe = tAsm = NaN; info = ""
    try
        tParse = @elapsed ch, fo = flexOPT.famousEquations(name)
        ex = ch.exprs isa Tuple ? ch.exprs : (ch.exprs,)
        println("  parsed: ", length(ex), " expression(s), coordinates ", ch.coordinates, ", vars ", ch.vars)
        tRecipe = @elapsed rec = geoRecipe(name; timeDomain)
        println("  recipe in ", round(tRecipe; digits=1), " s")
        if !timeDomain
            nd = length(ch.coordinates)
            nv = ch.vars isa Tuple ? length(ch.vars) : 1
            # number of material arrays the recipe expects (scalar variables such as k are
            # spatial arrays too on the numerical side)
            nM = size(rec["recette"].lhs.varM, 1)
            sz = ntuple(_ -> 7, nd)
            models = [fill(1.0 + 0.1q, sz) for q in 1:nM]
            tAsm = @elapsed op = geoAssemble(rec, models; name="check_$(name)")
            info = "A $(size(op.A)), nnz $(nnz(op.A)), NField $(op.NField), varM $(nM) (vars $(nv))"
            any(!isfinite, nonzeros(op.A)) && (status = "NaN in A")
            println("  assembled: ", info)
        else
            info = "time-domain recipe (assembled in the radar stage)"
        end
    catch err
        status = "FAILED: " * sprint(showerror, err)[1:min(end, 400)]
        println("  ", status)
    end
    push!(checkRows, (name=name, status=status, tParse=tParse, tRecipe=tRecipe, tAsm=tAsm, info=info))
end
println("\n==== summary")
for r in checkRows
    @printf("%-26s %-8s parse %5.1f s  recipe %6.1f s  assemble %5.1f s  %s\n", r.name,
        startswith(r.status, "ok") ? "ok" : "FAIL", r.tParse, r.tRecipe, r.tAsm, r.info)
    startswith(r.status, "ok") || println("    ", r.status)
end
