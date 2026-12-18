# dev/geodynamica_dec2026/stages/gallery.jl -- collect the gallery items made by other sub-projects
#
# These items need runs of other sub-projects (some are long: kernels, 3-D hill, Paul's models,
# Japan Trench), so they are NOT recomputed here: the figure each one made is copied to
# outputs/gallery_<item>.{png,pdf} (PDF copied when it exists, otherwise converted from the PNG
# with macOS `sips`). The command that regenerates each one is in README.md.
# Search order for a source file: this checkout, then GEO_SOURCE_ROOTS (colon-separated; by
# default the main checkout when this is a .claude/worktrees/<name> worktree), because outputs/
# and data/ are git-ignored and live where the run was made.

GALLERY_ITEMS = [
    ("poisson1D", ["application/Poisson_1D/outputs/convergence/convergence_same__convFD3-convFD5-OPT3",
                   "application/Poisson_1D/outputs/forward/forward_same__OPT3_Nx233"]),
    ("marmousiRays", ["dev/raytheory/outputs/s4/marmousi_s100",
                      "dev/raytheory/outputs/s4/marmousi_preview_matplotlib"]),
    ("kirishimaTopo2D", ["helpers/cmame/paper_figures/fig_topo2D"]),
    ("hill3D", ["helpers/cmame/paper_figures/fig_hill3D", "dev/cutCells/outputs/compareAll/wiggles_hill"]),
    ("kernelPKP", ["dev/spherical1DelasticKernel/outputs/k5/k5_quicklook_PKP150"]),
    ("paulSeismograms", ["dev/new_Paul_models/outputs/synthetics/section_overlay_north_vert"]),
    ("paulNeutrinos", ["dev/new_Paul_models/outputs/neutrinos/nu_00_maps"]),
    ("japanTrench", ["dev/japanTrench_nov2026/outputs/f3_tiny/record_EW", "dev/japanTrench_nov2026/outputs/step3_coarse/record_EW"]),
    ("sonification", ["application/Sonification/outputs/earth_hum", "application/Sonification/outputs/hum"]),
]

geoSourceRoots = let roots = [flexopt_root]
    extra = get(ENV, "GEO_SOURCE_ROOTS", "")
    if !isempty(extra)
        append!(roots, split(extra, ':'))
    elseif occursin("/.claude/worktrees/", flexopt_root)
        push!(roots, split(flexopt_root, "/.claude/worktrees/")[1])
    end
    roots
end

"First existing <stem>.png / .pdf among the roots; also accepts a stem that is a glob-free prefix match in its folder."
function gallerySource(stems)
    for stem in stems, root in geoSourceRoots
        for ext in (".pdf", ".png")
            f = joinpath(root, stem * ext)
            isfile(f) && return (root=root, stem=stem)
        end
        dir = joinpath(root, dirname(stem))
        if isdir(dir)
            hits = filter(n -> startswith(n, basename(stem)) && endswith(n, ".png"), readdir(dir))
            isempty(hits) || return (root=root, stem=joinpath(dirname(stem), first(sort(hits))[1:end-4]))
        end
    end
    nothing
end

galleryRows = []
for (item, stems) in GALLERY_ITEMS
    src = gallerySource(stems)
    if isnothing(src)
        println("  ", rpad(item, 18), "MISSING (none of ", join(stems, ", "), ")")
        push!(galleryRows, (item=item, source="missing")); continue
    end
    mkpath(DEV_OUTPUT_DIR[])
    out = joinpath(DEV_OUTPUT_DIR[], "gallery_" * item)
    png, pdf = joinpath(src.root, src.stem * ".png"), joinpath(src.root, src.stem * ".pdf")
    isfile(png) && cp(png, out * ".png"; force=true)
    if isfile(pdf)
        cp(pdf, out * ".pdf"; force=true)
        isfile(png) || (Sys.isapple() && run(pipeline(`sips -s format png $(pdf) --out $(out).png`, devnull)))
    elseif Sys.isapple()
        run(pipeline(`sips -s format pdf $(png) --out $(out).pdf`, devnull))
    end
    where = src.root == flexopt_root ? "" : "  [from " * src.root * "]"
    println("  ", rpad(item, 18), src.stem, where)
    push!(galleryRows, (item=item, source=joinpath(src.root, src.stem)))
end
