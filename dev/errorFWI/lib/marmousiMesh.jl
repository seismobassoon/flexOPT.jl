# Marmousi-2 as 435 polygons (vector horizons digitised by Y. Capdeville, quad mesh of specfem2d): water, layers and
# faults are kept sharp. Materials are recomputed from marmousi2.mat with the rules of Martin (2004, tables 2.3, 2.8):
# Vp = v0 + k z (z: depth from the sea surface), then Vs and ρ from Vp for sand (1) and shale (2). Reads only.
const MARM_MESH = "/Users/nobuaki/Documents/Github/othersPackages/specfem2d/EXAMPLES/applications/meshing/Marmousi_mesh_of_the_model"
function meshMaterials()
    L = readlines(joinpath(MARM_MESH, "original_mesh_from_Yann_Capdeville_2009_using_Gmsh", "marmousi2.mat"))[3:437]
    [(t = split(l); (rock=parse(Int, t[2]), k=parse(Float64, t[3]), v0=parse(Float64, t[4]), vs=parse(Float64, t[5]), ρ=parse(Float64, t[6]))) for l in L]
end
"Polygon number (1…435; 240 = water; 0 outside) on the grid x = (i-1)d, depth = (j-1)d."
function meshIndex(d; W=17000.0, H=3500.0, x0=0.0)
    P = joinpath(MARM_MESH, "MESH-default"); rd(f) = split(read(joinpath(P, f), String))
    c = parse.(Float64, rd("nodes_coords_file")[2:end]); X, Z = c[1:2:end], c[2:2:end]
    e = reshape(parse.(Int, rd("mesh_file")[2:end]), 4, :); m = parse.(Int, rd("materials_file"))
    ztop = maximum(Z); G = zeros(Int, round(Int, W / d) + 1, round(Int, H / d) + 1)
    for q in axes(e, 2)
        x = [X[n] - x0 for n in e[:, q]]; z = [ztop - Z[n] for n in e[:, q]]
        for i in max(1, ceil(Int, minimum(x) / d - 1e-9) + 1):min(size(G, 1), floor(Int, maximum(x) / d + 1e-9) + 1), j in max(1, ceil(Int, minimum(z) / d - 1e-9) + 1):min(size(G, 2), floor(Int, maximum(z) / d + 1e-9) + 1)
            G[i, j] == 0 || continue; px, pz = (i - 1) * d, (j - 1) * d; s = [(x[mod1(a + 1, 4)] - x[a]) * (pz - z[a]) - (z[mod1(a + 1, 4)] - z[a]) * (px - x[a]) for a in 1:4]
            (all(>=(-1e-3), s) || all(<=(1e-3), s)) && (G[i, j] = m[q])
        end
    end
    return G, (extrema(X), extrema(Z), size(e, 2))
end
"Vp, Vs (m/s), ρ (kg/m³) of polygon p at depth z."
function rockAt(mat, p, z)
    p == 240 && return (1500.0, 0.0, 1010.0); r = mat[p]; r.rock == 4 && return (r.v0 + r.k * z, r.vs, r.ρ)
    v = r.v0 + r.k * z; r.rock == 1 ? (v, 0.804v - 856, 273.6v^0.261) : (v, 0.770v - 867, 280.6v^0.265)
end
function meshModel(d)
    G, info = meshIndex(d); mat = meshMaterials(); A = [G[i, j] == 0 ? (NaN, NaN, NaN) : rockAt(mat, G[i, j], (j - 1) * d) for i in axes(G, 1), j in axes(G, 2)]
    return (; poly=G, vp=first.(A), vs=getindex.(A, 2), ρ=last.(A), info, mat)
end
