# Thin uniform plates that diverged, final layer (rest terms outside the mass inverse), three components, layers on the four sides, 8 nodes, zeta dt 0.3.   plate3c.jl steps
include("corner3c.jl")
for nz in (6, 12, 24), (al, mx) in ((0.0, 0.0), (0.1, 0.06)); g, a = one_(nz, 8, 0.3, al, mx, true); @printf("%2d planes, al dt %.2f, mix %.2f, %d steps, 3 components: growth %+.1e per step; max|u| %s\n", nz, al, mx, ST, g, join((@sprintf("%.1e", x) for x in a), " ")); flush(stdout); end
