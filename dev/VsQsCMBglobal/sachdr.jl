# sachdr.jl — print key SAC headers (saclst replacement on stella).  Stdlib only.
#   julia dev/VsQsCMBglobal/sachdr.jl FILE [FILE ...]
# IDEP: 5 unknown, 6 displacement (nm), 7 velocity (nm/s), 8 acceleration, 50 volts (counts)
include(joinpath(@__DIR__, "cc_event.jl"))
@printf("%-40s %6s %5s %4s %7s %8s %9s %9s %8s %7s %5s\n", "file", "net", "sta", "cmp", "delta", "npts", "b", "o", "gcarc", "evdp", "idep")
for f in ARGS
    s = readsac(f); raw = read(f, 632); iv = reinterpret(Int32, raw[281:440]); iv = iv[7] == 6 ? iv : bswap.(iv)
    @printf("%-40s %6s %5s %4s %7.3f %8d %9.2f %9.2f %8.3f %7.1f %5d\n", basename(f), s.net, s.sta, s.cmp,
            s.delta, length(s.x), s.b, hdr(s, "o"), s.gcarc, s.evdp, iv[17])
end
