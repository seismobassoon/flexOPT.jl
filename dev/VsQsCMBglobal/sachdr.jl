# sachdr.jl — print key SAC headers (saclst replacement on stella).  Stdlib only.
#   julia dev/VsQsCMBglobal/sachdr.jl FILE [FILE ...]
# IDEP: 5 unknown, 6 displacement (nm), 7 velocity (nm/s), 8 acceleration, 50 volts (counts)
# nz = reference time (year jday hh:mm:ss.ms); kcmpnm = raw header text, cmp(file) = from the file name
include(joinpath(@__DIR__, "cc_event.jl"))
for f in ARGS
    s = readsac(f); raw = read(f, 632); iv = reinterpret(Int32, raw[281:440]); iv = iv[7] == 6 ? collect(iv) : bswap.(iv)
    _, _, cf, loc = fileinfo(f, s)
    @printf("%s\n  net=%s sta=%s cmp(file)=%s loc=%s kcmpnm='%s'  delta=%.4f npts=%d b=%.3f e=%.3f o=%.3f a=%.3f t1=%.3f\n",
            basename(f), s.net, s.sta, cf, loc, kstr(raw[441:632], 160, 8), s.delta, length(s.x), s.b,
            hdr(s, "e"), hdr(s, "o"), hdr(s, "a"), hdr(s, "t1"))
    @printf("  nz=%d %03d %02d:%02d:%02d.%03d  gcarc=%.3f az=%.2f baz=%.2f evdp=%.1f idep=%d  max|x|=%.4g\n",
            iv[1], iv[2], iv[3], iv[4], iv[5], iv[6], s.gcarc, s.az, s.baz, s.evdp, iv[17], maximum(abs, s.x))
end
