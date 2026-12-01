# application/Playground/core_extras.jl — v1 additions to PlaygroundCore (Claude-authored)
# (included inside module PlaygroundCore; mirrors web/engine.js, which was tested in Node + Chromium)
#
#  * typed linear equations  u_t = …  /  u_tt = …  →  RK4 in time;
#      CONV = 2nd-order centred differences, OPT-style = 4th-order centred (leading Taylor error cancelled)
#  * elastic P-SV, velocity–stress staggered grid (Virieux 1986);
#      CONV = 2nd order, OPT-style = 4th order (Levander 1988)
#  These are NOT flexOPT's OPT recipes (that will be a later "flexOPT engine" switch).

# ============================================================================ equation parser
struct EquationError <: Exception
    msg::String
end
Base.showerror(io::IO, e::EquationError) = print(io, e.msg)

struct ParsedEquation
    order::Int                              # 1: u_t = …   2: u_tt = …
    terms::Dict{Symbol,Function}            # basis term => coefficient as a function of c (km/s)
    text::String
end

const BASIS = (:u, :u_x, :u_z, :u_xx, :u_zz, :u_xz, :u_t)
const TOKRE = r"(\d+\.?\d*(?:[eE][-+]?\d+)?|\.\d+|[A-Za-z_][A-Za-z0-9_]*|[-+*/^()])"

"""
    parseEquation(text) -> ParsedEquation

Grammar: left side `u_t` or `u_tt`; right side a LINEAR combination of u, u_x, u_z, u_xx,
u_zz, u_xz, u_t (2nd order only), lap(u) (also ∇²u, Δu), with coefficients made of numbers,
`pi` and `c` (rock speed), + - * / ^ and parentheses. The text is never evaluated as code.
"""
function parseEquation(text::AbstractString)
    s = replace(String(text), r"[−–]" => "-", r"[·×]" => "*")
    s = replace(s, r"∇\s*²\s*u|∇\s*\^\s*2\s*u|Δ\s*u" => "lap(u)")
    s = replace(s, "²" => "^2")
    s = replace(s, "u_zx" => "u_xz")
    parts = split(s, '=')
    length(parts) == 2 || throw(EquationError("Write it as  u_t = …  or  u_tt = …  (one \"=\" sign)."))
    lhs = replace(parts[1], r"\s" => "")
    order = lhs == "u_tt" ? 2 : lhs == "u_t" ? 1 :
        throw(EquationError("The left side must be u_t (first order in time) or u_tt (second order)."))

    # tokens
    src = String(parts[2]); toks = String[]; pos = 1
    while true
        while pos <= ncodeunits(src) && isspace(src[pos])
            pos = nextind(src, pos)
        end
        pos > ncodeunits(src) && break
        m = match(TOKRE, src, pos)
        (m === nothing || m.offset != pos) &&
            throw(EquationError("I do not understand \"" * first(src[pos:end], 8) * "\"."))
        push!(toks, m.match); pos += ncodeunits(m.match)
    end
    # implicit multiplication: "4u_xx", "2(…)", ")(" , "c u"
    isval(t) = isdigit(t[1]) || t[1] == '.' || isletter(t[1]) || t[1] == '_' || t == ")"
    isstart(t) = isdigit(t[1]) || t[1] == '.' || isletter(t[1]) || t[1] == '_' || t == "("
    i = length(toks)
    while i > 1
        if isval(toks[i-1]) && isstart(toks[i]) && toks[i-1] != "lap"
            insert!(toks, i, "*")
        end
        i -= 1
    end

    # linear forms: Dict(basis or :c0 => coefficient function of c)
    p = Ref(1)
    peek() = p[] <= length(toks) ? toks[p[]] : nothing
    next() = (t = peek(); p[] += 1; t)
    K(v) = Dict{Symbol,Function}(:c0 => (c -> v))
    scal(A) = all(==(:c0), keys(A))
    function addf(A, B, sg)
        R = Dict{Symbol,Function}()
        for k in union(keys(A), keys(B))
            a = get(A, k, nothing); b = get(B, k, nothing)
            R[k] = a !== nothing && b !== nothing ? (c -> a(c) + sg * b(c)) : a !== nothing ? a : (c -> sg * b(c))
        end
        R
    end
    scalef(A, f) = Dict{Symbol,Function}(k => (c -> f(c) * a(c)) for (k, a) in A)
    local expr, term, factor, powr, atom
    expr = function ()
        A = term()
        while peek() in ("+", "-")
            o = next(); A = addf(A, term(), o == "+" ? 1 : -1)
        end
        A
    end
    term = function ()
        A = factor()
        while peek() in ("*", "/")
            o = next(); B = factor()
            if o == "*"
                A = scal(A) ? scalef(B, A[:c0]) : scal(B) ? scalef(A, B[:c0]) :
                    throw(EquationError("u times u is not linear: one side of each product must be a number or c."))
            else
                scal(B) || throw(EquationError("Dividing by u is not linear."))
                b = B[:c0]; A = scalef(A, c -> 1 / b(c))
            end
        end
        A
    end
    factor = function ()
        peek() == "-" && (next(); return scalef(factor(), c -> -1.0))
        peek() == "+" && (next(); return factor())
        powr()
    end
    powr = function ()
        A = atom()
        if peek() == "^"
            next(); B = factor()
            (scal(A) && scal(B)) || throw(EquationError("Only numbers and c can be raised to a power."))
            a = A[:c0]; b = B[:c0]
            return Dict{Symbol,Function}(:c0 => (c -> a(c)^b(c)))
        end
        A
    end
    atom = function ()
        t = next()
        t === nothing && throw(EquationError("The right side ends too early."))
        if t == "("
            A = expr(); next() == ")" || throw(EquationError("A \")\" is missing.")); return A
        end
        (isdigit(t[1]) || t[1] == '.') && return K(parse(Float64, t))
        t == "pi" && return K(Float64(π))
        t == "c" && return Dict{Symbol,Function}(:c0 => (c -> c))
        if t == "lap"
            next() == "(" || throw(EquationError("Write lap(u)."))
            A = expr()
            next() == ")" || throw(EquationError("A \")\" is missing after lap(."))
            collect(keys(A)) == [:u] || throw(EquationError("lap( ) works on u only, e.g. c^2*lap(u)."))
            a = A[:u]
            return Dict{Symbol,Function}(:u_xx => a, :u_zz => a)
        end
        sym = Symbol(t)
        if sym in BASIS
            (sym == :u_t && order == 1) && throw(EquationError("u_t cannot be on the right side of a first-order equation."))
            return Dict{Symbol,Function}(sym => (c -> 1.0))
        end
        throw(EquationError("Unknown word \"$t\". Use u, u_x, u_z, u_xx, u_zz, u_xz, u_t, lap(u), c, numbers."))
    end
    R = expr()
    p[] <= length(toks) && throw(EquationError("I do not understand the end: \"" * join(toks[p[]:end], " ") * "\"."))
    haskey(R, :c0) && throw(EquationError("Every term must contain u (sources come from your clicks)."))
    isempty(R) && throw(EquationError("The right side has no u in it."))
    return ParsedEquation(order, R, String(strip(String(text))))
end

# ============================================================================ custom equations (RK4)
# max |symbol|·h^order of the 4th-order stencils (for the time step)
const SYM4 = Dict(:u => 1.0, :u_x => 1.3722, :u_z => 1.3722, :u_xx => 16 / 3, :u_zz => 16 / 3, :u_xz => 1.883)

function customSetup!(coef, eqn::ParsedEquation, prop, inside, h, ppw, vmaxS)
    NX, NZ = size(prop)
    for (b, f) in eqn.terms
        C = zeros(NX, NZ)
        for j in 1:NZ, i in 1:NX
            inside[i, j] || continue
            v = f(prop[i, j])
            isfinite(v) || throw(EquationError("A coefficient is not a number somewhere (division by zero?)."))
            C[i, j] = v
        end
        coef[b] = C
    end
    rE = 0.0; rO = 0.0; bmax = 0.0; smin = Inf
    for j in 1:NZ, i in 1:NX
        inside[i, j] || continue
        e = 0.0; o = 0.0
        for (b, C) in coef
            a = abs(C[i, j])
            if b == :u_t
                bmax = max(bmax, a)
            elseif b == :u
                e += a
            elseif b in (:u_x, :u_z)
                o += a * SYM4[b] / h
            else
                e += a * SYM4[b] / h^2
            end
        end
        rE = max(rE, e); rO = max(rO, o)
        s2 = max(haskey(coef, :u_xx) ? coef[:u_xx][i, j] : 0.0, haskey(coef, :u_zz) ? coef[:u_zz][i, j] : 0.0)
        s2 > 0 && (smin = min(smin, sqrt(s2)))
    end
    # painting may raise c up to vmaxS: include the coefficients at that speed
    let e = 0.0, o = 0.0
        for (b, f) in eqn.terms
            a = abs(f(vmaxS)); isfinite(a) || continue
            b == :u_t ? (bmax = max(bmax, a)) : b == :u ? (e += a) : b in (:u_x, :u_z) ? (o += a * SYM4[b] / h) : (e += a * SYM4[b] / h^2)
        end
        rE = max(rE, e); rO = max(rO, o)
    end
    Λ = eqn.order == 2 ? sqrt(rE) + rO + bmax : rE + rO
    dt = Λ > 0 ? 1.8 / Λ : 0.01
    f0 = eqn.order == 2 ? (isfinite(smin) ? smin / (2.5 * ppw * h) : 1 / (40dt)) : 0.0
    return dt, f0
end

# u_z-derivative used inside the cross term
@inline d1z(u, i, j, o4) = o4 ? (8 * (u[i, j+1] - u[i, j-1]) - (u[i, j+2] - u[i, j-2])) / 12 : 0.5 * (u[i, j+1] - u[i, j-1])

"out = L u (spatial operator, without the u_t term)."
function applyL!(out, sim::Sim, u, o4::Bool)
    NX, NZ, h, inside, C = sim.NX, sim.NZ, sim.h, sim.inside, sim.coef
    ih = 1 / h; ih2 = ih^2
    cu = get(C, :u, nothing); cx = get(C, :u_x, nothing); cz = get(C, :u_z, nothing)
    cxx = get(C, :u_xx, nothing); czz = get(C, :u_zz, nothing); cxz = get(C, :u_xz, nothing)
    @threads :static for j in 3:NZ-2
        @inbounds for i in 3:NX-2
            if !inside[i, j]
                out[i, j] = 0.0; continue
            end
            r = 0.0
            cu === nothing || (r += cu[i, j] * u[i, j])
            if o4
                cx === nothing  || (r += cx[i, j] * (8 * (u[i+1, j] - u[i-1, j]) - (u[i+2, j] - u[i-2, j])) / 12 * ih)
                cz === nothing  || (r += cz[i, j] * (8 * (u[i, j+1] - u[i, j-1]) - (u[i, j+2] - u[i, j-2])) / 12 * ih)
                cxx === nothing || (r += cxx[i, j] * (16 * (u[i+1, j] + u[i-1, j]) - (u[i+2, j] + u[i-2, j]) - 30 * u[i, j]) / 12 * ih2)
                czz === nothing || (r += czz[i, j] * (16 * (u[i, j+1] + u[i, j-1]) - (u[i, j+2] + u[i, j-2]) - 30 * u[i, j]) / 12 * ih2)
                cxz === nothing || (r += cxz[i, j] * (8 * (d1z(u, i+1, j, true) - d1z(u, i-1, j, true)) -
                                                      (d1z(u, i+2, j, true) - d1z(u, i-2, j, true))) / 12 * ih2)
            else
                cx === nothing  || (r += cx[i, j] * 0.5 * (u[i+1, j] - u[i-1, j]) * ih)
                cz === nothing  || (r += cz[i, j] * 0.5 * (u[i, j+1] - u[i, j-1]) * ih)
                cxx === nothing || (r += cxx[i, j] * (u[i+1, j] + u[i-1, j] - 2u[i, j]) * ih2)
                czz === nothing || (r += czz[i, j] * (u[i, j+1] + u[i, j-1] - 2u[i, j]) * ih2)
                cxz === nothing || (r += cxz[i, j] * 0.5 * (d1z(u, i+1, j, false) - d1z(u, i-1, j, false)) * ih2)
            end
            out[i, j] = r
        end
    end
    return out
end

function stepCustom!(sim::Sim, f::Field, o4::Bool)
    dt = sim.dt; A = f.aux; u = f.u
    if sim.eqn.order == 1
        au, bu, Lu = A[:au], A[:bu], A[:Lu]
        applyL!(Lu, sim, u, o4);  @. au = Lu;      @. bu = u + 0.5dt * Lu
        applyL!(Lu, sim, bu, o4); @. au += 2Lu;    @. bu = u + 0.5dt * Lu
        applyL!(Lu, sim, bu, o4); @. au += 2Lu;    @. bu = u + dt * Lu
        applyL!(Lu, sim, bu, o4); @. u = (u + dt / 6 * (au + Lu)) * sim.damp
        return f
    end
    v, ku, kv, au, av, bu, bv, Lu = A[:v], A[:ku], A[:kv], A[:au], A[:av], A[:bu], A[:bv], A[:Lu]
    ct = get(sim.coef, :u_t, nothing)
    is, js = sim.src; ih2 = 1 / sim.h^2
    function rhs!(U, V, tt, w, first)
        applyL!(Lu, sim, U, o4)
        if ct === nothing
            @. ku = V; @. kv = Lu
        else
            @. ku = V; @. kv = Lu + ct * V
        end
        if sim.inside[is, js]
            kv[is, js] += ricker(tt, sim.f0, sim.t0) * ih2
        end
        if first
            @. au = w * ku; @. av = w * kv
        else
            @. au += w * ku; @. av += w * kv
        end
    end
    t = sim.t
    rhs!(u, v, t, 1.0, true)
    @. bu = u + 0.5dt * ku; @. bv = v + 0.5dt * kv
    rhs!(bu, bv, t + dt / 2, 2.0, false)
    @. bu = u + 0.5dt * ku; @. bv = v + 0.5dt * kv
    rhs!(bu, bv, t + dt / 2, 2.0, false)
    @. bu = u + dt * ku; @. bv = v + dt * kv
    rhs!(bu, bv, t + dt, 1.0, false)
    @. u = (u + dt / 6 * au) * sim.damp
    @. v = (v + dt / 6 * av) * sim.damp
    return f
end

"First-order equations: a Gaussian bump whose width follows `points per wavelength`."
dropBump!(sim::Sim, i::Int, j::Int) = addHeat!(sim, i, j; σcells = max(1.5, sim.bumpSigma))

# ============================================================================ elastic P-SV
vsRule(vp) = vp <= 1.6 ? 0.0 : vp / sqrt(3)              # water (Vp ≤ 1.6 km/s) is a fluid
rhoRule(vp) = vp <= 1.6 ? 1.0 : 1.74 * vp^0.25          # Gardner-like density (g/cm³)

function elasticSetup!(mat, prop, inside, h, ppw, vmaxS, vs, nx, nz)
    NX, NZ = size(prop)
    lam = zeros(NX, NZ); mu = zeros(NX, NZ); b = zeros(NX, NZ)
    vsmin = Inf; vpmin = Inf; vpmax = vmaxS
    for j in 1:NZ, i in 1:NX
        inside[i, j] || continue
        vp = prop[i, j]
        if vs === nothing
            s = vsRule(vp); ρ = rhoRule(vp)
        else
            s = vs[clamp(i - PAD, 1, nx), clamp(j - PAD, 1, nz)]
            (isfinite(s) && s > 0) || (s = 0.0)
            ρ = s > 0 ? 1.74 * vp^0.25 : 1.0
        end
        mu[i, j] = ρ * s^2; lam[i, j] = ρ * vp^2 - 2mu[i, j]; b[i, j] = 1 / ρ
        s > 0 && (vsmin = min(vsmin, s)); vpmin = min(vpmin, vp); vpmax = max(vpmax, vp)
    end
    mat[:lam] = lam; mat[:mu] = mu; mat[:b] = b
    dt = 0.45 * h / vpmax                              # 4th-order staggered limit ≈ 0.606
    f0 = (isfinite(vsmin) ? vsmin : vpmin) / (2.5 * ppw * h)
    return dt, f0
end

# vx(i,j)  vz(i+½,j+½)  σxx,σzz(i+½,j)  σxz(i,j+½); material at the node (toy simplification)
function stepElastic!(sim::Sim, f::Field, o4::Bool)
    NX, NZ, h, dt = sim.NX, sim.NZ, sim.h, sim.dt
    lam, mu, b, damp = sim.mat[:lam], sim.mat[:mu], sim.mat[:b], sim.damp
    vx, vz, sxx, szz, sxz = f.aux[:vx], f.aux[:vz], f.aux[:sxx], f.aux[:szz], f.aux[:sxz]
    c1 = (o4 ? 9 / 8 : 1.0) / h; c2 = (o4 ? -1 / 24 : 0.0) / h
    @threads :static for j in 3:NZ-2
        @inbounds for i in 3:NX-2
            bk = b[i, j]
            if bk == 0
                vx[i, j] = 0.0; vz[i, j] = 0.0; continue
            end
            dxs = c1 * (sxx[i, j] - sxx[i-1, j]) + c2 * (sxx[i+1, j] - sxx[i-2, j])
            dzs = c1 * (sxz[i, j] - sxz[i, j-1]) + c2 * (sxz[i, j+1] - sxz[i, j-2])
            vx[i, j] = (vx[i, j] + dt * bk * (dxs + dzs)) * damp[i, j]
            dxz = c1 * (sxz[i+1, j] - sxz[i, j]) + c2 * (sxz[i+2, j] - sxz[i-1, j])
            dzz = c1 * (szz[i, j+1] - szz[i, j]) + c2 * (szz[i, j+2] - szz[i, j-1])
            vz[i, j] = (vz[i, j] + dt * bk * (dxz + dzz)) * damp[i, j]
        end
    end
    is, js = sim.src
    w = ricker(sim.t + dt, sim.f0, sim.t0) / h^2
    (sim.srcType == :force && b[is, js] > 0) && (vz[is, js] += dt * b[is, js] * w)
    @threads :static for j in 3:NZ-2
        @inbounds for i in 3:NX-2
            if b[i, j] == 0
                sxx[i, j] = 0.0; szz[i, j] = 0.0; sxz[i, j] = 0.0; continue
            end
            l = lam[i, j]; m = mu[i, j]
            dvx = c1 * (vx[i+1, j] - vx[i, j]) + c2 * (vx[i+2, j] - vx[i-1, j])
            dvz = c1 * (vz[i, j] - vz[i, j-1]) + c2 * (vz[i, j+1] - vz[i, j-2])
            sxx[i, j] = (sxx[i, j] + dt * ((l + 2m) * dvx + l * dvz)) * damp[i, j]
            szz[i, j] = (szz[i, j] + dt * (l * dvx + (l + 2m) * dvz)) * damp[i, j]
            dzvx = c1 * (vx[i, j+1] - vx[i, j]) + c2 * (vx[i, j+2] - vx[i, j-1])
            dxvz = c1 * (vz[i, j] - vz[i-1, j]) + c2 * (vz[i+1, j] - vz[i-2, j])
            sxz[i, j] = (sxz[i, j] + dt * m * (dzvx + dxvz)) * damp[i, j]
        end
    end
    if sim.srcType == :explosion && b[is, js] > 0
        sxx[is, js] += dt * w; szz[is, js] += dt * w
    end
    return f
end
