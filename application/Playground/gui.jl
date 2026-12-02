# application/Playground/gui.jl — the window (GLMakie) (Claude-authored)
#
#   left  : OPT panel        right : CONV panel        bottom : seismograms (OPT black, CONV red)
#   column on the right: menus, sliders, buttons, colour bar, QR code to the README
#
# Mouse: click = source (waves) / drop heat (diffusion); Shift+click = receiver;
#        "Paint" switched on = drag to paint the model. Space bar = play/pause.
#        Drop an image file on the window = use it as a model.

module PlaygroundGUI

using GLMakie, FileIO, WAV, Printf, Dates
using ..PlaygroundCore, ..PlaygroundModels
const PC = PlaygroundCore

const EQUATIONS = ["Waves (sound, earthquakes)" => :wave, "Rock waves: P and S (elastic)" => :elastic,
                   "Heat (diffusion)" => :diffusion, "Write your own equation (box below)" => :custom]
const EXAMPLES = ["Waves" => "u_tt = c^2*lap(u)", "Damped waves" => "u_tt = c^2*lap(u) - 1.5*u_t",
    "Stretched waves" => "u_tt = 2*c^2*u_xx + 0.5*c^2*u_zz", "Tilted waves" => "u_tt = c^2*lap(u) + 0.8*c^2*u_xz",
    "Waves with mass" => "u_tt = c^2*lap(u) - 30*u", "Wind (advection)" => "u_t = -2*u_x",
    "Wind and heat" => "u_t = -2*u_x - u_z + 0.02*lap(u)", "Heat" => "u_t = 0.05*c*lap(u)",
    "Boom! (backwards heat)" => "u_t = -0.05*lap(u)"]
const SOURCES = ["Elastic source: push down" => :force, "Elastic source: explosion" => :explosion]
const SCHEMENAMES = ["OPT3", "CONV3", "OPT5", "CONV5"]
const SCHEMEDESC = Dict(:OPT3 => "OPT3  (3-point, optimally accurate)", :CONV3 => "CONV3  (3-point, conventional, 2nd order)",
                        :OPT5 => "OPT5  (5-point, optimally accurate)", :CONV5 => "CONV5  (5-point, conventional, 4th order)")
const EDGES = ["Open: waves leave the box" => :open,
               "Walls: waves bounce back" => :walls,
               "Free surface on top, open elsewhere" => :freetop]

edgeFlags(e) = e == :open ? (true, true, true, true) :
               e == :walls ? (false, false, false, false) : (true, true, false, true)

mutable struct State
    appDir::String
    library::Vector{Pair{String,Function}}
    cache::Dict{String,PGModel}
    model::PGModel
    sim::Sim
    equation::Symbol
    N::Int
    ppw::Float64
    speed::Int
    edges::Symbol
    playing::Bool
    gain::Float64
    peak::Float64
    srcKm::Tuple{Float64,Float64}
    recKm::Vector{Tuple{Float64,Float64}}
    eqn::ParsedEquation
    srcType::Symbol
    schemes::Dict{Symbol,Symbol}          # wave: left (:OPT) and right (:CONV) panel schemes
end

bumpMode(st) = st.equation == :diffusion || (st.equation == :custom && st.eqn.order == 1)
function seed!(st)
    i, j = st.sim.src .- PC.PAD
    st.equation == :diffusion ? addHeat!(st.sim, i, j) : bumpMode(st) ? dropBump!(st.sim, i, j) : nothing
end

# colours: wave field transparent around zero (the model shows through), blue < 0 < red
const WAVECMAP = let n = 255
    [begin
        t = 2 * (k - 1) / (n - 1) - 1
        a = clamp(abs(t) * 1.8, 0, 1)^0.8
        t < 0 ? RGBAf(0.10, 0.30, 0.90, a) : RGBAf(0.85, 0.10, 0.10, a)
    end for k in 1:n]
end
const MODELCMAP = cgrad([RGBf(0.97, 0.97, 0.95), RGBf(0.33, 0.33, 0.37)])   # light = slow, dark = fast
const OUTSIDE = RGBf(0.86, 0.91, 1.0)

km2idx(sim, (x, z)) = (clamp(floor(Int, x / sim.h) + 1, 1, sim.nx), clamp(floor(Int, z / sim.h) + 1, 1, sim.nz))
idx2km(sim, (i, j)) = ((i - 0.5) * sim.h, (j - 0.5) * sim.h)

function newSim(st::State)
    m = st.model
    useVp = st.equation == :elastic && m.vp !== nothing
    v, h = useVp ? resampleArray(m, m.vp, st.N) : resampleModel(m, st.N)
    vs = (st.equation == :elastic && m.vs !== nothing) ? resampleArray(m, m.vs, st.N)[1] : nothing
    vmaxS = useVp ? maximum(filter(isfinite, v)) : m.vrange[2]
    sim = buildSim(v, h, st.equation; ppw = st.ppw, open = edgeFlags(st.edges), vmaxStable = vmaxS,
                   eqn = st.eqn, srcType = st.srcType, vs = vs, schemes = st.schemes)
    sim.src = km2idx(sim, st.srcKm) .+ PC.PAD
    for r in st.recKm
        addReceiver!(sim, km2idx(sim, r)...)
    end
    return sim
end

function launch(appDir::String; figsize = (1500, 980))
    GLMakie.activate!(title = "flexOPT.jl playground", focus_on_show = true)
    outDir = mkpath(joinpath(appDir, "outputs"))
    library = modelLibrary(appDir)
    m0 = library[1].second()
    st = State(appDir, library, Dict(library[1].first => m0), m0,
               buildSim(fill(1.0, 20, 20), 1.0, :wave), :wave, 200, 4.0, 8, m0.edges, true, 1e-12, 0.0,
               m0.src, copy(m0.recs), parseEquation("u_tt = c^2*lap(u)"), :force, Dict(:OPT => :OPT3, :CONV => :CONV3))
    st.sim = newSim(st)

    fig = Figure(size = figsize, fontsize = 15)
    gl = fig[1, 1] = GridLayout()
    cp = fig[1, 2] = GridLayout(tellheight = false, valign = :top)
    colsize!(fig.layout, 2, Fixed(340))

    # ---------------------------------------------------------------- observables
    interior32(A) = Float32.(PC.interiorView(st.sim, A))
    modelMat() = (M = interior32(st.sim.prop); M[M .<= 0] .= NaN32; M)
    xr = Observable(0.0 .. st.model.width)
    zr = Observable(0.0 .. st.model.depth)
    modelObs = Observable(modelMat())
    vrangeObs = Observable(Float32.(st.model.vrange))
    waveObs = Dict(s => Observable(interior32(st.sim.fields[s].u)) for s in PC.SCHEMES)
    crange = Observable((-1f-9, 1f-9))
    srcObs = Observable([Point2f(st.srcKm...)])
    recObs = Observable([Point2f(r...) for r in st.recKm])
    recLab = Observable([(string(k), Point2f(r...)) for (k, r) in enumerate(st.recKm)])
    traceObs = Dict(s => Observable(Point2f[]) for s in PC.SCHEMES)
    timeText = Observable("t = 0 s")
    infoText = Observable("")
    eqMsg = Observable("u = the wave or heat, c = rock speed. Words: u, u_x, u_z, u_xx, u_zz, u_xz, u_t, lap(u), c, numbers.")
    paintMode = Observable(false)
    painting = Ref(false)

    # ---------------------------------------------------------------- panels
    titles = Dict(:OPT => "OPT  (optimally accurate operators)", :CONV => "CONV  (conventional finite differences)")
    axes = Dict{Symbol,Axis}()
    for (k, s) in enumerate(PC.SCHEMES)
        ax = Axis(gl[1, k]; title = titles[s], aspect = DataAspect(), yreversed = true,
                  xlabel = "x (km)", ylabel = k == 1 ? "depth (km)" : "")
        heatmap!(ax, xr, zr, modelObs; colormap = MODELCMAP, colorrange = vrangeObs,
                 nan_color = OUTSIDE, interpolate = false)
        heatmap!(ax, xr, zr, waveObs[s]; colormap = WAVECMAP, colorrange = crange, interpolate = false)
        scatter!(ax, recObs; marker = :dtriangle, markersize = 16, color = :limegreen,
                 strokecolor = :black, strokewidth = 1)
        text!(ax, recLab; fontsize = 13, offset = (7, 2), align = (:left, :bottom))
        scatter!(ax, srcObs; marker = :star5, markersize = 24, color = :gold,
                 strokecolor = :black, strokewidth = 1.5)
        for name in (:rectanglezoom, :scrollzoom, :dragpan, :limitreset)
            try deregister_interaction!(ax, name) catch end
        end
        axes[s] = ax
    end
    linkaxes!(axes[:OPT], axes[:CONV])
    Label(gl[0, 1:2], timeText; fontsize = 18, tellwidth = false)

    axS = Axis(gl[2, 1:2]; xlabel = "time (s)", ylabel = "receiver", yreversed = true,
               title = "Seismograms at the receivers:  black = OPT,  red = CONV  (same scale, raw amplitudes)")
    lines!(axS, traceObs[:CONV]; color = :red, linewidth = 1.3)
    lines!(axS, traceObs[:OPT]; color = :black, linewidth = 1.3)
    rowsize!(gl, 2, Relative(0.3))

    # ---------------------------------------------------------------- controls
    r = 0
    Label(cp[r += 1, 1], "flexOPT.jl playground"; fontsize = 26, font = :bold, halign = :left)
    Label(cp[r += 1, 1], "1. What happens?"; halign = :left, font = :bold)
    mEq = Menu(cp[r += 1, 1]; options = first.(EQUATIONS), default = EQUATIONS[1].first, width = 320)
    tbEq = Textbox(cp[r += 1, 1]; stored_string = "u_tt = c^2*lap(u)", width = 320, fontsize = 14)
    mEx = Menu(cp[r += 1, 1]; options = [k * ":  " * v for (k, v) in EXAMPLES], prompt = "Example equations…", default = nothing, width = 320)
    Label(cp[r += 1, 1], eqMsg; halign = :left, justification = :left, word_wrap = true, width = 320, fontsize = 12, color = :gray30)
    mSrc = Menu(cp[r += 1, 1]; options = first.(SOURCES), default = SOURCES[1].first, width = 320)
    bs = GridLayout(cp[r += 1, 1])
    Label(bs[1, 1], "Left"; halign = :left); Label(bs[1, 3], "Right"; halign = :left)
    mSchL = Menu(bs[1, 2]; options = SCHEMENAMES, default = "OPT3", width = 110)
    mSchR = Menu(bs[1, 4]; options = SCHEMENAMES, default = "CONV3", width = 110)
    Label(cp[r += 1, 1], "2. Where?"; halign = :left, font = :bold)
    mModel = Menu(cp[r += 1, 1]; options = first.(library), default = library[1].first, width = 320)
    Label(cp[r += 1, 1], "3. Edges of the box"; halign = :left, font = :bold)
    mEdge = Menu(cp[r += 1, 1]; options = first.(EDGES), default = first(EDGES[findfirst(e -> e.second == st.edges, EDGES)]),
                 width = 320)
    sg = SliderGrid(cp[r += 1, 1],
        (label = "Grid points", range = 60:10:500, startvalue = st.N, format = x -> string(x)),
        (label = "Points / wavelength", range = 2.0:0.5:12.0, startvalue = st.ppw, format = x -> string(x)),
        (label = "Speed", range = 1:1:60, startvalue = st.speed, format = x -> string(x)),
        (label = "Brush: slow-fast", range = 0.0:0.05:1.0, startvalue = 1.0, format = x -> string(x));
        width = 320)
    sN, sPPW, sSpeed, sBrush = sg.sliders
    b1 = GridLayout(cp[r += 1, 1])
    bPlay = Button(b1[1, 1]; label = "Pause", width = 150)
    bRestart = Button(b1[1, 2]; label = "Restart", width = 150)
    bClear = Button(b1[2, 1]; label = "Clear receivers", width = 150)
    bListen = Button(b1[2, 2]; label = "Listen (receiver)", width = 150)
    octObs = Observable(0)
    bo = GridLayout(b1[4, 1:2])
    bOctDown = Button(bo[1, 1]; label = "Lower (octave)", width = 120)
    Label(bo[1, 2], lift(o -> (o > 0 ? "+" : "") * string(o), octObs); fontsize = 18, width = 50)
    bOctUp = Button(bo[1, 3]; label = "Higher (octave)", width = 120)
    bp = GridLayout(b1[3, 1])
    tPaint = Toggle(bp[1, 1]; active = false)
    Label(bp[1, 2], "Paint"; halign = :left)
    bSave = Button(b1[3, 2]; label = "Save picture", width = 150)
    Label(cp[r += 1, 1], infoText; halign = :left, justification = :left, word_wrap = true, width = 320,
          fontsize = 13)
    Label(cp[r += 1, 1],
          "Click = source (star) or bump.  Shift + click = receiver.\nPaint on + drag = change the rock.  Drop an image = new model.";
          halign = :left, justification = :left, fontsize = 13, color = :gray30)
    Colorbar(cp[r += 1, 1]; colormap = MODELCMAP, limits = vrangeObs, vertical = false, width = 300,
             label = "rock speed (km/s): light = slow, dark = fast", flipaxis = false)
    qrPath = joinpath(appDir, "qr", "playground_qr.png")
    if isfile(qrPath)
        qr = GridLayout(cp[r += 1, 1])
        axQ = Axis(qr[1, 1]; aspect = DataAspect(), width = 90, height = 90)
        image!(axQ, rotr90(load(qrPath)))
        hidedecorations!(axQ); hidespines!(axQ)
        Label(qr[1, 2], "Play on a phone\n(scan me)"; fontsize = 13, halign = :left)
    end

    # ---------------------------------------------------------------- refresh helpers
    function refreshInfo()
        s = st.sim
        g = @sprintf("Grid %d x %d, h = %.3g km, dt = %.3g s.", s.nx, s.nz, s.h, s.dt)
        infoText[] = st.equation == :wave ?
            @sprintf("Source frequency f0 = %.3g Hz.  Shortest wavelength = %.1f grid points.\n", s.f0, st.ppw) * g *
                "\nFewer points per wavelength = cheaper but CONV gets wrong (dispersion)." :
            st.equation == :elastic ?
            @sprintf("P and S waves (S = P/1.73, none in water or liquid core). f0 = %.3g Hz, shortest S wave = %.1f points.\n", s.f0, st.ppw) * g * " Colours: up-down speed." :
            st.equation == :custom ?
            (st.eqn.order == 2 ? "Your equation (2nd order in time): waves start at the star.\n" :
                                 "Your equation (1st order in time): click to drop a bump.\n") * g :
            @sprintf("Heat diffusion: click to drop heat. Grid %d x %d.\n(points per wavelength is not used here)", s.nx, s.nz)
        styl = st.equation in (:custom, :elastic)
        wave = st.equation == :wave
        axes[:OPT].title = wave ? SCHEMEDESC[st.schemes[:OPT]] : styl ? "OPT-style  (4th order, leading error cancelled)" : titles[:OPT]
        axes[:CONV].title = wave ? SCHEMEDESC[st.schemes[:CONV]] : styl ? "CONV  (conventional, 2nd order)" : titles[:CONV]
    end
    function refreshMarkers()
        srcObs[] = [Point2f(st.srcKm...)]
        recLab[] = [(string(k), Point2f(r...)) for (k, r) in enumerate(st.recKm)]
        recObs[] = [Point2f(r...) for r in st.recKm]
    end
    function rebuild!()
        try
            st.sim = newSim(st)
        catch err
            err isa EquationError || rethrow()
            eqMsg[] = err.msg
            st.eqn = parseEquation("u_tt = c^2*lap(u)")
            st.sim = newSim(st)
        end
        seed!(st)
        st.gain = 1e-12; st.peak = 0.0
        modelObs[] = modelMat()
        vrangeObs[] = Float32.(st.model.vrange)
        for s in PC.SCHEMES
            waveObs[s][] = interior32(st.sim.fields[s].u)
            traceObs[s][] = Point2f[]
        end
        xr[] = 0.0 .. st.model.width
        zr[] = 0.0 .. st.model.depth
        limits!(axes[:OPT], 0, st.model.width, 0, st.model.depth)
        refreshMarkers(); refreshInfo()
    end
    function updateTraces!()
        sim = st.sim
        n = length(sim.recs)
        if n == 0
            for s in PC.SCHEMES
                traceObs[s][] = Point2f[]
            end
            return
        end
        m = 1e-30
        for s in PC.SCHEMES, tr in sim.fields[s].traces
            isempty(tr) || (m = max(m, maximum(abs, tr)))
        end
        g = 0.45 / m
        L = length(sim.fields[:OPT].traces[1])
        stride = max(1, cld(L, 2500))
        for s in PC.SCHEMES
            pts = Point2f[]
            for (k, tr) in enumerate(sim.fields[s].traces)
                for i in 1:stride:length(tr)
                    push!(pts, Point2f((i - 1) * sim.dt, k - g * tr[i]))   # up = positive (yreversed)
                end
                push!(pts, Point2f(NaN, NaN))
            end
            traceObs[s][] = pts
        end
        axS.yticks = (collect(1:n), string.(1:n))
        limits!(axS, 0, max(L * sim.dt, sim.dt), 0.3, n + 0.7)
    end
    function updateFrame!()
        sim = st.sim
        m = 1e-30
        for s in PC.SCHEMES
            W = waveObs[s]
            A = PC.interiorView(sim, sim.fields[s].u)
            size(W[]) == size(A) || (W[] = Float32.(A))
            W[] .= A
            m = max(m, maximum(abs, W[]))
            notify(W)
        end
        if !isfinite(m) || m > 1e30
            st.playing = false; bPlay.label[] = "Play"
            PC.restart!(sim); seed!(st); st.gain = 1e-12; st.peak = 0.0
            eqMsg[] = infoText[] = "Boom! The numbers exploded: this equation is unstable (for example heat flowing backwards). Change it and press Play."
            m = 1e-30
        end
        st.gain = max(0.97 * st.gain, m); st.peak = max(st.peak, m)
        G = Float32(0.6 * max(st.gain, 0.04 * st.peak))   # floor: do not blow up leftover noise
        crange[] = (-G, G)
        timeText[] = @sprintf("t = %.3g s", sim.t)
        updateTraces!()
    end

    # ---------------------------------------------------------------- callbacks
    function selectModel(label)
        try
            m = get!(() -> Dict(st.library)[label](), st.cache, label)
            st.model = m; st.srcKm = m.src; st.recKm = copy(m.recs); st.edges = m.edges
            k = findfirst(e -> e.second == m.edges, EDGES)
            mEdge.i_selected[] == k || (mEdge.i_selected[] = k)
            rebuild!()
        catch err
            infoText[] = "Could not load this model: " * sprint(showerror, err)
            @error "model" exception = (err, catch_backtrace())
        end
    end
    on(mModel.selection) do label
        label === nothing || selectModel(label)
    end
    on(mEq.selection) do label
        label === nothing && return
        st.equation = Dict(EQUATIONS)[label]; rebuild!()
    end
    on(mEdge.selection) do label
        label === nothing && return
        e = Dict(EDGES)[label]
        e == st.edges && return
        st.edges = e; rebuild!()
    end
    function applyEq(text)
        text === nothing && return
        try
            st.eqn = parseEquation(text)
            eqMsg[] = st.eqn.order == 2 ? "OK: second order in time, waves start at the star." : "OK: first order in time, click to drop a bump."
            st.equation == :custom || (mEq.i_selected[] = findfirst(e -> e.second == :custom, EQUATIONS))
            st.equation = :custom
            st.playing || togglePlay()
            rebuild!()
        catch err
            err isa EquationError || rethrow()
            eqMsg[] = err.msg
        end
    end
    on(applyEq, tbEq.stored_string)
    on(mEx.selection) do label
        label === nothing && return
        txt = EXAMPLES[findfirst(e -> startswith(label, e.first * ":"), EXAMPLES)].second
        tbEq.displayed_string[] = txt
        tbEq.stored_string[] = txt
    end
    for (menu, panel) in ((mSchL, :OPT), (mSchR, :CONV))
        on(menu.selection) do label
            label === nothing && return
            st.schemes[panel] = Symbol(label)
            st.equation == :wave && rebuild!()
        end
    end
    on(mSrc.selection) do label
        label === nothing && return
        st.srcType = Dict(SOURCES)[label]
        st.equation == :elastic && rebuild!()
    end
    on(v -> (st.N = v; rebuild!()), sN.value)
    on(v -> (st.ppw = v; rebuild!()), sPPW.value)
    on(v -> (st.speed = v), sSpeed.value)
    on(a -> (paintMode[] = a), tPaint.active)

    togglePlay() = (st.playing = !st.playing; bPlay.label[] = st.playing ? "Pause" : "Play")
    on(_ -> togglePlay(), bPlay.clicks)
    on(bRestart.clicks) do _
        PC.restart!(st.sim)
        seed!(st)
        st.gain = 1e-12; st.peak = 0.0
        updateFrame!()
    end
    on(_ -> (octObs[] = max(-4, octObs[] - 1)), bOctDown.clicks)
    on(_ -> (octObs[] = min(4, octObs[] + 1)), bOctUp.clicks)
    on(bClear.clicks) do _
        empty!(st.recKm); clearReceivers!(st.sim); refreshMarkers(); updateTraces!()
    end
    on(bSave.clicks) do _
        f = joinpath(outDir, "playground_" * Dates.format(now(), "yyyymmdd_HHMMSS") * ".png")
        try
            save(f, fig); infoText[] = "Picture saved: " * f
        catch err
            infoText[] = "Could not save the picture: " * sprint(showerror, err)
        end
    end
    on(bListen.clicks) do _
        msg = listen(st, outDir, octObs[])
        msg === nothing || (infoText[] = msg)
    end
    on(events(fig.scene).keyboardbutton) do ev
        ev.key == Keyboard.space && ev.action == Keyboard.press && togglePlay()
    end
    on(events(fig.scene).dropped_files) do files
        isempty(files) && return
        f = first(files)
        try
            m = pictureModel(f)
            label = m.name
            st.cache[label] = m
            if !(label in first.(st.library))
                push!(st.library, label => (() -> m))
                mModel.options[] = first.(st.library)
            end
            mModel.i_selected[] = findfirst(==(label), first.(st.library))
            selectModel(label)
        catch err
            infoText[] = "This file is not an image I can read: " * basename(f)
        end
    end

    # mouse on the two panels
    function paintAt(p)
        sim = st.sim
        i, j = km2idx(sim, (p[1], p[2]))
        lo, hi = st.model.vrange
        PC.paint!(sim, i, j, lo + sBrush.value[] * (hi - lo); radius = max(2, sim.nx ÷ 60))
        modelObs[] = modelMat()
    end
    function keepPaint()   # store the painted model so that it survives a change of grid
        M = Float64.(modelMat())
        st.model = PGModel(st.model.name, M, st.model.width, st.model.depth, st.model.vrange,
                           st.model.src, st.model.recs, st.model.edges, nothing, nothing)
        st.cache[st.model.name] = st.model
    end
    for ax in values(axes)
        on(events(ax.scene).mousebutton; priority = 10) do ev
            if ev.button == Mouse.left && ev.action == Mouse.release && painting[]
                painting[] = false; keepPaint()
                return Consume(true)
            end
            (ev.button == Mouse.left && ev.action == Mouse.press && is_mouseinside(ax.scene)) || return Consume(false)
            p = mouseposition(ax.scene)
            (0 <= p[1] <= st.model.width && 0 <= p[2] <= st.model.depth) || return Consume(false)
            shift = ispressed(ax.scene, Keyboard.left_shift) || ispressed(ax.scene, Keyboard.right_shift)
            if shift
                push!(st.recKm, (p[1], p[2]))
                addReceiver!(st.sim, km2idx(st.sim, (p[1], p[2]))...)
                refreshMarkers(); updateTraces!()
            elseif paintMode[]
                painting[] = true; paintAt(p)
            elseif st.equation == :diffusion
                addHeat!(st.sim, km2idx(st.sim, (p[1], p[2]))...)
            elseif bumpMode(st)
                dropBump!(st.sim, km2idx(st.sim, (p[1], p[2]))...)
            else
                st.srcKm = (p[1], p[2])
                setSource!(st.sim, km2idx(st.sim, st.srcKm)...)
                st.gain = 1e-12; st.peak = 0.0
                refreshMarkers()
            end
            return Consume(true)
        end
        on(events(ax.scene).mouseposition; priority = 10) do _
            painting[] && is_mouseinside(ax.scene) && paintAt(mouseposition(ax.scene))
            return Consume(false)
        end
    end

    refreshInfo()
    screen = display(fig)

    # ---------------------------------------------------------------- animation loop
    @async begin
        try
            while isopen(screen)
                if st.playing
                    PC.step!(st.sim, st.speed)
                    updateFrame!()
                end
                sleep(1 / 60)
            end
        catch err
            @error "Playground animation stopped" exception = (err, catch_backtrace())
        end
    end
    return fig, screen, st
end

"""
Play the last receiver: OPT, a short silence, then CONV (same loudness scale), shifted by `oct` octaves.
Wave-like traces are played as sound waves (playback speed sets the pitch, ×2 per octave); slow ones
(heat, bumps) as a melody whose pitch follows the value (two octaves of range, base 220 Hz × 2^oct).
"""
function listen(st::State, outDir, oct::Int = 0)
    sim = st.sim
    isempty(sim.recs) && return "Add a receiver first (Shift + click)."
    k = length(sim.recs)
    a = sim.fields[:OPT].traces[k]; b = sim.fields[:CONV].traces[k]
    length(a) < 10 && return "Let the waves run a little first."
    m = max(maximum(abs, a), maximum(abs, b), 1e-30)
    Fs = 44100; o2 = 2.0^oct
    interp(x, p) = (i0 = floor(Int, p); w = p - i0; i0 >= length(x) ? x[end] : (1 - w) * x[i0] + w * x[i0+1])
    if sim.f0 > 0
        fdt = sim.f0 * sim.dt                                  # cycles per sample at f0
        R = clamp(length(a) / 2.0, 150 / fdt, 800 / fdt) * o2   # playback rate
        resample(x) = (n = clamp(round(Int, length(x) * Fs / R), 2, 20Fs);
                       [interp(x, 1 + (i - 1) * (length(x) - 1) / (n - 1)) * (0.8 / m) for i in 1:n])
        A = resample(a); B = resample(b); kind = "as sound"
    else
        f0 = 220 * o2; n = 3Fs
        function melody(x)
            y = zeros(n); ph = 0.0
            for i in 1:n
                v = abs(interp(x, 1 + (i - 1) * (length(x) - 1) / (n - 1))) / m
                ph += 2π * f0 * 2^(2v) / Fs
                y[i] = min(1, i / 2000, (n - i) / 2000) * (0.15 + 0.5v) * sin(ph)
            end
            y
        end
        A = melody(a); B = melody(b); kind = "as a melody (higher = more)"
    end
    y = vcat(A, zeros(Fs ÷ 2), B)
    f = joinpath(outDir, "receiver$(k)_OPT_then_CONV_oct$(oct).wav")
    wavwrite(y, f; Fs = Fs)
    try
        if Sys.isapple()
            run(`afplay $f`; wait = false)
        elseif Sys.iswindows()
            run(`powershell -c "(New-Object Media.SoundPlayer '$f').PlaySync()"`; wait = false)
        else
            run(`sh -c "aplay '$f' || paplay '$f'"`; wait = false)
        end
    catch
        return "Sound saved (could not play it here): " * f
    end
    return "Playing receiver $k $kind: first OPT, then CONV (octave $oct). Saved in " * f
end

end # module
