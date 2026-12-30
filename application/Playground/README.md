# flexOPT.jl playground 🌊

**Make waves, watch them travel through rock, the Earth, or your own drawing, and see how computers sometimes get them wrong.**

No programming needed. It works for kids, students and grown-ups.

<p align="center">
  <img src="qr/playground_qr_printable.png" width="230" alt="QR code: play online">
  &nbsp;&nbsp;&nbsp;
  <img src="qr/readme_qr_printable.png" width="230" alt="QR code: this page">
</p>

---

## Two ways to play

### 1. Online (nothing to install)

Scan the left QR code with a phone or tablet, or open this link on any computer:
**https://seismobassoon.github.io/playground/**

It works in any recent browser (Safari, Chrome, Firefox, Edge), including on iPhone and Android. It speaks English, French and Japanese for now (menu at the top right; your browser's language is picked automatically).
On a phone, the **"Use a photo or a drawing"** button lets you take a picture with the camera.

### 2. On your computer (bigger, faster)

This is the same game in its own window, made with the Julia language. You don't need to know Julia: a launcher does everything.

| Your computer | What to do |
|---|---|
| **Mac** | Open the `application/Playground` folder and double-click **`Start-Mac.command`**. The first time, macOS may refuse to open it: right-click it, choose **Open**, then **Open** again. |
| **Windows** | Open the `application/Playground` folder and double-click **`Start-Windows.bat`**. If Julia is not installed, it installs it, then asks you to double-click again. |
| **Linux** | In a terminal: `application/Playground/Start-Linux.sh` |

⏳ **The very first start takes 10 to 20 minutes.** The computer downloads and prepares the graphics pieces. Leave the black window open; you will see text scrolling.
After that it opens in about a minute. To make it open in a few seconds, see [Faster start](#faster-start-optional).

You need an internet connection for the first start only.

How to get the `flexOPT` folder: ask the person who gave you this page, or download it from GitHub (green **Code** button, then **Download ZIP**, then unzip).

---

## How to play

You see **two screens showing the same wave**. Both are computed on the same grid of points, but with two different recipes:

* **OPT** (left): "optimally accurate" operators
* **CONV** (right): the classic, conventional recipe

| You want to… | Do this |
|---|---|
| Make a wave (put the ⭐ source) | **Click** or **tap** on a screen |
| Record the shaking at a spot (put a 🔻 receiver) | **Shift + click** (computer), or choose **Receiver** then tap (online) |
| Change the rock | Switch on **Paint**, then drag. The "slow to fast" slider picks the rock |
| Use your own picture | **Drop the image file on the window** (computer) or press **Use a photo or a drawing** (online) |
| Hear the wave | Press **Listen**. You hear the last receiver, first OPT, then CONV. Too low or too high to hear? Press **Lower** or **Higher** (one octave each). Heat is played as a melody: the higher the note, the more heat |
| Pause | **Play/Pause** button or the **space bar** |
| Save a picture of the screen | **Save picture** (computer: goes into the `outputs` folder) |

**Colours:** light grey = soft, slow rock; dark grey = hard, fast rock; red = push, blue = pull.
Below the screens, the **seismograms** show what each receiver felt over time, in black (OPT) and red (CONV), drawn at the same scale.

### The controls

* **What happens?** Waves (sound, earthquakes), Rock waves P and S (elastic), Heat (heat slowly spreading), or **Write your own equation** (see below)
* **Where?** Empty box, two layers, a slow lens, Marmousi (a famous oil-exploration model), a volcano (hard rock, a liquid magma chamber and conduit, air above), the whole Earth (PREM model, P waves or S waves), the Moon (VPREMOON model), Mars (TAYAK model, from the InSight mission), or your own pictures
* **Edges of the box:** open (waves leave), walls (waves bounce), or free surface on top (like the ground or the sea surface)
* **Points per wavelength:** how many grid points fit in the shortest wave. *Fewer points = faster but less exact.*
* **Left screen / Right screen** (waves): which recipe each screen uses. **OPT3** and **CONV3** use 3 points in each direction, **OPT5** and **CONV5** use 5. CONV5 is better than CONV3 in space but its time step stays 2nd order, so from about 6 points per wavelength OPT3 already beats it; OPT5 is the most accurate.
* **Grid points:** how fine the grid is. More points = sharper but slower.
* **Speed:** how many computer steps per picture.

### Rock waves: P and S

Real rock carries two kinds of waves. **P waves** push and pull, and they are fast. **S waves** shake sideways, are slower (here P speed ÷ 1.73), and **cannot travel in water or in a liquid**.
The colours show the up-and-down speed of the ground. You can choose the source: a **push down** (like a hammer blow, which makes P and S waves) or an **explosion** (mostly P waves).

### Write your own equation

Choose *Write your own equation*, then type a rule in the box (or pick an example) and press **Use this equation** (Enter on the computer).

* Start with `u_tt =` for something that **swings like a wave**, or `u_t =` for something that **flows or spreads**, like heat or smoke in the wind.
* The words you can use:

| word | means |
|---|---|
| `u` | the thing that moves (the wave, the heat…) |
| `u_x`, `u_z` | how fast `u` changes going right, going down |
| `u_xx`, `u_zz`, `u_xz` | how much `u` bends (the "curvature") |
| `lap(u)` | `u_xx + u_zz`, the bending in all directions (also `∇²u`) |
| `u_t` | how fast `u` changes in time (only after `u_tt =`) |
| `c` | the rock speed at that spot (from the model) |

* You can also use numbers, `pi`, `+ − * / ^` and brackets. `4u_xx` means `4*u_xx`.
* Examples: `u_tt = c^2*lap(u) - 1.5*u_t` (waves that die out), `u_tt = 2*c^2*u_xx + 0.5*c^2*u_zz` (waves faster sideways), `u_t = -2*u_x` (wind blowing to the right), `u_t = 0.05*c*lap(u)` (heat).
* Only **linear** rules work for now: `u*u_x` is refused, and the box tells you why.
* If the numbers explode, the playground stops and says **Boom!**. Try `u_t = -0.05*lap(u)` (heat flowing backwards) to see it happen.

For rock waves and your own equations, the left screen uses an **"OPT-style"** recipe: the biggest error of each derivative is cancelled, so it is 4th order. The right screen uses the usual 2nd-order recipe. This is a simplified cousin of flexOPT's optimally accurate operators, not flexOPT itself.

### Global seismograms and neutrinos (1-D Earth)

Two more choices in *What happens?* share one **editable 1-D planet** (Earth PREM, Moon VPREMOON or Mars TAYAK). The left plot shows Vp, Vs and density against depth: choose Vs, Vp or ρ and **drag** on the plot to change the layers (the change is smooth over the chosen width; dashed lines = the original model). *Back to the original model* undoes everything.

* **Global seismograms (1-D Earth):** a sideways push at the chosen depth shakes the whole planet; seismometers every 2° record the sideways (transverse, SH) motion, with periods longer than 50 s or 30 s. The record section shows S, ScS, SS, SSS, sS, ScS² and the Love wave, with their predicted travel-time curves. Change the layers and watch the waves move (grey = original model): the *Smooth* brush makes gentle bumps, the *Sharp* brush draws layers with sudden jumps (set the width down to 10 km and drag up and down quickly for zigzags), and *Add random zigzags* puts random layers (±2 to ±20 %) everywhere. *Undo* takes back the last change. *Operator* chooses OPT3 or CONV3 for the radial direction; *Also the other operator* draws the other one in red, and *Radial points per wavelength* shows when CONV3 starts to go wrong. Click on the record section to see one seismogram large below. *Waveform* switches between displacement, velocity and acceleration instantly (no new computation). To look closely at one seismogram: drag across it to zoom into that time span, use the mouse wheel or two fingers to zoom, Shift + wheel (or the ↕ buttons) for bigger or smaller wiggles, and double-click (or *Whole trace*) to go back. *Component* chooses T (SH), Z (up-down) or R (along the path); Z and R are the P and SV waves (P, PP, PcP, S, SKS, PKP, PKiKP, PKIKP, Rayleigh), which also cross the liquid core and the inner core, and for them you can choose the source (push down, push sideways, explosion).
* **Move the core:** two sliders change the radius of the core–mantle boundary and of the inner core (0 = no inner core; the Moon and Mars start without one). The layers keep their values and the boundary value is extended where a layer grows.
* **Neutrinos through the Earth:** atmospheric neutrinos (twice as many ν_μ as ν_e) cross the planet and a perfect detector counts them by flavour and arrival direction. Those coming from below crossed the whole planet: many ν_μ became ν_τ, and the density of the layers changes how ν_e mix (look through the core). Drag ρ and see the counts change; click a direction to see the probabilities against energy.

### Find what is hidden (tomography game)

Choose **Find what is hidden** in *What happens?*. The left screen hides the underground (a grey "?"); the right one shows your image.

1. One person picks a model in *Where?*, or paints something with *Paint*, or loads a drawing. The others don't look!
2. Choose where the **shots** (stars) and **geophones** (triangles) go: on the surface like a field trip line, through the box like a hospital scanner, all around, or tap to place them yourself.
3. Press **Measure travel times**: the playground "shoots" and reads when the first wave reaches each geophone (with a small picking error you can choose).
4. Press **Make the image**: the computer guesses the rocks from all the travel times, in a few rounds, while you watch. The plot below shows the measured times (dots) and the times your image predicts (lines).
5. Press **Show the truth** and compare. The score is the image error, counted only where rays went (faded cells = no ray went there).

**With real field data** (hammer seismics, geophones, phones…): pick the first-arrival time on each record, then press **Paste field data** and paste one line per pick, either `x_shot, x_geophone, time` (a straight line on flat ground) or `x_shot, z_shot, x_geophone, z_geophone, time`, in metres and milliseconds (or km and s). **Copy the data** gives the same format, so you can also play with the game's data in a spreadsheet.

Good to know: a line on the surface only "sees" down to about a quarter or a third of its length, and rays go around slow bodies (so a slow lens can stay faint). Both are true in real life too.

---

## Things to try

1. **Break the computer.** Set *Points per wavelength* to **3**. The CONV wave (red) drags a long tail of wiggles behind it; OPT (black) stays a clean pulse. This mistake is called **numerical dispersion**. It is the computer's fault, not nature's. Now try **8**: both agree.
2. **Volcano.** Choose *Volcano* and put the source under one flank: the waves slow down in the magma, and with *Rock waves* the S waves cannot go through it.
3. **Lens.** Choose *Slow lens* and watch the wave bend and focus behind it, like light through a magnifying glass.
4. **Echoes.** Choose *Two layers* and put receivers at the surface: you see the wave coming back up from the boundary (a *reflection*). Seismologists find oil and map the Earth this way.
5. **The Earth's shadow.** Choose *Earth (PREM): S waves*. S waves cannot cross the liquid outer core, so a big part of the planet stays quiet. This is how we discovered that the core is liquid!
6. **Draw your own planet.** On white paper, draw with a thick dark pen (dark = hard rock). Take a photo and load it. Where do waves go faster? Where do they get trapped?
7. **Listen.** Put a receiver far away, use 3 points per wavelength, and press *Listen*: the CONV sound "rings", the OPT sound is a clean knock.
8. **Heat.** Switch to *Heat*, then tap several times. Heat spreads quicker in dark (fast) rock.
9. **Other planets.** Choose *Moon* or *Mars* with *Rock waves*: the Moon has a tiny liquid core, Mars a huge one (more than half of its radius). Which planet has the biggest S-wave shadow?
10. **The S-wave shadow, for real.** Choose *Rock waves: P and S*, then *Earth (PREM)*, then *Explosion*, and lower *Speed* to 2. The P wave dives, slows down and bends into the liquid core. Now choose *Push down*: the S waves never enter the core.
11. **Invent a world.** In *Write your own equation*, try `u_tt = c^2*lap(u) - 30*u` (waves with "mass", where the pitch changes the speed), then `u_t = -2*u_x - u_z + 0.02*lap(u)` (smoke in a diagonal wind). Lower *Points per wavelength* and watch CONV go wrong first.

---

## Your own pictures

* Any **PNG or JPG** works: a photo, a scan, or a drawing.
* **Dark = hard, fast rock. White = soft, slow rock.** Transparent parts count as white.
* On the computer you can also put images in the `pictures/` folder. They then appear in the *Where?* menu at the next start.
* Big photos are shrunk automatically.

---

## Faster start (optional)

On the computer, you can prepare a "fast start" once (5 to 15 minutes, about 400 MB on your disk, not shared):

```sh
julia --project=application/Playground application/Playground/build_fast_start.jl
```

The `Start-…` launchers use it automatically. To undo it, delete the `build/` folder.

---

## Something went wrong?

* **"julia: command not found"** just after the installation: close the window and double-click the launcher again.
* **The window is black, or the first start seems frozen:** be patient the first time (up to 20 min). If it really stops with red text, take a photo of the text and send it to the person who gave you the program.
* **Mac says the file is from an "unidentified developer":** right-click the file, choose **Open**, then **Open**.
* **It is slow:** lower *Grid points* or *Speed*. Heat is slower than waves, so use about 100 to 150 grid points for heat.
* **No sound:** check the volume. Online, the sound starts only after you press the button (browsers require it).

---

## For the curious: what is OPT?

A computer only knows the wave at the grid points, so it must *guess* how the wave curves between them. The classic guess (CONV) makes small errors in time and in space, and short waves then travel at a wrong speed. The **optimally accurate operators** (Geller & Takeuchi 1995, 1998; Takeuchi & Geller 2000) use exactly the same neighbouring points, but with other weights. Fuji & Duretz (2025) showed where these weights come from: OPT is a **finite-element method** whose trial functions are Taylor expansions and whose test functions are hat functions. The error drops from "proportional to the grid step squared" to "proportional to the step to the power 4", for about twice the work per point.

This playground is a toy version of **flexOPT.jl**, a research code (IPGP, Paris) that uses the same idea for real seismology: inside the Earth, the Moon, volcanoes and more.

---

## For developers

```
application/Playground/
├── README.md               this page
├── Start-Mac.command, Start-Windows.bat, Start-Linux.sh   launchers (install Julia with juliaup if missing)
├── run.jl                  activates the SMALL local environment (Project.toml) and opens the window
├── Project.toml            GLMakie, FileIO, ImageIO, Colors, WAV only (not the full flexOPT environment)
├── core.jl                 the engine: 2-D wave + diffusion, CONV vs OPT, sponge, receivers (no package)
├── core_extras.jl          v1: equation parser, typed equations (RK4; CONV 2nd vs OPT-style 4th order),
│                           elastic P-SV (velocity-stress staggered grid; 2nd vs 4th order)
├── models.jl               models: analytic ones (incl. the volcano: rock 4.5 km/s, liquid magma 2.5 km/s, air =
│                           free surface), Marmousi (8-bit PNG, 52 KB), planet disks read from dataInput/model/:
│                           Earth PREM, Moon VPREMOON (Garcia et al. 2011), Mars TAYAK (Khan et al. 2016); the
│                           outer 1 % of the radius takes the layer at 0.99 R (thin regolith/crust is sub-grid)
├── gui.jl                  GLMakie window
├── build_fast_start.jl     optional sysimage (PackageCompiler, built locally, git-ignored)
├── precompile_workload.jl  what the sysimage rehearses
├── models/  pictures/      small built-in images
├── qr/                     QR codes (online version, this README) + printable cards
└── web/                    the online version: ONE self-contained index.html (~150 KB)
    ├── template.html, engine.js   sources (engine.js = JavaScript port of core.jl)
    ├── earth1d.js          1-D planet: editable profile, movable CMB and ICB, SH and P-SV seismograms (CONV3/OPT3),
    │                       travel times, neutrinos
    ├── tomo.js             v2 tomography: eikonal (fast sweeping), rays down −∇T, damped + smoothed
    │                       least squares (CGLS) on coarse cells, 6 nonlinear rounds; 1-D gradient start
    │                       model (analytic v0 + k z travel times) for surface data
    ├── i18n/<code>.json    every text of the page, one file per language (en, fr, ja, ...)
    ├── i18n_sheet.py       language files <-> one spreadsheet (i18n/translations.csv) for translators
    └── build_index.py      rebuilds index.html (embeds engine, PREM, images, all languages)
```

* **Nothing in `src/` is used or modified.** The Playground has its own minimal engine, so it starts fast and runs in real time. The OPT stencil is the 2-D predictor-corrector form (3×3 stencil, 4th-order dispersion): `a = c²Δₕu`, then `a_OPT = c²[Δₕu + h²/6·DxxDzz u] − (h² − c²Δt²)/12·Δₕa`, with CFL 0.5. For diffusion it is the same correction with explicit Euler.
* Checked with a NumPy prototype and Node (JS engine): at 3 points per wavelength the CONV late ringing is about 38 % of the peak, against under 5 % for OPT. The Cerjan sponge (40 cells, a = 0.32/PAD) reflects about 0.5 to 1 %.
* **Online copy:** `web/index.html` is published as `playground/index.html` in the `seismobassoon.github.io` repository (https://seismobassoon.github.io/playground/). After changing `template.html` or `engine.js`, run `web/build_index.py` and copy `index.html` there again.
* **Wave schemes (left/right menus):** all leapfrog in time at CFL 0.5. CONV3 = 5-point Laplacian; OPT3 = Geller–Takeuchi predictor–corrector on the 3×3 stencil; CONV5 = 4th-order (5-point per direction) Laplacian; OPT5 = c²L4u + Δt²/12·c⁴L4²u + Δt⁴/360·c⁶L4³u + h⁴/90·c²(∂x⁶+∂z⁶)u, i.e. the leading time error (Δt², Δt⁴) and space error (h⁴) of the 5-point operator cancelled with the equation. Von Neumann check (worst propagation direction, CFL 0.5), phase-speed error at 3 / 4 / 6 / 8 points per wavelength: CONV3 14.5 / 8.0 / 3.5 / 1.9 %, OPT3 6.1 / 2.1 / 0.45 / 0.14 %, CONV5 3.5 / 1.9 / 1.0 / 0.60 %, OPT5 3.3 / 0.73 / 0.076 / 0.014 %. Stability limits: CFL 0.70 (CONV3, OPT3), 0.61 (CONV5), 0.69 (OPT5).
* **1-D Earth (web only for now, `web/earth1d.js`):** profiles on 5-km nodes from the DSM model files (outer 0.5 % of the radius takes the layer below). SH seismograms by a frequency-domain toroidal solver in the outer solid shell (CMB and surface traction-free), written for w = W/r in self-adjoint form (r⁴μw′)′ + (ω²ρr⁴ − (l(l+1)−2)μr²)w = source, with linear elements: CONV3 = consistent mass (1/6, 2/3, 1/6), OPT3 = Geller–Takeuchi weights (1/12, 5/6, 1/12) on every zeroth-order term (4th-order dispersion for constant coefficients). Element coefficients are averaged over each element from the 5-km model nodes (harmonic mean for r⁴μ in the radial-derivative term, arithmetic for ρr⁴ and μr², i.e. the long-wavelength Backus limit), so drawn layers thinner than an element still act on the waves; for PREM this changes the seismograms by about 1 % compared with midpoint sampling. Source: horizontal point force (not a double couple); receivers on the great circle perpendicular to the force (pure T). Complex frequency (ωᵢ = ln 50 / window), Gaussian source spectrum with corner at half the highest frequency, elastic (no Q), l up to 1.2 ωa/Vs,min + 20. Record section: each distance scaled by one factor shared by all its curves. Travel times: exact ray parameter integration through constant-velocity 5-km shells (Love ≈ 4.4 km/s). Checked: ScS at 30° / 90° = 984 / 1414 s for PREM (100 km depth); 89 seismograms in 0.6 s (50 s) to 1.7 s (30 s) in the browser. Neutrinos: 3 flavours, normal ordering, δ = 0, θ12 33.4°, θ13 8.57°, θ23 49.0°, Δm²21 7.42·10⁻⁵, Δm²31 2.51·10⁻³ eV² (approximate), V = 7.63·10⁻¹⁴ eV · Ye · ρ (Ye 0.4957 mantle, 0.4656 core), evolution by exact 3×3 exponentials over 80-km steps along the chord; flux Φμ = 2Φe ∝ E^−2.7, σ ∝ E, 20 direction bins × 40 energies. Velocity / acceleration: the stored spectra are multiplied by iω or (iω)² with the same complex frequency before the inverse transform (checked against finite differences of the displacement: 1 % at dt = 4 s). Not yet: Z and R components (P-SV with the liquid core: two coupled radial fields plus the fluid core, so about 4× the time and memory of SH; the UI will warn before computing), OPT5/CONV5 for the radial operator (needs 5-point boundary closures), double-couple sources, attenuation — the planned route is your flexOPT `dev/spherical1Delastic` code through the desktop "flexOPT engine" switch.
* **P-SV (`E1D.psv`):** U, V in the mantle and inner core, Q (p = ωQ) in the liquid core, coupled at the CMB and ICB; no gravity, no attenuation. One radial grid per region, with the interfaces and the source on nodes; Backus averages per element. CONV3 = linear Galerkin; OPT3 = Taylor trial functions with hat test functions (Fuji & Duretz 2025), including the first-derivative U–V terms and the boundary rows (band half-width 5, non-symmetric LU). The degrees l beyond the travelling waves are faded out smoothly, for SH too (a sharp cut left an error of 3 to 70 % at a source depth of 100 km). Checks (Node, Dec 2026): homogeneous sphere ₀S₀ 2.5634 (exact 2.5633) and ₀S₂ 2.6396 (2.640); liquid core = limit of a solid core with Vs → 0 (0.2 to 5 % at Vs = 0.08 km/s); PREM, 50 s, vertical force at 100 km, against OPT3 with 40 points per wavelength: at 8 points, CONV3 6 to 29 % and OPT3 1 to 4 %; at 6 points (the default), 10 to 47 % and 2 to 9 %; at 4 points, 21 to 80 % and 6 to 26 %.
* **Curved surfaces are staircases:** planet surfaces, the liquid cores and the air above the volcano are cut along grid cells (a cell is in or out by its centre, u = 0 outside); no cut-cell operators. This costs first-order geometric accuracy and small fake diffractions near those surfaces, for every scheme alike; the cut-cell volume integrals of `src/cutCells/` would be the proper fix, through the planned "flexOPT engine" switch.
* **v1 schemes (typed equations, elastic):** these are *OPT-style*, not flexOPT's OPT recipes. For typed equations: RK4 in time for both panels, so the difference is purely spatial (2nd- vs 4th-order centred differences; time step from the spectral radius of the 4th-order operator, including the speed the brush can paint). For elastic: Virieux staggered velocity-stress with 2nd-order (CONV) or Levander 4th-order (OPT-style) derivatives, material at the nodes, vacuum above a free surface, Vs = Vp/√3 (0 if Vp ≤ 1.6 km/s), Gardner-like density, and PREM's own Vs for the Earth. The parser never evaluates code: it builds coefficient functions of `c` and refuses non-linear terms.
* **Checked (JavaScript engine, Node + headless Chromium):** with typed waves at 3 points per wavelength, CONV arrives about 0.5 s late against OPT-style; advection moves at exactly the typed speed; the backwards heat equation blows up and is caught; an elastic explosion gives P only; there is no S below a vertical push; the PREM P wave refracts into the core. The Julia files mirror the same code.
* **v2 tomography (web only for now):** first-order eikonal on a 90-point grid, rays traced back from each geophone down −∇T, slowness on coarse cells solved by CGLS with neighbour smoothing (λ scaled to the column norm of G, set by the *Smoothness* slider) and light damping, each round's change capped at ±30 % per cell. Surface data start from the best 1-D model v0 + k·depth (grid search on the analytic gradient travel times). Checked in Node: crosswell slow lens recovered to ~10 % with the misfit at the noise level; a 5 m slow layer over fast rock (field-style picks in m and ms) fitted to 0.3 ms.
* **Next:** the tomography in the desktop window; a "flexOPT engine" switch that sends typed equations to flexOPT's real OPT recipes; webcam capture on the desktop; reading phone or geophone recordings directly and picking first arrivals in the app. The online version can be hosted anywhere (GitHub Pages, Dropbox, USB key), because `web/index.html` needs no server.
* Outputs (screenshots, WAV) go to `outputs/` (git-ignored).
