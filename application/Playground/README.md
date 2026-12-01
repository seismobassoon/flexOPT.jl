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

It works in any recent browser (Safari, Chrome, Firefox, Edge), including on iPhone and Android.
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
| Hear the wave | Press **Listen**. You hear the last receiver, first OPT, then CONV |
| Pause | **Play/Pause** button or the **space bar** |
| Save a picture of the screen | **Save picture** (computer: goes into the `outputs` folder) |

**Colours:** light grey = soft, slow rock; dark grey = hard, fast rock; red = push, blue = pull.
Below the screens, the **seismograms** show what each receiver felt over time, in black (OPT) and red (CONV), drawn at the same scale.

### The controls

* **What happens?** Waves (sound, earthquakes) or Heat (heat slowly spreading)
* **Where?** Empty box, two layers, a slow lens, Marmousi (a famous oil-exploration model), the whole Earth (PREM model, P waves or S waves), a volcano drawing, or your own pictures
* **Edges of the box:** open (waves leave), walls (waves bounce), or free surface on top (like the ground or the sea surface)
* **Points per wavelength:** how many grid points fit in the shortest wave. *Fewer points = faster but less exact.*
* **Grid points:** how fine the grid is. More points = sharper but slower.
* **Speed:** how many computer steps per picture.

---

## Things to try

1. **Break the computer.** Set *Points per wavelength* to **3**. The CONV wave (red) drags a long tail of wiggles behind it; OPT (black) stays a clean pulse. This mistake is called **numerical dispersion**. It is the computer's fault, not nature's. Now try **8**: both agree.
2. **Lens.** Choose *Slow lens* and watch the wave bend and focus behind it, like light through a magnifying glass.
3. **Echoes.** Choose *Two layers* and put receivers at the surface: you see the wave coming back up from the boundary (a *reflection*). Seismologists find oil and map the Earth this way.
4. **The Earth's shadow.** Choose *Earth (PREM): S waves*. S waves cannot cross the liquid outer core, so a big part of the planet stays quiet. This is how we discovered that the core is liquid!
5. **Draw your own planet.** On white paper, draw with a thick dark pen (dark = hard rock). Take a photo and load it. Where do waves go faster? Where do they get trapped?
6. **Listen.** Put a receiver far away, use 3 points per wavelength, and press *Listen*: the CONV sound "rings", the OPT sound is a clean knock.
7. **Heat.** Switch to *Heat*, then tap several times. Heat spreads quicker in dark (fast) rock.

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

A computer only knows the wave at the grid points, so it must *guess* how the wave curves between them. The classic guess (CONV) makes small errors in time and in space, and short waves then travel at a wrong speed. The **optimally accurate operators** (Geller & Takeuchi 1995, 1998; Takeuchi & Geller 2000) use exactly the same neighbouring points, but with weights chosen so that the time error and the space error **cancel each other**. The error drops from "proportional to the grid step squared" to "proportional to the step to the power 4", for about twice the work per point.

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
├── models.jl               models: analytic ones, Marmousi (8-bit PNG, 52 KB), PREM disk read from
│                           dataInput/model/earth/PREM.psv.model, pictures as models
├── gui.jl                  GLMakie window
├── build_fast_start.jl     optional sysimage (PackageCompiler, built locally, git-ignored)
├── precompile_workload.jl  what the sysimage rehearses
├── models/  pictures/      small built-in images
├── qr/                     QR codes (online version, this README) + printable cards
└── web/                    the online version: ONE self-contained index.html (~100 KB)
    ├── template.html, engine.js   sources (engine.js = JavaScript port of core.jl)
    └── build_index.py      rebuilds index.html (embeds engine, PREM, images)
```

* **Nothing in `src/` is used or modified.** The Playground has its own minimal engine, so it starts fast and runs in real time. The OPT stencil is the 2-D predictor-corrector form (3×3 stencil, 4th-order dispersion): `a = c²Δₕu`, then `a_OPT = c²[Δₕu + h²/6·DxxDzz u] − (h² − c²Δt²)/12·Δₕa`, with CFL 0.5. For diffusion it is the same correction with explicit Euler.
* Checked with a NumPy prototype and Node (JS engine): at 3 points per wavelength the CONV late ringing is about 38 % of the peak, against under 5 % for OPT. The Cerjan sponge (40 cells, a = 0.32/PAD) reflects about 0.5 to 1 %.
* **Online copy:** `web/index.html` is published as `playground/index.html` in the `seismobassoon.github.io` repository (https://seismobassoon.github.io/playground/). After changing `template.html` or `engine.js`, run `web/build_index.py` and copy `index.html` there again.
* **Not yet:** elastic (P-SV), "type your own equation", webcam capture on the desktop, field-trip tomography. The online version can be hosted anywhere (GitHub Pages, Dropbox, USB key), because `web/index.html` needs no server.
* Outputs (screenshots, WAV) go to `outputs/` (git-ignored).
