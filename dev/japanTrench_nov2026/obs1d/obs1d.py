# Teleseismic P plane wave through a 1-D stack, recorded at an OBS on the sea floor.
# Exact global-matrix solution (Knopoff), Aki & Richards convention e^{i(px+qz-wt)}, z down.
# Models per station (37 N line, Japan Trench box of dev/japanTrench_nov2026):
#   (1) PREM, free surface at the sea floor (ocean = nothing)
#   (2) PREM + water LOAD (mass rho_w h on the sea floor, vertical only)
#   (3) PREM + real WATER layer (acoustic, pressure-free sea surface)
#   (4) real water + local NIED column under the station (step1 quick model), PREM below it
import sys, json
import numpy as np, h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MODEL = sys.argv[1]; TOPO = sys.argv[2]; OUT = sys.argv[3]

# ---------------------------------------------------------------- settings
P_SLOW = 0.06e-3          # s/m (0.06 s/km), as PLANE_WAVE in config.jl
BAZ = 160.0               # back azimuth (deg): wave travels towards 340 deg
PERIOD = 20.0; FP = 1 / PERIOD; T0 = 30.0       # Ricker, centred at T0 at the half-space top
Z_HS = 150e3              # top of the half-space (incident P defined there)
WINDOW = 512.0; FMAX = 0.15
RHO_W, VP_W = 1030.0, 1500.0
F_REF = 1.0               # Hz, reference frequency of the velocities
VS_MIN = 1000.0
STATIONS = [141.6, 142.0, 142.4, 142.8, 143.2, 143.6]   # lon at 37.0 N
LAT = 37.0

# ---------------------------------------------------------------- PREM (isotropic, no ocean), SI
def prem(d):            # depth (m) -> (vp, vs, rho, Qmu, Qkappa)
    if d < 15e3:   return 5800., 3200., 2600., 600., 57823.
    if d < 24.4e3: return 6800., 3900., 2900., 600., 57823.
    x = d / 1e3
    if d < 80e3:   return 8110. - (x - 24.4) * 0.5, 4490. - (x - 24.4) * 0.36, 3380., 600., 57823.
    return 8080. - (x - 80) * 0.6, 4470. - (x - 80) * 0.36, 3370., 80., 57823.

# ---------------------------------------------------------------- bathymetry (GMT grid of step1)
h = h5py.File(TOPO, "r"); t = h["topo"][()]
gx = h[t["x"]][()]; gy = h[t["y"]][()]; gz = h[t["z"]][()]       # gz[ix, iy]
if gx.size != gz.shape[0]:
    gx = 0.5 * (gx[:-1] + gx[1:]); gy = 0.5 * (gy[:-1] + gy[1:])
def topo(lon, lat):
    i = np.searchsorted(gx, lon) - 1; j = np.searchsorted(gy, lat) - 1
    wx = (lon - gx[i]) / (gx[i+1] - gx[i]); wy = (lat - gy[j]) / (gy[j+1] - gy[j])
    return float((1-wx)*(1-wy)*gz[i,j] + wx*(1-wy)*gz[i+1,j] + (1-wx)*wy*gz[i,j+1] + wx*wy*gz[i+1,j+1])

# ---------------------------------------------------------------- NIED column (quick model: dx 5 km, z -90..+10 km)
m = h5py.File(MODEL, "r")
Vp = m["Vp"][()]; Vs = m["Vs"][()]; Rho = m["ρ"][()]; Qmu = m["Qμ"][()]; nied = m["niedMask"][()]   # [k, j, i]
Nz, Ny, Nx = Vp.shape; DX = 5e3; ZMIN = -90e3; R_E = 6371e3
assert (Nx, Ny, Nz) == (81, 81, 21)
def column(lon, lat):
    x = (lon - 142.0) * np.pi / 180 * R_E * np.cos(np.radians(37.0))
    y = (lat - 37.0) * np.pi / 180 * R_E
    i = int(round((x + 200e3) / DX)); j = int(round((y + 200e3) / DX))
    drop = (x*x + y*y) / (2 * R_E)
    cells = []
    for k in range(Nz):
        if Rho[k, j, i] > 0.01 and Vs[k, j, i] > 0:
            d = -(ZMIN + k * DX) - drop                     # depth below sea level of the node
            cells.append((d, 1e3 * Vp[k, j, i], max(1e3 * Vs[k, j, i], VS_MIN), 1e3 * Rho[k, j, i],
                          Qmu[k, j, i], bool(nied[k, j, i])))
    return sorted(cells, key=lambda c: c[0])               # shallow first

# ---------------------------------------------------------------- layer stacks
def prem_layers(top, dz=2e3):
    L = []; d = top
    while d < Z_HS - 1:
        d2 = min(d + dz, Z_HS)
        for b in (15e3, 24.4e3, 80e3):                     # keep the discontinuities
            if d < b < d2: d2 = b
        vp, vs, rho, qm, qk = prem(0.5 * (d + d2)); L.append(dict(h=d2 - d, vp=vp, vs=vs, rho=rho, qm=qm, qk=qk)); d = d2
    return L

def nied_layers(top, cells):
    L = []; d = top
    for c in cells:
        bottom = c[0] + DX / 2
        if bottom <= d: continue
        L.append(dict(h=bottom - d, vp=c[1], vs=c[2], rho=c[3], qm=c[4], qk=57823.)); d = bottom
    return L + prem_layers(d)

# ---------------------------------------------------------------- global-matrix solution
def cvel(v, Q, w):     # constant-Q complex velocity, e^{-iwt}
    return v * (1 + np.log(w / (2*np.pi*F_REF)) / (np.pi * Q) - 0.5j / Q)

def qa(c, p): q = np.sqrt(1 / c**2 - p**2 + 0j); return q if q.imag >= 0 else -q

def solid_cols(a, b, rho, p, eta, nu):
    # f = (ux, uz, sxz/(iw), szz/(iw)); columns P down, P up, S down, S up
    g = 1 - 2 * b*b * p*p
    cols = []
    for q in (eta, -eta):
        cols.append([a*p, a*q, 2*rho*b*b*a*p*q, rho*a*g])
    for q in (nu, -nu):
        cols.append([b*q, -b*p, rho*b*g, -2*rho*b**3*p*q])
    return np.array(cols, dtype=complex).T            # 4 x 4

def response(layers, water_h, mode, w, p=P_SLOW):
    """mode: 'none' | 'load' | 'water'. Returns (ux, uz, pressure) at the solid top for a
    unit upgoing P (displacement amplitude 1) at the top of the half-space."""
    hs = prem(Z_HS + 1)
    L = layers + [dict(h=None, vp=hs[0], vs=hs[1], rho=hs[2], qm=hs[3], qk=hs[4])]
    n = len(L)
    cols, phases = [], []
    for l in L:
        a = cvel(l["vp"], 1 / ((4/3)*(l["vs"]/l["vp"])**2 / l["qm"] + (1-(4/3)*(l["vs"]/l["vp"])**2) / l["qk"]), w)
        b = cvel(l["vs"], l["qm"], w)
        eta, nu = qa(a, p), qa(b, p)
        cols.append(solid_cols(a, b, l["rho"], p, eta, nu))
        phases.append(None if l["h"] is None else np.exp(1j * w * np.array([eta, -eta, nu, -nu]) * l["h"]))
    fluid = mode == "water"
    nu_ = 4 * (n - 1) + 2 + (2 if fluid else 0)          # unknowns (half-space: P down, S down)
    off = 2 if fluid else 0
    def idx(il, k):  # unknown index of wave k in solid layer il (half-space: k in {0, 2})
        if il < n - 1: return off + 4 * il + k
        return off + 4 * (n - 1) + (0 if k == 0 else 1)
    A = np.zeros((nu_, nu_), complex); rhs = np.zeros(nu_, complex); r = 0
    if fluid:
        aw = VP_W; qw = qa(aw, p); E = np.exp(1j * w * np.array([qw, -qw]) * water_h)
        # sea surface: szz = 0  (fluid column: (uz, szz/(iw)) = (a q, rho a))
        A[r, 0] = RHO_W*aw; A[r, 1] = RHO_W*aw; r += 1
        # sea floor: uz, szz continuous, sxz(solid) = 0
        for row, fl in ((1, (aw*qw, -aw*qw)), (3, (RHO_W*aw, RHO_W*aw))):
            A[r, 0] = fl[0]*E[0]; A[r, 1] = fl[1]*E[1]
            for k in range(4): A[r, idx(0, k)] -= cols[0][row, k]
            r += 1
        for k in range(4): A[r, idx(0, k)] = cols[0][2, k]
        r += 1
    else:
        mload = RHO_W * water_h if mode == "load" else 0.0
        for k in range(4): A[r, idx(0, k)] = cols[0][2, k]          # sxz = 0
        r += 1
        for k in range(4): A[r, idx(0, k)] = cols[0][3, k] - 1j * w * mload * cols[0][1, k]   # szz/(iw) - iw m uz = 0
        r += 1
    for il in range(n - 1):                                        # interface below layer il
        for row in range(4):
            for k in range(4): A[r, idx(il, k)] = cols[il][row, k] * phases[il][k]
            if il + 1 < n - 1:
                for k in range(4): A[r, idx(il + 1, k)] -= cols[il + 1][row, k]
            else:
                A[r, idx(n - 1, 0)] -= cols[n-1][row, 0]; A[r, idx(n - 1, 2)] -= cols[n-1][row, 2]
                rhs[r] += cols[n-1][row, 1] * 1.0                 # incident upgoing P, amplitude 1
            r += 1
    assert r == nu_
    x = np.linalg.solve(A, rhs)
    top = cols[0] @ np.array([x[idx(0, k)] for k in range(4)])
    pressure = -1j * w * top[3]                                    # p = -szz
    return top[0], top[1], pressure

def ricker_spec(f):   # \int r(t-T0) e^{+iwt} dt  (e^{-iwt} convention)
    return 2/np.sqrt(np.pi) * f*f / FP**3 * np.exp(-(f/FP)**2) * np.exp(2j*np.pi*f*T0)

freqs = np.arange(1, int(FMAX * WINDOW) + 1) / WINDOW
times = np.arange(0, 160.0, 0.25)
def seismograms(layers, water_h, mode):
    U = np.array([response(layers, water_h, mode, 2*np.pi*f) for f in freqs]) * ricker_spec(freqs)[:, None]
    E = np.exp(-2j*np.pi*np.outer(freqs, times))
    s = 2 / WINDOW * np.real(U.T @ E)          # (3, nt): ux (radial, along propagation), uz (down), p
    return dict(R=s[0], Z=-s[1], P=s[2])

# ---------------------------------------------------------------- runs
results = []
for lon in STATIONS:
    elev = topo(lon, LAT)
    if elev >= 0: print(f"{lon} E is on land ({elev:.0f} m), skipped"); continue
    hw = -elev
    cells = column(lon, LAT)
    st = dict(lon=lon, depth=hw, models={})
    st["models"]["1-D PREM, no water"] = seismograms(prem_layers(hw), hw, "none")
    st["models"]["PREM + water load"] = seismograms(prem_layers(hw), hw, "load")
    st["models"]["PREM + real water"] = seismograms(prem_layers(hw), hw, "water")
    st["models"]["NIED column + real water"] = seismograms(nied_layers(hw, cells), hw, "water")
    st["nied_fraction"] = np.mean([c[5] for c in cells if c[0] < 80e3]) if cells else 0.0
    st["column"] = [(c[0], c[1], c[2], c[5]) for c in cells]
    results.append(st)
    print(f"OBS {lon:.1f}E 37.0N: water {hw:.0f} m, NIED on {100*st['nied_fraction']:.0f} % of the column (<80 km)")

# ---------------------------------------------------------------- figure: seismograms
colors = {"1-D PREM, no water": "0.55", "PREM + water load": "tab:orange",
          "PREM + real water": "tab:blue", "NIED column + real water": "tab:red"}
styles = {"1-D PREM, no water": "-", "PREM + water load": "--", "PREM + real water": "-", "NIED column + real water": "-"}
comps = [("Z", "vertical u_z (up)"), ("R", "radial u_R (towards 340°)"), ("P", "sea-floor pressure (water models)")]
ns = len(results)
fig, axes = plt.subplots(ns, 3, figsize=(15, 2.1 * ns + 1.2), sharex=True)
for r, st in enumerate(results):
    for c, (key, title) in enumerate(comps):
        ax = axes[r, c]
        for name, s in st["models"].items():
            if key == "P" and "water" not in name: continue
            if key == "P" and "load" in name: continue
            ax.plot(times, s[key], color=colors[name], ls=styles[name], lw=1.1, label=name)
        ax.axvline(T0, color="0.8", lw=0.6)
        if r == 0: ax.set_title(title, fontsize=11)
        if c == 0: ax.set_ylabel(f"{st['lon']:.1f}°E\nwater {st['depth']/1e3:.1f} km", fontsize=9)
        ax.tick_params(labelsize=8)
axes[0, 0].legend(fontsize=8, loc="upper right")
for c in range(3): axes[-1, c].set_xlabel("time (s); incident P (Ricker 20 s) peaks at 150 km depth at 30 s")
fig.suptitle("Teleseismic P plane wave (p = 0.06 s/km, back azimuth 160°, Ricker 20 s) at OBS along 37°N — "
             "exact layered (1-D) solution, unit incident displacement, raw amplitudes (m, Pa)", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(f"{OUT}/obs_teleseismicP_20s_37N.png", dpi=130)

# ---------------------------------------------------------------- figure: the columns
fig2, ax2 = plt.subplots(1, 2, figsize=(10, 5.5), sharey=True)
dz = np.linspace(0, 150e3, 600)
ax2[0].plot([prem(d)[1]/1e3 for d in dz], dz/1e3, "k", lw=2, label="PREM")
ax2[1].plot([prem(d)[0]/1e3 for d in dz], dz/1e3, "k", lw=2, label="PREM")
for st in results:
    col = np.array([(c[0], c[1], c[2]) for c in st["column"]])
    ax2[0].step(col[:, 2]/1e3, col[:, 0]/1e3, where="mid", label=f"{st['lon']:.1f}°E (water {st['depth']/1e3:.1f} km)")
    ax2[1].step(col[:, 1]/1e3, col[:, 0]/1e3, where="mid")
    for a in ax2: a.axhline(st["depth"]/1e3, color="0.85", lw=0.5)
for a, lab in zip(ax2, ("Vs (km/s)", "Vp (km/s)")):
    a.set_xlabel(lab); a.invert_yaxis(); a.grid(alpha=0.3)
ax2[0].set_ylabel("depth below sea level (km)"); ax2[0].legend(fontsize=8)
fig2.suptitle("Local NIED columns under the OBS (step1 quick model, 5 km cells; PREM below ~87 km)")
fig2.tight_layout(); fig2.savefig(f"{OUT}/obs_columns_37N.png", dpi=130)

summary = {f"{st['lon']:.1f}E": {name: {k: float(np.max(np.abs(v))) for k, v in s.items()} for name, s in st["models"].items()}
           for st in results}
json.dump(summary, open(f"{OUT}/obs_peak_amplitudes.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
