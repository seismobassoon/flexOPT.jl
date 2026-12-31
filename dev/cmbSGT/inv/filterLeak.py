# How much of PKIKP the zero-phase band-pass of make_envelopes.py puts before its arrival (Claude, 31 Dec 2026): python filterLeak.py
import numpy as np, csv
from scipy.signal import iirfilter, zpk2sos, sosfilt
def bp(x, dt, a, b): z = zpk2sos(*iirfilter(4, [a*2*dt, b*2*dt], btype="band", ftype="butter", output="zpk")); y = sosfilt(z, x); return sosfilt(z, y[::-1])[::-1]
dt = .05; t = np.arange(-60, 60, dt)
for nm, f in (("0.5-2 Hz (used)", (.5, 2.)), ("0.2-0.6 Hz (track 2)", (.2, .6))):
    print(nm)
    for lab, src in (("spike", np.where(np.abs(t) < dt/2, 1., 0)), ("2 s causal pulse", np.where((t >= 0) & (t < 2), np.sin(np.pi*np.clip(t, 0, 2)/2)**2, 0)), ("0.7 Hz burst, 4 s", np.where((t >= 0) & (t < 4), np.sin(2*np.pi*.7*t)*np.sin(np.pi*np.clip(t, 0, 4)/4)**2, 0))):
        # response prefilter of make_envelopes: cosine taper 0.5 fmin..fmin, fmax..2 fmax (zero phase)
        F = np.fft.rfftfreq(len(t), dt); a, b = f; c = np.where(F < a/2, 0, np.where(F < a, .5-.5*np.cos(np.pi*(F-a/2)/(a/2)), np.where(F < b, 1, np.where(F < 2*b, .5+.5*np.cos(np.pi*(F-b)/b), 0)))); y = bp(np.fft.irfft(np.fft.rfft(src)*c, len(t)), dt, a, b); k = np.abs(y).max(); t0 = t[np.argmax(np.abs(y))]; s = t - t0
        print("  ", lab, "level before the peak, rms % of the peak:", " ".join(f"[{u},{v}] {100*y[(s>=u)&(s<v)].std()/k:.3f}" for u, v in ((-20,-16),(-16,-12),(-12,-9),(-9,-7),(-7,-5),(-5,-3.5))))
