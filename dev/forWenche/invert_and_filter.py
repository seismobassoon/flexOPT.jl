#!/usr/bin/env python3
"""dev/forWenche/invert_and_filter.py  (Claude-authored, 22 Dec 2026)

Inversion with the A files of step w2, and tomographic filtering of a 3-D model.
Needs numpy, scipy, h5py only (no flexOPT).

    minimise |Cd^-1/2 (d - A m)|^2 + |m / sigma_m|^2 + lam^2 |D m|^2        (LSQR)

The same operator applied to d = A m_true gives the filtered model R m_true, with
R = (A' Cd^-1 A + Cm^-1 + lam^2 D'D)^-1 A' Cd^-1 A, without ever forming R
(Ritsema et al. 2007, doi:10.1029/2006JB004566; with data noise: Freissler et al. 2020,
doi:10.1093/gji/ggaa231).

  python invert_and_filter.py RUN_DIR invert  --sigma-m 0.01 --lam 100 --out model.h5
  python invert_and_filter.py RUN_DIR filter  --input m3d.npy --sigma-m 0.01 --lam 100 --out filtered.h5
  python invert_and_filter.py RUN_DIR spike   --lat 0 --lon 180 --radius 3600 --par Vs ... --out spike.h5
  python invert_and_filter.py RUN_DIR matrix  ... --out R.h5            (small N only)

m3d.npy: N values in the order of A (all the dlnVp, then all the dlnVs), relative to the SAME
1-D model as the kernels; `voxel_average` below averages a 3-D model over the voxels.
Use for filter / spike / matrix exactly the options (weights, sigma_m, lam, terms) of the inversion.
"""
import argparse, glob, os
import h5py
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, lsqr
from scipy.spatial import cKDTree


def voxel_average(f, bounds, n=4):
    """Volume average of f(r_km, lat_deg, lon_deg) (vectorised) over voxels, bounds[nvox, 6]."""
    x = (np.arange(n) + 0.5) / n
    r1, r2, la1, la2, lo1, lo2 = bounds.T
    s, w = 0.0, 0.0
    for a in x:
        r = r1 + a * (r2 - r1)
        for b in x:                       # uniform in sin(latitude): equal areas
            z = np.sin(np.radians(la1)) + b * (np.sin(np.radians(la2)) - np.sin(np.radians(la1)))
            for c in x:
                s = s + r**2 * f(r, np.degrees(np.arcsin(z)), lo1 + c * (lo2 - lo1)); w = w + r**2
    return s / w


class Problem:
    def __init__(self, run, observable="dT", sigma_m=0.01, lam=0.0, event_term=2.0, station_term=1.0):
        with h5py.File(os.path.join(run, "voxels.h5"), "r") as f:
            self.bounds = f["bounds"][:]                       # (nvox, 6)
        self.nv = len(self.bounds); self.N = 2 * self.nv
        self.blocks, d, sig, ev, sta = [], [], [], [], []
        files = sorted(glob.glob(os.path.join(run, "A", "*.h5")))
        if not files:
            raise SystemExit("no A files in " + run)
        obs = ["dT", "dlnA"] if observable == "both" else [observable]
        for ie, name in enumerate(files):
            with h5py.File(name, "r") as f:
                net, st = f["net"].asstr()[:], f["sta"].asstr()[:]
                for o in obs:
                    di = f["dT_s" if o == "dT" else "dlnA"][:]; si = f["sigma_dT_s" if o == "dT" else "sigma_dlnA"][:]
                    ok = np.isfinite(di) & np.isfinite(si) & (si > 0)
                    if not ok.any():
                        continue
                    self.blocks.append((f["A_" + o][:][ok] / si[ok, None]).astype(np.float32))   # weighted
                    d.append(di[ok] / si[ok]); sig.append(si[ok])
                    ev += [(o, ie)] * ok.sum(); sta += [(o, a + "." + b) for a, b in zip(net[ok], st[ok])]
        self.d = np.concatenate(d); self.sigma = np.concatenate(sig); self.nd = len(self.d)
        # event and station terms: extra unknowns, damped to event_term / station_term
        # (standard deviations in s for dT; the same numbers / 10 for dlnA); 0 switches them off
        cols, prior = [], []
        for keys, sd in ((ev, event_term), (sta, station_term)):
            if sd > 0:
                u = {k: j for j, k in enumerate(sorted(set(keys)))}
                cols.append(sp.csr_matrix((1 / self.sigma, (np.arange(self.nd), [u[k] for k in keys])), shape=(self.nd, len(u))))
                prior += [sd if k[0] == "dT" else sd / 10 for k in sorted(u)]
        self.T = sp.hstack(cols).tocsr() if cols else sp.csr_matrix((self.nd, 0))
        reg = [sp.identity(self.N) / sigma_m]
        if lam > 0:
            D = self.differences(); reg.append(lam * sp.block_diag([D, D]))
        self.P = sp.block_diag([sp.vstack(reg), sp.diags(1 / np.array(prior))] if prior else [sp.vstack(reg)]).tocsr()
        self.M = self.N + self.T.shape[1]

    def differences(self):
        """First differences between neighbouring voxels (same layer: 4-6 neighbours; next layer: nearest)."""
        b = self.bounds; la, lo = np.radians((b[:, 2] + b[:, 3]) / 2), np.radians((b[:, 4] + b[:, 5]) / 2)
        x = np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]
        layers = [np.where(b[:, 0] == r)[0] for r in np.unique(b[:, 0])]
        pairs = set()
        for i, l in enumerate(layers):
            size = np.radians(b[l[0], 3] - b[l[0], 2])
            pairs |= {(l[p], l[q]) for p, q in cKDTree(x[l]).query_pairs(1.3 * size)}
            if i + 1 < len(layers):
                up = layers[i + 1]; fine, coarse = (l, up) if len(l) >= len(up) else (up, l)
                pairs |= {(p, coarse[q]) for p, q in zip(fine, cKDTree(x[coarse]).query(x[fine])[1])}
        p = np.array(sorted(pairs)); k = np.arange(len(p)); o = np.ones(len(p))
        return sp.csr_matrix((np.r_[o, -o], (np.r_[k, k], np.r_[p[:, 0], p[:, 1]])), shape=(len(p), self.nv))

    def forward(self, m):
        """Weighted data Cd^-1/2 A m (no event or station term)."""
        m = m.astype(np.float32)
        return np.concatenate([B @ m for B in self.blocks]).astype(float)

    def adjoint(self, y):
        out = np.zeros(self.N); i = 0
        for B in self.blocks:
            out += B.T @ y[i:i + len(B)].astype(np.float32); i += len(B)
        return out

    def solve(self, dw, iters=2000, tol=1e-8, verbose=True):
        """Model for the weighted data dw; returns (m, terms)."""
        op = LinearOperator((self.nd + self.P.shape[0], self.M), dtype=float,
                            matvec=lambda v: np.r_[self.forward(v[:self.N]) + self.T @ v[self.N:], self.P @ v],
                            rmatvec=lambda y: np.r_[self.adjoint(y[:self.nd]), self.T.T @ y[:self.nd]] + self.P.T @ y[self.nd:])
        x, stop, it = lsqr(op, np.r_[dw, np.zeros(self.P.shape[0])], atol=tol, btol=tol, iter_lim=iters)[:3]
        if verbose:
            print(f"LSQR: {it} iterations" + ("" if stop != 7 else "  NOT CONVERGED: increase --iters"))
        return x[:self.N], x[self.N:]

    def filter(self, m_true, noise=False, seed=0, **kw):
        dw = self.forward(m_true)
        if noise:                                           # one realisation of N(0, sigma) data errors
            dw = dw + np.random.default_rng(seed).standard_normal(self.nd)
        return self.solve(dw, **kw)[0]

    def matrix(self):
        """Explicit R (N x N), only for small problems."""
        if self.M > 30000:
            raise SystemExit(f"{self.M} unknowns: R would be too large, use filter or spike")
        A = np.hstack([np.vstack(self.blocks).astype(float), self.T.toarray()])
        G = A.T @ A
        return np.linalg.solve(G + (self.P.T @ self.P).toarray(), G[:, :self.N])[:self.N]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run"); p.add_argument("action", choices=["invert", "filter", "spike", "matrix"])
    p.add_argument("--observable", choices=["dT", "dlnA", "both"], default="dT")
    p.add_argument("--sigma-m", type=float, default=0.01, help="prior standard deviation of dlnV")
    p.add_argument("--lam", type=float, default=0.0, help="weight of the differences between neighbours")
    p.add_argument("--event-term", type=float, default=2.0); p.add_argument("--station-term", type=float, default=1.0)
    p.add_argument("--iters", type=int, default=2000); p.add_argument("--out", required=True)
    p.add_argument("--input"); p.add_argument("--noise", action="store_true"); p.add_argument("--seed", type=int, default=0)
    p.add_argument("--lat", type=float); p.add_argument("--lon", type=float); p.add_argument("--radius", type=float)
    p.add_argument("--par", choices=["Vp", "Vs"], default="Vs")
    a = p.parse_args()
    q = Problem(a.run, a.observable, a.sigma_m, a.lam, a.event_term, a.station_term)
    print(f"{q.nd} data, {q.N} unknowns + {q.M - q.N} event / station terms")
    out = {"bounds": q.bounds}
    if a.action == "invert":
        m, t = q.solve(q.d, iters=a.iters)
        r = q.d - q.forward(m) - q.T @ t
        print(f"variance reduction {100 * (1 - (r @ r) / (q.d @ q.d)):.1f} %, chi2/n {r @ r / q.nd:.2f}")
        out.update(m=m, terms=t, residual=r * q.sigma)
    elif a.action == "filter":
        x = np.load(a.input); assert x.shape == (q.N,), f"{a.input}: {q.N} values expected"
        out.update(m_input=x, m=q.filter(x, a.noise, a.seed, iters=a.iters))
    elif a.action == "spike":
        b = q.bounds; lon = a.lon % 360
        j = np.where((b[:, 0] <= a.radius) & (a.radius < b[:, 1]) & (b[:, 2] <= a.lat) & (a.lat <= b[:, 3]) & (b[:, 4] <= lon) & (lon <= b[:, 5]))[0]
        assert len(j), "no voxel there"
        x = np.zeros(q.N); x[j[0] + (q.nv if a.par == "Vs" else 0)] = 1.0
        out.update(m_input=x, m=q.filter(x, iters=a.iters))    # column of R: how this voxel is smeared
    else:
        out.update(R=q.matrix())
    with h5py.File(a.out, "w") as f:
        for k, v in out.items():
            f[k] = v
    print("->", a.out)
