"""Reference field from emg3d (3-D finite volumes, Werthmueller et al. 2019), for compare_emg3d.jl.
Box of 128^3 cells with perfectly conducting walls, sea over rock on a plane tilted in x-z, vertical dipole in the rock.
A and Psi of 3DinductionAPsiFreq are deduced from E on the same staggered grid: -lap A = curl curl E (exact discrete
solution, A_t = 0 and d_n A_n = 0 on the walls, so div A = 0), then grad Psi = E - A.
    python emg3d_reference.py <tilt in degrees> <arith|harm> <output> [cells per side, 128] [sea/rock ratio, 320]
"""
import sys, numpy as np, emg3d
from scipy.fft import dctn, dct, dst, idct, idst
tilt, mean, out = np.deg2rad(float(sys.argv[1])), sys.argv[2], sys.argv[3]
n = int(sys.argv[4]) if len(sys.argv) > 4 else 128; C = float(sys.argv[5]) if len(sys.argv) > 5 else 320.0
h = 128/n; M_ROCK = 1e-4                                     # omega mu0 sigma of the rock, per unit length squared
omega = 2*np.pi; mu0 = 4e-7*np.pi; sig = M_ROCK/(omega*mu0)
nv = np.array([-np.sin(tilt), np.cos(tilt)]); d0 = nv @ np.array([64.0, 66.0 if tilt == 0 else 65.3])      # flat: on cell faces
s = 16; t = (np.arange(n*s) + 0.5)*h/s                       # fraction of sea in each (x, z) cell
sea = (nv[0]*t[:, None] + nv[1]*t[None, :] > d0).reshape(n, s, n, s).mean(axis=(1, 3))
c = sea*C + 1 - sea if mean == 'arith' else 1/(sea/C + 1 - sea)
grid = emg3d.TensorMesh([np.full(n, h)]*3, (0, 0, 0)); cond = np.repeat((sig*c)[:, None, :], n, axis=1)
model = emg3d.Model(grid, property_x=cond, mapping='Conductivity')
src = emg3d.get_source_field(grid, (56, 60, 8, 0, 90), frequency=1.0)
e = emg3d.solve(model, src, tol=1e-9, verb=1, sslsolver=True, semicoarsening=True, linerelaxation=True)
Ex, Ey, Ez = (np.array(f) for f in (e.fx, e.fy, e.fz)); D = lambda f, a: np.diff(f, axis=a)/h
scale = 1e-4/sig; Ex, Ey, Ez = Ex/scale, Ey/scale, Ez/scale
Hx, Hy, Hz = D(Ez, 1) - D(Ey, 2), D(Ex, 2) - D(Ez, 0), D(Ey, 0) - D(Ex, 1); I = slice(1, -1)
b = [np.zeros_like(Ex), np.zeros_like(Ey), np.zeros_like(Ez)]
b[0][:, I, I] = (D(Hz, 1)[:, :, I] - D(Hy, 2)[:, I, :]); b[1][I, :, I] = (D(Hx, 2)[I, :, :] - D(Hz, 0)[:, :, I]); b[2][I, I, :] = (D(Hy, 0)[:, I, :] - D(Hx, 1)[I, :, :])
# sign of the time factor and residual, away from the source
me = M_ROCK*np.repeat(((c + np.roll(c, 1, axis=0))/2)[:, None, :], n, axis=1)[1:, 1:, :]; zi = slice(n//4, 3*n//4)
r = {sg: abs(b[2][I, I, :] + sg*1j*me*Ez[I, I, :])[:, :, zi].max()/abs(me*Ez[I, I, :])[:, :, zi].max() for sg in (1, -1)}
print('residual with +i, -i:', r); conj = r[-1] < r[1]
lam = 2 - 2*np.cos(np.pi*np.arange(n)/n)
def poisson(f, d):                                           # component along axis d: cosine along d, sine along the others
    core = f[tuple(slice(None) if a == d else I for a in range(3))]
    for a in range(3): core = dct(core, 2, axis=a, norm='ortho') if a == d else dst(core, 1, axis=a, norm='ortho')
    L = [lam if a == d else lam[1:] for a in range(3)]; core = core*h*h/(L[0][:, None, None] + L[1][None, :, None] + L[2][None, None, :])
    for a in range(3): core = idct(core, 2, axis=a, norm='ortho') if a == d else idst(core, 1, axis=a, norm='ortho')
    g = np.zeros_like(f); g[tuple(slice(None) if a == d else I for a in range(3))] = core; return g
A = [poisson(b[d], d) for d in range(3)]; E = [Ex, Ey, Ez]; G = [E[d] - A[d] for d in range(3)]
psi = np.concatenate([np.zeros((1, n+1, n+1)), np.cumsum(G[0]*h, axis=0)])
print('grad Psi closes: %.1e %.1e' % (abs(D(psi, 1) - G[1]).max(), abs(D(psi, 2) - G[2]).max()), ' max |A| %.2e |E| %.2e' % (abs(A[2]).max(), 1))
def nodal(f, d):                                             # edge centres -> nodes, 4 points
    g = np.moveaxis(f, d, 0); r = np.zeros((n+1,) + g.shape[1:], complex); r[2:-2] = (-g[:-3] + 9*g[1:-2] + 9*g[2:-1] - g[3:])/16
    return np.moveaxis(r, 0, d)
F = np.stack([nodal(A[d], d) for d in range(3)] + [psi]); F = F.conj() if conj else F
F.astype(np.complex128).ravel(order='C').tofile(out); print('written', F.shape, 'iterations info', getattr(e, 'info', ''))
