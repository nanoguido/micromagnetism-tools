"""Helicity gamma and fitted (r, w) per depth layer of the shell for the relaxed state."""
import sys
import numpy as np
import s2lib
from scipy.optimize import least_squares
g = sys.argv[1] if len(sys.argv) > 1 else "A0"
geo = s2lib.Geo(g)
d = geo.measure()
s, u = geo.coords(d["zc"], d["phic"])
rho = np.hypot(s, u)
depth = geo.Rz - np.hypot(geo.X, geo.Y)
mn = geo.mn
th = np.arccos(np.clip(mn, -1, 1))
psi = np.arctan2(np.sum(geo.mb * geo.ephi, -1), np.sum(geo.mb * geo.es, -1))
alpha = np.arctan2(u, s)
for k in range(10):
    sel = geo.mask & (rho < 40e-9) & (depth >= k * 1e-9) & (depth < (k + 1) * 1e-9)
    wgt = np.sin(th[sel]) ** 2
    gam = np.angle(np.sum(wgt * np.exp(1j * (psi[sel] - alpha[sel]))))
    fit = least_squares(lambda q: th[sel] - s2lib.theta_ansatz(rho[sel], q[0]*1e-9, q[1]*1e-9), [12, 7])
    print(f"depth {k}-{k+1} nm: N={sel.sum():6d} gamma={gam:+.3f} ({np.degrees(gam):+.1f} deg) r={fit.x[0]:.2f} w={fit.x[1]:.2f}")
