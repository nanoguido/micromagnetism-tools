"""Sanity check: ansatz at the fitted (r, w, gamma) vs the relaxed state; generation timing."""
import sys, time
import numpy as np
import s2lib
g = sys.argv[1] if len(sys.argv) > 1 else "A0"
geo = s2lib.Geo(g)
d = geo.measure()
print("gamma", d["gamma"], "gslope rad/nm", d["gslope"]*1e-9)
t0 = time.time()
m, rho = geo.ansatz(d["r_fit"], d["w_fit"], d["gamma"], d["zc"], d["phic"], gslope=d["gslope"])
t1 = time.time()
mb = m[geo.sl].astype(float)
diff = np.linalg.norm(mb - geo.mb, axis=-1)
for R in (15e-9, 30e-9, 45e-9, 60e-9, 80e-9):
    sel = geo.mask & (rho < R)
    print(f"rho<{R*1e9:.0f} nm: rms|dm| = {np.sqrt(np.mean(diff[sel]**2)):.4f}, max {diff[sel].max():.4f}, N={sel.sum()}")
print("outside 60 nm identical:", np.abs(diff[geo.mask & (rho > 60e-9)]).max())
d2 = geo.measure(mb)
print("re-measured ansatz:", {k: round(v*1e9, 3) if k in ("r_fit", "w_fit", "r_s", "r_u") else round(v, 4) for k, v in d2.items()})
print(f"ansatz time {t1-t0:.1f} s")
t2 = time.time(); geo.write("/dev/shm/s2test.ovf" if False else "tmp_test.ovf", m); print(f"write {time.time()-t2:.1f} s")
