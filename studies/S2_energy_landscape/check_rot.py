"""Check of the rotated ansatz: skyrmion at phi = 45 deg, relaxed one erased."""
import sys
import numpy as np
import s2lib
g = sys.argv[1] if len(sys.argv) > 1 else "A0"
geo = s2lib.Geo(g, box_y=125, x_min=-1e-9)
d = geo.measure()
m, rho = geo.ansatz(d["r_fit"], d["w_fit"], d["gamma"], d["zc"], np.radians(45), gslope=d["gslope"], clear=(d["zc"], d["phic"]))
mb = m[geo.sl].astype(float)
q = geo.measure(mb)
print("relaxed:", round(d["r_fit"]*1e9, 2), round(d["w_fit"]*1e9, 2), round(d["gamma"], 3), "phi", np.degrees(d["phic"]))
print("rotated:", round(q["r_fit"]*1e9, 2), round(q["w_fit"]*1e9, 2), round(q["gamma"], 3), "phi", round(np.degrees(q["phic"]), 2), "ncore", q["ncore"], "rms", round(q["rms"], 4))
mn = np.sum(mb * geo.nv, -1)
print("min m.n near old site (phi<20deg):", mn[geo.mask & (np.abs(geo.phi) < np.radians(20))].min())
