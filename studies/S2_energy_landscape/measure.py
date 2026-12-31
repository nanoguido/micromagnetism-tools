"""Measure centre, helicity and (r, w) of the relaxed skyrmions. Usage: measure.py [geom ...]"""
import sys
import numpy as np
import s2lib

for g in (sys.argv[1:] or ["A0", "Ap10", "Ap20"]):
    geo = s2lib.Geo(g)
    d = geo.measure()
    print(g, " ".join(f"{k}={v*1e9:.3f}nm" if k in ("zc", "r_fit", "w_fit", "r_s", "r_u", "r_area") else
                      f"{k}={v:.4g}" for k, v in d.items()), flush=True)
