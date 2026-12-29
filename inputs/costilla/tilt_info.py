"""Tamaño del skyrmion en un film inclinado: celdas con m·n < 0 y radio equivalente."""
import sys, os, numpy as np
sys.path.insert(0, os.path.expanduser("~/micromagnetism/tools"))
from skyrmion_info import read_ovf
for d in sys.argv[1:]:
    r = read_ovf(os.path.join(d, "input.out", "mn_relaxed.ovf"))
    a = max((np.asarray(x) for x in r if isinstance(x, np.ndarray)), key=lambda x: x.size)
    mn = a[..., 0] if a.ndim == 4 else a
    N = int((mn < -1e-6).sum()); c3 = 0.125 if "c05" in d else 1.0
    print(f"{os.path.basename(d)}: celdas m·n<0 = {N:6d}  r_eq(4 nm) = {np.sqrt(N * c3 / 4 / np.pi):5.2f} nm  min = {mn.min():+.3f}")
