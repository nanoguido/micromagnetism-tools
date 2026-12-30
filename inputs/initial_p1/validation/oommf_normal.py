#!/usr/bin/env python3
"""Normal (eje de anisotropía) tal como lo define SIMU_P1.py (OOMMF), incluido su
`tangente`, que usa 2*sech(...) donde la derivada exacta tiene sech(...)**2:
  u = (x/ρ, y/ρ, -tan) / |...|,  tan = amp δ [2 sech(a+δz) - 2 sech(a-δz)]
Escribe un OVF2 binario (float32) en la malla centrada de mumax3, para ext_NormalFromFile.
Uso: oommf_normal.py --P 16 --E 400 --nxy 100 --nz 600 -o normal_oommf.ovf  (nm, celda 1 nm)
"""
import argparse
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--P", type=float, required=True); p.add_argument("--E", type=float, required=True)
p.add_argument("--a", type=float, default=-1.0); p.add_argument("--h0", type=float, default=-0.6)
p.add_argument("--nxy", type=int, required=True); p.add_argument("--nz", type=int, required=True)
p.add_argument("-o", required=True)
g = p.parse_args()
a, h0 = g.a, g.h0
amp = -g.P / (2 * np.tanh(a))
delta = (2 / g.E) * np.arccosh((2 * np.sinh(2 * a) - h0 * np.cosh(2 * a)) / h0)
sech = lambda x: 1 / np.cosh(x)
x = (np.arange(g.nxy) - 0.5 * (g.nxy - 1)); z = (np.arange(g.nz) - 0.5 * (g.nz - 1))
Z, Y, X = np.meshgrid(z, x, x, indexing="ij")
rho = np.hypot(X, Y); rho[rho == 0] = np.inf
tan = amp * delta * (-(sech(a - delta * Z)) * 2 + (sech(a + delta * Z)) * 2)   # tal cual SIMU_P1
u = np.stack([X / rho, Y / rho, -tan], axis=-1)
u /= np.linalg.norm(u, axis=-1, keepdims=True)
c = 1e-9
hdr = f"""# OOMMF OVF 2.0
# Segment count: 1
# Begin: Segment
# Begin: Header
# Title: normal_oommf
# meshtype: rectangular
# meshunit: m
# xmin: {-g.nxy*c/2:e}
# ymin: {-g.nxy*c/2:e}
# zmin: {-g.nz*c/2:e}
# xmax: {g.nxy*c/2:e}
# ymax: {g.nxy*c/2:e}
# zmax: {g.nz*c/2:e}
# valuedim: 3
# valuelabels: nx ny nz
# valueunits: 1 1 1
# xbase: {c/2:e}
# ybase: {c/2:e}
# zbase: {c/2:e}
# xnodes: {g.nxy}
# ynodes: {g.nxy}
# znodes: {g.nz}
# xstepsize: {c:e}
# ystepsize: {c:e}
# zstepsize: {c:e}
# End: Header
# Begin: Data Binary 4
"""
with open(g.o, "wb") as f:
    f.write(hdr.encode())
    f.write(np.array([1234567.0], "<f4").tobytes())
    f.write(u.astype("<f4").tobytes())
    f.write(b"\n# End: Data Binary 4\n# End: Segment\n")
print(g.o, "max|tan| =", np.abs(tan).max())
