#!/usr/bin/env python3
"""Curvas universales del film plano (modelo de Kravchuk 2018): R_s(delta)/l, E(delta)/E_BP y
omega_mu(delta)/Omega0 de los modos localizados, con el EVP radial 1D (radial1d.py).
Con la parte isotropa de la curvatura (D_eff, K_c) dan una prediccion semi-analitica de los picos:
  f_mu(H) ~ (2 gamma K_c / 2pi Ms) * w_mu(delta_eff),  delta_eff = pi D_eff / (4 sqrt(A K_c))."""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import radial1d as R1
out = []
for delta in np.r_[np.arange(0.30, 0.90, 0.05), np.arange(0.90, 0.985, 0.02)]:
    d = delta * 4 / np.pi
    Rs_est = delta / np.sqrt(1 - delta**2)
    Rmax = Rs_est + 25.0
    N = int(min(900, max(400, Rmax / 0.05)))
    ev, Rs, E = R1.kravchuk_evp(d, mus=(-3, -2, -1, 0, 2, 3, 4), Rmax=Rmax, N=N)
    rec = dict(delta=float(delta), d=float(d), Rs=float(Rs), E=float(E))
    for mu, v in ev.items():
        v = [x for x in v if x > 1e-3]
        if mu == -1:   # descartar el companero del modo cero
            v = [x for x in v if x > 0.02]
        rec[f'w{mu}'] = float(min(v)) if v else None
    out.append(rec)
    print(json.dumps(rec), flush=True)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'resultados', 'curvas_universales.json'), 'w'), indent=1)
