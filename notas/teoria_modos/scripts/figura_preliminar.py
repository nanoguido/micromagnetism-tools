#!/usr/bin/env python3
"""Figuras preliminares: curvas universales del film plano (EVP 1D) y prediccion semi-analitica
(parte isotropa: D_eff, K_c; sin Delta ni metrica) de r_s y f_respiracion vs kappa_s."""
import os, json, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import modos_solver as MS
H0 = os.path.dirname(os.path.abspath(__file__))
rec = [json.loads(l) for l in open(os.path.join(H0, '..', 'resultados', 'curvas_universales.log')) if l.startswith('{')]
dl = np.array([r['delta'] for r in rec]); Rs = np.array([r['Rs'] for r in rec])
w0 = np.array([r['w0'] for r in rec])
wm1 = np.array([r['w-1'] if (r['w-1'] and r['delta'] >= 0.575) else np.nan for r in rec])
wm1art = np.array([r['w-1'] if (r['w-1'] and r['delta'] < 0.575) else np.nan for r in rec])
w2 = np.array([r['w2'] if r['w2'] else np.nan for r in rec])
plt.rcParams.update({'font.size': 9})
fig, ax = plt.subplots(1, 3, figsize=(10, 3.0))
ax[0].plot(dl, Rs, 'k.-'); ax[0].plot([0.95], [3.51], 'r*', label='Kravchuk 2018: $R_s(0.95)=3.51\\ell$')
ax[0].set_xlabel('$\\delta=\\pi d/4$'); ax[0].set_ylabel('$R_s/\\ell$'); ax[0].legend(fontsize=6)
ax[1].plot(dl, w0, 'C0.-', label='$\\mu=0$ (respiración)')
ax[1].plot(dl, wm1, 'C3.-', label='$\\mu=-1$ (CCW)')
ax[1].plot(dl, wm1art, 'C3x', label='$\\mu=-1$: artefacto (modo cero no resuelto)')
ax[1].plot(dl, w2, 'C2.-', label='$\\mu=2$')
ax[1].axhline(1, color='k', lw=0.6); ax[1].set_xlabel('$\\delta$'); ax[1].set_ylabel('$\\omega/\\Omega_0$')
ax[1].set_ylim(0, 1.05); ax[1].legend(fontsize=6)
ok = np.isfinite(w0)
for key, col in [('neelA', 'C0'), ('neelB', 'C3'), ('blochB', 'C2'), ('neelA_inv', 'C0'), ('neelB_inv', 'C3')]:
    m = MS.MATERIALS[key]; A = m['A'] * 1e18; D = m['D'] * 1e9; K = m['K']
    for R0, ls in ((100.0, '-'), (50.0, '--')):
        kp = 1 / R0; ks = np.linspace(-kp, kp, 81)
        H = (ks + kp) / 2; Dl = (kp - ks) / 2
        if m['dmi'] == 'int':
            De = D + 2 * A * H; Kc = K - 2 * D * H - A * (H**2 + Dl**2)
        else:
            De = np.sqrt(D**2 + 4 * A**2 * H**2); Kc = K - A * (H**2 + Dl**2)
        de = np.pi * np.abs(De) / (4 * np.sqrt(A * Kc))
        W0 = MS.GAMMA * 2 * Kc / m['Ms'] / (2 * np.pi * 1e9)
        f = W0 * np.interp(de, dl[ok], w0[ok], left=np.nan, right=np.nan)
        lab = (MS.MATERIALS[key].get('label', key) if R0 == 100 else None)
        ax[2].plot(ks * R0, f, ls, color=col, alpha=0.5 if 'inv' in key else 1, label=lab)
ax[2].set_xlabel('$\\kappa_s/\\kappa_\\varphi$'); ax[2].set_ylabel('$f_{\\mu=0}$ (GHz), aprox. isótropa')
ax[2].legend(fontsize=5); ax[2].set_title('— $R_0$=100 nm, -- $R_0$=50 nm', fontsize=7)
fig.tight_layout(); fig.savefig(os.path.join(H0, '..', 'figuras', 'curvas_universales_preliminar.pdf'))
