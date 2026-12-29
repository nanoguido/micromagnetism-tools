#!/usr/bin/env python3
"""Figura de geometria: perfiles R(z) y mapa (A,B) -> (kappa_s, kappa_phi) en el centro."""
import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figuras')
plt.rcParams.update({'font.size': 9})
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
z = np.linspace(-150, 150, 600)
for A, B, c in [(15, 40, 'C3'), (-15, 40, 'C0'), (15, 100, 'C1'), (-15, 100, 'C9')]:
    R = 50 + A * np.exp(-(z / B)**2)
    ax[0].plot(z, R, color=c, label=f'A={A:+d}, B={B} nm')
    ax[0].plot(z, -R, color=c)
ax[0].axhline(0, color='0.7', lw=0.5)
ax[0].set_xlabel('z (nm)'); ax[0].set_ylabel('R(z) (nm)'); ax[0].legend(fontsize=6, loc='center right')
ax[0].set_title(r'$R(z)=R_b+A\,e^{-(z/B)^2}$, $R_b=50$ nm', fontsize=8)
ks = np.linspace(-0.06, 0.06, 3)
for Rb, mk in [(50, 'o'), (100, 's')]:
    for Bf, col in zip([0.5, 1, 2, 4], ['C0', 'C1', 'C2', 'C3']):
        Aa = Rb * np.linspace(-0.5, 1.0, 31)
        B = Bf * Rb
        ax[1].plot(2 * Aa / B**2 * 1e3, 1 / (Rb + Aa) * 1e3, mk + '-', ms=2, lw=0.7, color=col,
                   label=f'$R_b$={Rb}, B={Bf:g}$R_b$')
kpp = np.linspace(0, 0.045, 10)
ax[1].plot(kpp * 1e3, kpp * 1e3, 'k--', lw=0.8, label=r'$\Delta=0$ (umbílico)')
ax[1].plot(-kpp * 1e3, kpp * 1e3, 'k:', lw=0.8, label=r'$H=0$')
ax[1].axvline(0, color='k', lw=0.5)
ax[1].set_xlim(-80, 80); ax[1].set_ylim(0, 45)
ax[1].set_xlabel(r'$\kappa_s=2A/B^2$ ($10^{-3}$ nm$^{-1}$)'); ax[1].set_ylabel(r'$\kappa_\varphi=1/R_0$ ($10^{-3}$ nm$^{-1}$)')
ax[1].legend(fontsize=5, ncol=2, loc='upper left')
ax[1].text(40, 3, 'bulto', ha='center'); ax[1].text(-40, 3, 'cuello', ha='center')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'geometria.pdf'))
