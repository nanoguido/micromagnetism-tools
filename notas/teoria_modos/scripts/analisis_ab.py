#!/usr/bin/env python3
"""
analisis_ab.py -- resultados en (A, B) para la gaussiana (modelo con curvatura variable en la huella):
frecuencias vs A a B fijo, mapas de estabilidad, Thiele (k_z, Gamma_z, rotacion azimutal) y comparacion
con la estimacion adiabatica local U'' = dE/dH H'' + dE/dDelta Delta''.

Uso: python3 analisis_ab.py --res ../resultados/cluster/res --fig ../figuras --tab ../resultados
"""
import os
import sys
import json
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import modos_solver as MS
from analisis import load_lines, status, internal_modes, MATLAB, MUCOL, THICK

plt.rcParams.update({'font.size': 9, 'legend.fontsize': 7, 'savefig.bbox': 'tight'})


def kappa_derivs(Rb, A, B):
    R0 = Rb + A
    ks0, kp0 = 2 * A / B**2, 1 / R0
    ks2 = -12 * A * (2 * A**2 + B**2) / B**6
    kp2 = -2 * A * (2 * A**2 + 2 * A * Rb - B**2) / (B**4 * R0**2)
    return ks0, kp0, ks2, kp2


def thiele_numbers(o, mat):
    """Thiele: Gamma_z (1/s), rotacion por nm de desplazamiento (Hz/nm), con alpha del material."""
    m = MS.MATERIALS[mat]
    G, Dv, k = abs(o['G']), o['D_vv'], o['k_z']
    al = m['alpha']
    pref = MS.GAMMA / m['Ms']                      # (rad/s)/(J/m^3)
    Gam = pref * al * Dv * k / (G**2 + al**2 * Dv**2)
    R0 = o['Rb'] + o['A']
    frot = pref * G * k / (G**2 + al**2 * Dv**2) / R0 / (2 * np.pi)   # Hz por nm de desplazamiento
    return Gam, frot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--res', required=True)
    ap.add_argument('--fig', required=True)
    ap.add_argument('--tab', required=True)
    ap.add_argument('--fits', default=None, help='resumen_kappa.json con pendientes E(H,Delta)')
    a = ap.parse_args()
    lines = load_lines(a.res, 'lineas_ab')
    fits = json.load(open(a.fits))['pendientes'] if a.fits and os.path.exists(a.fits) else {}
    mats = ['neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv']
    rows = []
    for (m, Rb, B), pts in lines.items():
        for p in pts:
            o = p['obs']
            if 'Rb' not in o:
                continue
            st = status(p)
            r = dict(mat=m, Rb=Rb, B=B, A=o['A'], ks=o.get('ks'), kp=o.get('kp'), st=st, r0=o.get('r0'),
                     ell=o.get('ell'), c2=o.get('c2'), s2=o.get('s2'), E=o.get('E_8piA'), k_z=o.get('k_z'),
                     f_gap=o.get('f_gap'))
            if o.get('k_z') is not None and st == 'estable':
                r['Gamma_z'], r['frot_Hz_per_nm'] = thiele_numbers(o, m)
                # estimacion adiabatica (funcion local E(H, Delta) del barrido de curvatura constante)
                f = fits.get(m, {}).get('E')
                if f:
                    ks0, kp0, ks2, kp2 = kappa_derivs(Rb, o['A'], B)
                    H, Dl = 0.5 * (ks0 + kp0), 0.5 * (kp0 - ks0)
                    H2, D2 = 0.5 * (ks2 + kp2), 0.5 * (kp2 - ks2)
                    EH = f['dH'] + 2 * f['dHH'] * H + f['dHDD'] * Dl**2
                    ED = 2 * f['dDD'] * Dl + 2 * f['dHDD'] * H * Dl
                    E0 = 8 * np.pi * MS.MATERIALS[m]['A'] * 1e18     # J/m^3 nm^2
                    r['k_z_adiab'] = float(E0 * (EH * H2 + ED * D2))
            r['modes'] = [(md['f'], md['mu'], md.get('Gamma'), md.get('w_n'), md.get('w_u'), md.get('w_v'))
                          for md in internal_modes(p)] if st == 'estable' else []
            rows.append(r)
    with open(os.path.join(a.tab, 'tabla_AB.json'), 'w') as f:
        json.dump(rows, f, indent=0, default=float)

    # --- figura: frecuencias vs A a B fijo
    for Rb in (50.0, 100.0):
        Bs = [Rb, 2 * Rb]
        fig, axs = plt.subplots(len(Bs), 3, figsize=(10, 5.6), sharex=True)
        for i, B in enumerate(Bs):
            for j, m in enumerate(['neelA', 'neelB', 'blochB']):
                ax = axs[i, j]
                for mm, ls in ((m, '-'), (m + '_inv', '--')):
                    key = (mm, Rb, B)
                    if key not in lines:
                        continue
                    for p in lines[key]:
                        o = p['obs']
                        if status(p) != 'estable':
                            if 'A' in o:
                                ax.plot(o['A'], 0, 'x', color='0.5', ms=4)
                            continue
                        for md in internal_modes(p):
                            ax.scatter(o['A'], md['f'], s=10, color=MUCOL.get(md['mu'], '0.5'),
                                       marker='o' if ls == '-' else '^', zorder=3)
                    g = [(p['obs']['A'], p['obs']['f_gap']) for p in lines[key] if p['obs'].get('f_gap')]
                    if g:
                        g = np.array(sorted(g))
                        ax.plot(g[:, 0], g[:, 1], 'k' + ls, lw=0.7)
                ax.axvline(0, color='0.7', lw=0.5)
                ax.set_title(f'{MATLAB[m]}, $R_b$={Rb:.0f}, B={B:.0f} nm', fontsize=7)
                if i == len(Bs) - 1:
                    ax.set_xlabel('A (nm)')
                if j == 0:
                    ax.set_ylabel('f (GHz)')
        hs = [plt.Line2D([], [], marker='o', ls='', color=MUCOL[mu], label=fr'$\mu={mu}$') for mu in (0, -1, 2, -2, 3, 4)]
        hs += [plt.Line2D([], [], marker='^', ls='', color='0.4', label='Néel $D<0$')]
        axs[0, -1].legend(handles=hs, fontsize=6)
        fig.tight_layout()
        fig.savefig(os.path.join(a.fig, f'modos_vs_A_Rb{Rb:.0f}.pdf')); plt.close(fig)

    # --- mapas: estado y frecuencia de respiracion en (A/Rb, B/Rb); signo de k_z
    for Rb in (50.0, 100.0):
        fig, axs = plt.subplots(1, len(mats), figsize=(2.6 * len(mats), 2.7), sharey=True)
        for j, m in enumerate(mats):
            ax = axs[j]
            R = [r for r in rows if r['mat'] == m and r['Rb'] == Rb]
            for r in R:
                x, y = r['A'] / Rb, r['B'] / Rb
                if r['st'] != 'estable':
                    ax.plot(x, y, 'x', color='0.6', ms=4)
                    continue
                fb = [md[0] for md in r['modes'] if md[1] == 0]
                c = ax.scatter(x, y, c=[min(fb) if fb else np.nan], cmap='viridis', s=28,
                               vmin=0, vmax=MS.gap_frequency(MS.MATERIALS[m], 0, 0),
                               marker='o' if (r.get('k_z') or 0) > 0 else 's', edgecolors='r' if (r.get('k_z') or 0) < 0 else 'none')
            ax.set_xlabel('$A/R_b$')
            ax.set_title(MATLAB[m], fontsize=7)
        axs[0].set_ylabel('$B/R_b$')
        fig.colorbar(c, ax=axs, label=r'$f_{\mu=0}$ (GHz)', shrink=0.8)
        fig.suptitle(fr'$R_b$={Rb:.0f} nm: círculos $k_z>0$ (centro estable), cuadrados rojos $k_z<0$; x = sin skyrmion estable', fontsize=8)
        fig.savefig(os.path.join(a.fig, f'mapa_AB_Rb{Rb:.0f}.pdf')); plt.close(fig)

    # --- Thiele: k_z vs A (B fijo) numerico vs adiabatico
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9))
    for i, Rb in enumerate((50.0, 100.0)):
        for m, col in zip(['neelA', 'neelB', 'blochB', 'neelA_inv'], ['C0', 'C3', 'C2', 'C1']):
            for B, ls in ((Rb, '-'), (2 * Rb, '--')):
                R = sorted([r for r in rows if r['mat'] == m and r['Rb'] == Rb and r['B'] == B and r['st'] == 'estable'
                            and r.get('k_z') is not None], key=lambda r: r['A'])
                if not R:
                    continue
                A_ = [r['A'] for r in R]
                axs[i].plot(A_, [r['k_z'] * THICK[m] * 1e-9 * 1e-18 / 1e-18 for r in R], ls, color=col, marker='.',
                            label=f'{MATLAB[m]}, B={B:.0f}' if ls == '-' or i == 0 else None)
                if all('k_z_adiab' in r for r in R):
                    axs[i].plot(A_, [r['k_z_adiab'] * THICK[m] * 1e-9 for r in R], ':', color=col)
        axs[i].axhline(0, color='k', lw=0.5)
        axs[i].set_xlabel('A (nm)'); axs[i].set_title(f'$R_b$={Rb:.0f} nm', fontsize=8)
    axs[0].set_ylabel(r'$k_z=U^{\prime\prime}(0)$ (aJ/nm$^2$)')
    axs[0].legend(fontsize=5)
    fig.tight_layout(); fig.savefig(os.path.join(a.fig, 'thiele_kz.pdf')); plt.close(fig)
    print('filas', len(rows))


if __name__ == '__main__':
    main()
