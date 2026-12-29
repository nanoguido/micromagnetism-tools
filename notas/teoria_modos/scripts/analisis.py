#!/usr/bin/env python3
"""
analisis.py -- lee los resultados del cluster (res/lineas, res/lineas_ab, res/validacion.json,
res/convergencia.json) y produce tablas (json/csv) y figuras para el reporte.

Uso: python3 analisis.py --res ../resultados/cluster/res --fig ../figuras --tab ../resultados
"""
import os
import sys
import json
import glob
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import modos_solver as MS

plt.rcParams.update({'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 7, 'figure.dpi': 150,
                     'savefig.bbox': 'tight'})
MATLAB = {'neelA': 'Néel A (Pt/Co/AlOx), $D>0$', 'neelB': 'Néel B (Pt/Co/MgO), $D>0$',
          'blochB': 'Bloch (gemelo de B)', 'neelA_inv': 'Néel A, $D<0$', 'neelB_inv': 'Néel B, $D<0$'}
THICK = {'neelA': 1.5, 'neelA_inv': 1.5, 'neelB': 1.06, 'neelB_inv': 1.06, 'blochB': 1.06}   # nm
KT300 = 1.380649e-23 * 300
MUCOL = {0: 'C0', 1: 'k', -1: 'C3', 2: 'C2', -2: 'C8', 3: 'C1', -3: 'C9', 4: 'C4', -4: 'C6', 5: 'C5', 6: 'C7'}
TRANS_F = 0.1   # GHz: por debajo, sector traslacional (no resuelto por el solver local; ver Thiele)


def load_lines(res, sub='lineas'):
    data = {}
    for fn in sorted(glob.glob(os.path.join(res, sub, '*.json'))):
        d = json.load(open(fn))
        if sub == 'lineas':
            key = (d['mat'], round(d['kp'], 5), bool(d['metric']))
            pts = sorted(d['points'].values(), key=lambda p: p['obs'].get('ks', 0))
        else:
            key = (d['mat'], d['Rb'], d['B'])
            pts = sorted(d['points'].values(), key=lambda p: p['obs'].get('A', 0))
        for p in pts:
            p['_K'] = MS.MATERIALS[d['mat']]['K']
        data[key] = pts
    return data


def internal_modes(p):
    return [m for m in p['modes'] if m['f'] > TRANS_F and m['f'] < p['obs']['f_gap'] and m['loc'] > 0.5]


def status(p):
    o = p['obs']
    if not o.get('exists'):
        return 'sin skyrmion'
    # Criterio de confinamiento revisado (v1): el piso de ruido del torque de L-BFGS es ~1e2-2e3 J/m^3
    # para estados bien relajados (que coinciden con el 1D), y >~1e5 J/m^3 para estados que no convergen.
    # El umbral 2e-3 K usado en el cluster clasificaba mal parte de los primeros; se usa 2e-2 K.
    K = p.get('_K', None)
    tol = 2e-2 * K if K else 1e4
    conf = o['r0'] < 0.35 * o.get('Rdom', 1e9) and o['torque'] < tol
    if not conf:
        return 'expandido'
    if o.get('unstable_eigs'):
        return 'inestable'
    return 'estable'


def stability_limits(pts):
    """Intervalos de ks con skyrmion estable y confinado (lista de [ks_min, ks_max])."""
    ks = np.array([p['obs']['ks'] for p in pts])
    ok = np.array([status(p) == 'estable' for p in pts])
    out, cur = [], None
    for k, s in zip(ks, ok):
        if s and cur is None:
            cur = [k, k]
        elif s:
            cur[1] = k
        elif cur is not None:
            out.append(cur); cur = None
    if cur is not None:
        out.append(cur)
    return out


def mode_table(pts):
    rows = []
    for p in pts:
        o = p['obs']
        for m in internal_modes(p):
            rows.append(dict(ks=o['ks'], kp=o.get('kp'), A=o.get('A'), f=m['f'], mu=m['mu'], loc=m['loc'],
                             Gamma=m.get('Gamma', np.nan), w_n=m.get('w_n', np.nan), w_u=m.get('w_u', np.nan),
                             w_v=m.get('w_v', np.nan), st=status(p)))
    return rows


# ----------------------------------------------------------------------------- figuras
def fig_validation(val, figdir):
    fl = val['flat']
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    dl = [x['delta'] for x in fl]
    ax[0].plot(dl, [x['Rs1d'] for x in fl], 'k-', label='1D (Kravchuk 2018, Ec. 3)')
    ax[0].plot(dl, [x['Rs2d'] for x in fl], 'o', mfc='none', label='2D polar (este trabajo)')
    ax[0].plot([0.95], [3.51], 'r*', ms=9, label=r'$R_s(\delta=0.95)=3.51\,\ell$ [Kravchuk]')
    ax[0].set_xlabel(r'$\delta=d/d_0$'); ax[0].set_ylabel(r'$R_s/\ell$'); ax[0].legend()
    for mu in (0, -1, 2, 3, -2):
        y1 = [min(x['modes1d'].get(str(mu), x['modes1d'].get(mu, [np.nan])) or [np.nan]) if mu != -1 else
              (max(x['modes1d'].get(str(mu), [np.nan]) or [np.nan])) for x in fl]
        y2 = []
        for x in fl:
            c = [m['f'] for m in x['modes2d'] if m['mu'] == mu and m['f'] > 0.005 and m['loc'] > 0.5]
            y2.append(min(c) if c else np.nan)
        ax[1].plot(dl, y1, '-', color=MUCOL[mu], label=fr'$\mu={mu}$ (1D)')
        ax[1].plot(dl, y2, 'o', mfc='none', color=MUCOL[mu])
    dd = np.linspace(0.5, 0.97, 50)
    ax[1].plot(dd, (1 - dd**2) / dd, 'k:', lw=0.8, label=r'$(1-\delta^2)/\delta$')
    ax[1].set_xlabel(r'$\delta$'); ax[1].set_ylabel(r'$\omega/\Omega_0$'); ax[1].set_ylim(0, 1.02)
    ax[1].legend(ncol=2)
    fig.savefig(os.path.join(figdir, 'validacion_plano.pdf')); plt.close(fig)


def fig_equilibrium(lines, kps, figdir, mats=('neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv')):
    fig, axs = plt.subplots(3, len(kps), figsize=(3.4 * len(kps), 7.0), sharex=True)
    for j, kp in enumerate(kps):
        for m in mats:
            key = (m, round(kp, 5), True)
            if key not in lines:
                continue
            pts = [p for p in lines[key] if status(p) in ('estable',)]
            ks = np.array([p['obs']['ks'] for p in pts])
            col = {'neelA': 'C0', 'neelB': 'C3', 'blochB': 'C2', 'neelA_inv': 'C0', 'neelB_inv': 'C3'}[m]
            ls = '--' if 'inv' in m else '-'
            axs[0, j].plot(ks * 1e3, [p['obs']['r0'] for p in pts], ls, color=col, marker='.', label=MATLAB[m])
            sgn = np.array([np.sign(p['obs']['c2']) if abs(p['obs']['c2']) > abs(p['obs']['s2']) else 0 for p in pts])
            axs[1, j].plot(ks * 1e3, [p['obs']['ell'] for p in pts], ls, color=col, marker='.')
            axs[2, j].plot(ks * 1e3, [p['obs']['E_8piA'] for p in pts], ls, color=col, marker='.')
            # marcar puntos perdidos
            bad = [p for p in lines[key] if status(p) != 'estable']
            for p in bad:
                axs[0, j].plot(p['obs']['ks'] * 1e3, 0, 'x', color=col, ms=4)
        axs[0, j].set_title(fr'$\kappa_\varphi={kp*1e3:.1f}\,\mu$m$^{{-1}}$ ($R_0={1/kp if kp else np.inf:.0f}$ nm)')
        axs[2, j].set_xlabel(r'$\kappa_s$ (10$^{-3}$ nm$^{-1}$)')
        for i in range(3):
            axs[i, j].axvline(-kp * 1e3, color='0.6', lw=0.6, ls=':')
            axs[i, j].axvline(kp * 1e3, color='0.6', lw=0.6, ls=':')
    axs[0, 0].set_ylabel(r'$r_0$ (nm)'); axs[1, 0].set_ylabel(r'elipticidad $|r_2|/r_0$')
    axs[2, 0].set_ylabel(r'$E_{sk}/(8\pi A d)$')
    axs[0, 0].legend(fontsize=6)
    fig.savefig(os.path.join(figdir, 'equilibrio_vs_ks.pdf')); plt.close(fig)


def fig_modes(lines, kps, figdir, mats=('neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv')):
    for m in mats:
        fig, axs = plt.subplots(1, len(kps), figsize=(3.4 * len(kps), 2.9), sharey=True)
        for j, kp in enumerate(kps):
            key = (m, round(kp, 5), True)
            if key not in lines:
                continue
            pts = lines[key]
            ks_ok = [p['obs']['ks'] for p in pts if status(p) == 'estable']
            gap = [(p['obs']['ks'], p['obs']['f_gap']) for p in pts]
            g = np.array(gap)
            axs[j].plot(g[:, 0] * 1e3, g[:, 1], 'k-', lw=0.8, label='borde del continuo')
            for p in pts:
                if status(p) != 'estable':
                    continue
                for md in internal_modes(p):
                    s = 6 + 30 * min(1.0, np.sqrt(max(md.get('w_n', 0), 0) / 1e6)) if 'w_n' in md else 8
                    axs[j].scatter(p['obs']['ks'] * 1e3, md['f'], s=8, color=MUCOL.get(md['mu'], '0.5'),
                                   zorder=3)
            if ks_ok:
                axs[j].axvspan(min(ks_ok) * 1e3, max(ks_ok) * 1e3, color='0.95', zorder=0)
            axs[j].axvline(0, color='0.7', lw=0.5)
            axs[j].set_title(fr'{MATLAB[m]}, $R_0={1/kp if kp else np.inf:.0f}$ nm', fontsize=8)
            axs[j].set_xlabel(r'$\kappa_s$ (10$^{-3}$ nm$^{-1}$)')
        axs[0].set_ylabel('f (GHz)')
        hs = [plt.Line2D([], [], marker='o', ls='', color=MUCOL[mu], label=fr'$\mu={mu}$') for mu in (0, -1, 2, -2, 3, 4)]
        axs[-1].legend(handles=hs, fontsize=6, loc='upper right')
        fig.savefig(os.path.join(figdir, f'modos_vs_ks_{m}.pdf')); plt.close(fig)


def fig_spectra(res, lines, kps, figdir, mats=('neelA', 'neelB', 'blochB')):
    for drive in ('n', 'u', 'v'):
        fig, axs = plt.subplots(len(mats), len(kps), figsize=(3.3 * len(kps), 2.4 * len(mats)), squeeze=False)
        for i, m in enumerate(mats):
            for j, kp in enumerate(kps):
                key = (m, round(kp, 5), True)
                if key not in lines:
                    continue
                kss, specs, fg = [], [], None
                for p in lines[key]:
                    o = p['obs']
                    tag = f'{m}_kp{kp:.4f}_ks{o["ks"]:+.4f}_met'
                    fn = os.path.join(res, 'espectros', tag + '.npz')
                    if status(p) != 'estable' or not os.path.exists(fn):
                        continue
                    z = np.load(fn)
                    if fg is None:
                        fmax = 1.1 * max(pp['obs']['f_gap'] for pp in lines[key] if pp['obs'].get('f_gap'))
                        fg = np.linspace(0, fmax, 600)
                    kss.append(o['ks'])
                    specs.append(np.interp(fg, z['f'], z[drive], right=0))
                if not kss:
                    continue
                S = np.array(specs)
                S = np.clip(S, 0, None)
                S = S / S.max(axis=1, keepdims=True)
                kss = np.array(kss)
                dk = 0.005
                ext = [(kss.min() - dk / 2) * 1e3, (kss.max() + dk / 2) * 1e3, 0, fg[-1]]
                axs[i, j].imshow(S.T, origin='lower', aspect='auto', extent=ext, cmap='magma',
                                 norm=LogNorm(1e-3, 1), interpolation='nearest')
                g = np.array([(p['obs']['ks'], p['obs']['f_gap']) for p in lines[key] if p['obs'].get('f_gap')])
                axs[i, j].plot(g[:, 0] * 1e3, g[:, 1], 'c-', lw=0.7)
                axs[i, j].set_xlim(ext[0], ext[1]); axs[i, j].set_ylim(0, fg[-1])
                axs[i, j].set_title(fr'{MATLAB[m]}, $R_0={1/kp:.0f}$ nm', fontsize=7)
                axs[i, j].set_xlabel(r'$\kappa_s$ (10$^{-3}$ nm$^{-1}$)')
                axs[i, j].set_ylabel('f (GHz)')
        fig.suptitle({'n': 'excitación uniforme normal a la superficie (local)',
                      'u': r'excitación tangente azimutal $e_\varphi$', 'v': r'excitación tangente axial $e_s$'}[drive],
                     fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(figdir, f'espectro_{drive}.pdf')); fig.savefig(os.path.join(figdir, f'espectro_{drive}.png'), dpi=200)
        plt.close(fig)


def fit_slopes(lines, mats=('neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv'), kmax=0.0101):
    """Ajuste local f_mu(H, Delta) = f0 + aH H + bHH H^2 + bDD Delta^2 y E, r0 idem."""
    out = {}
    for m in mats:
        rows = {}
        for (mm, kp, met), pts in lines.items():
            if mm != m or not met or kp > kmax:
                continue
            for p in pts:
                o = p['obs']
                if status(p) != 'estable' or abs(o['ks']) > kmax:
                    continue
                for md in internal_modes(p):
                    rows.setdefault(('f', md['mu']), []).append((o['H'], o['Delta'], md['f']))
                rows.setdefault(('E', None), []).append((o['H'], o['Delta'], o['E_8piA']))
                rows.setdefault(('r0', None), []).append((o['H'], o['Delta'], o['r0']))
                rows.setdefault(('ell', None), []).append((o['H'], o['Delta'], o['ell']))
        res = {}
        for (q, mu), v in rows.items():
            v = np.array(v)
            if len(v) < 8:
                continue
            Hh, Dd, y = v.T
            X = np.c_[np.ones_like(Hh), Hh, Hh**2, Dd**2, Hh * Dd**2]
            if q == 'ell':
                X = np.c_[np.abs(Dd), Hh * np.abs(Dd)]
            c, *_ = np.linalg.lstsq(X, y, rcond=None)
            rms = float(np.sqrt(np.mean((X @ c - y)**2)))
            names = ['c_D', 'c_HD'] if q == 'ell' else ['y0', 'dH', 'dHH', 'dDD', 'dHDD']
            res[f'{q}' + ('' if mu is None else f'_mu{mu}')] = dict(zip(names, map(float, c)), rms=rms, n=len(v))
        out[m] = res
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--res', required=True)
    ap.add_argument('--fig', required=True)
    ap.add_argument('--tab', required=True)
    a = ap.parse_args()
    os.makedirs(a.fig, exist_ok=True)
    lines = load_lines(a.res, 'lineas')
    summ = {}
    # limites de estabilidad y valores planos
    lim = {}
    for (m, kp, met), pts in sorted(lines.items()):
        lim[f'{m}|{kp:.5f}|{"met" if met else "flat"}'] = [[float(x) for x in iv] for iv in stability_limits(pts)]
    summ['limites'] = lim
    summ['pendientes'] = fit_slopes(lines)
    # tabla plana (kappa = 0)
    flat = {}
    for m in ('neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv'):
        pts = lines.get((m, 0.0, True))
        if not pts:
            continue
        p = min(pts, key=lambda p: abs(p['obs']['ks']))
        o = p['obs']
        flat[m] = dict(r0=o['r0'], E_8piA=o['E_8piA'], f_gap=o['f_gap'],
                       barrier_kT=(1 - o['E_8piA']) * 8 * np.pi * MS.MATERIALS[m]['A'] * THICK[m] * 1e-9 / KT300,
                       modes=[(md['f'], md['mu'], md.get('Gamma')) for md in internal_modes(p)])
    summ['plano'] = flat
    # tablas por punto
    import csv
    with open(os.path.join(a.tab, 'tabla_kappa.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['mat', 'metric', 'kp', 'ks', 'H', 'Delta', 'K', 'estado', 'r0', 'ell', 'c2', 's2', 'psi',
                    'E_8piA', 'f_gap', 'modos(f:mu:Gamma:w_n:w_u:w_v)'])
        for (m, kp, met), pts in sorted(lines.items()):
            for p in pts:
                o = p['obs']
                md = ';'.join(f"{x['f']:.4f}:{x['mu']}:{x.get('Gamma', np.nan):.4f}:{x.get('w_n', np.nan):.3g}:"
                              f"{x.get('w_u', np.nan):.3g}:{x.get('w_v', np.nan):.3g}" for x in internal_modes(p))
                w.writerow([m, met, kp, o.get('ks'), o.get('H'), o.get('Delta'), o.get('KG'), status(p),
                            o.get('r0'), o.get('ell'), o.get('c2'), o.get('s2'), o.get('psi_mean'),
                            o.get('E_8piA'), o.get('f_gap'), md])
    kps = [0.01, 0.02]
    if os.path.exists(os.path.join(a.res, 'validacion.json')):
        val = json.load(open(os.path.join(a.res, 'validacion.json')))
        fig_validation(val, a.fig)
    fig_equilibrium(lines, kps, a.fig)
    fig_modes(lines, kps, a.fig)
    fig_spectra(a.res, lines, kps, a.fig)
    with open(os.path.join(a.tab, 'resumen_kappa.json'), 'w') as f:
        json.dump(summ, f, indent=1, default=float)
    print(json.dumps(summ['plano'], indent=1, default=float))


if __name__ == '__main__':
    main()
