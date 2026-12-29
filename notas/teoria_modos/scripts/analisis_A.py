#!/usr/bin/env python3
"""
analisis_A.py -- (v1) resultados organizados en funcion de la amplitud A de la modulacion
(A>0 abultamiento, A<0 cuello, A=0 cilindro) y de las dos anchuras criticas:
  B = sqrt(2) R : cambia el signo de dH(0) ~ A(2/B^2 - 1/R^2)/2  -> signo del corrimiento lineal (Neel)
  B = sqrt(6) R : cambia el signo de H''(0) (Costilla et al. arXiv:2612.27145, Ec. A1) -> pinning
Lee resultados/tabla_AB.json (de analisis_ab.py) y resultados/resumen_kappa.json (ajustes locales).

Uso: python3 analisis_A.py --tab ../resultados --fig ../figuras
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
from analisis import MATLAB

plt.rcParams.update({'font.size': 9, 'legend.fontsize': 7, 'savefig.bbox': 'tight'})
S2, S6 = np.sqrt(2.0), np.sqrt(6.0)


def HD0(Rb, A, B):
    ks, kp = 2 * A / B**2, 1 / (Rb + A)
    return 0.5 * (ks + kp), 0.5 * (kp - ks)


def floc(fit, H, D):
    return fit['y0'] + fit['dH'] * H + fit['dHH'] * H**2 + fit['dDD'] * D**2 + fit['dHDD'] * H * D**2


def f_of(r, mu):
    fs = [md[0] for md in r['modes'] if md[1] == mu]
    return min(fs) if fs else np.nan


def w_of(r, mu, k=3):
    ws = [(md[0], md[k]) for md in r['modes'] if md[1] == mu]
    return min(ws)[1] if ws else np.nan


def series(rows, m, Rb, B, key):
    R = sorted([r for r in rows if r['mat'] == m and r['Rb'] == Rb and r['B'] == B and r['st'] == 'estable'],
               key=lambda r: r['A'])
    return np.array([r['A'] for r in R]), np.array([key(r) for r in R]), R


def lin_coef(A, y, h=10.0):
    """coeficiente lineal en A=0 por diferencia central con A=+-h (y(A)-y(-A))/(2h)."""
    d = dict(zip(np.round(A, 6), y))
    if h in d and -h in d:
        return (d[h] - d[-h]) / (2 * h)
    return np.nan


def bstyle(b):
    if b < S2:
        return '--'
    if b < S6:
        return '-'
    return ':'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tab', required=True)
    ap.add_argument('--fig', required=True)
    a = ap.parse_args()
    rows = json.load(open(os.path.join(a.tab, 'tabla_AB.json')))
    fits = json.load(open(os.path.join(a.tab, 'resumen_kappa.json')))['pendientes']
    out = {}

    # ---------- Fig 1: corrimiento del modo de respiracion vs A, Rb = 100, todas las B
    Rb = 100.0
    mats = ['neelA', 'neelA_inv', 'neelB_inv', 'blochB']
    Bs = sorted(set(r['B'] for r in rows if r['Rb'] == Rb))
    cmap = plt.get_cmap('viridis')
    fig, axs = plt.subplots(1, 4, figsize=(12, 3.2))
    for j, m in enumerate(mats):
        ax = axs[j]
        for i, B in enumerate(Bs):
            A, f, R = series(rows, m, Rb, B, lambda r: f_of(r, 0))
            if len(A) == 0 or 0.0 not in A:
                continue
            f0 = f[list(A).index(0.0)]
            c = cmap(i / (len(Bs) - 1))
            ax.plot(A, f - f0, bstyle(B / Rb), marker='o', ms=3, color=c, label=f'B={B/Rb:g}R')
            # prediccion local (ajuste de curvatura constante evaluado en H(0), Delta(0))
            if m in fits and 'f_mu0' in fits[m]:
                AA = np.linspace(A.min(), A.max(), 100)
                AA = AA[2 * np.abs(AA) / B**2 <= 0.012]      # rango de validez del ajuste local (|ks|<=0.01)
                H, D = HD0(Rb, AA, B)
                H0, D0 = HD0(Rb, 0.0, B)
                ax.plot(AA, floc(fits[m]['f_mu0'], H, D) - floc(fits[m]['f_mu0'], H0, D0), lw=0.5, color=c, alpha=0.6)
        ax.axhline(0, color='0.7', lw=0.5); ax.axvline(0, color='0.7', lw=0.5)
        ax.set_xlabel('A (nm)   [A<0 cuello, A>0 abultamiento]')
        yl = [l.get_ydata() for l in ax.get_lines() if l.get_marker() == 'o']
        if yl:
            y = np.concatenate(yl); ax.set_ylim(np.nanmin(y) - 0.15 * np.ptp(y), np.nanmax(y) + 0.15 * np.ptp(y))
        ax.set_title(MATLAB[m], fontsize=8)
        if j == 0:
            ax.set_ylabel(r'$f_0(A)-f_0(0)$ (GHz)')
    axs[0].legend(fontsize=6, ncol=1)
    fig.suptitle(r'$R_b=100$ nm. Trazo: -- $B<\sqrt{2}R$, — $\sqrt{2}R<B<\sqrt{6}R$, ··· $B>\sqrt{6}R$. '
                 r'Líneas finas: estimación local $f(H(0),\Delta(0))$', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.fig, 'respiracion_vs_A_Rb100.pdf')); plt.close(fig)

    # ---------- Fig 2: coeficientes lineales en A=0 vs B/R: df0/dA y dk_z/dA
    fig, axs = plt.subplots(2, 2, figsize=(9, 5.6), sharex=True)
    out['coef_lineales'] = {}
    for col, Rb in enumerate((100.0, 50.0)):
        h = 10.0 if Rb == 100 else 5.0
        Bs = sorted(set(r['B'] for r in rows if r['Rb'] == Rb))
        for m, mk in (('neelA', 'o'), ('neelA_inv', 'v'), ('neelB_inv', 's'), ('neelB', 'D'), ('blochB', '^')):
            cf, ck, bb = [], [], []
            for B in Bs:
                A, f, R = series(rows, m, Rb, B, lambda r: f_of(r, 0))
                A2, kz, _ = series(rows, m, Rb, B, lambda r: r['k_z'] if r['k_z'] is not None else np.nan)
                c1, c2 = lin_coef(A, f, h), lin_coef(A2, kz, h)
                bb.append(B / Rb); cf.append(c1); ck.append(c2)
            bb, cf, ck = map(np.array, (bb, cf, ck))
            out['coef_lineales'][f'{m}|{Rb:g}'] = dict(B_over_R=bb.tolist(), df0dA_GHz_per_nm=cf.tolist(),
                                                      dkzdA_Jm3_per_nm=ck.tolist())
            # normalizacion para ver el cruce: dividir por |valor en B maxima|
            ok = np.isfinite(cf)
            if ok.sum() >= 2:
                axs[0, col].plot(bb[ok], cf[ok] * 1e3, marker=mk, ms=4, label=MATLAB[m])
            ok = np.isfinite(ck)
            if ok.sum() >= 2:
                axs[1, col].plot(bb[ok], np.sign(ck[ok]) * np.log10(1 + np.abs(ck[ok])), marker=mk, ms=4, label=MATLAB[m])
        for ax in axs[:, col]:
            ax.axvspan(S2, S6, color='y', alpha=0.15)
            ax.axvline(S2, color='C3', lw=0.7, ls='--'); ax.axvline(S6, color='C0', lw=0.7, ls='--')
            ax.axhline(0, color='0.5', lw=0.5)
            ax.set_xscale('log')
            ax.set_xticks([0.5, 1, S2, 2, S6, 4]); ax.set_xticklabels(['0.5', '1', r'$\sqrt{2}$', '2', r'$\sqrt{6}$', '4'])
        axs[0, col].set_title(fr'$R_b$={Rb:.0f} nm (diferencia central $A=\pm{h:g}$ nm)', fontsize=8)
        axs[1, col].set_xlabel('$B/R_b$')
    axs[0, 0].set_ylabel(r'$\partial f_0/\partial A|_{A=0}$ (MHz/nm)')
    axs[1, 0].set_ylabel(r'sgn$\cdot\log_{10}(1+|\partial k_z/\partial A|)$  [J m$^{-3}$/nm]')
    axs[0, 0].legend(fontsize=6)
    fig.suptitle(r'Rojo: $B=\sqrt{2}R$ (signo de $\delta H(0)$); azul: $B=\sqrt{6}R$ (Costilla et al., Ec. A1); banda: ventana', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.fig, 'coeficientes_vs_B.pdf')); plt.close(fig)

    # cruces (interpolacion lineal en x = 1/B^2)
    out['cruces'] = {}
    for k, v in out['coef_lineales'].items():
        for q in ('df0dA_GHz_per_nm', 'dkzdA_Jm3_per_nm'):
            bb, y = np.array(v['B_over_R']), np.array(v[q])
            ok = np.isfinite(y)
            bb, y = bb[ok], y[ok]
            cr = []
            for i in range(len(y) - 1):
                if y[i] * y[i + 1] < 0:
                    x1, x2 = 1 / bb[i]**2, 1 / bb[i + 1]**2
                    x0 = x1 - y[i] * (x2 - x1) / (y[i + 1] - y[i])
                    cr.append(float(1 / np.sqrt(x0)))
            out['cruces'][f'{k}|{q}'] = cr
    # prediccion local del cruce de frecuencia: B^2/R^2 = 2(f_H - f_D)/(f_H + f_D) evaluado en el cilindro
    out['cruce_local'] = {}
    for m in ('neelA', 'neelA_inv', 'neelB', 'neelB_inv', 'blochB'):
        ft = fits.get(m, {}).get('f_mu0')
        if not ft:
            continue
        for Rb in (100.0, 50.0):
            H, D = 0.5 / Rb, 0.5 / Rb
            fH = ft['dH'] + 2 * ft['dHH'] * H + ft['dHDD'] * D**2
            fD = 2 * ft['dDD'] * D + 2 * ft['dHDD'] * H * D
            r2 = 2 * (fH - fD) / (fH + fD)
            out['cruce_local'][f'{m}|{Rb:g}'] = dict(fH=fH, fD=fD, B_over_R=float(np.sqrt(r2)) if r2 > 0 else None)

    # ---------- Fig 3: paridad. B fijo, f0(A)-f0(0) normalizado, y partes par/impar
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
    out['paridad'] = {}
    for j, B in enumerate((100.0, 400.0)):
        ax = axs[j]
        for m, mk in (('neelA', 'o'), ('neelA_inv', 'v'), ('neelB_inv', 's'), ('blochB', '^')):
            A, f, R = series(rows, m, 100.0, B, lambda r: f_of(r, 0))
            if 0.0 not in A:
                continue
            f0 = f[list(A).index(0.0)]
            ax.plot(A, (f - f0) / f0 * 100, marker=mk, ms=4, label=MATLAB[m])
            d = dict(zip(A, f))
            par = {}
            for h in (10.0, 20.0, 30.0, 50.0):
                if h in d and -h in d:
                    par[h] = dict(impar=(d[h] - d[-h]) / 2 / f0, par=((d[h] + d[-h]) / 2 - f0) / f0)
            out['paridad'][f'{m}|B{B:g}'] = par
        ax.axhline(0, color='0.7', lw=0.5); ax.axvline(0, color='0.7', lw=0.5)
        ax.set_xlabel('A (nm)'); ax.set_title(fr'$R_b=100$, $B={B/100:g}R$', fontsize=8)
    axs[0].set_ylabel(r'$[f_0(A)-f_0(0)]/f_0(0)$ (%)')
    axs[0].legend(fontsize=6)
    # partes impar / par a A=+-20 nm vs B
    ax = axs[2]
    for m, mk in (('neelA', 'o'), ('neelA_inv', 'v'), ('blochB', '^')):
        bb, io, pa = [], [], []
        for B in sorted(set(r['B'] for r in rows if r['Rb'] == 100.0)):
            A, f, R = series(rows, m, 100.0, B, lambda r: f_of(r, 0))
            d = dict(zip(A, f))
            if 0.0 in d and 20.0 in d and -20.0 in d:
                bb.append(B / 100); io.append(abs(d[20.] - d[-20.]) / 2 / d[0.] * 100)
                pa.append(abs((d[20.] + d[-20.]) / 2 - d[0.]) / d[0.] * 100)
        ax.plot(bb, io, marker=mk, ls='-', label=MATLAB[m] + ' |impar|')
        ax.plot(bb, pa, marker=mk, ls=':', mfc='none', label=MATLAB[m] + ' |par|')
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.axvline(S2, color='C3', lw=0.7, ls='--'); ax.axvline(S6, color='C0', lw=0.7, ls='--')
    ax.set_xlabel('$B/R_b$'); ax.set_ylabel(r'% de $f_0(0)$ en $A=\pm20$ nm')
    ax.legend(fontsize=5)
    fig.tight_layout()
    fig.savefig(os.path.join(a.fig, 'paridad.pdf')); plt.close(fig)

    # ---------- Fig 4: modo mu=2: peso FMR (excitacion normal) y elipticidad vs Delta(0)
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.2))
    allD, allw, allell = [], [], []
    for m, mk in (('neelA', 'o'), ('blochB', '^'), ('neelB_inv', 's'), ('neelA_inv', 'v')):
        for Rb in (100.0, 50.0):
            R = [r for r in rows if r['mat'] == m and r['Rb'] == Rb and r['st'] == 'estable']
            D = np.array([HD0(Rb, r['A'], r['B'])[1] for r in R])
            ell = np.array([r['ell'] for r in R])
            w2 = np.array([w_of(r, 2) / w_of(r, 0) for r in R])
            f2 = np.array([f_of(r, 2) for r in R])
            lab = f'{MATLAB[m]}, $R_b$={Rb:g}'
            axs[0].scatter(np.abs(D), ell, s=8, marker=mk, label=lab)
            ok = np.isfinite(w2) & (w2 > 0) & (np.abs(D) > 1e-6)
            axs[1].scatter(np.abs(D[ok]), w2[ok], s=8, marker=mk, label=lab)
            if m == 'neelA':
                allD += list(np.abs(D[ok])); allw += list(w2[ok]); allell += list(ell)
                for B in ((Rb,) if Rb == 100.0 else (Rb, 2 * Rb)):
                    A, f, _ = series(rows, m, Rb, B, lambda r: f_of(r, 2))
                    A0, f0, _ = series(rows, m, Rb, B, lambda r: f_of(r, 0))
                    ok2 = np.isfinite(f)
                    if ok2.sum() > 1:
                        l, = axs[2].plot(A[ok2] / Rb, f[ok2], marker=mk, ms=3, lw=0.7, label=fr'$\mu=2$, $R_b$={Rb:g}, B={B/Rb:g}R')
                        axs[2].plot(A0 / Rb, f0, marker='.', ms=3, lw=0.5, ls=':', color=l.get_color())
    x = np.logspace(-4.3, -1.2, 10)
    axs[0].plot(x, 2.854 * x, 'k--', lw=0.7, label=r'$c_\Delta|\Delta|$ (ajuste κ const.)')
    if len(allD) > 3:
        lD, lw = np.log(allD), np.log(allw)
        p = np.polyfit(lD, lw, 1)
        out['mu2_peso_loglog'] = dict(pendiente=float(p[0]), n=len(allD))
        axs[1].plot(x, np.exp(np.polyval(p, np.log(x))), 'k--', lw=0.7, label=f'ajuste Néel A: pendiente {p[0]:.2f}')
    for ax in axs[:2]:
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel(r'$|\Delta(0)|$ (nm$^{-1}$)')
    axs[0].set_ylabel(r'elipticidad $\ell=|r_2|/r_0$')
    axs[1].set_ylabel(r'$w_n(\mu=2)/w_n(\mu=0)$')
    axs[2].set_xlabel('$A/R_b$'); axs[2].set_ylabel(r'$f$ (GHz), Néel A ($\mu=2$ sólido, $\mu=0$ punteado)')
    axs[0].legend(fontsize=5); axs[1].legend(fontsize=5); axs[2].legend(fontsize=5, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(a.fig, 'modo_mu2_vs_Delta.pdf')); plt.close(fig)

    # punto umbilico: Delta(0)=0  <=>  2A(Rb+A) = B^2
    out['umbilico'] = {f'Rb{Rb:g}_B{B:g}': float((-Rb + np.sqrt(Rb**2 + 2 * B**2)) / 2)
                       for Rb in (50.0, 100.0) for B in sorted(set(r['B'] for r in rows if r['Rb'] == Rb))}
    with open(os.path.join(a.tab, 'resumen_A.json'), 'w') as f:
        json.dump(out, f, indent=1, default=float)
    print(json.dumps({k: out[k] for k in ('cruces', 'cruce_local', 'umbilico')}, indent=1))
    print('mu2', out.get('mu2_peso_loglog'))
    print(json.dumps(out['paridad'], indent=0)[:3000])


if __name__ == '__main__':
    main()
