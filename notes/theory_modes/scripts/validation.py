#!/usr/bin/env python3
"""
validation.py -- checks of the mode solver:
 (a) flat Neel film: 2D polar solver vs the 1D radial EVP of Kravchuk et al. (PRB 97, 064403) for
     several delta = d/d0; radius Rs(delta=0.95) = 3.51 l (text of the paper) and asymptotes (13).
 (b) Thiele coefficient of Korniienko et al. (PRB 102, 014432): C = C1 + C2 d ~ 1.556 (d=0.98),
     and slope dE/dH of the 2D solver (sphere of large radius) vs the formula E ~ C H.
 (c) cylinder: orientation of the ellipse (Bichs, Yershov, Kravchuk, LTP 51, 550 (2025)).
 (d) position-dependent curvature of the Gaussian within the skyrmion footprint (kap_fn) vs constant
     curvatures of the centre (quantifies the gradient terms left out of the local model).
Usage: python3 validation.py --out DIR [--nproc N]
"""
import os
import sys
import json
import argparse
import numpy as np
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mode_solver as MS
import radial1d as R1


def flat_case(delta):
    A, K, Ms = 1.6e-11, 5.8e5, 1.1e6
    d = delta * 4 / np.pi
    mat = dict(Ms=Ms, A=A, K=K, D=d * np.sqrt(A * K), dmi='int', alpha=0.02)
    lw = np.sqrt(A / K) * 1e9
    W0 = 2 * MS.GAMMA * K / Ms / (2 * np.pi * 1e9)
    Rd = min(40 * lw, max(15 * lw, 12 * lw + 6 * (delta / np.sqrt(1 - delta**2)) * lw))
    out, S = MS.solve_point(mat, 0.0, 0.0, Rdom=Rd, Nr=int(Rd / 0.25), Nchi=17, nev=40, alpha=0.0,
                            want_spectrum=False)
    o = out['obs']
    m2d = [dict(f=x['f'] / W0, mu=x['mu'], loc=x['loc']) for x in out['modes'] if x['f'] < W0]
    ev, Rs, E = R1.kravchuk_evp(d, mus=(-3, -2, -1, 0, 1, 2, 3), Rmax=Rd / lw, N=700)
    return dict(delta=delta, d=d, Rs2d=o['r0'] / lw, E2d=o['E_8piA'], Rs1d=Rs, E1d=E,
                modes2d=m2d, modes1d={int(k): v.tolist() for k, v in ev.items()})


def korniienko_C(d=0.98):
    r, th, Rs, E = R1.radial_profile(d, Rmax=40, N=8000)
    C1 = 0.25 * np.trapezoid(th - np.sin(th) * np.cos(th), r)
    C2 = 0.25 * np.trapezoid(r * np.sin(th)**2, r)
    # my coefficients of Costilla (Eq. 4): C1' = 1/4 int r (th' + s c / r) dr, C2' = 1/4 int r s^2 dr
    thp = np.gradient(th, r)
    C1c = 0.25 * np.trapezoid(r * thp + np.sin(th) * np.cos(th), r)
    return dict(d=d, Rs=Rs, C1=C1, C2=C2, C=C1 + C2 * d, C1_costilla=C1c, C2_costilla=C2)


def slope_dEdH(d=0.98, Hs=(-0.004, -0.002, 0.0, 0.002, 0.004)):
    """dE/dH of the 2D solver on a large sphere (metric included), units of l and 8 pi A."""
    A, K, Ms = 1.6e-11, 5.8e5, 1.1e6
    mat = dict(Ms=Ms, A=A, K=K, D=d * np.sqrt(A * K), dmi='int', alpha=0.02)
    lw = np.sqrt(A / K) * 1e9
    Es = []
    for H in Hs:
        out, S = MS.solve_point(mat, H, 0.0, Rdom=80, Nr=320, Nchi=17, nev=10, alpha=0.0,
                                want_spectrum=False)
        Es.append(out['obs']['E_8piA'])
    p = np.polyfit(np.array(Hs) * lw, Es, 2)
    return dict(d=d, H_l=(np.array(Hs) * lw).tolist(), E=Es, dEdH_l=p[1], d2EdH2=2 * p[0])


def cylinder_case(args):
    mat, R0, sgn = args
    kp = 1.0 / R0
    out, S = MS.solve_point(mat, 0.5 * kp, 0.5 * kp, Rdom=70 if 'neelA' in mat else 100,
                            Nr=int((70 if 'neelA' in mat else 100) * 2.5), Nchi=17, nev=30,
                            alpha=0.0, want_spectrum=False)
    o = out['obs']
    ang = 0.5 * np.degrees(np.arctan2(o['s2'], o['c2']))
    return dict(mat=mat, R0=R0, r0=o['r0'], ell=o['ell'], c2=o['c2'], s2=o['s2'],
                angle_major_deg=ang, psi=o['psi_mean'])


def gauss_kap(Rb, Aa, Bb):
    def kap(u, v):
        z = v
        e = np.exp(-(z / Bb)**2)
        R = Rb + Aa * e
        Rp = -2 * Aa * z / Bb**2 * e
        Rpp = Aa * e * (4 * z**2 / Bb**4 - 2 / Bb**2)
        g = np.sqrt(1 + Rp**2)
        return 1 / (R * g), -Rpp / g**3
    return kap


def gauss_case(args):
    mat, Rb, Aa, Bb = args
    kap = gauss_kap(Rb, Aa, Bb)
    ku0, kv0 = kap(np.array(0.0), np.array(0.0))
    ku0, kv0 = float(ku0), float(kv0)
    H, Dl = 0.5 * (ku0 + kv0), 0.5 * (ku0 - kv0)
    Rd = 70 if 'neelA' in mat else 100
    if ku0 * kv0 > 0:
        Rd = min(Rd, 0.9 * np.pi / np.sqrt(ku0 * kv0))
    res = {}
    for lab, kf in (('const', None), ('var', kap)):
        out, S = MS.solve_point(mat, H, Dl, Rdom=Rd, Nr=int(Rd * 2.5), Nchi=17, nev=30, alpha=0.0,
                                want_spectrum=False, kap_fn=kf, KG=ku0 * kv0)
        o = out['obs']
        res[lab] = dict(r0=o['r0'], ell=o['ell'], c2=o['c2'], E=o['E_8piA'], confined=o['exists'],
                        modes=[(x['f'], x['mu']) for x in out['modes'] if x['f'] < o['f_gap']])
    return dict(mat=mat, Rb=Rb, A=Aa, B=Bb, ks=kv0, kp=ku0, **res)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--nproc', type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    res = {}
    with Pool(a.nproc) as p:
        res['flat'] = p.map(flat_case, [0.5, 0.6, 0.7, 0.8, 0.9, 0.95])
        res['cyl'] = p.map(cylinder_case, [(m, R0, 1) for m in ['neelA', 'neelA_inv', 'neelB', 'neelB_inv', 'blochB']
                                           for R0 in (50.0, 100.0)])
        gcases = []
        for m in ['neelA', 'neelB', 'blochB', 'neelA_inv']:
            for (Rb, Aa, Bb) in [(50, 10, 40), (50, -10, 40), (50, 10, 100), (50, -10, 100), (100, 25, 100),
                                 (100, -25, 100), (100, 50, 200), (100, -50, 200)]:
                gcases.append((m, Rb, Aa, Bb))
        res['gauss'] = p.map(gauss_case, gcases)
    res['korniienko'] = korniienko_C(0.98)
    res['slope'] = slope_dEdH(0.98)
    with open(os.path.join(a.out, 'validation.json'), 'w') as f:
        json.dump(res, f, indent=1, default=float)
    print(json.dumps(res['korniienko']), json.dumps(res['slope']))
    print('FIN')
