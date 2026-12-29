#!/usr/bin/env python3
"""
barrido_ab.py -- barrido directo en (A, B) de la gaussiana R(z) = Rb + A exp(-(z/B)^2) con el
skyrmion en el centro, usando el modelo polar geodesico con curvaturas VARIABLES dentro de la
huella del skyrmion (kappa_phi(z), kappa_s(z) exactas a lo largo de v ~ z; metrica con K(0)).
Para cada punto: equilibrio, modos (LLG linealizada), espectro de absorcion (alpha), datos de
Thiele (G, D_vv) y potencial rigido U(dz) evaluado desplazando la geometria (rigidez k_z).

Uso: python3 barrido_ab.py --out DIR [--nproc 16]
"""
import os
import sys
import json
import time
import argparse
import numpy as np
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import modos_solver as MS
from validacion import gauss_kap
from barrido import remap

RDOM = {'neelA': 70.0, 'neelA_inv': 70.0, 'neelB': 100.0, 'neelB_inv': 100.0, 'blochB': 100.0}


def shifted(kap, dz):
    return lambda u, v: kap(u, v + dz)


def run_point(mat, Rb, Aa, Bb, m_prev, r_prev, outdir, Nchi=17):
    kap = gauss_kap(Rb, Aa, Bb)
    ku0, kv0 = [float(x) for x in kap(np.array(0.0), np.array(0.0))]
    H, Dl, KG = 0.5 * (ku0 + kv0), 0.5 * (ku0 - kv0), ku0 * kv0
    Rd = RDOM[mat]
    if KG > 0:
        Rd = min(Rd, 0.9 * np.pi / np.sqrt(KG))
    Nr = int(round(Rd * 2.5))
    material = MS.MATERIALS[mat]
    S = MS.CurvedSkyrmion(material, H=H, Delta=Dl, KG=KG, Rdom=Rd, Nr=Nr, Nchi=Nchi, kap_fn=kap)
    m0 = remap(m_prev, r_prev, Nchi, S.rn[:S.Nr]) if m_prev is not None else S.initial(rho0=np.sqrt(S.A / S.K))
    t0 = time.time()
    S.relax(m0)
    obs = S.observables()
    obs.update(torque=float(S.torque_max()), Rdom=float(S.Rdom), Nr=Nr, relax=S.relax_info,
               ks=kv0, kp=ku0, H=H, Delta=Dl, KG=KG, Rb=Rb, A=Aa, B=Bb,
               f_gap=float(MS.gap_frequency(material, H, Dl)))
    exists = (obs['mn_min'] < -0.5) and np.isfinite(obs['r0']) and (obs['r0'] < 0.55 * S.Rdom)
    obs['exists'] = bool(exists)
    obs['confined'] = bool(exists and obs['r0'] < 0.35 * S.Rdom and obs['torque'] < 2e-3 * S.K)
    rec = dict(obs=obs, modes=[])
    if exists:
        # potencial rigido U(dz): misma textura, geometria desplazada
        dzs = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
        U = []
        for dz in dzs:
            S2 = MS.CurvedSkyrmion(material, H=H, Delta=Dl, KG=KG, Rdom=Rd, Nr=Nr, Nchi=Nchi,
                                   kap_fn=shifted(kap, dz))
            U.append(S2.energy(S.m) - S2.E_uniform())
        U = np.array(U)
        p = np.polyfit(dzs, U, 2)
        obs['U_dz'] = U.tolist()
        obs['k_z'] = float(2 * p[0])          # J/m^3 (energia por espesor / nm^2)
        obs['F0'] = float(-p[1])
        S.rloc = obs['r0'] + 3 * np.sqrt(S.A / S.K) + 5
        S.build_linear()
        td = MS.translation_data(S)
        obs.update(G=td['G'], D_vv=td['D_vv'], D_uu=td['D_uu'])
        vals0, vecs0, _ = S.modes(nev=40, alpha=0.0)
        cl = S.classify(vals0, vecs0)
        obs['unstable_eigs'] = [[complex(v).real, complex(v).imag] for v in vals0
                                if abs(v.real) > 0.05 * max(1.0, abs(v.imag))]
        fgrid = np.linspace(0.0, 1.15 * obs['f_gap'], 2000)
        try:
            valsA, P, modal = S.absorption(material['alpha'], fgrid, nev=40)
            for d in cl:
                j = int(np.argmin(np.abs(valsA - vals0[d['idx']])))
                d['Gamma'] = float(-valsA[j].real)
                d['f_damped'] = float(-valsA[j].imag)
                for key in modal:
                    d['w_' + key] = float(modal[key][j])
            tag = f'{mat}_Rb{Rb:g}_A{Aa:+g}_B{Bb:g}'
            np.savez_compressed(os.path.join(outdir, 'espectros_ab', f'{tag}.npz'), f=fgrid, **P)
        except Exception as e:      # noqa
            obs['spectrum_error'] = repr(e)
        for d in cl:
            d.pop('idx', None)
        rec['modes'] = [d for d in cl if d['f'] < 1.1 * obs['f_gap']]
    obs['t_point'] = time.time() - t0
    return rec, S.m, S.rn[:S.Nr]


def run_line(args):
    mat, Rb, Bb, Alist, outdir = args
    fn = os.path.join(outdir, 'lineas_ab', f'{mat}_Rb{Rb:g}_B{Bb:g}.json')
    if os.path.exists(fn):
        return fn
    recs = {}
    Alist = np.array(sorted(Alist))
    i0 = int(np.argmin(np.abs(Alist)))
    for branch in (Alist[i0:], Alist[:i0 + 1][::-1]):
        m_prev = r_prev = None
        nfail = 0
        for Aa in branch:
            key = f'{Aa:+.2f}'
            if key in recs:
                continue
            if nfail >= 99:
                recs[key] = dict(obs=dict(A=float(Aa), exists=False, skipped=True), modes=[])
                continue
            try:
                rec, m, r = run_point(mat, Rb, float(Aa), Bb, m_prev, r_prev, outdir)
            except Exception as e:      # noqa
                rec, m, r = dict(obs=dict(A=float(Aa), error=repr(e), exists=False), modes=[]), None, None
            recs[key] = rec
            ok = rec['obs'].get('confined') and not rec['obs'].get('unstable_eigs')
            m_prev, r_prev = (m, r) if ok else (None, None)
            nfail = 0 if ok else nfail + 1
    with open(fn, 'w') as f:
        json.dump(dict(mat=mat, Rb=Rb, B=Bb, points=recs), f)
    return fn


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--nproc', type=int, default=16)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out, 'lineas_ab'), exist_ok=True)
    os.makedirs(os.path.join(a.out, 'espectros_ab'), exist_ok=True)
    mats = ['neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv']
    tasks = []
    for Rb in (50.0, 100.0):
        Alist = np.round(Rb * np.array([-0.5, -0.4, -0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0]), 2)
        for Bf in (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0):
            for m in mats:
                tasks.append((m, Rb, Bf * Rb, Alist, a.out))
    t0 = time.time()
    with Pool(a.nproc) as p:
        for fn in p.imap_unordered(run_line, tasks):
            print(f'[{time.time() - t0:8.1f} s] {fn}', flush=True)
    print('FIN', time.time() - t0)
