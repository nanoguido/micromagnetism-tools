#!/usr/bin/env python3
"""
sweep.py -- sweep in (kappa_s, kappa_phi) of the equilibrium and of the eigenmodes for several
materials, with continuation in kappa_s from 0 towards both sides.  Parallelized over lines
(material, kappa_phi) with multiprocessing.  Writes one JSON per line in <out>/lines/ and the
absorption spectra as .npz.

Usage:  python3 sweep.py --out DIR [--nproc 16] [--quick]
"""
import os
import sys
import json
import time
import argparse
import numpy as np
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mode_solver as MS

RDOM = {'neelA': 70.0, 'neelA_inv': 70.0, 'neelB': 100.0, 'neelB_inv': 100.0, 'blochB': 100.0}
NR_PER_NM = 2.5          # h = 0.4 nm


def remap(m_old, r_old, Nchi, r_new):
    """Interpolates a state (Nr_old, Nchi, 3) onto another radial grid (same Nchi)."""
    M = m_old.reshape(len(r_old), Nchi, 3)
    out = np.empty((len(r_new), Nchi, 3))
    for k in range(Nchi):
        for c in range(3):
            out[:, k, c] = np.interp(r_new, r_old, M[:, k, c], right=(1.0 if c == 2 else 0.0))
    out /= np.linalg.norm(out, axis=2)[:, :, None]
    return out.ravel()


def run_point(mat, ks, kp, m_prev, r_prev, Nchi, outdir, tag, metric=True, spectrum=True):
    H, Dl = 0.5 * (ks + kp), 0.5 * (kp - ks)
    KG = ks * kp
    Rdom = RDOM[mat]
    if metric and KG > 0:
        Rdom = min(Rdom, 0.9 * np.pi / np.sqrt(KG))
    Nr = int(round(Rdom * NR_PER_NM))
    S = MS.CurvedSkyrmion(MS.MATERIALS[mat], H=H, Delta=Dl, metric=metric, Rdom=Rdom, Nr=Nr, Nchi=Nchi)
    if m_prev is not None:
        m0 = remap(m_prev, r_prev, Nchi, S.rn[:S.Nr])
    else:
        lw = np.sqrt(S.A / S.K)
        m0 = S.initial(rho0=lw)
    t0 = time.time()
    S.relax(m0)
    obs = S.observables()
    obs.update(torque=float(S.torque_max()), Rdom=float(S.Rdom), Nr=Nr, Nchi=Nchi,
               relax=S.relax_info, f_gap=float(MS.gap_frequency(MS.MATERIALS[mat], H, Dl)),
               ks=ks, kp=kp, H=H, Delta=Dl, KG=KG, metric=metric)
    exists = (obs['mn_min'] < -0.5) and np.isfinite(obs['r0']) and (obs['r0'] < 0.55 * S.Rdom)
    obs['exists'] = bool(exists)
    # confined and converged: the skyrmion does not touch the boundary and the residual torque is small
    obs['confined'] = bool(exists and obs['r0'] < 0.35 * S.Rdom and obs['torque'] < 2e-3 * S.K)
    rec = dict(obs=obs, modes=[])
    if exists:
        S.rloc = obs['r0'] + 3 * np.sqrt(S.A / S.K) + 5
        S.build_linear()
        vals0, vecs0, _ = S.modes(nev=40, alpha=0.0)
        cl = S.classify(vals0, vecs0)
        unstable = [complex(v) for v in vals0 if abs(v.real) > 1e-3 * max(1.0, abs(v.imag))]
        obs['unstable_eigs'] = [[u.real, u.imag] for u in unstable]
        if spectrum:
            fg = obs['f_gap']
            fgrid = np.linspace(0.0, 1.15 * fg, 2000)
            try:
                valsA, P, modal = S.absorption(MS.MATERIALS[mat]['alpha'], fgrid, nev=40)
                for d in cl:
                    j = int(np.argmin(np.abs(valsA - vals0[d['idx']])))
                    d['Gamma'] = float(-valsA[j].real)
                    d['f_damped'] = float(-valsA[j].imag)
                    for key in modal:
                        d['w_' + key] = float(modal[key][j])
                np.savez_compressed(os.path.join(outdir, 'spectra', f'{tag}.npz'), f=fgrid,
                                    **{k: v for k, v in P.items()})
            except Exception as e:      # noqa
                obs['spectrum_error'] = repr(e)
        for d in cl:
            d.pop('idx', None)
        rec['modes'] = [d for d in cl if d['f'] < 1.1 * obs['f_gap']]
    obs['t_point'] = time.time() - t0
    return rec, S.m, S.rn[:S.Nr]


def run_line(args):
    mat, kp, ks_list, Nchi, outdir, metric = args
    fn = os.path.join(outdir, 'lines', f'{mat}_kp{kp:.4f}_{"met" if metric else "flat"}.json')
    if os.path.exists(fn):
        return fn
    recs = {}
    # continuation: from ks = 0 towards + and towards -
    ks_sorted = np.array(sorted(ks_list))
    i0 = int(np.argmin(np.abs(ks_sorted)))
    for branch in (ks_sorted[i0:], ks_sorted[:i0 + 1][::-1]):
        m_prev, r_prev = None, None
        nfail = 0
        for ks in branch:
            key = f'{ks:+.4f}'
            if key in recs and m_prev is not None:
                continue
            if nfail >= 99:     # (no cut-off: the stable region need not be contiguous to ks = 0)
                recs[key] = dict(obs=dict(ks=float(ks), kp=float(kp), exists=False, skipped=True), modes=[])
                continue
            tag = f'{mat}_kp{kp:.4f}_ks{ks:+.4f}_{"met" if metric else "flat"}'
            try:
                rec, m, r = run_point(mat, float(ks), float(kp), m_prev, r_prev, Nchi, outdir, tag,
                                      metric=metric)
            except Exception as e:      # noqa
                rec, m, r = dict(obs=dict(ks=float(ks), kp=float(kp), error=repr(e), exists=False), modes=[]), None, None
            recs[key] = rec
            if rec['obs'].get('confined') and not rec['obs'].get('unstable_eigs'):
                m_prev, r_prev = m, r
                nfail = 0
            else:
                nfail += 1
                # after losing the skyrmion, retry with a fresh seed only once
                m_prev, r_prev = None, None
    with open(fn, 'w') as f:
        json.dump(dict(mat=mat, kp=kp, Nchi=Nchi, metric=metric, points=recs), f)
    return fn


def convergence(outdir):
    """Convergence tests in Nr, Rdom, Nchi at representative points."""
    cases = [('neelA', 0.0, 0.0), ('neelA', 0.02, 0.02), ('neelA', -0.02, 0.02), ('neelB', 0.0, 0.0),
             ('neelB', 0.01, 0.01), ('neelB', -0.01, 0.01), ('blochB', 0.0, 0.02), ('blochB', -0.02, 0.02)]
    grids = [(70, 2.5, 9), (70, 2.5, 13), (70, 2.5, 17), (70, 2.5, 25), (70, 4.0, 17), (100, 2.5, 17),
             (130, 2.5, 17), (100, 4.0, 25)]
    jobs = [(mat, ks, kp, g) for mat, ks, kp in cases for g in grids]
    with Pool(16) as p:
        res = p.map(_conv_one, jobs)
    with open(os.path.join(outdir, 'convergence.json'), 'w') as f:
        json.dump(res, f)


def _conv_one(job):
    mat, ks, kp, (Rdom, nrpn, Nchi) = job
    if True:
        H, Dl = 0.5 * (ks + kp), 0.5 * (kp - ks)
        if True:
            KG = ks * kp
            Rd = min(Rdom, 0.9 * np.pi / np.sqrt(KG)) if KG > 0 else Rdom
            t0 = time.time()
            out, S = MS.solve_point(mat, H, Dl, Rdom=Rd, Nr=int(Rd * nrpn), Nchi=Nchi, nev=30,
                                    alpha=0.0, want_spectrum=False)
            o = out['obs']
            return dict(mat=mat, ks=ks, kp=kp, Rdom=Rd, Nr=int(Rd * nrpn), Nchi=Nchi, nrpn=nrpn,
                        r0=o['r0'], ell=o['ell'], E=o['E_8piA'], exists=o['exists'],
                        t=time.time() - t0,
                        modes=[dict(f=d['f'], mu=d['mu'], loc=d['loc']) for d in out['modes']
                               if d['f'] < 1.02 * o['f_gap']])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--nproc', type=int, default=16)
    ap.add_argument('--quick', action='store_true')
    ap.add_argument('--conv', action='store_true')
    ap.add_argument('--Nchi', type=int, default=17)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out, 'lines'), exist_ok=True)
    os.makedirs(os.path.join(a.out, 'spectra'), exist_ok=True)
    mats = ['neelA', 'neelB', 'blochB', 'neelA_inv', 'neelB_inv']
    kps = [0.0, 0.005, 0.01, 1 / 75, 0.02, 0.025, 0.03]
    ks_list = np.round(np.arange(-0.06, 0.0601, 0.005), 4)
    if a.quick:
        mats, kps, ks_list = ['neelA'], [0.02], np.round(np.arange(-0.02, 0.0201, 0.01), 4)
    tasks = [(m, kp, ks_list, a.Nchi, a.out, True) for m in mats for kp in kps]
    # flat metric (previous model) only for R0 = 50 and 100 nm, to quantify the effect of K
    if not a.quick:
        tasks += [(m, kp, ks_list, a.Nchi, a.out, False) for m in ['neelA', 'neelB', 'blochB'] for kp in [0.01, 0.02]]
    # the most expensive lines first
    tasks.sort(key=lambda t: -t[1])
    t0 = time.time()
    with Pool(a.nproc) as p:
        for fn in p.imap_unordered(run_line, tasks):
            print(f'[{time.time() - t0:8.1f} s] {fn}', flush=True)
    if a.conv:
        convergence(a.out)
    print('FIN', time.time() - t0)
