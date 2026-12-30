#!/usr/bin/env python3
"""
radial1d.py -- referencia independiente 1D para el film plano (y la parte isotropa de la curvatura
en el limite de metrica plana): perfil radial exacto y problema de autovalores por armonico
azimutal mu de Kravchuk et al., PRB 97, 064403 (2018), Ec. (10)-(11):

   H_mu psi = omega sigma_x psi,   H_mu = [[-Lap_r + mu^2/r^2 + U1, mu W], [mu W, -Lap_r + mu^2/r^2 + U2]]
   U1 = cos2Th (1 + 1/r^2) - (d/r) sin2Th
   U2 = cos^2Th (1 + 1/r^2) - Th'^2 - d (Th' + sinTh cosTh / r)
   W  = (2/r^2) cosTh - (d/r) sinTh
Unidades: l = sqrt(A/K), Omega0 = 2 gamma K / Ms, d = |D|/sqrt(A K).
Convencion de Kravchuk: dtheta = f cos(omega t + mu chi + eta); mu = +1 es el modo traslacional (cero).
"""
import numpy as np
from scipy.optimize import minimize
import scipy.linalg as sla


def radial_profile(d, Rmax=40.0, N=4000, rho0=None):
    """Minimiza e = th'^2 + sin^2/r^2 - d (th' + s c / r) + sin^2  (unidades l, signo: Neel d>0,
    I_D < 0 => energia DMI negativa).  th(0)=pi, th(Rmax)=0.  Devuelve r, th."""
    r = np.linspace(0, Rmax, N + 1)
    h = r[1] - r[0]
    rm = 0.5 * (r[1:] + r[:-1])
    free = np.ones(N + 1, bool); free[0] = free[-1] = False
    full = np.zeros(N + 1); full[0] = np.pi
    Dd = d

    def E(x):
        th = full.copy(); th[free] = x
        dth = np.diff(th) / h
        tb = 0.5 * (th[1:] + th[:-1])
        s, c = np.sin(tb), np.cos(tb)
        e = dth**2 + s**2 / rm**2 + Dd * (dth + s * c / rm) + s**2
        w = rm * h
        de_d = (2 * dth + Dd) * w / h
        de_b = 0.5 * (2 * s * c / rm**2 + Dd * (c * c - s * s) / rm + 2 * s * c) * w
        g = np.zeros(N + 1)
        g[1:] += de_d + de_b
        g[:-1] += -de_d + de_b
        return np.sum(e * w), g[free]
    if rho0 is None:
        dl = d / (4 / np.pi)
        rho0 = max(0.3, dl / np.sqrt(max(1 - dl**2, 1e-3)))
    x0 = 2 * np.arctan2(np.sinh(rho0), np.sinh(r))
    res = minimize(E, x0[free], jac=True, method='L-BFGS-B',
                   options=dict(maxiter=50000, maxfun=100000, gtol=1e-11, ftol=1e-16))
    th = full.copy(); th[free] = res.x
    c = np.cos(th)
    i = np.argmax(c > 0)
    Rs = r[i - 1] + (0 - c[i - 1]) / (c[i] - c[i - 1]) * h
    # energia en unidades de E_bp = 8 pi A L  ->  E/(8 pi) con integral 2 pi int e r dr
    Etot = 2 * np.pi * res.fun / (8 * np.pi)
    return r, th, Rs, Etot


def kravchuk_evp(d, mus=(-3, -2, -1, 0, 1, 2, 3), Rmax=40.0, N=1500, prof=None):
    """Frecuencias (unidades Omega0) de los modos localizados (omega < 1) para cada mu."""
    if prof is None:
        r0, th0, Rs, Esk = radial_profile(d, Rmax=Rmax, N=8 * N)
    else:
        r0, th0, Rs, Esk = prof
    h = Rmax / (N + 0.5)
    rc = (np.arange(N) + 0.5) * h        # centros
    rfp = (np.arange(N) + 1.0) * h       # caras exteriores
    rfm = np.arange(N) * h               # caras interiores (rfm[0] = 0)
    Th = np.interp(rc, r0, th0)
    dTh = np.interp(rc, 0.5 * (r0[1:] + r0[:-1]), np.diff(th0) / np.diff(r0))
    # -Lap_r (FV, Dirichlet en Rmax+h/2... aprox Rmax)
    main = (rfp + rfm) / (rc * h**2)
    off = -rfp[:-1] / (rc[:-1] * h**2)
    offl = -rfm[1:] / (rc[1:] * h**2)
    L = np.diag(main) + np.diag(off, 1) + np.diag(offl, -1)
    c2, s2 = np.cos(2 * Th), np.sin(2 * Th)
    cs, sn = np.cos(Th), np.sin(Th)
    U1 = c2 * (1 + 1 / rc**2) - d / rc * s2
    U2 = cs**2 * (1 + 1 / rc**2) - dTh**2 - d * (dTh + sn * cs / rc)
    W = 2 / rc**2 * cs - d / rc * sn
    out = {}
    for mu in mus:
        Hm = np.block([[L + np.diag(mu**2 / rc**2 + U1), np.diag(mu * W)],
                       [np.diag(mu * W), L + np.diag(mu**2 / rc**2 + U2)]])
        sx = np.block([[np.zeros((N, N)), np.eye(N)], [np.eye(N), np.zeros((N, N))]])
        ev = sla.eigvals(sx @ Hm)        # sigma_x^-1 = sigma_x
        ev = ev[np.abs(ev.imag) < 1e-8].real
        ev = np.sort(ev[(ev > -1e-3) & (ev < 1.0)])
        out[mu] = ev
    return out, Rs, Esk


if __name__ == '__main__':
    for d in [0.6, 0.919, 1.0, 1.2]:
        o, Rs, E = kravchuk_evp(d)
        print(f"d = {d}: Rs = {Rs:.4f} l, E = {E:.4f} E_bp;", {k: np.round(v, 4).tolist() for k, v in o.items()})
