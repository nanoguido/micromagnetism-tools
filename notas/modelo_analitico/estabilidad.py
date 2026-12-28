#!/usr/bin/env python3
"""
Modelo de estabilidad de un skyrmion de Bloch en un nanotubo modulado R(z).

Usa los resultados de derivacion.py:
  e = A(|D_u m|^2+|D_v m|^2) + D m.curl m + K_eff(1-m_n^2)
  con  D_u m = (d_u m_u + k_phi m_n, d_u m_v, d_u m_n - k_phi m_u)
       D_v m = (d_v m_u, d_v m_v + k_s m_n, d_v m_n - k_s m_v)       (Omega -> 0, gauge paralelo)
  (u = coordenada azimutal, v = meridional, n = normal exterior)

Secciones
  1. Solver radial exacto (plano y con terminos de curvatura promediados en chi):
       e_rad = A(th'^2+sin^2/r^2) + D_c (th'+sin cos/r) + K_c sin^2,
       D_c = sqrt(D^2 + A^2 (k_s+k_phi)^2),  K_c = K_eff - A(k_s^2+k_phi^2)/2
  2. Ansatz de pared 360 (rho, w) y E(rho).
  3. Modelo variacional 2D (curvaturas constantes) con elipticidad y modulacion de helicidad:
       E(k_phi,k_s) ~ E0 + c1 (k_s^2+k_phi^2) + c2 k_s k_phi   (sin termino lineal: Bloch)
  4. Cilindro: radio del skyrmion vs R, inestabilidad eliptica / expansion.
  5. Potencial U(z0) = c1(k_s^2+k_phi^2) + c2 k_s k_phi sobre perfiles tanh (OOMMF) y gaussiano;
     fuerza F = -dU/ds, rigidez U''(0); comparacion con la frontera OOMMF.
Unidades internas: longitudes en nm, densidades en J/m^3; energia * d(nm) en 1e-27 J -> aJ = 1e-18 J.
"""
import os
import json
import numpy as np
from scipy.optimize import minimize, brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, 'figuras')
os.makedirs(FIG, exist_ok=True)

# ----------------------------------------------------------------------------- material
mu0 = 4e-7 * np.pi
Ms, A_SI, D_SI, K_SI = 1.1e5, 8.78e-12, 1.2e-3, 2.1e5
Keff = K_SI - mu0 * Ms**2 / 2
A = A_SI * 1e18          # J/m^3 * nm^2
D = D_SI * 1e9           # J/m^3 * nm
dthk = 10.0              # nm
R0 = 50.0                # nm (radio exterior de referencia)
lw = np.sqrt(A / Keff)
Dc = 4 * np.sqrt(A * Keff) / np.pi
TO_AJ = dthk * 1e-27 / 1e-18        # (J/m^3 nm^2) * d -> aJ
kT300 = 1.380649e-23 * 300 / 1e-18  # aJ
OUT = {}

# ============================================================================ 1. radial
def radial_solver(Aa, Dd, Kk, Rmax=60., N=1200, fix=None, x0=None):
    """Minimiza E[th] = 2pi int [A(th'^2+s^2/r^2) + D(th'+s c/r) + K s^2] r dr.
    th(0)=pi, th(Rmax)=0.  fix=(j, value) fija th en el nodo j (para E(rho)).
    Devuelve dict con r, th, E (J/m^3 nm^2), rho (m_n=0)."""
    r = np.linspace(0, Rmax, N + 1)
    h = r[1] - r[0]
    rm = 0.5 * (r[1:] + r[:-1])
    free = np.ones(N + 1, bool)
    free[0] = free[-1] = False
    th_full = np.zeros(N + 1)
    th_full[0] = np.pi
    if fix is not None:
        free[fix[0]] = False
        th_full[fix[0]] = fix[1]

    def E(x):
        th = th_full.copy()
        th[free] = x
        dth = np.diff(th) / h
        tb = 0.5 * (th[1:] + th[:-1])
        s, c = np.sin(tb), np.cos(tb)
        e = Aa * (dth**2 + s**2 / rm**2) + Dd * (dth + s * c / rm) + Kk * s**2
        w = 2 * np.pi * rm * h
        de_d = (2 * Aa * dth + Dd) * w / h
        de_b = 0.5 * (Aa * 2 * s * c / rm**2 + Dd * (c * c - s * s) / rm + Kk * 2 * s * c) * w
        g = np.zeros(N + 1)
        g[1:] += de_d + de_b
        g[:-1] += -de_d + de_b
        return np.sum(e * w), g[free]

    if x0 is None:
        rho0 = 6.5 if fix is None else r[fix[0]]
        x0 = 2 * np.arctan(np.sinh(rho0 / 3.) / np.sinh(np.maximum(r, 1e-9) / 3.))
        x0[0] = np.pi
    res = minimize(E, x0[free], jac=True, method='L-BFGS-B',
                   options=dict(maxiter=30000, maxfun=60000, gtol=1e-9, ftol=1e-14))
    th = th_full.copy()
    th[free] = res.x
    cth = np.cos(th)
    i = np.argmax(cth > 0)
    rho = r[i - 1] + (0 - cth[i - 1]) / (cth[i] - cth[i - 1]) * h if i > 0 else 0.
    return dict(r=r, th=th, E=res.fun, rho=rho, ok=res.success)


def eff_params(ks, kp):
    """D y K efectivos del modelo radial promediado (helicidad optima)."""
    Dc_ = np.sqrt(D**2 + (A * (ks + kp))**2)
    Kc_ = Keff - A * (ks**2 + kp**2) / 2
    return Dc_, Kc_

# ============================================================================ 2. ansatz DW
rq = np.linspace(1e-4, 80, 8001)


def th_dw(r, rho, w):
    return 2 * np.arctan(np.sinh(rho / w) / np.sinh(r / w))


def E_dw(rho, w, Aa=A, Dd=D, Kk=Keff):
    th = th_dw(rq, rho, w)
    dth = np.gradient(th, rq)
    s, c = np.sin(th), np.cos(th)
    e = Aa * (dth**2 + s**2 / rq**2) + Dd * (dth + s * c / rq) + Kk * s**2
    return 2 * np.pi * np.trapezoid(e * rq, rq)


def dw_opt(Aa=A, Dd=D, Kk=Keff, rho_fix=None):
    if rho_fix is None:
        f = lambda p: E_dw(p[0], p[1], Aa, Dd, Kk)
        res = minimize(f, [6.5, 3.], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-6))
        return res.x, res.fun
    f = lambda p: E_dw(rho_fix, p[0], Aa, Dd, Kk)
    res = minimize(f, [3.], method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-6))
    return res.x, res.fun


def dw_integrals(rho, w):
    th = th_dw(rq, rho, w)
    dth = np.gradient(th, rq)
    s, c = np.sin(th), np.cos(th)
    I_ex = 2 * np.pi * np.trapezoid((dth**2 + s**2 / rq**2) * rq, rq)
    I_D = 2 * np.pi * np.trapezoid((dth + s * c / rq) * rq, rq)
    I_K = 2 * np.pi * np.trapezoid(s**2 * rq, rq)
    return I_ex, I_D, I_K

# ============================================================================ 3. modelo 2D
L2, h2 = 40., 0.25
ug = np.arange(-L2, L2 + h2 / 2, h2)
UU, VV = np.meshgrid(ug, ug, indexing='ij')     # axis0 = u (azimutal), axis1 = v (meridional)


def E2D(p, kp, ks, Kk=Keff, Dd=D, return_m=False):
    """Energia (J/m^3 nm^2) relativa al estado uniforme m = n, curvaturas constantes.
    p = (rho, w, psi, sp, sq, hc, hs): radio, ancho, helicidad, deformacion eliptica
    (matriz exp(S), S=[[sp,sq],[sq,-sp]]), modulacion de helicidad m=2."""
    rho, w, psi, sp_, sq_, hc, hs = p
    lam = np.hypot(sp_, sq_) + 1e-300
    ch, sh = np.cosh(lam / 2), np.sinh(lam / 2) / lam
    # M^{1/2} = exp(S/2)
    m11, m12, m22 = ch + sh * sp_, sh * sq_, ch - sh * sp_
    eu = m11 * UU + m12 * VV
    ev = m12 * UU + m22 * VV
    r = np.hypot(eu, ev) + 1e-12
    chi = np.arctan2(ev, eu)
    th = th_dw(r, rho, w)
    Phi = chi + psi + hc * np.cos(2 * chi) + hs * np.sin(2 * chi)
    st = np.sin(th)
    mu, mv, mn = st * np.cos(Phi), st * np.sin(Phi), np.cos(th)
    gu = lambda f: np.gradient(f, h2, axis=0)
    gv = lambda f: np.gradient(f, h2, axis=1)
    du = (gu(mu) + kp * mn, gu(mv), gu(mn) - kp * mu)
    dv = (gv(mu), gv(mv) + ks * mn, gv(mn) - ks * mv)
    ex = A * (sum(x * x for x in du) + sum(x * x for x in dv) - (kp**2 + ks**2))
    # curl = e_u x D_u m + e_v x D_v m  (componentes u,v,n)
    cu = dv[2]
    cv = -du[2]
    cn = du[1] - dv[0]
    dm = Dd * (mu * cu + mv * cv + mn * cn)
    an = Kk * (1 - mn**2)
    E = np.sum(ex + dm + an) * h2 * h2
    if return_m:
        return E, (mu, mv, mn)
    return E


P0 = np.array([6.5, 3.0, np.pi / 2, 0, 0, 0, 0])


def opt2D(kp, ks, p0=None, free=None):
    p0 = P0.copy() if p0 is None else np.array(p0, float)
    free = np.ones(7, bool) if free is None else np.array(free, bool)

    def f(x):
        p = p0.copy()
        p[free] = x
        return E2D(p, kp, ks)
    res = minimize(f, p0[free], method='L-BFGS-B',
                   options=dict(maxiter=500, ftol=1e-15, gtol=1e-8, eps=1e-7))
    p = p0.copy()
    p[free] = res.x
    return p, res.fun

# ============================================================================ geometria
def tanh_profile(Esp, P, a=-1.0, h0=-0.6):
    amp = -P / (2 * np.tanh(a))
    delta = (2 / Esp) * np.arccosh((2 * np.sinh(2 * a) - h0 * np.cosh(2 * a)) / h0)
    R = lambda z: R0 + amp * (np.tanh(delta * z + a) - np.tanh(delta * z - a))
    return R


def gauss_profile(aa, bb):
    return lambda z: R0 * (1 + aa * np.exp(-(z / (bb * R0))**2))


def curvatures(Rfun, z, mid=True):
    """curvaturas principales de la superficie media (offset d/2 hacia adentro)."""
    hz = z[1] - z[0]
    Rz = Rfun(z)
    R1 = np.gradient(Rz, hz)
    R2 = np.gradient(R1, hz)
    g = np.sqrt(1 + R1**2)
    ks = -R2 / g**3
    kp = 1 / (Rz * g)
    if mid:
        ks = ks / (1 - dthk / 2 * ks)
        kp = kp / (1 - dthk / 2 * kp)
    s = np.concatenate([[0], np.cumsum(0.5 * (g[1:] + g[:-1]) * hz)])
    return ks, kp, s, Rz, R1


# ============================================================================ main
if __name__ == '__main__':
    print(f"K_eff = {Keff:.4e} J/m^3, l_w = {lw:.3f} nm, Dc = {Dc*1e-9*1e3:.4f} mJ/m^2, "
          f"kappa = D/Dc = {D/Dc:.4f}")
    # --- 1. plano: solver radial
    sol = radial_solver(A, D, Keff)
    sol2 = radial_solver(A, D, Keff, N=2400)
    print(f"[radial plano] rho = {sol['rho']:.3f} nm (N=1200), {sol2['rho']:.3f} (N=2400); "
          f"E = {sol['E']*TO_AJ:.4f} aJ = {sol['E']/(A):.3f} A d  (8pi = {8*np.pi:.3f})")
    (rdw, wdw), Edw = dw_opt()
    th = th_dw(rq, rdw, wdw)
    print(f"[ansatz DW] rho = {rdw:.3f} nm, w = {wdw:.3f} nm, E = {Edw*TO_AJ:.4f} aJ "
          f"(+{(Edw-sol['E'])/sol['E']*100:.2f}% sobre exacto)")
    Iex, ID, IK = dw_integrals(rdw, wdw)
    print(f"  integrales: I_ex = {Iex:.3f}, I_D = {ID:.3f} nm, I_K = S = {IK:.2f} nm^2")
    # forma cerrada asintotica (rho >> w): w = l_w, rho = l_w / sqrt(2(1-kappa))
    rho_cf = lw / np.sqrt(2 * (1 - D / Dc))
    print(f"  forma cerrada asintotica rho = l_w/sqrt(2(1-kappa)) = {rho_cf:.2f} nm")
    # integral exacta I_D y S para el perfil exacto
    r, th = sol['r'], sol['th']
    dth = np.gradient(th, r)
    rr = np.maximum(r, 1e-9)
    S_ex = 2 * np.pi * np.trapezoid(np.sin(th)**2 * r, r)
    ID_ex = 2 * np.pi * np.trapezoid((dth * r + np.sin(th) * np.cos(th)), r)
    print(f"  perfil exacto: S = int sin^2 dA = {S_ex:.2f} nm^2, I_D = {ID_ex:.3f} nm")
    OUT.update(Keff=Keff, lw=lw, Dc_mJ=Dc * 1e-6, kappa=D / Dc, rho_exact=sol['rho'],
               E_exact_aJ=sol['E'] * TO_AJ, rho_dw=rdw, w_dw=wdw, E_dw_aJ=Edw * TO_AJ,
               S_exact=S_ex, ID_exact=ID_ex, rho_closed=rho_cf)
    # coeficientes perturbativos del modelo radial promediado (perfil exacto, 1er orden)
    c1_rad = -A / 2 * S_ex - A**2 * abs(ID_ex) / (2 * D)
    c2_rad = -A**2 * abs(ID_ex) / D
    print(f"  perturbativo (radial, sin elipse): c1 = {c1_rad*TO_AJ:.4f} aJ nm^2, "
          f"c2 = {c2_rad*TO_AJ:.4f} aJ nm^2")

    # --- E(rho) curvas: plano y cilindros
    rhos = np.linspace(0.6, 16, 25)
    curves = {}
    for lab, (ks, kp) in {'plano': (0, 0), 'cilindro R=50': (0, 1 / 45.),
                          'cilindro R=25': (0, 1 / 20.), 'panza R=80, R_s=300': (1/300., 1 / 75.)}.items():
        Dc_, Kc_ = eff_params(ks, kp)
        Ec = []
        Er = []
        prev = None
        for rh in rhos:
            Ec.append(dw_opt(A, Dc_, Kc_, rho_fix=rh)[1])
            N = 900
            j = int(round(rh / 60 * N))
            sj = radial_solver(A, Dc_, Kc_, N=N, fix=(j, np.pi / 2))
            Er.append(sj['E'])
        curves[lab] = (np.array(Ec), np.array(Er))
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for lab, (Ec, Er) in curves.items():
        l, = ax.plot(rhos, Er * TO_AJ, '-', label=lab + ' (radial exacto)')
        ax.plot(rhos, Ec * TO_AJ, '--', color=l.get_color(), lw=1)
    ax.axhline(8 * np.pi * A * TO_AJ, color='k', lw=0.8, ls=':')
    ax.text(10, 8 * np.pi * A * TO_AJ * 1.01, r'$8\pi A d$ (colapso BP)', fontsize=8)
    ax.set_xlabel(r'$\rho$ (nm)  [$m\cdot n=0$]')
    ax.set_ylabel(r'$E_{sk}-E_{unif}$ (aJ)')
    ax.set_title('E(ρ): línea = radial restringido, trazos = ansatz DW')
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'E_rho.png'), dpi=160)
    plt.close(fig)
    for lab, (Ec, Er) in curves.items():
        i = np.argmin(Er)
        bar = (8 * np.pi * A - Er[i])
        print(f"  E(rho) {lab:22s}: min en rho~{rhos[i]:.1f}, E_min={Er[i]*TO_AJ:.4f} aJ, "
              f"barrera hasta BP (8piAd) ~ {bar*TO_AJ:.3f} aJ = {bar*TO_AJ/kT300:.0f} kT")

    # --- 3. modelo 2D: calibracion plano y ajuste c1, c2
    p_flat, E_flat = opt2D(0, 0, free=[1, 1, 0, 0, 0, 0, 0])
    print(f"[2D plano] rho={p_flat[0]:.3f} w={p_flat[1]:.3f}  E={E_flat*TO_AJ:.4f} aJ "
          f"(1D DW: {Edw*TO_AJ:.4f})")
    ksl = []
    for (kp, ks) in [(0.02, 0), (0, 0.02), (0.02, 0.02), (0.02, -0.02), (0.04, 0), (0.03, 0.01),
                     (0.03, -0.01)]:
        pr, Er_ = opt2D(kp, ks, p0=p_flat, free=[1, 1, 0, 0, 0, 0, 0])   # redondo, psi fija
        ph, Eh_ = opt2D(kp, ks, p0=pr, free=[1, 1, 1, 0, 0, 0, 0])       # + helicidad
        pf, Ef_ = opt2D(kp, ks, p0=ph, free=[1, 1, 1, 1, 1, 1, 1])       # + elipse + modul.
        ksl.append((kp, ks, Er_ - E_flat, Eh_ - E_flat, Ef_ - E_flat, pf))
        print(f"  kp={kp:+.3f} ks={ks:+.3f}: dE redondo={(Er_-E_flat)*TO_AJ:+.5f} "
              f"+helic={(Eh_-E_flat)*TO_AJ:+.5f} +elipse={(Ef_-E_flat)*TO_AJ:+.5f} aJ | "
              f"rho={pf[0]:.3f} w={pf[1]:.3f} dpsi={np.degrees(pf[2]-np.pi/2):+.2f} deg "
              f"sp={pf[3]:+.4f} sq={pf[4]:+.4f} hc={pf[5]:+.4f} hs={pf[6]:+.4f}")
    Mfit = np.array([[k[0]**2 + k[1]**2, k[0] * k[1]] for k in ksl])
    fits = {}
    for j, nm in [(2, 'redondo'), (3, 'helicidad'), (4, 'completo')]:
        y = np.array([k[j] for k in ksl])
        cc, resid, *_ = np.linalg.lstsq(Mfit, y, rcond=None)
        fits[nm] = cc
        print(f"  ajuste {nm:10s}: c1 = {cc[0]*TO_AJ:+.4f}, c2 = {cc[1]*TO_AJ:+.4f} aJ nm^2;"
              f" resid rel = {np.sqrt(np.mean((Mfit@cc-y)**2))/np.std(y):.3f}")
    c1, c2 = fits['completo']
    OUT.update(c1_aJnm2=c1 * TO_AJ, c2_aJnm2=c2 * TO_AJ, c1_rad=c1_rad * TO_AJ,
               c2_rad=c2_rad * TO_AJ, fits={k: list(v * TO_AJ) for k, v in fits.items()})

    # --- 4. cilindro: radio vs R (radial efectivo) y elipse
    Rs = np.array([12, 15, 20, 25, 30, 40, 50, 60, 75, 100, 150, 300, 1e4])
    rho_cyl, rho_2d, crit = [], [], []
    for Rm in Rs:
        ks, kp = 0., 1. / Rm
        Dc_, Kc_ = eff_params(ks, kp)
        rho_cyl.append(radial_solver(A, Dc_, Kc_, Rmax=80, N=1600)['rho'])
        crit.append(Dc_ / (4 * np.sqrt(A * Kc_) / np.pi))
    print("[cilindro] R_mid, rho_radial, kappa_eff=D_c/Dc(K_c):")
    for Rm, rr_, cr in zip(Rs, rho_cyl, crit):
        print(f"   R={Rm:7.1f}  rho={rr_:6.3f}  kappa_eff={cr:.4f}")
    # R donde kappa_eff = 1 (expansion a franja)
    fcr = lambda Rm: eff_params(0, 1 / Rm)[0] / (4 * np.sqrt(A * eff_params(0, 1 / Rm)[1]) / np.pi) - 1
    R_strip = brentq(fcr, 6.0, 100)
    print(f"  kappa_eff=1 (expansion/elongacion) para R_mid = {R_strip:.2f} nm")
    OUT.update(R_strip=R_strip)
    # elipse en cilindro chico
    for Rm in (45., 25., 15.):
        pf, Ef_ = opt2D(1 / Rm, 0, p0=p_flat)
        print(f"  2D cilindro R_mid={Rm}: rho={pf[0]:.3f} w={pf[1]:.3f} "
              f"dpsi={np.degrees(pf[2]-np.pi/2):+.2f} sp={pf[3]:+.4f} sq={pf[4]:+.4f} "
              f"aspect={np.exp(np.hypot(pf[3],pf[4])):.3f} dE={(Ef_-E_flat)*TO_AJ:+.4f} aJ")
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    ax[0].semilogx(Rs[:-1], rho_cyl[:-1], 'o-')
    ax[0].axhline(sol['rho'], ls=':', c='k', label='plano')
    ax[0].axvline(R_strip, ls='--', c='r', label=r'$\kappa_{eff}=1$')
    ax[0].set_xlabel(r'$R_{mid}$ (nm)')
    ax[0].set_ylabel(r'$\rho$ (nm)')
    ax[0].legend(fontsize=8)
    ax[0].set_title('Cilindro: radio del skyrmion')
    ax[1].semilogx(Rs[:-1], crit[:-1], 's-')
    ax[1].axhline(1, c='r', ls='--')
    ax[1].set_xlabel(r'$R_{mid}$ (nm)')
    ax[1].set_ylabel(r'$D_c/D_{crit}(K_c)$')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'cilindro.png'), dpi=160)
    plt.close(fig)

    # --- 5. potencial sobre perfiles
    def U_of(Rfun, zmax=1500., nz=30001):
        z = np.linspace(-zmax, zmax, nz)
        ks, kp, s, Rz, R1 = curvatures(Rfun, z)
        U = c1 * (ks**2 + kp**2) + c2 * ks * kp
        U = U - U[0]
        F = -np.gradient(U, s)
        return z, U, F, ks, kp, Rz, R1

    def metrics(Rfun):
        z, U, F, ks, kp, Rz, R1 = U_of(Rfun)
        i0 = len(z) // 2
        hz = z[1] - z[0]
        U2 = (U[i0 + 5] - 2 * U[i0] + U[i0 - 5]) / (5 * hz)**2
        Dc_, Kc_ = eff_params(ks[i0], kp[i0])
        return dict(Fmax=np.max(np.abs(F)), U0=U[i0], U2=U2, ks0=ks[i0], kp0=kp[i0],
                    R1max=np.max(np.abs(R1)), ksmax=np.max(np.abs(ks)))

    pts = np.array([(150, 2.5), (200, 4.5), (250, 8.5), (300, 11.5), (350, 14.5), (400, 16.5),
                    (450, 19.5), (500, 21.5), (550, 24.5)])
    print("\n[frontera OOMMF] P<0 (panza). Unidades: F en fN, U en aJ y kT, U'' en aJ/nm^2")
    rows = []
    for Esp, Pc in pts:
        for sgn, nm in ((-1, 'panza'), (+1, 'cuello')):
            m = metrics(tanh_profile(Esp, sgn * Pc))
            Fn = m['Fmax'] * TO_AJ * 1e-18 / 1e-9 * 1e15   # aJ/nm -> fN
            rows.append((Esp, sgn * Pc, Fn, m['U0'] * TO_AJ, m['U2'] * TO_AJ, m['R1max'],
                         m['ksmax'] * R0, m['ks0'], m['kp0']))
            if nm == 'panza':
                Dc_, Kc_ = eff_params(m['ks0'], m['kp0'])
                rr0 = radial_solver(A, Dc_, Kc_, Rmax=60, N=1200)['rho']
                print(f"  Esp={Esp:3.0f} P={sgn*Pc:+5.1f}: Fmax={Fn:6.2f} fN  U(0)={m['U0']*TO_AJ:+.4f} aJ"
                      f" ({m['U0']*TO_AJ/kT300:+.2f} kT)  U''(0)={m['U2']*TO_AJ:+.2e}  |R'|max={m['R1max']:.3f}"
                      f"  |ks|max R0={m['ksmax']*R0:.3f}  rho(0)={rr0:.3f} nm")
    rows = np.array(rows)
    bul = rows[rows[:, 1] < 0]
    nec = rows[rows[:, 1] > 0]
    print("  (mismos puntos interpretados como CUELLO, P>0 con la formula):")
    for rw in nec:
        Dc_, Kc_ = eff_params(rw[7], rw[8])
        rr0 = radial_solver(A, Dc_, Kc_, Rmax=60, N=1200)['rho']
        print(f"  Esp={rw[0]:3.0f} P={rw[1]:+5.1f}: R(0)={R0-rw[1]:.1f} Fmax={rw[2]:6.2f} fN  U(0)={rw[3]:+.4f} aJ"
              f" ({rw[3]/kT300:+.2f} kT)  U''(0)={rw[4]:+.2e}  rho(0)={rr0:.3f} nm  kappa_eff={Dc_/(4*np.sqrt(A*Kc_)/np.pi):.3f}")
    for j, nm in [(2, 'Fmax'), (3, 'U(0)'), (4, "U''(0)")]:
        v = np.abs(nec[:, j])
        print(f"  [cuello] dispersion de {nm:8s}: media={v.mean():.3g}, CV={v.std()/v.mean()*100:.0f}%")
    OUT['boundary_neck'] = nec.tolist()
    # Pc(Esp) que predice cada criterio de 1 parametro (umbral = mediana sobre los puntos)
    zz = np.linspace(-1500, 1500, 30001)

    def crit_vals(Esp, P):
        ks, kp, s, Rz, R1 = curvatures(tanh_profile(Esp, P), zz)
        U = c1 * (ks**2 + kp**2) + c2 * ks * kp
        F = -np.gradient(U, s)
        return dict(F=np.max(np.abs(F)) * TO_AJ * 1e6, ks=np.max(np.abs(ks)) * R0,
                    Rp=np.max(np.abs(R1)))
    OUT['criterios'] = {}
    for sgn, lab in ((-1, 'panza'), (+1, 'cuello')):
        for key in ('F', 'ks', 'Rp'):
            vals = np.array([crit_vals(e_, sgn * p_)[key] for e_, p_ in pts])
            thr = np.median(vals)
            pc = []
            for e_, p_ in pts:
                try:
                    pc.append(brentq(lambda P: crit_vals(e_, sgn * P)[key] - thr, 0.05, 40))
                except ValueError:
                    pc.append(np.nan)
            pc = np.array(pc)
            rms = np.sqrt(np.nanmean((pc - pts[:, 1])**2))
            print(f"  criterio {key:2s} ({lab}): umbral={thr:.3g}  Pc_modelo={np.round(pc, 1)}  rms={rms:.2f} nm")
            OUT['criterios'][f'{lab}_{key}'] = dict(thr=thr, Pc=pc.tolist(), rms=rms)

    for j, nm in [(2, 'Fmax'), (3, 'U(0)'), (4, "U''(0)"), (5, "|R'|max"), (6, 'ks_max R0')]:
        v = np.abs(bul[:, j])
        print(f"  dispersion a lo largo de la frontera de {nm:10s}: media={v.mean():.3g}, "
              f"CV={v.std()/v.mean()*100:.0f}%")
    OUT['boundary'] = bul.tolist()

    # mapa en (Esp, P) del criterio Fmax y U(0); calibrar el umbral con los puntos
    Esps = np.linspace(100, 600, 41)
    Ps = np.linspace(0.5, 30, 40)
    FM = np.zeros((len(Ps), len(Esps)))
    UM = np.zeros_like(FM)
    U2M = np.zeros_like(FM)
    for i, P in enumerate(Ps):
        for j, Esp in enumerate(Esps):
            m = metrics(tanh_profile(Esp, -P))
            FM[i, j] = m['Fmax'] * TO_AJ * 1e6
            UM[i, j] = m['U0'] * TO_AJ
            U2M[i, j] = -m['U2'] * TO_AJ
    thrF = np.median(np.abs(bul[:, 2]))
    thrU = np.median(np.abs(bul[:, 3]))
    thrU2 = np.median(np.abs(bul[:, 4]))
    fig, ax = plt.subplots(figsize=(6, 4.5))
    cs1 = ax.contour(Esps, Ps, FM, levels=[thrF], colors='C0')
    cs2 = ax.contour(Esps, Ps, UM, levels=[thrU], colors='C1', linestyles='--')
    cs3 = ax.contour(Esps, Ps, U2M, levels=[thrU2], colors='C2', linestyles=':')
    ax.plot(pts[:, 0], pts[:, 1], 'ko', label='frontera OOMMF (P<0)')
    ax.plot([], [], 'C0-', label=f'|F|max = {thrF:.1f} fN')
    ax.plot([], [], 'C1--', label=f'ΔU(0) = {thrU*1e3:.2f} zJ')
    ax.plot([], [], 'C2:', label=f"-U''(0) = {thrU2:.1e} aJ/nm²")
    ax.set_xlabel('Esp (nm)')
    ax.set_ylabel('|P| (nm)  [panza, P<0]')
    ax.set_title('Criterios de 1 parámetro vs frontera OOMMF')
    ax.legend(fontsize=8, loc='upper left')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'frontera_tanh.png'), dpi=160)
    plt.close(fig)

    # perfiles U(z), F(z) representativos
    fig, ax = plt.subplots(2, 1, figsize=(6, 5.5), sharex=True)
    for Esp, P in [(300, -11.5), (300, 11.5), (550, -24.5), (150, -2.5)]:
        z, U, F, *_ = U_of(tanh_profile(Esp, P))
        ax[0].plot(z, U * TO_AJ * 1e3, label=f'Esp={Esp}, P={P:+}')
        ax[1].plot(z, F * TO_AJ * 1e6, label=f'Esp={Esp}, P={P:+}')
    ax[0].set_ylabel('U(z0) (zJ)')
    ax[1].set_ylabel('F = -dU/ds (fN)')
    ax[1].set_xlabel('z0 (nm)')
    ax[0].legend(fontsize=7)
    ax[0].set_xlim(-600, 600)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'potencial_tanh.png'), dpi=160)
    plt.close(fig)

    # --- Gaussiana (a, b)
    aa = np.linspace(-0.6, 0.6, 61)
    bb = np.linspace(0.5, 12, 47)
    GF = np.zeros((len(aa), len(bb)))
    GU2 = np.zeros_like(GF)
    for i, a_ in enumerate(aa):
        for j, b_ in enumerate(bb):
            z, U, F, *_ = U_of(gauss_profile(a_, b_), zmax=max(1500, 6 * b_ * R0), nz=30001)
            i0 = len(z) // 2
            hz = z[1] - z[0]
            GF[i, j] = np.max(np.abs(F)) * TO_AJ * 1e6
            GU2[i, j] = (U[i0 + 5] - 2 * U[i0] + U[i0 - 5]) / (5 * hz)**2 * TO_AJ
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    im = ax[0].pcolormesh(bb, aa, np.sign(GU2) * np.log10(np.abs(GU2) + 1e-14), cmap='RdBu',
                          shading='auto', vmin=-9, vmax=9)
    ax[0].contour(bb, aa, GU2, levels=[0], colors='k')
    ax[0].set_xlabel('b = B/R0')
    ax[0].set_ylabel('a = A/R0')
    ax[0].set_title("sign·log10|U''(0)|: rojo = máximo (repulsivo)")
    fig.colorbar(im, ax=ax[0])
    cs = ax[1].contour(bb, aa, GF, levels=[thrF / 2, thrF, 2 * thrF], colors=['C1', 'C0', 'C2'])
    ax[1].clabel(cs, fmt='%.1f fN', fontsize=7)
    # forma cerrada lineal (a pequeño): F_max = |c1| (4/sqrt(2e)) |a| /(b R0^4) ... ver modelo.md
    Rm0 = R0 - dthk / 2
    bl = np.linspace(0.5, 12, 100)
    # pendiente pequeña: dk_phi^2/ds max = (4 a / sqrt(2e)) R0/(b R0 * Rm0^3) aprox
    a_lin = thrF / (TO_AJ * 1e6) / (abs(c1) * 4 / np.sqrt(2 * np.e) * R0 / (bl * R0 * Rm0**3))
    ax[1].plot(bl, a_lin, 'k--', lw=1, label='forma cerrada O(a): a_c ∝ b')
    ax[1].plot(bl, -a_lin, 'k--', lw=1)
    ax[1].set_ylim(-0.6, 0.6)
    ax[1].set_xlabel('b = B/R0')
    ax[1].set_ylabel('a = A/R0')
    ax[1].set_title('|F|max: umbral calibrado con OOMMF (azul)')
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'gauss_ab.png'), dpi=160)
    plt.close(fig)
    # casos del paper (Costilla escalado): R0=50, B=50, A=+-25 ; y b_c donde U''(0)=0
    gam = c2 / c1
    print(f"\n[gaussiana] gamma = c2/c1 = {gam:.3f}; forma cerrada O(a): U(0) ~ (2a|c1|/R0^2)(1-gamma/b^2),"
          f" U''(0)=0 en b_c = sqrt(3 gamma) = {np.sqrt(3*gam):.3f}")
    for a_, b_ in [(0.5, 1.0), (-0.5, 1.0), (0.1, 1.0), (-0.1, 1.0), (0.5, 3.0), (-0.5, 3.0)]:
        z, U, F, ks, kp, Rz, R1 = U_of(gauss_profile(a_, b_))
        i0 = len(z) // 2
        im = np.argmin(U); iM = np.argmax(U)
        print(f"  a={a_:+.2f} b={b_:.1f}: U(0)={U[i0]*TO_AJ*1e3:+.2f} zJ ({U[i0]*TO_AJ/kT300:+.2f} kT); "
              f"min U={U[im]*TO_AJ*1e3:+.2f} zJ en z={z[im]:+.0f} nm; max U={U[iM]*TO_AJ*1e3:+.2f} zJ en z={z[iM]:+.0f};"
              f" |F|max={np.max(np.abs(F))*TO_AJ*1e6:.1f} fN")
    bscan = np.linspace(0.5, 8, 151)
    for a_ in (0.05, 0.1, 0.3, 0.5, -0.05, -0.1, -0.3, -0.5):
        u2 = []
        for b_ in bscan:
            z, U, *_ = U_of(gauss_profile(a_, b_), zmax=2500, nz=50001)
            i0 = len(z) // 2
            u2.append(U[i0 + 5] - 2 * U[i0] + U[i0 - 5])
        u2 = np.array(u2)
        ch = bscan[1:][np.sign(u2[1:]) != np.sign(u2[:-1])]
        print(f"  a={a_:+.2f}: U''(0) cambia de signo en b = {np.round(ch, 2)}  "
              f"(signo en b=0.5: {'min' if u2[0] > 0 else 'max'}, en b=8: {'min' if u2[-1] > 0 else 'max'})")
    print(f"  forma cerrada O(a): B_c = sqrt(3 gamma) R_mid = {np.sqrt(3*gam)*(R0-dthk/2):.1f} nm "
          f"(b_c = {np.sqrt(3*gam)*(R0-dthk/2)/R0:.2f})")
    OUT['gamma'] = gam
    OUT['thrF_fN'] = thrF
    OUT['thrU_aJ'] = thrU
    OUT['thrU2'] = thrU2
    with open(os.path.join(HERE, 'resultados.json'), 'w') as f:
        json.dump(OUT, f, indent=1, default=float)
    print("\nlisto; resultados.json y figuras/ escritos")
