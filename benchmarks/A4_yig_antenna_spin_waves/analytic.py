"""Analytic Damon-Eshbach dispersion, group velocity and decay length of a thin in-plane magnetized film.

Notation: B = mu0 H (bias, T), Ms, Meff = Ms - H_ani (A/m; Meff > Ms for easy-plane anisotropy), thickness d,
exchange Aex, gamma in rad/(s T), wave vector k perpendicular to M (Damon-Eshbach geometry).

* Kalinikos-Slavin lowest mode with exchange (B. A. Kalinikos and A. N. Slavin, J. Phys. C 19, 7013 (1986);
  Qin et al., arXiv:1810.04973, Eq. (4) for theta_H = 0 and Aex = 0, Ms = Meff):

      omega² = gamma² (B1)(B2),  B1 = B + Bex + mu0 Ms (1 - P),   B2 = B + Bex + mu0 (Meff - Ms) + mu0 Ms P
      P = (1 - e^{-kd}) / (kd)    (out-of-plane dynamic demagnetizing factor),  Bex = 2 Aex k² / Ms

  (k -> 0: Kittel, omega = gamma sqrt(B (B + mu0 Meff))).
* Exact Damon-Eshbach surface mode without exchange (Talalaevskij et al., PRB 95, 064409 (2017), Eq. (5)):
      omega² = gamma² [ (B + mu0 Meff / 2)² - (mu0 Meff / 2)² e^{-2kd} ]
  group velocity Eq. (6): v_g = gamma² d (mu0 Meff)² e^{-2kd} / (4 omega)
  attenuation length Eq. (7): L_att = v_g tau = gamma d (mu0 Meff)² e^{-2kd} / (2 alpha omega (mu0 Meff + 2B)).
* Damping: amplitude relaxation rate of an elliptical mode Gamma = alpha gamma (B1 + B2) / 2 (= the tau of Eq. (7));
  Qin et al. use tau = 1 / (2 pi alpha f) (circular approximation). Decay length l_d = v_g / Gamma.
"""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi


def _P(k, d):
    kd = np.asarray(k, float) * d
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(kd > 1e-12, (1 - np.exp(-kd)) / np.where(kd > 1e-12, kd, 1.0), 1 - kd / 2)


def ks_fields(k, B, Ms, Meff, d, Aex=0.0):
    k = np.abs(np.asarray(k, float))
    P = _P(k, d)
    Bex = 2 * Aex * k * k / Ms if Aex else 0.0 * k
    B1 = B + Bex + MU0 * Ms * (1 - P)
    B2 = B + Bex + MU0 * (Meff - Ms) + MU0 * Ms * P
    return B1, B2


def ks_omega(k, B, Ms, Meff, d, Aex=0.0, gamma=1.7595e11):
    B1, B2 = ks_fields(k, B, Ms, Meff, d, Aex)
    return gamma * np.sqrt(B1 * B2)


def de_omega(k, B, Meff, d, gamma=1.7595e11):
    """Talalaevskij Eq. (5)."""
    M = MU0 * Meff
    return gamma * np.sqrt((B + M / 2) ** 2 - (M / 2) ** 2 * np.exp(-2 * np.abs(k) * d))


def de_vg(k, B, Meff, d, gamma=1.7595e11):
    """Talalaevskij Eq. (6)."""
    M = MU0 * Meff
    return gamma ** 2 * d * M ** 2 * np.exp(-2 * np.abs(k) * d) / (4 * de_omega(k, B, Meff, d, gamma))


def de_latt(k, B, Meff, d, alpha, gamma=1.7595e11):
    """Talalaevskij Eq. (7) (omega from Eq. (5))."""
    M = MU0 * Meff
    w = de_omega(k, B, Meff, d, gamma)
    return gamma * d * M ** 2 * np.exp(-2 * np.abs(k) * d) / (2 * alpha * w * (M + 2 * B))


def ks_vg(k, B, Ms, Meff, d, Aex=0.0, gamma=1.7595e11, h=1e2):
    """d omega / d k (m/s), central difference (k in rad/m)."""
    k = np.asarray(k, float)
    return (ks_omega(k + h, B, Ms, Meff, d, Aex, gamma) - ks_omega(np.abs(k - h), B, Ms, Meff, d, Aex, gamma)) / (2 * h)


def ks_decay_length(k, B, Ms, Meff, d, alpha, Aex=0.0, gamma=1.7595e11):
    """l_d = v_g / Gamma with Gamma = alpha gamma (B1 + B2) / 2 (amplitude decay length)."""
    B1, B2 = ks_fields(k, B, Ms, Meff, d, Aex)
    return ks_vg(k, B, Ms, Meff, d, Aex, gamma) / (alpha * gamma * (B1 + B2) / 2)


def ks_k_of_f(f, B, Ms, Meff, d, Aex=0.0, gamma=1.7595e11, kmax=50e6):
    """Invert f(k) (monotonic DE branch) by bisection -> k (rad/m); NaN below the FMR frequency."""
    f = np.atleast_1d(np.asarray(f, float))
    out = np.full(f.shape, np.nan)
    for i, fv in enumerate(f):
        lo, hi = 0.0, kmax
        if ks_omega(lo, B, Ms, Meff, d, Aex, gamma) / (2 * np.pi) > fv:
            continue
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if ks_omega(mid, B, Ms, Meff, d, Aex, gamma) / (2 * np.pi) < fv:
                lo = mid
            else:
                hi = mid
        out[i] = 0.5 * (lo + hi)
    return out


def bias_for(f, k, Ms, Meff, d, Aex=0.0, gamma=1.7595e11):
    """Bias field B (T) at which the DE wave of wave vector k has frequency f (bisection)."""
    lo, hi = 0.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if ks_omega(k, mid, Ms, Meff, d, Aex, gamma) / (2 * np.pi) < f:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------- reference parameter sets
# Qin et al., arXiv:1810.04973: 40-nm PLD YIG, Ms = 115 kA/m, Meff = 184 kA/m (H_ani = -69 kA/m), gamma/2pi = 28 GHz/T,
# alpha = 3.5e-4; CPW with 2-um signal and ground lines and 1.6-um gaps, signal lines 45 um apart; bias 15.5 mT (DE).
QIN40 = dict(Ms=115e3, Meff=184e3, d=40e-9, Aex=3.5e-12, gamma=2 * np.pi * 28e9, alpha=3.5e-4, B=15.5e-3)
# Talalaevskij et al., PRB 95, 064409 (2017), Table I, 38-nm sputtered YIG: mu0 Ms = 150 mT, mu0 Meff = 227 mT,
# gamma/2pi = 29.0 GHz/T; alpha = 2.8e-3 (the value of their mumax3 simulations; Ti/Au cap raises alpha ~10x);
# CPW: signal 2 um, gap 1.5 um, 150 nm thick on 20 nm Al2O3; f = 6 GHz.
TALA38 = dict(Ms=0.150 / MU0, Meff=0.227 / MU0, d=38e-9, Aex=3.5e-12, gamma=2 * np.pi * 29.0e9, alpha=2.8e-3)


if __name__ == "__main__":
    q = QIN40
    for kk in (0.0, 0.72e6, 1.87e6, 5e6, 10e6):
        f = ks_omega(kk, q["B"], q["Ms"], q["Meff"], q["d"], q["Aex"], q["gamma"]) / (2 * np.pi)
        vg = ks_vg(max(kk, 1e3), q["B"], q["Ms"], q["Meff"], q["d"], q["Aex"], q["gamma"])
        print(f"Qin 40 nm, 15.5 mT: k={kk * 1e-6:5.2f} rad/um  f={f * 1e-9:.3f} GHz  v_g={vg:7.1f} m/s")
    t = TALA38
    k1 = 0.83e6
    B = bias_for(6e9, k1, t["Ms"], t["Meff"], t["d"], t["Aex"], t["gamma"])
    print(f"Talalaevskij 38 nm: bias for f=6 GHz at k1={k1 * 1e-6} rad/um: {B * 1e3:.2f} mT")
    print("  L (KS, Gamma) =", ks_decay_length(k1, B, t["Ms"], t["Meff"], t["d"], t["alpha"], t["Aex"], t["gamma"]) * 1e6, "um")
    print("  L (Eq. 7)     =", de_latt(k1, B, t["Meff"], t["d"], t["alpha"], t["gamma"]) * 1e6, "um")
