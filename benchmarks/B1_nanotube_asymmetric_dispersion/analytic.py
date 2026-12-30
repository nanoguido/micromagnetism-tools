"""Analytic n = 0 spin-wave dispersion of a nanotube in the vortex (azimuthal) state.

Otálora, Yan, Schultheiss, Hertel & Kákay, "Curvature-induced asymmetric spin-wave dispersion",
Phys. Rev. Lett. 117, 227203 (2016), Eqs. (1)-(3) and (5):

    ω0(kz) / (γ μ0 Ms) = K0(kz) + sqrt(A0(kz) B0(kz))                                   (1)
    A0 = lex² (kz² - 1/b²) + h0 + L0(kz),   B0 = lex² kz² + h0 + J0(kz)                  (2)
    J0 = (π/S) ∫ dk k³ Γ0(k)² / (2 (k² + kz²))
    K0 = (π/S) ∫ dk k² kz Γ0(k) Λ0(k) / (k² + kz²)                                        (3)
    L0 = (π/S) ∫ dk 2 k kz² Λ0(k)² / (k² + kz²)
    Δf = |f(kz) - f(-kz)| = (γ μ0 Ms / π) |K0(kz)|                                         (5)

with Λn(k) = ∫_r^R ρ Jn(kρ) dρ, Γ0 = -2 Λ1, S = π (R² - r²), b⁻² = 2π ln(R/r) / S, lex² = 2A/(μ0 Ms²) and h0 the
circular (azimuthal) field in units of Ms. (The paper prints Λ0 and "Γ0 = -2Λ1"; Λ1 is read as the first-order
analogue of Λ0, which makes J0 the radial and L0 the axial dynamic demagnetizing factors: J0(0) = 1 and
J0 + L0 -> 1 in the thin-shell limit, both checked below.) Closed forms:
Λ0(k) = [R J1(kR) - r J1(kr)] / k, Λ1(k) = [F(kR) - F(kr)] / k² with F(x) = (π x / 2)(J1(x) H0(x) - J0(x) H1(x))
(Struve functions H0, H1).

Sign: Eq. (1) gives f(kz) for one circulation sense. Reversing the circulation (or the propagation direction)
maps kz -> -kz, so only |Δf| and the sign relative to the chirality are physical (see README).
"""
from __future__ import annotations

import numpy as np
from scipy.special import j0, j1, struve

MU0 = 4e-7 * np.pi
GAMMA_LL = 1.7595e11   # rad/(s T), mumax3 default GammaLL


def _F1(x):
    return 0.5 * np.pi * x * (j1(x) * struve(0, x) - j0(x) * struve(1, x))


def lambda0(k, r, R):
    k = np.asarray(k, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = (R * j1(k * R) - r * j1(k * r)) / k
    return np.where(k > 0, out, 0.5 * (R * R - r * r))


def lambda1(k, r, R):
    k = np.asarray(k, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = (_F1(k * R) - _F1(k * r)) / (k * k)
    return np.where(k > 0, out, 0.0)


class TubeKernels:
    """Tabulates Λ0, Λ1 on a k grid once and evaluates J0, K0, L0 for many kz (trapezoidal rule)."""

    def __init__(self, r, R, kmax_factor=600.0, nk=400000):
        self.r, self.R = r, R
        d = R - r
        self.k = np.linspace(0.0, kmax_factor / d, nk)
        self.L0 = lambda0(self.k, r, R)
        self.G0 = -2.0 * lambda1(self.k, r, R)
        self.S = np.pi * (R * R - r * r)

    def integrals(self, kz):
        k, S = self.k, self.S
        kz = float(kz)
        den = k * k + kz * kz
        den = np.where(den > 0, den, np.inf)
        J = np.pi / S * np.trapezoid(k ** 3 * self.G0 ** 2 / (2 * den), k)
        K = np.pi / S * np.trapezoid(k ** 2 * kz * self.G0 * self.L0 / den, k)
        L = np.pi / S * np.trapezoid(2 * k * kz * kz * self.L0 ** 2 / den, k)
        return J, K, L


def dispersion(kz, r, R, Ms, Aex, B0, gamma=GAMMA_LL, kernels=None):
    """f(kz) in Hz of the n = 0 mode, Eq. (1). kz in rad/m (array), B0 = μ0 H0 (T) circular field."""
    ker = kernels or TubeKernels(r, R)
    lex2 = 2 * Aex / (MU0 * Ms * Ms)
    S = np.pi * (R * R - r * r)
    binv2 = 2 * np.pi * np.log(R / r) / S
    h0 = B0 / (MU0 * Ms)
    out = []
    for q in np.atleast_1d(kz):
        J, K, L = ker.integrals(q)
        A0 = lex2 * (q * q - binv2) + h0 + L
        B0_ = lex2 * q * q + h0 + J
        out.append(K + np.sqrt(A0 * B0_) if A0 * B0_ >= 0 else np.nan)
    return gamma * MU0 * Ms / (2 * np.pi) * np.array(out)


def asymmetry(kz, r, R, Ms, gamma=GAMMA_LL, kernels=None):
    """Δf(kz) = f(kz) - f(-kz) = (γ μ0 Ms / π) K0(kz), Eq. (5) with sign."""
    ker = kernels or TubeKernels(r, R)
    return np.array([gamma * MU0 * Ms / np.pi * ker.integrals(q)[1] for q in np.atleast_1d(kz)])


def fmr_limit(r, R, Ms, Aex, B0, gamma=GAMMA_LL):
    """kz = 0 limit quoted in the PRL: f = (γ/2π) sqrt((B0 - Bu)(B0 + μ0 Ms)), Bu = μ0 Ms lex²/b²."""
    lex2 = 2 * Aex / (MU0 * Ms * Ms)
    S = np.pi * (R * R - r * r)
    Bu = MU0 * Ms * lex2 * 2 * np.pi * np.log(R / r) / S
    return gamma / (2 * np.pi) * np.sqrt((B0 - Bu) * (B0 + MU0 * Ms))


# PRL parameters: permalloy tube, R = 30 nm, d = 10 nm, μ0 Ms = 1 T, A = 13 pJ/m
PRL = dict(r=20e-9, R=30e-9, Ms=1.0 / MU0, Aex=13e-12)


if __name__ == "__main__":
    ker = TubeKernels(PRL["r"], PRL["R"])
    J, K, L = ker.integrals(0.0)
    print(f"kz=0: J0={J:.5f} (expect 1)  K0={K:.1e}  L0={L:.1e}")
    for q in (20e6, 60e6, 200e6, 1e9):
        J, K, L = ker.integrals(q)
        print(f"kz={q * 1e-6:6.0f} rad/um: J0={J:.4f} L0={L:.4f} J0+L0={J + L:.4f} K0={K:+.4f}")
    for B in (0.08, 1.0):
        kz = np.array([-100e6, -50e6, 0.0, 50e6, 100e6])
        f = dispersion(kz, PRL["r"], PRL["R"], PRL["Ms"], PRL["Aex"], B, kernels=ker)
        print(f"B={B} T: f(kz=-100,-50,0,50,100 rad/um) =", np.round(f * 1e-9, 3),
              " FMR limit", round(fmr_limit(PRL["r"], PRL["R"], PRL["Ms"], PRL["Aex"], B) * 1e-9, 3))
    kz = np.linspace(1e6, 150e6, 150)
    df = asymmetry(kz, PRL["r"], PRL["R"], PRL["Ms"], kernels=ker)
    i = np.argmax(np.abs(df))
    print(f"max |Δf| = {abs(df[i]) * 1e-9:.3f} GHz at kz = {kz[i] * 1e-6:.1f} rad/um (λ = {2 * np.pi / kz[i] * 1e9:.0f} nm)")
