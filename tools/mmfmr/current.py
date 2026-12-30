"""Current-driven skyrmion motion: Thiele equation from a simulated profile.

For a rigid texture m(r - v t) in a film, projecting the Landau-Lifshitz-Gilbert
equation with the mumax3 torques onto the translation modes gives

    (α D_ij - G_ij) v_j = -F_i ,

with the gyrotensor G_ij = ∫ m·(∂_i m × ∂_j m) d²r (G_xy = 4π Q),
the dissipation tensor D_ij = ∫ ∂_i m·∂_j m d²r, and the driving force F_i
(all per unit thickness, so the film thickness drops out):

* spin-orbit torque (mumax3 Slonczewski term with Lambda = 1, i.e. FixedLayer
  = p, J = j, Pol = θ_SH, or the fork's ext_Jhm with p = n × j/|j|)::

      F_i = -γ a_DL ∫ ∂_i m·(p × m) d²r,   a_DL = ħ θ_SH j / (2 e d Ms)   (tesla)

  The field-like part (EpsilonPrime) exerts no force on a localized texture.

* Zhang-Li torque (mumax3 J, Pol, xi)::

      (α D - G) v = (G - ξ D) u,   u = μ_B P j / (e Ms (1 + ξ²))

  mumax3's J is the electrical current: electrons and, for ξ = α, the texture
  move along -J (v = -u).

All constants are those of the mumax3 CUDA kernels.
"""
from __future__ import annotations

import numpy as np

__all__ = ["HBAR", "QE", "MUB", "GAMMA_LL", "thiele_tensors", "sot_force",
           "solve_thiele", "thiele_sot", "thiele_stt", "stt_u", "sot_field", "fit_velocity"]

HBAR = 1.05457173e-34      # J s (cuda/constants.h)
QE = 1.60217646e-19        # C
MUB = 9.2740091523e-24     # J/T
GAMMA_LL = 1.7595e11       # rad/(T s), mumax3 GammaLL


def _grad(m, step, periodic):
    """∂x m, ∂y m of a 2D field m[ny, nx, 3]."""
    if periodic:
        dx = (np.roll(m, -1, axis=1) - np.roll(m, 1, axis=1)) / (2 * step[0])
        dy = (np.roll(m, -1, axis=0) - np.roll(m, 1, axis=0)) / (2 * step[1])
    else:
        dx = np.gradient(m, step[0], axis=1)
        dy = np.gradient(m, step[1], axis=0)
    return dx, dy


def thiele_tensors(m, step, periodic=True):
    """G_xy and D = (D_xx + D_yy)/2 (m², i.e. per unit thickness) of a 2D texture m[ny, nx, 3].

    Also returns D_xx, D_yy, D_xy for inspection.
    """
    dx, dy = _grad(m, step, periodic)
    dA = step[0] * step[1]
    g = np.sum(np.einsum("...i,...i", m, np.cross(dx, dy))) * dA
    dxx = np.sum(np.einsum("...i,...i", dx, dx)) * dA
    dyy = np.sum(np.einsum("...i,...i", dy, dy)) * dA
    dxy = np.sum(np.einsum("...i,...i", dx, dy)) * dA
    return dict(Gxy=g, D=0.5 * (dxx + dyy), Dxx=dxx, Dyy=dyy, Dxy=dxy, Q=g / (4 * np.pi))


def sot_field(j, theta_sh, ms, thickness):
    """Damping-like SOT amplitude a_DL = ħ θ_SH j / (2 e d Ms) (tesla)."""
    return HBAR * theta_sh * j / (2 * QE * thickness * ms)


def sot_force(m, step, p, a_dl, periodic=True):
    """F_i = -γ a_DL ∫ ∂_i m·(p × m) d²r (m²/s per unit thickness)."""
    dx, dy = _grad(m, step, periodic)
    pxm = np.cross(np.asarray(p, float), m)
    dA = step[0] * step[1]
    fx = -GAMMA_LL * a_dl * np.sum(np.einsum("...i,...i", dx, pxm)) * dA
    fy = -GAMMA_LL * a_dl * np.sum(np.einsum("...i,...i", dy, pxm)) * dA
    return np.array([fx, fy])


def solve_thiele(Gxy, D, alpha, rhs):
    """Solves (α D 1 - G) v = rhs with G = [[0, Gxy], [-Gxy, 0]]."""
    M = np.array([[alpha * D, -Gxy], [Gxy, alpha * D]])
    return np.linalg.solve(M, np.asarray(rhs, float))


def thiele_sot(m, step, alpha, p, a_dl, periodic=True):
    """Thiele velocity (vx, vy) (m/s) for SOT with polarization p and amplitude a_DL (T)."""
    t = thiele_tensors(m, step, periodic)
    F = sot_force(m, step, p, a_dl, periodic)
    return solve_thiele(t["Gxy"], t["D"], alpha, -F), t, F


def stt_u(j, pol, ms, xi=0.0):
    """Zhang-Li drift velocity u = μ_B P j / (e Ms (1+ξ²)) (m/s), as in mumax3."""
    return MUB * pol * j / (QE * ms * (1 + xi * xi))


def thiele_stt(Gxy, D, alpha, xi, u):
    """Thiele velocity for Zhang-Li torque: (α D - G) v = (G - ξ D) u, u a 2-vector (m/s)."""
    u = np.asarray(u, float)
    G = np.array([[0.0, Gxy], [-Gxy, 0.0]])
    return solve_thiele(Gxy, D, alpha, G @ u - xi * D * u)


def fit_velocity(t, x, tmin=None, tmax=None):
    """Least-squares slope of x(t) on [tmin, tmax] and its standard error."""
    t = np.asarray(t, float)
    x = np.asarray(x, float)
    sel = np.ones_like(t, bool)
    if tmin is not None:
        sel &= t >= tmin
    if tmax is not None:
        sel &= t <= tmax
    A = np.vstack([t[sel], np.ones(sel.sum())]).T
    coef, res, *_ = np.linalg.lstsq(A, x[sel], rcond=None)
    n = sel.sum()
    err = np.sqrt(res[0] / max(n - 2, 1) / np.sum((t[sel] - t[sel].mean()) ** 2)) if res.size else 0.0
    return coef[0], err
