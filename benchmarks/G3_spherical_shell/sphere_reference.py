"""Axially symmetric states of a thin spherical shell with easy-normal anisotropy and no DMI
(Kravchuk et al., PRB 94, 144402 (2016), arXiv:1606.02598), by direct minimization.

m lies in the meridian plane at angle alpha(theta) from the z axis (theta: polar angle on the sphere,
Theta = alpha - theta the angle from the normal). In units of E_BP = 8 pi A L and l = sqrt(A/K):

  E = 1/4 int_0^pi [ alpha'^2 + sin^2(alpha)/sin^2(theta) + R^2 sin^2(alpha - theta) ] sin(theta) dtheta

Hedgehog alpha = theta: E = 1 for every R. Onion (3D-onion, Q = 0): alpha(0) = alpha(pi) = 0, m ~ z. On the sphere
the skyrmion is homotopic to the onion: it is what the onion turns into when its symmetric profile becomes unstable
for R > R1 (paper: R0 = 1.842, R1 = 2.458); an asymmetric initial guess finds it.
"""
import numpy as np
from scipy.optimize import minimize


class Sphere:
    def __init__(self, R, n=2000):
        self.R = R
        self.t = np.linspace(0, np.pi, n + 1)
        self.h = self.t[1] - self.t[0]
        self.tm = 0.5 * (self.t[1:] + self.t[:-1])

    def energy(self, x):
        a = np.concatenate([[0.0], x, [0.0]])          # alpha(0) = alpha(pi) = 0 (onion class)
        ap = np.diff(a) / self.h
        am = 0.5 * (a[1:] + a[:-1])
        st = np.sin(self.tm)
        f = 0.25 * (ap**2 + np.sin(am)**2 / st**2 + self.R**2 * np.sin(am - self.tm)**2) * st
        E = np.sum(f) * self.h
        fa = 0.25 * 2 * ap * st
        fb = 0.25 * (np.sin(2 * am) / st**2 + self.R**2 * np.sin(2 * (am - self.tm))) * st
        g = np.zeros_like(a)
        g[1:] += fa + 0.5 * self.h * fb
        g[:-1] += -fa + 0.5 * self.h * fb
        return E, g[1:-1]

    def relax(self, a0):
        r = minimize(self.energy, a0[1:-1], jac=True, method="L-BFGS-B",
                     options=dict(maxiter=100000, gtol=1e-11, ftol=1e-15))
        return r.fun, np.concatenate([[0.0], r.x, [0.0]])


def onion(R, asym=0.0):
    s = Sphere(R)
    # symmetric onion guess alpha ~ 0 (m ~ z); asym tilts it towards a skyrmion at the south pole
    a0 = 0.3 * np.sin(2 * s.t) + asym * np.sin(s.t)
    E, a = s.relax(a0)
    return s, E, a


def skyrmion_radius(s, a):
    """Lateral radius R sin(theta_s) where m.n = cos(alpha - theta) = 0, nearest to a pole."""
    c = np.cos(a - s.t)
    i = np.nonzero(np.sign(c[1:]) != np.sign(c[:-1]))[0]
    return [s.R * np.sin(s.t[k] + s.h * c[k] / (c[k] - c[k + 1])) for k in i]


REF = {}  # filled by main(): R -> (E_onion_sym, E_skyrmion, skyrmion lateral radius)


if __name__ == "__main__":
    from scipy.optimize import brentq
    E0 = lambda R: onion(R)[1] - 1.0
    R0 = brentq(E0, 1.5, 2.2, xtol=1e-5)
    print(f"R0 (E_onion = E_hedgehog = E_BP): {R0:.4f} l   (paper 1.842)")
    rows = []
    for R in (1.6, 1.8, 2.0, 2.2, 2.4, 2.5, 2.6, 2.8, 3.0):
        s, Es, a_s = onion(R)
        s, Ea, a_a = onion(R, asym=1.0)
        print(f"R={R}: E_onion sym {Es:.5f}  asym-start {Ea:.5f}  m.n zeros {np.round(skyrmion_radius(s, a_a), 3)}  "
              f"alpha_max/pi {a_a.max()/np.pi:.3f}")
        rr = skyrmion_radius(s, a_a)
        rows.append((R, Es, Ea, rr[0] if Ea < Es - 1e-4 else np.nan))
    np.savetxt("reference.csv", rows, delimiter=",", fmt="%.6f",
               header=f"R0={R0:.5f}\nR_l,E_onion_sym_EBP,E_asym_start_EBP,skyrmion_radius_l", comments="# ")
