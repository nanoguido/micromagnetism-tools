"""Radially symmetric skyrmion states on a Gaussian bump z = A exp(-r^2/(2 r0^2)).

Direct minimization of the reduced energy, Eq. (4) of Kravchuk et al.,
PRB 97, 064403 (2018) [arXiv:1706.05653], in units of E_BP = 8 pi A_ex L,
lengths in units of the magnetic length l = sqrt(A_ex/K):

  E = 1/4 int_0^inf [ Th'^2 + 2 Th' (d sin^2 Th - k1) + Xi sin^2 Th
                      - 2 k2 (r'/r) sin Th cos Th + k1^2 + k2^2 ] r(s) ds
  Xi = 1 + r'^2/r^2 - k2^2 + d H,  H = k1 + k2,
  m = sin Th e_s + cos Th n,  Th(0) = pi.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import cumulative_trapezoid


def bump_geometry(A, r0=1.0, S=16.0, ds=0.004):
    """Arc-length parameterization of the Gaussian profile."""
    r = np.linspace(0, 40.0 * max(1, r0), 400001)
    zp = -A * r / r0**2 * np.exp(-r**2 / (2 * r0**2))
    zpp = -A / r0**2 * (1 - r**2 / r0**2) * np.exp(-r**2 / (2 * r0**2))
    s_of_r = cumulative_trapezoid(np.sqrt(1 + zp**2), r, initial=0)
    s = np.arange(0, S + ds / 2, ds)
    sm = 0.5 * (s[1:] + s[:-1])  # midpoints

    def at(ss):
        rr = np.interp(ss, s_of_r, r)
        zpi = -A * rr / r0**2 * np.exp(-rr**2 / (2 * r0**2))
        zppi = -A / r0**2 * (1 - rr**2 / r0**2) * np.exp(-rr**2 / (2 * r0**2))
        q = np.sqrt(1 + zpi**2)
        k1 = zppi / q**3
        with np.errstate(invalid="ignore", divide="ignore"):
            k2 = np.where(rr > 0, zpi / (rr * q), zppi)
        rp = 1 / q
        return rr, rp, k1, k2

    return s, sm, at(sm)


class Model:
    def __init__(self, A, d, r0=1.0, S=16.0, ds=0.004):
        self.s, self.sm, (self.r, self.rp, self.k1, self.k2) = bump_geometry(A, r0, S, ds)
        self.ds = self.s[1] - self.s[0]
        self.d = d
        H = self.k1 + self.k2
        self.Xi = 1 + self.rp**2 / self.r**2 - self.k2**2 + d * H
        self.c0 = 0.25 * np.sum((self.k1**2 + self.k2**2) * self.r) * self.ds  # geometric constant

    def energy(self, x):
        th = np.concatenate([[np.pi], x])
        a = np.diff(th) / self.ds
        b = 0.5 * (th[1:] + th[:-1])
        sb, cb = np.sin(b), np.cos(b)
        r, k1, k2, rp, d = self.r, self.k1, self.k2, self.rp, self.d
        f = 0.25 * r * (a**2 + 2 * a * (d * sb**2 - k1) + self.Xi * sb**2 - 2 * k2 * rp / r * sb * cb)
        E = np.sum(f) * self.ds + self.c0
        fa = 0.25 * r * (2 * a + 2 * (d * sb**2 - k1))
        fb = 0.25 * r * (2 * a * d * 2 * sb * cb + self.Xi * 2 * sb * cb - 2 * k2 * rp / r * (cb**2 - sb**2))
        g = np.zeros_like(th)
        g[1:] += fa + 0.5 * self.ds * fb
        g[:-1] += -fa + 0.5 * self.ds * fb
        return E, g[1:]

    def relax(self, th0):
        res = minimize(self.energy, th0[1:], jac=True, method="L-BFGS-B",
                       options=dict(maxiter=200000, maxfun=400000, gtol=1e-10, ftol=1e-15, maxcor=30))
        th = np.concatenate([[np.pi], res.x])
        return res.fun, th

    def radius(self, th):
        """Arc length s and radius r where cos Th = 0 (first crossing from the centre); None if none."""
        c = np.cos(th)
        i = np.where(np.sign(c[1:]) != np.sign(c[:-1]))[0]
        if len(i) == 0:
            return None, None
        i = i[0]
        s = self.s[i] + self.ds * c[i] / (c[i] - c[i + 1])
        return s, np.interp(s, self.sm, self.r)


def guess(m, R, w=0.3, target=0.0):
    """Initial guess: pi at the centre, a wall of width w at arc length R towards target."""
    s = m.s
    return target + (np.pi - target) * 0.5 * (1 - np.tanh((s - R) / w))


def states(A, d, r0=1.0, radii=(0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0)):
    """Collect distinct local minima reached from a set of initial guesses."""
    m = Model(A, d, r0)
    found = []
    for target in (0.0, 2 * np.pi, np.pi):
        for R in (radii if target != np.pi else (0.0,)):
            th0 = guess(m, R, target=target) if target != np.pi else np.full_like(m.s, np.pi)
            E, th = m.relax(th0)
            Q = 0.5 * (np.cos(th[-1]) - np.cos(th[0]))
            s_R, r_R = m.radius(th)
            key = (round(E, 4), round(Q))
            if all(abs(E - f[0]) > 2e-4 or round(Q) != f[1] for f in found):
                found.append((E, round(Q), s_R, r_R, th))
    found.sort(key=lambda f: f[0])
    return m, found


# Appendix E of the paper: energies (units of E_BP) of the stable states at the points of Fig. 3
PAPER = [  # (A, d, state, E_paper)
    (2, 0.0, "II", 1.094), (2, 0.0, "IIp", 0.225),
    (2, 1.2, "IV", 0.630), (2, 1.2, "IIp", 0.155),
    (2, -0.368, "I", 1.201), (2, -0.368, "II", 1.201), (2, -0.368, "IIp", 0.245),
    (2, -1.2, "I", -0.282), (2, -1.2, "IIp", 0.283),
]
# initial guesses (wall position in units of l, Θ(∞)) that lead to each state
SEEDS = {"IIp": (None, np.pi), "II": (0.3, 0.0), "I": (2.5, 2 * np.pi), "IV": (4.0, 0.0)}


def solve(A, d, state):
    m = Model(A, d)
    R, target = SEEDS[state]
    if state == "I" and d < -1:
        R = 2.5
    th0 = np.full_like(m.s, np.pi) if R is None else guess(m, R, target=target)
    E, th = m.relax(th0)
    b = 0.5 * (th[1:] + th[:-1])
    Ean = 0.25 * np.sum(np.sin(b) ** 2 * m.r) * m.ds
    sR, rR = m.radius(th)
    return m, E, Ean, th, sR, rR


if __name__ == "__main__":
    import os
    import csv
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, "profiles"), exist_ok=True)
    rows = []
    for A, d, state, Ep in PAPER:
        m, E, Ean, th, sR, rR = solve(A, d, state)
        rows.append(dict(A=A, d=d, state=state, E_paper=Ep, E_1d=round(E, 5), E_anis_1d=round(Ean, 5),
                         s_R=None if sR is None else round(sR, 5), r_R=None if rR is None else round(rR, 5)))
        print(rows[-1], flush=True)
        if A == 2 and d in (0.0, -0.368):
            # Θ at the nodes s_i; r at the nodes from the midpoint table
            r_nodes = np.interp(m.s, m.sm, m.r, left=0.0)
            np.savetxt(os.path.join(here, "profiles", f"A{A}_d{d:+.3f}_{state}.txt"),
                       np.column_stack([m.s, r_nodes, th]), header=f"Kravchuk 2018 Eq.(4), A={A}, r0=1, d={d}, "
                       f"state {state}, E={E:.5f} E_BP\ns(l) r(l) Theta(rad)", fmt="%.8e")
    with open(os.path.join(here, "reference.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
