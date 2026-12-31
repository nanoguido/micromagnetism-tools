#!/usr/bin/env python3
"""
Symbolic derivation (sympy) of the thin-layer micromagnetic energy on a
surface of revolution r(z,phi) = (R(z) cos phi, R(z) sin phi, z), and its reduction
for a Bloch skyrmion (collective coordinates).

Conventions
-----------
* Right-handed orthonormal frame (e_u, e_v, n) = (e_phi, e_s, n), with n = e_phi x e_s the
  OUTWARD normal: n = (cos phi, sin phi, -R')/g,  g = sqrt(1+R'^2).
* Arc-length derivatives: D_u = (1/R) d/dphi,  D_v = d/ds = (1/g) d/dz.
* Principal curvatures (positive for a surface that is convex seen from outside):
      kappa_s   = -R''/g^3     (meridional; > 0 in a bulge, < 0 in a neck)
      kappa_phi = 1/(R g)      (azimuthal)
  and the "connection" (geodesic curvature of the parallels)  Omega = R'/(R g).
* m = m_u e_phi + m_v e_s + m_n n.
* Energy (per unit volume, thin layer of thickness d, m independent of the normal):
      e = A (|D_u m|^2 + |D_v m|^2) + D m.(curl m) + K_eff (1 - m_n^2)
  (mumax3-style bulk DMI "Dbulk": D m.(nabla x m); local demag -> K_eff = K - mu0 Ms^2/2).

Run:  python3 derivation.py      (prints results and LaTeX)
"""
import sympy as sp

sp.init_printing(use_unicode=True)
TEX = []


def show(name, expr):
    print(f"\n--- {name} ---")
    sp.pprint(expr)
    TEX.append((name, sp.latex(expr)))


# ---------------------------------------------------------------------------
# 1. Geometry of the surface of revolution and frame relations
# ---------------------------------------------------------------------------
z, ph = sp.symbols('z phi', real=True)
R = sp.Function('R', positive=True)(z)
Rp, Rpp = R.diff(z), R.diff(z, 2)
g = sp.sqrt(1 + Rp**2)
c, s = sp.cos(ph), sp.sin(ph)
X = sp.Matrix([R*c, R*s, z])
e_v = X.diff(z) / g          # e_s (meridional)
e_u = X.diff(ph) / R         # e_phi (azimuthal)
n = e_u.cross(e_v)           # outward normal

Dv = lambda V: V.diff(z) / g
Du = lambda V: V.diff(ph) / R

ks = -Rpp / g**3
kp = 1 / (R * g)
Om = Rp / (R * g)


def zero(V):
    return all(sp.simplify(sp.expand(x)) == 0 for x in V)


checks = {
    "n = (c, s, -R')/g": zero(n - sp.Matrix([c, s, -Rp]) / g),
    "D_v e_s = -kappa_s n": zero(Dv(e_v) + ks * n),
    "D_v e_phi = 0": zero(Dv(e_u)),
    "D_v n = kappa_s e_s": zero(Dv(n) - ks * e_v),
    "D_u e_phi = -kappa_phi n - Omega e_s": zero(Du(e_u) + kp * n + Om * e_v),
    "D_u e_s = Omega e_phi": zero(Du(e_v) - Om * e_u),
    "D_u n = kappa_phi e_phi": zero(Du(n) - kp * e_u),
}
print("Frame relations (Frenet/Darboux) verified:")
for k_, v_ in checks.items():
    print(f"  {k_:40s} {v_}")
assert all(checks.values())

# ---------------------------------------------------------------------------
# 2. Covariant derivatives of m in the local frame and check against Cartesian ones
# ---------------------------------------------------------------------------
mu = sp.Function('m_u')(z, ph)
mv = sp.Function('m_v')(z, ph)
mn = sp.Function('m_n')(z, ph)
M = mu * e_u + mv * e_v + mn * n

# formula in local components (u, v, n)
DuM_loc = sp.Matrix([Du(mu) + Om * mv + kp * mn,
                     Du(mv) - Om * mu,
                     Du(mn) - kp * mu])
DvM_loc = sp.Matrix([Dv(mu),
                     Dv(mv) + ks * mn,
                     Dv(mn) - ks * mv])
F = sp.Matrix.hstack(e_u, e_v, n)
ok = zero(Du(M) - F * DuM_loc) and zero(Dv(M) - F * DvM_loc)
print("\nD_u m and D_v m in the local frame == Cartesian derivative :", ok)
assert ok

# ---------------------------------------------------------------------------
# 3. Energy density in curvilinear form with symbols (local curvatures)
# ---------------------------------------------------------------------------
A, D, K = sp.symbols('A D K_eff', positive=True)
ku, kv, W = sp.symbols('kappa_phi kappa_s Omega', real=True)
# components and derivatives as symbols
Mu, Mv, Mn = sp.symbols('m_u m_v m_n', real=True)
dU = sp.symbols('mu_u mv_u mn_u', real=True)   # D_u of (m_u, m_v, m_n)
dV = sp.symbols('mu_v mv_v mn_v', real=True)   # D_v of (m_u, m_v, m_n)
DuMs = sp.Matrix([dU[0] + W * Mv + ku * Mn, dU[1] - W * Mu, dU[2] - ku * Mu])
DvMs = sp.Matrix([dV[0], dV[1] + kv * Mn, dV[2] - kv * Mv])
mvec = sp.Matrix([Mu, Mv, Mn])
eu, ev, en = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])

e_ex = A * (DuMs.dot(DuMs) + DvMs.dot(DvMs))
curl = eu.cross(DuMs) + ev.cross(DvMs)    # nabla x m restricted to the surface
e_dm = D * mvec.dot(curl)

# separate by order in curvature (Omega is treated as a connection, see notes)
eps = sp.Symbol('epsilon')
sub = {ku: eps * ku, kv: eps * kv}
e_ex_e = sp.expand(e_ex.subs(sub))
e_dm_e = sp.expand(e_dm.subs(sub))
ex0, ex1, ex2 = [e_ex_e.coeff(eps, i) for i in range(3)]
dm0, dm1 = e_dm_e.coeff(eps, 0), e_dm_e.coeff(eps, 1)
norm = {Mn**2: 1 - Mu**2 - Mv**2}
show("Exchange, order 0 (isotropic + connection Omega)", sp.factor_terms(ex0))
show("Exchange, order 1: effective Neel-type DMI induced by curvature", sp.factor_terms(ex1))
ex2s = sp.simplify(ex2)
show("Exchange, order 2: effective anisotropy induced by curvature", ex2s)
show("Bulk DMI, order 0 (flat in the local frame)", sp.factor_terms(dm0))
show("Bulk DMI, order 1: induced (off-diagonal) anisotropy", sp.factor(dm1))
assert sp.simplify(ex2 - A * (ku**2 * (Mu**2 + Mn**2) + kv**2 * (Mv**2 + Mn**2))) == 0
assert sp.simplify(dm1 - D * (ku - kv) * Mu * Mv) == 0
print("\n=> e_ex^(2) = A[kappa_phi^2 (m_u^2+m_n^2) + kappa_s^2 (m_v^2+m_n^2)]")
print("=> e_DM^(1) = D (kappa_phi - kappa_s) m_u m_v     (m_u = m_phi, m_v = m_s)")

# ---------------------------------------------------------------------------
# 4. Check: cylinder of radius R (kappa_s = 0, kappa_phi = 1/R, Omega = 0)
# ---------------------------------------------------------------------------
Rc = sp.Symbol('R', positive=True)
cyl_ex = sp.expand((ex1 + ex2).subs({ku: 1 / Rc, kv: 0, W: 0}))
cyl_dm = sp.expand(dm1.subs({ku: 1 / Rc, kv: 0}))
show("Cylinder: exchange curvature terms", cyl_ex)
show("Cylinder: bulk-DMI curvature term", cyl_dm)
known = A / Rc**2 * (Mu**2 + Mn**2) + 2 * A / Rc * (Mn * dU[0] - Mu * dU[2])
print("Matches Sheka et al. (exchange in a cylinder: A/R^2 (m_phi^2+m_rho^2)"
      " + (2A/R)(m_rho d_phi m_phi - m_phi d_phi m_rho)) :",
      sp.simplify(cyl_ex - known) == 0)
print("Bulk DMI in a cylinder: +(D/R) m_phi m_z  (helical anisotropy; m_z = m_s)")

# ---------------------------------------------------------------------------
# 5. Reduction for a skyrmion: m = (sin th cos(chi+psi), sin th sin(chi+psi), cos th)
#    in polar coordinates of the tangent plane (u = r cos chi, v = r sin chi),
#    constant curvatures, Omega = 0 (parallel-transport gauge, see model.md).
# ---------------------------------------------------------------------------
r, chi, psi = sp.symbols('r chi psi', real=True)
th = sp.Function('theta')(r)
Phi = chi + psi
mu_ = sp.sin(th) * sp.cos(Phi)
mv_ = sp.sin(th) * sp.sin(Phi)
mn_ = sp.cos(th)
d_u = lambda f: sp.cos(chi) * f.diff(r) - sp.sin(chi) / r * f.diff(chi)
d_v = lambda f: sp.sin(chi) * f.diff(r) + sp.cos(chi) / r * f.diff(chi)
subsk = {Mu: mu_, Mv: mv_, Mn: mn_,
         dU[0]: d_u(mu_), dU[1]: d_u(mv_), dU[2]: d_u(mn_),
         dV[0]: d_v(mu_), dV[1]: d_v(mv_), dV[2]: d_v(mn_), W: 0}


def chi_avg(expr):
    expr = sp.expand(sp.expand_trig(expr.subs(subsk)))
    return sp.simplify(sp.integrate(expr, (chi, 0, 2 * sp.pi)) / (2 * sp.pi))


th_p = th.diff(r)
avg = {}
for name, ex in [("ex0", ex0), ("ex1", ex1), ("ex2", ex2), ("dm0", dm0), ("dm1", dm1)]:
    avg[name] = chi_avg(ex)
    show(f"<{name}>_chi for the skyrmion", avg[name])

# identification
w_dm = th_p + sp.sin(th) * sp.cos(th) / r
assert sp.simplify(avg["ex0"] - A * (th_p**2 + sp.sin(th)**2 / r**2)) == 0
assert sp.simplify(avg["dm0"] - D * sp.sin(psi) * w_dm) == 0
assert sp.simplify(avg["ex1"] - A * (ku + kv) * sp.cos(psi) * w_dm) == 0
assert sp.simplify(avg["ex2"] - (A * (ku**2 + kv**2) * (1 - sp.sin(th)**2 / 2))) == 0
assert avg["dm1"] == 0
print("""
Result (azimuthal average, round skyrmion):
  <e> = A(th'^2 + sin^2 th / r^2) + [D sin(psi) + A(kappa_s+kappa_phi) cos(psi)] (th' + sin th cos th / r)
        + [K_eff - A(kappa_s^2+kappa_phi^2)/2] sin^2 th  + A(kappa_s^2+kappa_phi^2)   (background constant)
  * The user's functional (D>0, +D(th'+...)) corresponds to psi = +pi/2 (Bloch); since
    int (th' + sin th cos th/r) r dr < 0, the energy is minimized by maximizing D sin psi + 2AH cos psi.
  * With curvature the helicity tilts: tan(psi - pi/2) = -A(kappa_s+kappa_phi)/D = -2AH/D,
    and the effective DMI is D_eff = sqrt(D^2 + 4 A^2 H^2)  (H = (kappa_s+kappa_phi)/2).
  * Effective anisotropy: K_curv = K_eff - A(kappa_s^2+kappa_phi^2)/2.
  * D(kappa_phi-kappa_s) m_u m_v and the anisotropic part of the exchange (prop. to cos 2chi, sin 2chi)
    do not contribute to the round skyrmion: they couple to the elliptical mode (m=2) -> 2nd order.
""")

# 2nd-order term from helicity tilt: minimum in psi
ps = sp.Symbol('psi')
Ieff = sp.Symbol('I_D', real=True)   # I_D = int (th' + sin cos / r) r dr  (< 0 for the skyrmion)
Epsi = (D * sp.sin(ps) + 2 * A * sp.Symbol('H') * sp.cos(ps)) * Ieff
print("E(psi) = ", Epsi, " (I_D<0) -> optimal tan(psi) = D/(2AH); E_min = -sqrt(D^2+4A^2H^2)|I_D|")

# ---------------------------------------------------------------------------
# 6. Curvatures of the Gaussian profile R = R0(1 + a exp(-(z/B)^2)) (closed form)
# ---------------------------------------------------------------------------
R0, a, b, x = sp.symbols('R_0 a b x', real=True)   # x = z/B, b = B/R0
Rg = R0 * (1 + a * sp.exp(-x**2))
dz = lambda f: f.diff(x) / (b * R0)
gg = sp.sqrt(1 + dz(Rg)**2)
ks_g = sp.simplify(-dz(dz(Rg)) / gg**3)
kp_g = sp.simplify(1 / (Rg * gg))
show("Gaussian: kappa_s(x)", ks_g)
show("Gaussian: kappa_phi(x)", kp_g)
# first-order expansion in a
ks1 = sp.series(ks_g, a, 0, 2).removeO()
kp1 = sp.series(kp_g, a, 0, 2).removeO()
show("kappa_s, O(a)", sp.simplify(ks1))
show("kappa_phi, O(a)", sp.simplify(kp1))
Q = sp.series(ks_g**2 + kp_g**2, a, 0, 2).removeO()
show("kappa_s^2 + kappa_phi^2, O(a)", sp.simplify(Q))
dQ = sp.simplify(dz(Q))
show("d/dz (kappa_s^2+kappa_phi^2), O(a)", dQ)
xs = sp.sqrt(sp.Rational(1, 2))
print("max |d/dz kappa_phi^2| at O(a): at x = 1/sqrt2 ->",
      sp.simplify(sp.Abs(dz(kp1**2).subs(x, xs))).series(a, 0, 2))
# second derivative at 0 (stability of the position z0 = 0)
Q2 = sp.series(ks_g**2 + kp_g**2, a, 0, 3).removeO()
d2Q0 = sp.simplify(dz(dz(Q2)).subs(x, 0))
show("d^2/dz^2 (kappa_s^2+kappa_phi^2) at z=0, O(a^2)", sp.expand(d2Q0))

with open(__file__.replace('derivation.py', 'derivation_latex.txt'), 'w') as f:
    for k_, v_ in TEX:
        f.write(f"% {k_}\n{v_}\n\n")
print("\nLaTeX written to derivation_latex.txt")
