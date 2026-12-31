"""Tutorial 04: symbolic checks of derivation.tex (curved shell -> equivalent flat film).

Every boxed formula of derivation.tex is verified with sympy:
  1. frame equations, curvatures and Gaussian curvature of a surface of revolution R(z)
  2. components of D_a m in the local frame, against the Cartesian derivative
  3. exchange: decomposition into flat part, curvature-induced DMI and anisotropy
  4. interfacial DMI (both conventions for m_n) and bulk DMI
  5. effective DMI of a round skyrmion: Néel cos(psi), Bloch sin(psi), same radial integral
  6. Riemann normal coordinates on the sphere: G(r) = r - K r^3/6
  7. Gaussian modulation of a tube, values at the centre
  8. gently curved graph z = h(x, y)
  9. membrane stresses and strains of a loaded tube, magnetoelastic energy in the local frame
It also draws figures/curvatures.png (H, Delta, K along a Gaussian bulge and neck).

Usage: python check.py [--no-figure]
"""
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
results = []


def check(name, expr_is_zero):
    ok = bool(expr_is_zero)
    results.append((name, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}")


def is_zero(e):
    return sp.simplify(sp.expand(e)) == 0


def all_zero(v):
    return all(is_zero(x) for x in v)


# ------------------------------------------------------------------ 1. surface of revolution
s, ph = sp.symbols("s phi", real=True)
rho = sp.Function("rho", positive=True)(s)
zf = sp.Function("z")(s)
r1, z1 = rho.diff(s), zf.diff(s)
# arc-length parametrization: rho'^2 + z'^2 = 1  =>  z'' = -rho' rho'' / z'
arc = lambda e: sp.simplify(e.subs(zf.diff(s, 2), -r1 * rho.diff(s, 2) / z1).subs(z1, sp.sqrt(1 - r1**2)))

X = sp.Matrix([rho * sp.cos(ph), rho * sp.sin(ph), zf])
e_s = X.diff(s)                       # unit, since rho'^2 + z'^2 = 1
e_ph = X.diff(ph) / rho
n = e_ph.cross(e_s)                   # right-handed (e_1, e_2, n) = (e_phi, e_s, n)
check("outward normal n = (z' cos, z' sin, -rho')",
      all_zero((n - sp.Matrix([z1 * sp.cos(ph), z1 * sp.sin(ph), -r1])).applyfunc(arc)))
D = {1: lambda F: F.diff(ph) / rho, 2: lambda F: F.diff(s)}   # D_1 = D_phi, D_2 = D_s
E = {1: e_ph, 2: e_s}
k_ph = z1 / rho
k_s = arc(r1 * zf.diff(s, 2) - rho.diff(s, 2) * z1)
h = {(1, 1): k_ph, (2, 2): k_s, (1, 2): 0, (2, 1): 0}
om = {1: -r1 / rho, 2: 0}
eps = {(1, 2): 1, (2, 1): -1, (1, 1): 0, (2, 2): 0}
ok = True
for a in (1, 2):
    for b in (1, 2):   # D_a e_b = omega_a eps_bc e_c - h_ab n
        rhs = sum((om[a] * eps[(b, c)] * E[c] for c in (1, 2)), sp.zeros(3, 1)) - h[(a, b)] * n
        ok &= all_zero((D[a](E[b]) - rhs).applyfunc(arc))
    rhs = sum((h[(a, b)] * E[b] for b in (1, 2)), sp.zeros(3, 1))   # D_a n = h_ab e_b
    ok &= all_zero((D[a](n) - rhs).applyfunc(arc))
check("frame equations (eq. frame) with omega_phi = -rho'/rho, omega_s = 0, h = diag(k_phi, k_s)", ok)
check("Gaussian curvature K = k_s k_phi = -rho''/rho (theorema egregium)",
      is_zero(arc(k_s * k_ph + rho.diff(s, 2) / rho)))
# the same curvatures in the z parametrization
zz = sp.symbols("z", real=True)
R = sp.Function("R", positive=True)(zz)
g = sp.sqrt(1 + R.diff(zz)**2)
Xz = sp.Matrix([R * sp.cos(ph), R * sp.sin(ph), zz])
nz = Xz.diff(ph).cross(Xz.diff(zz))
nz = nz / sp.sqrt(sp.simplify(nz.dot(nz)))
bzz = -Xz.diff(zz, 2).dot(nz)
bpp = -Xz.diff(ph, 2).dot(nz)
check("k_s = -R''/g^3 and k_phi = 1/(R g) in the z parametrization",
      is_zero(sp.simplify(bzz / g**2 + R.diff(zz, 2) / g**3)) and is_zero(sp.simplify(bpp / R**2 - 1 / (R * g))))

# ------------------------------------------------------------------ 2. D_a m in the local frame
mf = {i: sp.Function(f"m{i}")(s, ph) for i in (1, 2, 3)}     # m_phi, m_s, m_n
mvec = mf[1] * e_ph + mf[2] * e_s + mf[3] * n
ok = True
for a in (1, 2):
    Dm = D[a](mvec)
    for c in (1, 2):   # (D_a m)_c = D_a m_c - omega_a eps_cb m_b + h_ac m_n
        formula = D[a](mf[c]) - om[a] * sum(eps[(c, b)] * mf[b] for b in (1, 2)) + h[(a, c)] * mf[3]
        ok &= is_zero(arc(Dm.dot(E[c]) - formula))
    formula = D[a](mf[3]) - sum(h[(a, b)] * mf[b] for b in (1, 2))  # (D_a m)_n
    ok &= is_zero(arc(Dm.dot(n) - formula))
check("components of D_a m (eq. Dm) against the Cartesian derivative", ok)

# ------------------------------------------------------------------ 3-4. algebra of the energy terms
# independent symbols: covariant derivatives C[a][c] = calD_a m_c, N[a] = D_a m_n, symmetric h
C = [[sp.Symbol(f"C{a}{c}") for c in (1, 2)] for a in (1, 2)]
N = [sp.Symbol(f"N{a}") for a in (1, 2)]
m1_, m2_, mn = sp.symbols("m1 m2 mn")
mt = [m1_, m2_]
h11, h12, h22 = sp.symbols("h11 h12 h22")
hm = sp.Matrix([[h11, h12], [h12, h22]])
Dc = lambda a, c: C[a][c] + hm[a, c] * mn                       # (D_a m)_c
Dn = lambda a: N[a] - sum(hm[a, b] * mt[b] for b in range(2))   # (D_a m)_n
exch = sum(Dc(a, c)**2 for a in range(2) for c in range(2)) + sum(Dn(a)**2 for a in range(2))
flat = sum(C[a][c]**2 for a in range(2) for c in range(2)) + sum(N[a]**2 for a in range(2))
dmi = 2 * sum(hm[a, b] * (mn * C[a][b] - mt[b] * N[a]) for a in range(2) for b in range(2))
h2 = hm * hm
anis = mn**2 * h2.trace() + sum(mt[a] * h2[a, b] * mt[b] for a in range(2) for b in range(2))
check("exchange = flat + curvature DMI + curvature anisotropy (eq. ex), general symmetric h",
      is_zero(exch - flat - dmi - anis))
H_, Dl = sp.symbols("H Delta")
prin = {h11: H_ - Dl, h22: H_ + Dl, h12: 0}                      # k1 = H - Delta, k2 = H + Delta
dmi_HD = 2 * H_ * (mn * (C[0][0] + C[1][1]) - m1_ * N[0] - m2_ * N[1]) \
    + 2 * Dl * (mn * (C[1][1] - C[0][0]) + m1_ * N[0] - m2_ * N[1])
check("curvature DMI split into 2AH (Neel) + 2A Delta (C2v) (eq. exDMI)", is_zero(dmi.subs(prin) - dmi_HD))
unit = {mn**2: 1 - m1_**2 - m2_**2}
anis_HD = (H_**2 + Dl**2) * mn**2 + 2 * H_ * Dl * (m2_**2 - m1_**2) + (H_**2 + Dl**2)
check("curvature anisotropy A(H^2+Delta^2) m_n^2 + 2AH Delta (m2^2 - m1^2) + const (eq. exAnis)",
      is_zero(sp.expand(anis.subs(prin) - anis_HD).subs(unit)))
# interfacial DMI, m_n a scalar field: D[m_n div m - m_a D_a m_n], div m = (D_a m)_a
Dd = sp.Symbol("D")
LN = mn * (C[0][0] + C[1][1]) - m1_ * N[0] - m2_ * N[1]
eN = Dd * (mn * (Dc(0, 0) + Dc(1, 1)) - sum(mt[a] * N[a] for a in range(2)))
check("interfacial DMI = D L^N + 2DH m_n^2 (eq. N)", is_zero(eN.subs(prin) - Dd * LN - 2 * Dd * H_ * mn**2))
eN_fixed = Dd * (mn * (Dc(0, 0) + Dc(1, 1)) - sum(mt[a] * Dn(a) for a in range(2)))
check("interfacial DMI with n held fixed = D L^N + DH m_n^2 + D Delta (m2^2 - m1^2) + const",
      is_zero(sp.expand(eN_fixed.subs(prin) - Dd * LN - Dd * H_ * mn**2 - Dd * Dl * (m2_**2 - m1_**2)
                        - Dd * H_).subs(unit)))
# bulk DMI: m . curl m, curl m = e_a x D_a m,  e_a x e_b = eps_ab n,  e_a x n = -eps_ac e_c
ep = [[0, 1], [-1, 0]]
curl_n = sum(ep[a][b] * Dc(a, b) for a in range(2) for b in range(2))
curl_t = [-sum(ep[a][c] * Dn(a) for a in range(2)) for c in range(2)]
eB = Dd * (mn * curl_n + m1_ * curl_t[0] + m2_ * curl_t[1])
LB = mn * (C[0][1] - C[1][0]) - sum(ep[a][c] * mt[c] * N[a] for a in range(2) for c in range(2))
check("bulk DMI = D L^B - 2D Delta m1 m2 (eq. B), general h gives D eps_ac h_ab m_b m_c",
      is_zero(eB.subs(prin) - Dd * LB + 2 * Dd * Dl * m1_ * m2_)
      and is_zero(eB - Dd * LB - Dd * sum(ep[a][c] * hm[a, b] * mt[b] * mt[c]
                                           for a in range(2) for b in range(2) for c in range(2))))
# Cartesian cross-check of the 3D bulk DMI on a cylinder: (D/R) m_phi m_s
Rc = sp.Symbol("R", positive=True)
zc = sp.Symbol("zc", real=True)
mc = {i: sp.Function(f"q{i}")(ph, zc) for i in (1, 2, 3)}    # m_phi, m_s(=m_z), m_n(=m_rho)
eph_c = sp.Matrix([-sp.sin(ph), sp.cos(ph), 0])
ez_c = sp.Matrix([0, 0, 1])
er_c = sp.Matrix([sp.cos(ph), sp.sin(ph), 0])
Mc = mc[1] * eph_c + mc[2] * ez_c + mc[3] * er_c
curl = eph_c.cross(Mc.diff(ph) / Rc) + ez_c.cross(Mc.diff(zc))
eB_cyl = sp.simplify(Mc.dot(curl))
LB_cyl = mc[3] * (mc[2].diff(ph) / Rc - mc[1].diff(zc)) - (mc[2] * mc[3].diff(ph) / Rc - mc[1] * mc[3].diff(zc))
check("cylinder, Cartesian curl: m.curl m = L^B + (1/R) m_phi m_s",
      is_zero(eB_cyl - LB_cyl - mc[1] * mc[2] / Rc))
grad2 = sum(sp.simplify((Mc.diff(ph) / Rc)[i]**2 + Mc.diff(zc)[i]**2) for i in range(3))
flat_cyl = sum(mc[i].diff(ph)**2 / Rc**2 + mc[i].diff(zc)**2 for i in (1, 2, 3))
dmi_cyl = (2 / Rc) * (mc[3] * mc[1].diff(ph) / Rc - mc[1] * mc[3].diff(ph) / Rc)
check("cylinder, Cartesian gradient: |grad m|^2 = flat + (2/R)(m_n D_phi m_phi - m_phi D_phi m_n) + (m_phi^2 + m_n^2)/R^2",
      is_zero(sp.expand(grad2 - flat_cyl - dmi_cyl - (mc[1]**2 + mc[3]**2) / Rc**2)))

# ------------------------------------------------------------------ 5. effective DMI of a round skyrmion
r, chi, psi = sp.symbols("r chi psi", real=True)
th = sp.Function("theta")(r)
xx, yy = sp.symbols("x y", real=True)
mx = sp.sin(th) * sp.cos(chi + psi)
my = sp.sin(th) * sp.sin(chi + psi)
mz = sp.cos(th)
# Cartesian derivatives in polar coordinates
dx = lambda f: sp.cos(chi) * f.diff(r) - sp.sin(chi) / r * f.diff(chi)
dy = lambda f: sp.sin(chi) * f.diff(r) + sp.cos(chi) / r * f.diff(chi)
LN_p = mz * (dx(mx) + dy(my)) - (mx * dx(mz) + my * dy(mz))
LB_p = mz * (dx(my) - dy(mx)) - (my * dx(mz) - mx * dy(mz))
avgN = sp.simplify(sp.integrate(sp.expand(sp.expand_trig(LN_p)), (chi, 0, 2 * sp.pi)))
avgB = sp.simplify(sp.integrate(sp.expand(sp.expand_trig(LB_p)), (chi, 0, 2 * sp.pi)))
I = sp.simplify(avgN / sp.cos(psi))
check("round skyrmion: <L^N> = cos(psi) I(r), <L^B> = sin(psi) I(r), same I",
      is_zero(avgN - sp.cos(psi) * I) and is_zero(avgB - sp.sin(psi) * I))
check("I(r) = 2 pi (theta' + sin(theta) cos(theta)/r)",
      is_zero(I - 2 * sp.pi * (th.diff(r) + sp.sin(th) * sp.cos(th) / r)))
DN, DB = sp.symbols("D_N D_B", positive=True)
S_ = sp.sqrt(DN**2 + DB**2)
psi0 = sp.atan2(DB, DN)                    # cos psi0 = D_N/S, sin psi0 = D_B/S
check("best helicity: D_N cos psi + D_B sin psi = sqrt(D_N^2 + D_B^2) cos(psi - psi0), tan psi0 = D_B / D_N",
      is_zero(sp.expand_trig(S_ * sp.cos(psi - psi0)) - DN * sp.cos(psi) - DB * sp.sin(psi))
      and is_zero(sp.tan(psi0) - DB / DN))

# ------------------------------------------------------------------ 6. Riemann normal coordinates on the sphere
a_s = sp.Symbol("a", positive=True)
G = a_s * sp.sin(r / a_s)            # circumference / 2 pi of the geodesic circle of radius r
check("sphere: G(r) = a sin(r/a) = r - K r^3 / 6 + O(r^5), K = 1/a^2",
      is_zero(sp.series(G, r, 0, 5).removeO() - (r - r**3 / (6 * a_s**2))))

# ------------------------------------------------------------------ 7. Gaussian modulation
Rb, Am, B = sp.symbols("R_b A_m B", positive=True)
Am = sp.Symbol("A_m", real=True)
Rg = Rb + Am * sp.exp(-zz**2 / B**2)
gg = sp.sqrt(1 + Rg.diff(zz)**2)
ks0 = sp.simplify((-Rg.diff(zz, 2) / gg**3).subs(zz, 0))
kp0 = sp.simplify((1 / (Rg * gg)).subs(zz, 0))
R0 = Rb + Am
check("Gaussian: k_s(0) = 2A/B^2, k_phi(0) = 1/R0, H(0) = 1/(2R0) + A/B^2, K(0) = 2A/(B^2 R0)",
      is_zero(ks0 - 2 * Am / B**2) and is_zero(kp0 - 1 / R0)
      and is_zero((ks0 + kp0) / 2 - (1 / (2 * R0) + Am / B**2)) and is_zero(ks0 * kp0 - 2 * Am / (B**2 * R0)))

# ------------------------------------------------------------------ 8. graph z = h(x, y)
hxx, hxy, hyy = sp.symbols("h_xx h_xy h_yy", real=True)
hg = (hxx * xx**2 + 2 * hxy * xx * yy + hyy * yy**2) / 2    # flat at the origin
Xg = sp.Matrix([xx, yy, hg])
ng = Xg.diff(xx).cross(Xg.diff(yy))
ng = ng / sp.sqrt(ng.dot(ng))
at0 = {xx: 0, yy: 0}
bg = sp.Matrix(2, 2, lambda i, j: -(Xg.diff([xx, yy][i]).diff([xx, yy][j]).dot(ng)).subs(at0))
check("graph z = h(x,y): h_ab = -d_a d_b h, H = -lap(h)/2, K = det(d_a d_b h) at a flat point",
      all_zero(bg - sp.Matrix([[-hxx, -hxy], [-hxy, -hyy]])) and is_zero(bg.trace() / 2 + (hxx + hyy) / 2)
      and is_zero(bg.det() - (hxx * hyy - hxy**2)))

# ------------------------------------------------------------------ 9. membrane stresses, strains, magnetoelastic energy
F_, r_, d_, E_, nu, Bme, lam = sp.symbols("F r d E nu B_me lambda_s", positive=True)
Am9, Bw = sp.symbols("A_m B_w", real=True)
ks9, kp9 = sp.symbols("kappa_s kappa_phi", real=True)
Ns = F_ / (2 * sp.pi * r_)                        # theta = 0 at the centre
Np = -Ns * ks9 / kp9
sig_s, sig_p = Ns / d_, Np / d_
e_ss = (sig_s - nu * sig_p) / E_
e_pp = (sig_p - nu * sig_s) / E_
e_nn = -nu * (sig_s + sig_p) / E_
ebar = (e_ss + e_pp) / 2
check("membrane: N_s k_s + N_phi k_phi = 0 (no normal load); e_nn = -2 nu/(1-nu) ebar",
      is_zero(Ns * ks9 + Np * kp9) and is_zero(e_nn + 2 * nu / (1 - nu) * ebar))
cen = {ks9: 2 * Am9 / Bw**2, kp9: 1 / r_}
check("Gaussian centre: ebar = (1-nu)F/(4 pi r d E)(1 - 2A r/B^2), e_ss - e_pp = (1+nu)F/(2 pi r d E)(1 + 2A r/B^2)",
      is_zero(ebar.subs(cen) - (1 - nu) * F_ / (4 * sp.pi * r_ * d_ * E_) * (1 - 2 * Am9 * r_ / Bw**2))
      and is_zero((e_ss - e_pp).subs(cen) - (1 + nu) * F_ / (2 * sp.pi * r_ * d_ * E_) * (1 + 2 * Am9 * r_ / Bw**2)))
# frame invariance: m . (Q diag Q^T) m with Q = (e_s, e_phi, n) of a surface of revolution (slope angle th)
th9, ph9 = sp.symbols("theta_9 phi_9", real=True)
es9 = sp.Matrix([sp.sin(th9) * sp.cos(ph9), sp.sin(th9) * sp.sin(ph9), sp.cos(th9)])
ep9 = sp.Matrix([-sp.sin(ph9), sp.cos(ph9), 0])
en9 = sp.Matrix([sp.cos(th9) * sp.cos(ph9), sp.cos(th9) * sp.sin(ph9), -sp.sin(th9)])
Q9 = sp.Matrix.hstack(es9, ep9, en9)
a_ss, a_pp, a_nn = sp.symbols("a_ss a_pp a_nn", real=True)
ms9, mp9, mn9 = sp.symbols("m_s m_phi m_n", real=True)
eps_cart = Q9 * sp.diag(a_ss, a_pp, a_nn) * Q9.T
mvec = ms9 * es9 + mp9 * ep9 + mn9 * en9
# B1 = B2 = B: e = B1 sum m_i^2 e_ii + B2 sum_{i!=j} m_i m_j e_ij = B m.eps.m
emel_cart = sum(mvec[i] * mvec[j] * eps_cart[i, j] for i in range(3) for j in range(3))
check("e_mel (B1 = B2) is frame invariant: m.eps.m = e_ss m_s^2 + e_pp m_phi^2 + e_nn m_n^2",
      is_zero(sp.trigsimp(emel_cart - (a_ss * ms9**2 + a_pp * mp9**2 + a_nn * mn9**2))))
abar = (a_ss + a_pp) / 2
emel_loc = Bme * (a_ss * ms9**2 + a_pp * mp9**2 + a_nn * mn9**2)
dec = -Bme * (abar - a_nn) * mn9**2 + Bme / 2 * (a_ss - a_pp) * (ms9**2 - mp9**2) + Bme * abar
check("e_mel = -B(ebar - e_nn) m_n^2 + (B/2)(e_ss - e_pp)(m_s^2 - m_phi^2) + B ebar   (eq. mel, |m| = 1)",
      is_zero((emel_loc - dec).subs(ms9**2, 1 - mp9**2 - mn9**2)))
Bl = -3 * lam * E_ / (2 * (1 + nu))
dK = Bme * (ebar - e_nn)
check("Delta K_mel = B(1+nu)/(1-nu) ebar = -(3/4) lambda_s (sigma_s + sigma_phi)   (eq. Kmel)",
      is_zero(dK - Bme * (1 + nu) / (1 - nu) * ebar) and is_zero(dK.subs(Bme, Bl) + sp.Rational(3, 4) * lam * (sig_s + sig_p)))
check("sensitivity at the centre: Delta K_mel(0)/F = B(1+nu)/(4 pi r d E)(1 - 2A r/B^2)   (eq. sens)",
      is_zero(dK.subs(cen) / F_ - Bme * (1 + nu) / (4 * sp.pi * r_ * d_ * E_) * (1 - 2 * Am9 * r_ / Bw**2)))
# numbers quoted in the text
num = {nu: sp.Rational(35, 100), Am9: -20, Bw: 400, r_: 75}
amp = sp.N(((e_ss.subs(cen)) * (2 * sp.pi * 95 * d_ * E_) / F_).subs(num))
force = float(2 * sp.pi * 95e-9 * 10e-9 * 182e9 * 1e-3)
check(f"numbers: e_ss(0) = {amp:.3f} eps0 for A=-20, r=75, r_c=95, B=400; F(1 permille) = {force * 1e6:.2f} uN",
      abs(amp - 1.258) < 5e-4 and abs(force - 1.086e-6) < 5e-9)


# ------------------------------------------------------------------ figure
def figure():
    import numpy as np
    sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
    from mmfmr.plot import _plt, style, save
    plt = _plt()
    Rb_, B_ = 100.0, 100.0
    z = np.linspace(-300, 300, 1201)
    with style():
        fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.2), constrained_layout=True)
        for A_, col, lab in ((20.0, "C3", "bulge, $A_m=+20$ nm"), (-20.0, "C0", "neck, $A_m=-20$ nm")):
            R_ = Rb_ + A_ * np.exp(-z**2 / B_**2)
            R1 = -2 * z / B_**2 * A_ * np.exp(-z**2 / B_**2)
            R2 = A_ * np.exp(-z**2 / B_**2) * (4 * z**2 / B_**4 - 2 / B_**2)
            g_ = np.sqrt(1 + R1**2)
            ks_, kp_ = -R2 / g_**3, 1 / (R_ * g_)
            axes[0].plot(z, 1e3 * (ks_ + kp_) / 2, color=col, label=lab)
            axes[1].plot(z, 1e3 * (ks_ - kp_) / 2, color=col)
            axes[2].plot(z, 1e6 * ks_ * kp_, color=col)
        for ax in axes:
            ax.set_xlabel("z (nm)")
        axes[0].axhline(1e3 / (2 * Rb_), color="0.5", lw=0.7, ls="--", label="cylinder")
        axes[1].axhline(-1e3 / (2 * Rb_), color="0.5", lw=0.7, ls="--")
        axes[2].axhline(0, color="0.5", lw=0.7, ls="--")
        axes[0].set_ylabel(r"$H$ ($\mu$m$^{-1}$)")
        axes[1].set_ylabel(r"$\Delta=(\kappa_s-\kappa_\varphi)/2$ ($\mu$m$^{-1}$)")
        axes[2].set_ylabel(r"$K$ ($\mu$m$^{-2}$)")
        axes[0].legend(frameon=False, fontsize=6.5)
        fig.suptitle(r"Gaussian modulation $R(z)=R_b+A_m e^{-z^2/B^2}$, $R_b=B=100$ nm", fontsize=8)
        os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
        save(fig, os.path.join(HERE, "figures", "curvatures"), exts=("png",))


if "--no-figure" not in sys.argv:
    figure()
n_ok = sum(ok for _, ok in results)
print(f"\n{n_ok}/{len(results)} checks passed")
print("PASS" if n_ok == len(results) else "FAIL")
sys.exit(0 if n_ok == len(results) else 1)
