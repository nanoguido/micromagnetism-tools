#!/usr/bin/env python3
"""
Derivacion simbolica (sympy) de la energia micromagnetica de capa delgada sobre una
superficie de revolucion r(z,phi) = (R(z) cos phi, R(z) sin phi, z), y su reduccion
para un skyrmion de Bloch (coordenadas colectivas).

Convenciones
------------
* Marco ortonormal derecho (e_u, e_v, n) = (e_phi, e_s, n), con n = e_phi x e_s la
  normal EXTERIOR: n = (cos phi, sin phi, -R')/g,  g = sqrt(1+R'^2).
* Derivadas en longitud de arco: D_u = (1/R) d/dphi,  D_v = d/ds = (1/g) d/dz.
* Curvaturas principales (positivas para superficie convexa vista desde afuera):
      kappa_s   = -R''/g^3     (meridional; > 0 en una panza/bulge, < 0 en un cuello)
      kappa_phi = 1/(R g)      (azimutal)
  y la "conexion" (curvatura geodesica de los paralelos)  Omega = R'/(R g).
* m = m_u e_phi + m_v e_s + m_n n.
* Energia (por unidad de volumen, capa delgada de espesor d, m independiente de la normal):
      e = A (|D_u m|^2 + |D_v m|^2) + D m.(curl m) + K_eff (1 - m_n^2)
  (DMI de volumen tipo mumax3 "Dbulk": D m.(nabla x m); demag local -> K_eff = K - mu0 Ms^2/2).

Ejecutar:  python3 derivacion.py      (imprime resultados y LaTeX)
"""
import sympy as sp

sp.init_printing(use_unicode=True)
TEX = []


def show(name, expr):
    print(f"\n--- {name} ---")
    sp.pprint(expr)
    TEX.append((name, sp.latex(expr)))


# ---------------------------------------------------------------------------
# 1. Geometria de la superficie de revolucion y relaciones de marco
# ---------------------------------------------------------------------------
z, ph = sp.symbols('z phi', real=True)
R = sp.Function('R', positive=True)(z)
Rp, Rpp = R.diff(z), R.diff(z, 2)
g = sp.sqrt(1 + Rp**2)
c, s = sp.cos(ph), sp.sin(ph)
X = sp.Matrix([R*c, R*s, z])
e_v = X.diff(z) / g          # e_s (meridional)
e_u = X.diff(ph) / R         # e_phi (azimutal)
n = e_u.cross(e_v)           # normal exterior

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
print("Relaciones de marco (Frenet/Darboux) verificadas:")
for k_, v_ in checks.items():
    print(f"  {k_:40s} {v_}")
assert all(checks.values())

# ---------------------------------------------------------------------------
# 2. Derivadas covariantes de m en el marco local y verificacion contra cartesianas
# ---------------------------------------------------------------------------
mu = sp.Function('m_u')(z, ph)
mv = sp.Function('m_v')(z, ph)
mn = sp.Function('m_n')(z, ph)
M = mu * e_u + mv * e_v + mn * n

# formula en componentes locales (u, v, n)
DuM_loc = sp.Matrix([Du(mu) + Om * mv + kp * mn,
                     Du(mv) - Om * mu,
                     Du(mn) - kp * mu])
DvM_loc = sp.Matrix([Dv(mu),
                     Dv(mv) + ks * mn,
                     Dv(mn) - ks * mv])
F = sp.Matrix.hstack(e_u, e_v, n)
ok = zero(Du(M) - F * DuM_loc) and zero(Dv(M) - F * DvM_loc)
print("\nD_u m y D_v m en el marco local == derivada cartesiana :", ok)
assert ok

# ---------------------------------------------------------------------------
# 3. Densidad de energia en forma curvilinea con simbolos (curvaturas locales)
# ---------------------------------------------------------------------------
A, D, K = sp.symbols('A D K_eff', positive=True)
ku, kv, W = sp.symbols('kappa_phi kappa_s Omega', real=True)
# componentes y derivadas como simbolos
Mu, Mv, Mn = sp.symbols('m_u m_v m_n', real=True)
dU = sp.symbols('mu_u mv_u mn_u', real=True)   # D_u de (m_u, m_v, m_n)
dV = sp.symbols('mu_v mv_v mn_v', real=True)   # D_v de (m_u, m_v, m_n)
DuMs = sp.Matrix([dU[0] + W * Mv + ku * Mn, dU[1] - W * Mu, dU[2] - ku * Mu])
DvMs = sp.Matrix([dV[0], dV[1] + kv * Mn, dV[2] - kv * Mv])
mvec = sp.Matrix([Mu, Mv, Mn])
eu, ev, en = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])

e_ex = A * (DuMs.dot(DuMs) + DvMs.dot(DvMs))
curl = eu.cross(DuMs) + ev.cross(DvMs)    # nabla x m restringido a la superficie
e_dm = D * mvec.dot(curl)

# separar por orden en curvatura (Omega se trata como conexion, ver notas)
eps = sp.Symbol('epsilon')
sub = {ku: eps * ku, kv: eps * kv}
e_ex_e = sp.expand(e_ex.subs(sub))
e_dm_e = sp.expand(e_dm.subs(sub))
ex0, ex1, ex2 = [e_ex_e.coeff(eps, i) for i in range(3)]
dm0, dm1 = e_dm_e.coeff(eps, 0), e_dm_e.coeff(eps, 1)
norm = {Mn**2: 1 - Mu**2 - Mv**2}
show("Intercambio, orden 0 (isotropo + conexion Omega)", sp.factor_terms(ex0))
show("Intercambio, orden 1: DMI efectiva tipo Neel inducida por curvatura", sp.factor_terms(ex1))
ex2s = sp.simplify(ex2)
show("Intercambio, orden 2: anisotropia efectiva inducida por curvatura", ex2s)
show("DMI de volumen, orden 0 (plana en el marco local)", sp.factor_terms(dm0))
show("DMI de volumen, orden 1: anisotropia (fuera de la diagonal) inducida", sp.factor(dm1))
assert sp.simplify(ex2 - A * (ku**2 * (Mu**2 + Mn**2) + kv**2 * (Mv**2 + Mn**2))) == 0
assert sp.simplify(dm1 - D * (ku - kv) * Mu * Mv) == 0
print("\n=> e_ex^(2) = A[kappa_phi^2 (m_u^2+m_n^2) + kappa_s^2 (m_v^2+m_n^2)]")
print("=> e_DM^(1) = D (kappa_phi - kappa_s) m_u m_v     (m_u = m_phi, m_v = m_s)")

# ---------------------------------------------------------------------------
# 4. Chequeo: cilindro de radio R (kappa_s = 0, kappa_phi = 1/R, Omega = 0)
# ---------------------------------------------------------------------------
Rc = sp.Symbol('R', positive=True)
cyl_ex = sp.expand((ex1 + ex2).subs({ku: 1 / Rc, kv: 0, W: 0}))
cyl_dm = sp.expand(dm1.subs({ku: 1 / Rc, kv: 0}))
show("Cilindro: terminos de curvatura del intercambio", cyl_ex)
show("Cilindro: termino de curvatura de la DMI de volumen", cyl_dm)
known = A / Rc**2 * (Mu**2 + Mn**2) + 2 * A / Rc * (Mn * dU[0] - Mu * dU[2])
print("Coincide con Sheka et al. (intercambio en cilindro: A/R^2 (m_phi^2+m_rho^2)"
      " + (2A/R)(m_rho d_phi m_phi - m_phi d_phi m_rho)) :",
      sp.simplify(cyl_ex - known) == 0)
print("DMI de volumen en cilindro: +(D/R) m_phi m_z  (anisotropia helicoidal; m_z = m_s)")

# ---------------------------------------------------------------------------
# 5. Reduccion para un skyrmion: m = (sin th cos(chi+psi), sin th sin(chi+psi), cos th)
#    en coordenadas polares del plano tangente (u = r cos chi, v = r sin chi),
#    curvaturas constantes, Omega = 0 (gauge de transporte paralelo, ver modelo.md).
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
    show(f"<{name}>_chi para el skyrmion", avg[name])

# identificacion
w_dm = th_p + sp.sin(th) * sp.cos(th) / r
assert sp.simplify(avg["ex0"] - A * (th_p**2 + sp.sin(th)**2 / r**2)) == 0
assert sp.simplify(avg["dm0"] - D * sp.sin(psi) * w_dm) == 0
assert sp.simplify(avg["ex1"] - A * (ku + kv) * sp.cos(psi) * w_dm) == 0
assert sp.simplify(avg["ex2"] - (A * (ku**2 + kv**2) * (1 - sp.sin(th)**2 / 2))) == 0
assert avg["dm1"] == 0
print("""
Resultado (promedio azimutal, skyrmion redondo):
  <e> = A(th'^2 + sin^2 th / r^2) + [D sin(psi) + A(kappa_s+kappa_phi) cos(psi)] (th' + sin th cos th / r)
        + [K_eff - A(kappa_s^2+kappa_phi^2)/2] sin^2 th  + A(kappa_s^2+kappa_phi^2)   (const. de fondo)
  * El funcional del usuario (D>0, +D(th'+...)) corresponde a psi = +pi/2 (Bloch); como
    int (th' + sin th cos th/r) r dr < 0, la energia se minimiza maximizando D sin psi + 2AH cos psi.
  * Con curvatura la helicidad se inclina: tan(psi - pi/2) = -A(kappa_s+kappa_phi)/D = -2AH/D,
    y la DMI efectiva es D_eff = sqrt(D^2 + 4 A^2 H^2)  (H = (kappa_s+kappa_phi)/2).
  * Anisotropia efectiva: K_curv = K_eff - A(kappa_s^2+kappa_phi^2)/2.
  * D(kappa_phi-kappa_s) m_u m_v y la parte anisotropa del intercambio (prop. a cos 2chi, sin 2chi)
    no contribuyen al skyrmion redondo: acoplan al modo eliptico (m=2) -> 2o orden.
""")

# termino de 2o orden por inclinacion de helicidad: minimo en psi
ps = sp.Symbol('psi')
Ieff = sp.Symbol('I_D', real=True)   # I_D = int (th' + sin cos / r) r dr  (< 0 para el skyrmion)
Epsi = (D * sp.sin(ps) + 2 * A * sp.Symbol('H') * sp.cos(ps)) * Ieff
print("E(psi) = ", Epsi, " (I_D<0) -> optimo tan(psi) = D/(2AH); E_min = -sqrt(D^2+4A^2H^2)|I_D|")

# ---------------------------------------------------------------------------
# 6. Curvaturas del perfil gaussiano R = R0(1 + a exp(-(z/B)^2)) (forma cerrada)
# ---------------------------------------------------------------------------
R0, a, b, x = sp.symbols('R_0 a b x', real=True)   # x = z/B, b = B/R0
Rg = R0 * (1 + a * sp.exp(-x**2))
dz = lambda f: f.diff(x) / (b * R0)
gg = sp.sqrt(1 + dz(Rg)**2)
ks_g = sp.simplify(-dz(dz(Rg)) / gg**3)
kp_g = sp.simplify(1 / (Rg * gg))
show("Gaussiana: kappa_s(x)", ks_g)
show("Gaussiana: kappa_phi(x)", kp_g)
# desarrollo a primer orden en a
ks1 = sp.series(ks_g, a, 0, 2).removeO()
kp1 = sp.series(kp_g, a, 0, 2).removeO()
show("kappa_s, O(a)", sp.simplify(ks1))
show("kappa_phi, O(a)", sp.simplify(kp1))
Q = sp.series(ks_g**2 + kp_g**2, a, 0, 2).removeO()
show("kappa_s^2 + kappa_phi^2, O(a)", sp.simplify(Q))
dQ = sp.simplify(dz(Q))
show("d/dz (kappa_s^2+kappa_phi^2), O(a)", dQ)
xs = sp.sqrt(sp.Rational(1, 2))
print("max |d/dz kappa_phi^2| a O(a): en x = 1/sqrt2 ->",
      sp.simplify(sp.Abs(dz(kp1**2).subs(x, xs))).series(a, 0, 2))
# segunda derivada en 0 (estabilidad de la posicion z0 = 0)
Q2 = sp.series(ks_g**2 + kp_g**2, a, 0, 3).removeO()
d2Q0 = sp.simplify(dz(dz(Q2)).subs(x, 0))
show("d^2/dz^2 (kappa_s^2+kappa_phi^2) en z=0, O(a^2)", sp.expand(d2Q0))

with open(__file__.replace('derivacion.py', 'derivacion_latex.txt'), 'w') as f:
    for k_, v_ in TEX:
        f.write(f"% {k_}\n{v_}\n\n")
print("\nLaTeX escrito en derivacion_latex.txt")
