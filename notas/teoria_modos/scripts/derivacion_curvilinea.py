#!/usr/bin/env python3
"""
derivacion_curvilinea.py  --  geometria diferencial y funcional curvilineo de capa delgada
para un skyrmion en el centro de una modulacion R(z) de un nanotubo (sympy).

Extiende modelo_analitico/derivacion.py (DMI de volumen) con:
  A. Geometria diferencial de la superficie de revolucion en parametrizacion (s, phi):
     metrica, Christoffel, conexion de espin Omega, segunda forma fundamental,
     K = kappa_s kappa_phi = -rho''/rho = -d_s Omega - Omega^2, Laplace-Beltrami.
  B. DMI interfacial curvilinea  E = D[m_n div m - (m.grad) m_n]  (Kravchuk et al. 2016)
     separada por orden en curvatura; descomposicion en H = (k_s+k_phi)/2, Delta = (k_phi-k_s)/2.
  C. Marco polar geodesico (coordenadas normales de Riemann) centrado en el skyrmion:
     D_r m y D_chi m con G(r) (metrica) y operador de forma kappa_ab(chi);
     verificacion EXACTA en la esfera y en el cilindro contra la derivada cartesiana.
  D. Promedio azimutal (skyrmion redondo) hasta O(kappa^2) incluyendo la correccion
     metrica O(K) (area G dr dchi y conexion G'/G) para Neel y Bloch.
Convenciones: normal EXTERIOR n; kappa > 0 convexo visto desde afuera; (e_u,e_v,n) =
(e_phi, e_s, n) derecho; fondo m = +n y nucleo m = -n (theta(0) = pi).
Ejecutar: python3 derivacion_curvilinea.py   (imprime y escribe derivacion_curvilinea_latex.txt)
"""
import os
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = []


def show(name, expr):
    print(f"\n--- {name} ---")
    sp.pprint(expr, use_unicode=True)
    TEX.append((name, sp.latex(expr)))


def zero(V):
    return all(sp.simplify(sp.expand(x)) == 0 for x in V)


# =============================================================================
# A. Geometria diferencial de la superficie de revolucion
# =============================================================================
print("=" * 78 + "\nA. Geometria diferencial\n" + "=" * 78)
s, ph = sp.symbols('s phi', real=True)
rho = sp.Function('rho', positive=True)(s)      # radio en funcion de la longitud de arco
zf = sp.Function('z')(s)                         # z(s), con rho'^2 + z'^2 = 1
rp, zp = rho.diff(s), zf.diff(s)
X = sp.Matrix([rho * sp.cos(ph), rho * sp.sin(ph), zf])
Xs, Xp = X.diff(s), X.diff(ph)
unit = {zp**2: 1 - rp**2}
gmet = sp.Matrix([[Xs.dot(Xs), Xs.dot(Xp)], [Xp.dot(Xs), Xp.dot(Xp)]]).applyfunc(
    lambda e: sp.simplify(sp.expand(e).subs(unit)))
show("Primera forma fundamental g_ij en (s, phi)", gmet)
coords = [s, ph]
ginv = gmet.inv()
Gam = [[[sp.simplify(sum(ginv[a, d] * (gmet[d, b].diff(coords[c]) + gmet[d, c].diff(coords[b])
                                        - gmet[b, c].diff(coords[d])) / 2 for d in range(2)))
         for c in range(2)] for b in range(2)] for a in range(2)]
print("\nSimbolos de Christoffel no nulos:")
for a in range(2):
    for b in range(2):
        for c in range(b, 2):
            if Gam[a][b][c] != 0:
                print(f"  Gamma^{coords[a]}_{{{coords[b]}{coords[c]}}} =", Gam[a][b][c])
assert sp.simplify(Gam[1][0][1] - rp / rho) == 0
assert sp.simplify(Gam[0][1][1] + rho * rp) == 0
# normal exterior y segunda forma fundamental
e_s = Xs                                  # |X_s| = 1
e_ph = Xp / rho
n = e_ph.cross(e_s)                       # (e_phi, e_s, n) derecho
nn = sp.Matrix([zp * sp.cos(ph), zp * sp.sin(ph), -rp])
assert zero((n - nn).applyfunc(lambda e: sp.expand(e)))
b_ss = sp.simplify(-Xs.diff(s).dot(nn))    # b_ij = -X_ij . n  (convexo -> positivo)
b_pp = sp.simplify(-Xp.diff(ph).dot(nn))
b_sp = sp.simplify(-Xs.diff(ph).dot(nn))
k_s = sp.simplify(b_ss)                    # g_ss = 1
k_ph = sp.simplify(b_pp / rho**2)
show("kappa_s (meridional)", k_s)
show("kappa_phi (azimutal)", k_ph)
assert b_sp == 0
# Gauss: K = k_s k_phi = -rho''/rho (usando rho'^2+z'^2 = 1 => rho' rho'' = -z' z'')
Kgauss = -rho.diff(s, 2) / rho
zpp_sub = {zf.diff(s, 2): -rp * rho.diff(s, 2) / zp}
chk = sp.simplify((k_s * k_ph).subs(zpp_sub).subs(zp, sp.sqrt(1 - rp**2)) - Kgauss)
print("\nTheorema egregium  kappa_s*kappa_phi = -rho''/rho :", chk == 0)
assert chk == 0
Om = rp / rho
print("Conexion de espin  Omega = rho'/rho = Gamma^phi_{s phi};   K = -d_s Omega - Omega^2 :",
      sp.simplify(-Om.diff(s) - Om**2 - Kgauss) == 0)
fsc = sp.Function('f')(s, ph)
LB = sp.simplify((1 / sp.sqrt(gmet.det())) * (sp.sqrt(gmet.det()) * fsc.diff(s)).diff(s)
                 + fsc.diff(ph, 2) / rho**2)
show("Laplace-Beltrami en (s,phi)", LB)
# En terminos de R(z) (g = sqrt(1+R'^2)):  kappa_s = -R''/g^3, kappa_phi = 1/(R g), Omega = R'/(R g)
zz = sp.Symbol('z', real=True)
Rz = sp.Function('R', positive=True)(zz)
gz = sp.sqrt(1 + Rz.diff(zz)**2)
print("Con R(z): kappa_s = -R''/g^3, kappa_phi = 1/(R g), Omega = R'/(R g), ds = g dz (ver derivacion.py)")

# Gaussiana R = R0b + A exp(-(z/B)^2): curvaturas en el centro y sus segundas derivadas
Rb, Aa, Bb = sp.symbols('R_b A B', real=True)
Rg = Rb + Aa * sp.exp(-(zz / Bb)**2)
gg = sp.sqrt(1 + Rg.diff(zz)**2)
ks_g = -Rg.diff(zz, 2) / gg**3
kp_g = 1 / (Rg * gg)
Om_g = Rg.diff(zz) / (Rg * gg)
d_s = lambda f: f.diff(zz) / gg
cen = {}
for name, f in [("kappa_s", ks_g), ("kappa_phi", kp_g)]:
    f0 = sp.simplify(f.subs(zz, 0))
    f2 = sp.simplify(d_s(d_s(f)).subs(zz, 0))
    cen[name] = (f0, f2)
    show(f"Gaussiana: {name}(0)", f0)
    show(f"Gaussiana: d^2 {name}/ds^2 (0)", sp.factor(f2))
Om1 = sp.simplify(d_s(Om_g).subs(zz, 0))
show("Gaussiana: dOmega/ds (0)  (= -K(0) pues Omega(0)=0)", Om1)
H2 = sp.simplify((cen["kappa_s"][1] + cen["kappa_phi"][1]) / 2)
show("Gaussiana: H''(0)", sp.factor(H2))
print("H''(0) = 0  <=>  B^2 = 6 R0^2 + ... (limite |A| << R0: B_c = sqrt(6) R0, Costilla)")

# =============================================================================
# B. Funcional curvilineo: intercambio, DMI de volumen, DMI interfacial
# =============================================================================
print("\n" + "=" * 78 + "\nB. Funcional curvilineo (marco (e_phi, e_s, n))\n" + "=" * 78)
A, D, K = sp.symbols('A D K_eff', positive=True)
ku, kv, W = sp.symbols('kappa_phi kappa_s Omega', real=True)
H, Dl = sp.symbols('H Delta', real=True)
Mu, Mv, Mn = sp.symbols('m_u m_v m_n', real=True)
dU = sp.symbols('mu_u mv_u mn_u', real=True)   # d_u de (m_u, m_v, m_n)
dV = sp.symbols('mu_v mv_v mn_v', real=True)   # d_v
DuM = sp.Matrix([dU[0] + W * Mv + ku * Mn, dU[1] - W * Mu, dU[2] - ku * Mu])
DvM = sp.Matrix([dV[0], dV[1] + kv * Mn, dV[2] - kv * Mv])
mvec = sp.Matrix([Mu, Mv, Mn])
eu, ev = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0])
e_ex = A * (DuM.dot(DuM) + DvM.dot(DvM))
e_bulk = D * mvec.dot(eu.cross(DuM) + ev.cross(DvM))
divm = DuM.dot(eu) + DvM.dot(ev)                       # divergencia superficial
e_int = D * (Mn * divm - Mu * dU[2] - Mv * dV[2])     # d(m.n) = d m_n (componente): ver texto
eps = sp.Symbol('epsilon')
sub = {ku: eps * ku, kv: eps * kv}
orders = {}
for nm, ex in [("ex", e_ex), ("bulk", e_bulk), ("int", e_int)]:
    exe = sp.expand(ex.subs(sub))
    orders[nm] = [exe.coeff(eps, i) for i in range(3)]
show("DMI interfacial, orden 0 (plana + conexion)", sp.factor_terms(orders["int"][0]))
show("DMI interfacial, orden 1", sp.factor(orders["int"][1]))
assert sp.simplify(orders["int"][1] - D * (ku + kv) * Mn**2) == 0
assert orders["int"][2] == 0
print("=> e_int^(1) = D (kappa_s+kappa_phi) m_n^2 = 2 D H m_n^2  (ISOTROPA, sin parte Delta)")
HD = {ku: H + Dl, kv: H - Dl}
ex1 = sp.expand(orders["ex"][1].subs(HD))
ex1_iso = sp.expand(2 * A * H * (Mn * (dU[0] + dV[1]) - Mu * dU[2] - Mv * dV[2]))
ex1_an = sp.expand(2 * A * Dl * (Mn * (dU[0] - dV[1]) - Mu * dU[2] + Mv * dV[2]))
rest = sp.expand(ex1 - ex1_iso - ex1_an)
show("Intercambio O(kappa) - [2AH (DMI Neel isotropa) + 2A Delta (DMI anisotropa)]", rest)
print("   (resto = terminos con Omega x kappa, conexion; nulos en el centro Omega = 0)")
ex2 = sp.expand(orders["ex"][2].subs(HD))
ex2_form = sp.expand((A * (H**2 + Dl**2) * Mn**2 + 2 * A * H * Dl * (Mu**2 - Mv**2)
                      + A * (H**2 + Dl**2) * (Mu**2 + Mv**2 + Mn**2)))
print("Intercambio O(kappa^2) = A(H^2+D^2)(|m|^2 + m_n^2) + 2 A H Delta (m_u^2 - m_v^2) :",
      sp.simplify(ex2 - ex2_form) == 0)
assert sp.simplify(ex2 - ex2_form) == 0
bulk1 = sp.expand(orders["bulk"][1].subs(HD))
print("DMI volumen O(kappa) = 2 D Delta m_u m_v :", sp.simplify(bulk1 - 2 * D * Dl * Mu * Mv) == 0)
print("""
Resumen (centro de la modulacion, Omega = 0), con |m| = 1 y salvo constantes:
  Neel  : D_eff = D + 2AH ;  K_c = K_eff - 2DH - A(H^2+Delta^2)
          + 2A Delta [m_n(d_u m_u - d_v m_v) - m_u d_u m_n + m_v d_v m_n]   (DMI anisotropa ~ C2v)
          + 2A H Delta (m_u^2 - m_v^2)                                          (anisotropia en el plano)
  Bloch : D (bulk) + 2AH (DMI Neel inducida) ;  K_c = K_eff - A(H^2+Delta^2)
          + 2A Delta [...] + 2AH Delta (m_u^2 - m_v^2) + 2 D Delta m_u m_v
  Cilindro (k_s=0, k_phi=1/R): H = Delta = 1/(2R) -> 2DH m_n^2 = (D/R) m_n^2 (Neel)
""")

# =============================================================================
# C. Marco polar geodesico; verificacion exacta en esfera y cilindro
# =============================================================================
print("=" * 78 + "\nC. Marco polar geodesico (e_r, e_chi, n)\n" + "=" * 78)
r, chi = sp.symbols('r chi', real=True)
Gf = sp.Function('G')(r)
krr, krc, kcc = sp.symbols('kappa_rr kappa_rchi kappa_chichi', real=True)
mr, mc, mnn = [sp.Function(nm)(r, chi) for nm in ('m_r', 'm_chi', 'm_n')]


def Dr_loc(mr, mc, mn, krr, krc, kcc, G):
    return sp.Matrix([mr.diff(r) + krr * mn, mc.diff(r) + krc * mn, mn.diff(r) - krr * mr - krc * mc])


def Dc_loc(mr, mc, mn, krr, krc, kcc, G):
    Gp = G.diff(r)
    return sp.Matrix([mr.diff(chi) / G - Gp / G * mc + krc * mn,
                      mc.diff(chi) / G + Gp / G * mr + kcc * mn,
                      mn.diff(chi) / G - krc * mr - kcc * mc])


# (i) esfera de radio a, polo norte en el centro; r = distancia geodesica
a = sp.Symbol('a', positive=True)
th_s = r / a
Xsph = a * sp.Matrix([sp.sin(th_s) * sp.cos(chi), sp.sin(th_s) * sp.sin(chi), sp.cos(th_s)])
er = Xsph.diff(r)
Gs = a * sp.sin(r / a)
ec = Xsph.diff(chi) / Gs
ns = Xsph / a
Mfield = mr * er + mc * ec + mnn * ns
Fm = sp.Matrix.hstack(er, ec, ns)
ok1 = zero(sp.simplify(Mfield.diff(r) - Fm * Dr_loc(mr, mc, mnn, 1 / a, 0, 1 / a, Gs)))
ok2 = zero(sp.simplify(Mfield.diff(chi) / Gs - Fm * Dc_loc(mr, mc, mnn, 1 / a, 0, 1 / a, Gs)))
print("Esfera (G = a sin(r/a), kappa = 1/a, K = 1/a^2): D_r m y D_chi m exactas :", ok1 and ok2)
assert ok1 and ok2
# (ii) cilindro de radio Rc: u = r cos chi (azimutal), v = r sin chi (axial); G = r
Rc = sp.Symbol('R_c', positive=True)
uu, vv = r * sp.cos(chi), r * sp.sin(chi)
Xcyl = sp.Matrix([Rc * sp.sin(uu / Rc), vv, Rc * sp.cos(uu / Rc)])   # n = radial exterior
nc = sp.Matrix([sp.sin(uu / Rc), 0, sp.cos(uu / Rc)])
er_c = Xcyl.diff(r)
ec_c = Xcyl.diff(chi) / r
assert zero(sp.simplify(er_c.cross(ec_c) - nc))
# operador de forma en el marco polar: k_u = 1/Rc (H+Delta), k_v = 0
kr = (sp.cos(chi)**2) / Rc
krc_c = -sp.sin(chi) * sp.cos(chi) / Rc
kc = (sp.sin(chi)**2) / Rc
Mc = mr * er_c + mc * ec_c + mnn * nc
Fc = sp.Matrix.hstack(er_c, ec_c, nc)
ok3 = zero(sp.simplify(Mc.diff(r) - Fc * Dr_loc(mr, mc, mnn, kr, krc_c, kc, r)))
ok4 = zero(sp.simplify(Mc.diff(chi) / r - Fc * Dc_loc(mr, mc, mnn, kr, krc_c, kc, r)))
print("Cilindro (G = r, k_rr = H + Delta cos2chi, k_rchi = -Delta sin2chi, k_chichi = H - Delta cos2chi):",
      ok3 and ok4)
assert ok3 and ok4
print("""Forma general usada en el solver (orden kappa^2, curvaturas evaluadas en el punto):
  k_rr = H + Delta cos 2chi,  k_rchi = -Delta sin 2chi,  k_chichi = H - Delta cos 2chi
  (chi medido desde la direccion azimutal e_phi);  G(r) = sin(sqrt(K) r)/sqrt(K) (K>0),
  sinh(sqrt(-K) r)/sqrt(-K) (K<0):  g_chichi = G^2 = r^2 (1 - K r^2/3 + ...).
  El modelo es EXACTO (capa delgada) en la esfera y en el cilindro.""")

# =============================================================================
# D. Promedio azimutal de un skyrmion redondo con metrica O(K)
# =============================================================================
print("=" * 78 + "\nD. Skyrmion redondo: energia promediada en chi, con metrica\n" + "=" * 78)
Kg = sp.Symbol('K_G', real=True)
psi = sp.Symbol('psi', real=True)
th = sp.Function('theta')(r)
G_ser = r - Kg * r**3 / 6
mr_, mc_, mn_ = sp.sin(th) * sp.cos(psi), sp.sin(th) * sp.sin(psi), sp.cos(th)
k_rr = H + Dl * sp.cos(2 * chi)
k_rc = -Dl * sp.sin(2 * chi)
k_cc = H - Dl * sp.cos(2 * chi)
Gs_ = G_ser
Gp_ = sp.diff(G_ser, r)
X1 = [mr_.diff(r) + k_rr * mn_, mc_.diff(r) + k_rc * mn_, mn_.diff(r) - k_rr * mr_ - k_rc * mc_]
Y1 = [-Gp_ / Gs_ * mc_ + k_rc * mn_, Gp_ / Gs_ * mr_ + k_cc * mn_, -k_rc * mr_ - k_cc * mc_]
mv_ = [mr_, mc_, mn_]
eex = A * (sum(x**2 for x in X1) + sum(y**2 for y in Y1))
divm_ = X1[0] + Y1[1]
eint = D * (mn_ * divm_ - mr_ * mn_.diff(r))
ebulk = D * (mn_ * X1[1] - mc_ * X1[2] - mn_ * Y1[0] + mr_ * Y1[2])
eani = K * (1 - mn_**2)


def avg_area(e):
    """(1/2pi) int e G dchi, expandido a O(K_G) y a O(kappa^2)."""
    ee = sp.expand(e * Gs_)
    ee = sp.integrate(sp.expand(sp.expand_trig(ee)), (chi, 0, 2 * sp.pi)) / (2 * sp.pi)
    ee = sp.series(ee, Kg, 0, 2).removeO()
    return sp.expand(ee)


res = {}
for nm, e in [("ex", eex), ("int", eint), ("bulk", ebulk), ("ani", eani)]:
    res[nm] = avg_area(e)
eps2 = sp.Symbol('eps2')
for nm in res:
    res[nm] = sp.simplify(res[nm])
    show(f"<e_{nm}> G  (promedio en chi; skyrmion redondo; O(K_G))", sp.collect(sp.expand(res[nm]), Kg))
tp = th.diff(r)
sn, cs = sp.sin(th), sp.cos(th)
# formas esperadas (por unidad de area plana r dr dchi, ya multiplicado por r)
flat_ex = A * (tp**2 + sn**2 / r**2) * r
w_dm = (tp + sn * cs / r) * r
exp_ex_K0 = flat_ex + 2 * A * H * sp.cos(psi) * w_dm + A * (H**2 + Dl**2) * (1 + cs**2) * r
exp_int_K0 = D * sp.cos(psi) * w_dm + 2 * D * H * cs**2 * r
chk_ex = sp.simplify(sp.expand(res["ex"].subs(Kg, 0) - exp_ex_K0))
chk_int = sp.simplify(sp.expand(res["int"].subs(Kg, 0) - exp_int_K0))
print("\nO(K^0): <e_ex> = A(th'^2+s^2/r^2) + 2AH cos(psi)(th'+sc/r) + A(H^2+D^2)(1+cos^2 th) :", chk_ex == 0)
print("O(K^0): <e_int> = D cos(psi)(th'+sc/r) + 2DH cos^2 th :", chk_int == 0)
exp_bulk_K0 = D * sp.sin(psi) * w_dm
print("O(K^0): <e_bulk> = D sin(psi)(th'+sc/r) :", sp.simplify(sp.expand(res["bulk"].subs(Kg, 0) - exp_bulk_K0)) == 0)
corrK = {nm: sp.simplify(sp.expand(res[nm]).coeff(Kg, 1)) for nm in res}
for nm in corrK:
    show(f"Coeficiente de K_G en <e_{nm}> G", sp.factor_terms(corrK[nm]))
print("""
Interpretacion: la metrica de la superficie (curvatura intrinseca K = kappa_s kappa_phi) entra a O(K r^2):
  area  G ~ r(1 - K r^2/6)   y  conexion  G'/G ~ 1/r - K r/3.
Para Bloch esto es del MISMO orden que A kappa^2 y que (2AH)^2/D: debe incluirse (el modelo previo
de modelo.md usaba metrica plana).  El solver numerico (modos_solver.py) usa G(r) exacta de curvatura
constante K.""")

with open(os.path.join(HERE, '..', 'resultados', 'derivacion_curvilinea_latex.txt'), 'w') as f:
    for k_, v_ in TEX:
        f.write(f"% {k_}\n{v_}\n\n")
print("\nLaTeX escrito en resultados/derivacion_curvilinea_latex.txt")
