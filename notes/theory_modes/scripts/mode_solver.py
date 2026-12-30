#!/usr/bin/env python3
"""
mode_solver.py -- equilibrio y modos propios (LLG linealizada) de un skyrmion aislado en una
capa delgada curva, en coordenadas polares geodesicas (r, chi) centradas en el skyrmion.

Modelo (ver curvilinear_derivation.py):
  E/d = int_S [ A(|D_r m|^2 + |D_chi m|^2) + e_DMI + K(1 - m_n^2) ] dS,   dS = G(r) dr dchi
  D_r m   = (d_r m_r + k_rr m_n,  d_r m_c + k_rc m_n,  d_r m_n - k_rr m_r - k_rc m_c)
  D_chi m = (d_chi m_r/G - (G'/G) m_c + k_rc m_n,  d_chi m_c/G + (G'/G) m_r + k_cc m_n,
             d_chi m_n/G - k_rc m_r - k_cc m_c)
  e_DMI interfacial = D [m_n (e_r.D_r m + e_chi.D_chi m) - m_r d_r m_n - m_c d_chi m_n / G]
  e_DMI volumen     = D m.(e_r x D_r m + e_chi x D_chi m)
  k_rr = H + Delta cos2chi, k_rc = -Delta sin2chi, k_cc = H - Delta cos2chi (chi desde e_phi),
  con kappa_u = kappa_phi, kappa_v = kappa_s (opcionalmente funciones de la posicion (u, v)).
  G(r) = sin(sqrt(K)r)/sqrt(K) (K>0), sinh(...) (K<0), r (K=0): metrica de curvatura constante.

Discretizacion: volumenes finitos en r (nodos r_j=(j+1/2)h, caras r=jh; la cara r=0 tiene area 0),
espectral (Fourier) en chi.  Borde r = R_dom: Dirichlet m = n.  La energia es una forma cuadratica
E = 1/2 m^T Q m (Q dispersa 3N x 3N); |m| = 1 por nodo.
Equilibrio: L-BFGS sobre v (m = v/|v|).  Linealizacion (d'Aquino 2009 / Baker 2017):
  x = (a, b) en base tangente (e1 = dm/dtheta, e2 = m x e1);  Hcal = P^T (Q - Lambda) P,
  dx/dt = C J Hcal x  (+ Gilbert: (1 - alpha J) dx/dt = ...),  C_i = gamma/(Ms w_i).
Unidades internas: nm, J/m^3; frecuencias en GHz.
"""
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from scipy.optimize import minimize

GAMMA = 1.76085963e11       # rad s^-1 T^-1
MU0 = 4e-7 * np.pi

MATERIALS = {
    # Neel A: Pt/Co/AlOx (Costilla et al. / Korniienko et al.); K ya es efectiva
    'neelA': dict(Ms=1.1e6, A=1.6e-11, K=5.8e5, D=2.8e-3, dmi='int', alpha=0.02,
                  label=r'Néel A (Pt/Co/AlOx)'),
    # Neel B: Pt/Co/MgO (Boulle et al. 2016): Ku = 1.45e6 -> K_eff = Ku - mu0 Ms^2/2
    'neelB': dict(Ms=1.4e6, A=27.5e-12, K=1.45e6 - MU0 * 1.4e6**2 / 2, D=2.05e-3, dmi='int',
                  alpha=0.02, label=r'Néel B (Pt/Co/MgO)'),
    # Bloch "gemelo" de Neel B: misma Ms, A, K_eff, |D|; DMI de volumen
    'blochB': dict(Ms=1.4e6, A=27.5e-12, K=1.45e6 - MU0 * 1.4e6**2 / 2, D=2.05e-3, dmi='bulk',
                   alpha=0.02, label=r'Bloch (gemelo de B)'),
}
# apilamiento invertido (D < 0 respecto de la normal exterior): DMI de curvatura compite
MATERIALS['neelA_inv'] = dict(MATERIALS['neelA'], D=-2.8e-3, label=r'Néel A, D<0')
MATERIALS['neelB_inv'] = dict(MATERIALS['neelB'], D=-2.05e-3, label=r'Néel B, D<0')


def spectral_D(N):
    """Matriz de derivacion de Fourier en [0, 2pi).  N IMPAR (evita el modo de Nyquist espurio,
    que con N par no tiene costo de intercambio y duplica el espectro mu = 0)."""
    assert N % 2 == 1, "usar Nchi impar"
    h = 2 * np.pi / N
    col = np.zeros(N)
    j = np.arange(1, N)
    col[1:] = 0.5 * (-1.0) ** j / np.sin(j * h / 2)
    Dm = np.zeros((N, N))
    for k in range(N):
        Dm[:, k] = np.roll(col, k)
    return Dm      # Dm[i,k] = col[i-k]


class CurvedSkyrmion:
    def __init__(self, mat, H=0.0, Delta=0.0, KG=None, metric=True, Rdom=80.0, Nr=200, Nchi=17,
                 kap_fn=None):
        """mat: dict de material (SI).  H, Delta en nm^-1 (curvaturas en el centro).
        KG: curvatura gaussiana (por defecto (H+Delta)(H-Delta) = kappa_phi kappa_s).
        kap_fn(u, v) -> (kappa_u, kappa_v): curvaturas variables (opcional)."""
        self.mat = mat
        self.Ms = mat['Ms']
        self.A = mat['A'] * 1e18          # J/m^3 nm^2
        self.D = mat['D'] * 1e9           # J/m^3 nm
        self.K = mat['K']
        self.dmi = mat['dmi']
        self.H, self.Delta = H, Delta
        self.KG = (H + Delta) * (H - Delta) if KG is None else KG
        if not metric:
            self.KG = 0.0
        if self.KG > 0:
            Rdom = min(Rdom, 0.9 * np.pi / np.sqrt(self.KG))
        self.Rdom, self.Nr, self.Nchi = Rdom, Nr, Nchi
        self.kap_fn = kap_fn
        self._grid()
        self._build_Q()

    # ------------------------------------------------------------------ grilla y metrica
    def Gf(self, r):
        K = self.KG
        if abs(K) < 1e-14:
            return r, np.ones_like(r)
        if K > 0:
            q = np.sqrt(K)
            return np.sin(q * r) / q, np.cos(q * r)
        q = np.sqrt(-K)
        return np.sinh(q * r) / q, np.cosh(q * r)

    def _grid(self):
        Nr, Nc = self.Nr, self.Nchi
        self.h = h = self.Rdom / (Nr + 0.5)
        self.rn = (np.arange(Nr + 1) + 0.5) * h          # incluye anillo fantasma j = Nr
        self.rf = (np.arange(Nr) + 1.0) * h               # caras entre j y j+1
        self.chi = 2 * np.pi * np.arange(Nc) / Nc
        self.dchi = 2 * np.pi / Nc
        self.Ntot = (Nr + 1) * Nc
        self.Nint = Nr * Nc
        Gn, Gpn = self.Gf(self.rn)
        Gfa, _ = self.Gf(self.rf)
        self.Gn, self.Gpn, self.Gfa = Gn, Gpn, Gfa
        self.wn = np.repeat(Gn[:Nr] * h * self.dchi, Nc)          # pesos nodales (nm^2)
        self.wf = np.repeat(Gfa * h * self.dchi, Nc)              # pesos de cara
        RR, CC = np.meshgrid(self.rn[:Nr], self.chi, indexing='ij')
        self.RRn, self.CCn = RR, CC
        RF, CF = np.meshgrid(self.rf, self.chi, indexing='ij')
        self.RRf, self.CCf = RF, CF

    def _kap(self, R, C):
        u, v = R * np.cos(C), R * np.sin(C)
        if self.kap_fn is None:
            ku = np.full_like(R, self.H + self.Delta)
            kv = np.full_like(R, self.H - self.Delta)
        else:
            ku, kv = self.kap_fn(u, v)
        Hh, Dd = (ku + kv) / 2, (ku - kv) / 2
        krr = Hh + Dd * np.cos(2 * C)
        krc = -Dd * np.sin(2 * C)
        kcc = Hh - Dd * np.cos(2 * C)
        return krr.ravel(), krc.ravel(), kcc.ravel()

    # ------------------------------------------------------------------ operadores
    def _build_Q(self):
        Nr, Nc, h = self.Nr, self.Nchi, self.h
        nf = Nr * Nc
        node = lambda j, k: j * Nc + k
        J_ = np.repeat(np.arange(Nr), Nc)
        K_ = np.tile(np.arange(Nc), Nr)
        rows = np.arange(nf)
        n3 = 3 * self.Ntot

        def sel(c):          # componente c en nodos interiores
            return sps.csr_matrix((np.ones(nf), (rows, 3 * node(J_, K_) + c)), shape=(nf, n3))

        def avgf(c):
            return sps.csr_matrix((np.r_[0.5 * np.ones(nf), 0.5 * np.ones(nf)],
                                   (np.r_[rows, rows], np.r_[3 * node(J_, K_) + c, 3 * node(J_ + 1, K_) + c])),
                                  shape=(nf, n3))

        def drf(c):
            return sps.csr_matrix((np.r_[-np.ones(nf) / h, np.ones(nf) / h],
                                   (np.r_[rows, rows], np.r_[3 * node(J_, K_) + c, 3 * node(J_ + 1, K_) + c])),
                                  shape=(nf, n3))
        Ds = spectral_D(Nc)
        ii, kk = np.nonzero(np.abs(Ds) > 0)
        vals = Ds[ii, kk]

        def dch(c):
            rr, cc, vv = [], [], []
            for j in range(Nr):
                rr.append(j * Nc + ii)
                cc.append(3 * (j * Nc + kk) + c)
                vv.append(vals / self.Gn[j])
            return sps.csr_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                                  shape=(nf, n3))
        Nn = [sel(c) for c in range(3)]
        Af = [avgf(c) for c in range(3)]
        Dr = [drf(c) for c in range(3)]
        Dc = [dch(c) for c in range(3)]
        dg = sps.diags
        krr_f, krc_f, kcc_f = self._kap(self.RRf, self.CCf)
        krr_n, krc_n, kcc_n = self._kap(self.RRn, self.CCn)
        GpG = np.repeat(self.Gpn[:Nr] / self.Gn[:Nr], Nc)
        X1 = Dr[0] + dg(krr_f) @ Af[2]
        X2 = Dr[1] + dg(krc_f) @ Af[2]
        X3 = Dr[2] - dg(krr_f) @ Af[0] - dg(krc_f) @ Af[1]
        Y1 = Dc[0] - dg(GpG) @ Nn[1] + dg(krc_n) @ Nn[2]
        Y2 = Dc[1] + dg(GpG) @ Nn[0] + dg(kcc_n) @ Nn[2]
        Y3 = Dc[2] - dg(krc_n) @ Nn[0] - dg(kcc_n) @ Nn[1]
        Wf, Wn = dg(self.wf), dg(self.wn)
        A, D, K = self.A, self.D, self.K
        Q = 2 * A * (X1.T @ Wf @ X1 + X2.T @ Wf @ X2 + X3.T @ Wf @ X3
                     + Y1.T @ Wn @ Y1 + Y2.T @ Wn @ Y2 + Y3.T @ Wn @ Y3)
        if self.dmi == 'int':
            B = Af[2].T @ Wf @ X1 + Nn[2].T @ Wn @ Y2 - Af[0].T @ Wf @ Dr[2] - Nn[1].T @ Wn @ Dc[2]
        else:
            B = Af[2].T @ Wf @ X2 - Af[1].T @ Wf @ X3 - Nn[2].T @ Wn @ Y1 + Nn[0].T @ Wn @ Y3
        Q = Q + D * (B + B.T)
        Q = Q - 2 * K * (Nn[2].T @ Wn @ Nn[2])
        self.Q = Q.tocsr()
        self.n3i = 3 * self.Nint
        self.Qii = self.Q[:self.n3i, :self.n3i].tocsr()
        self.Qig = self.Q[:self.n3i, self.n3i:].tocsr()
        mg = np.zeros(3 * Nc)
        mg[2::3] = 1.0
        self.mghost = mg
        self.bvec = self.Qig @ mg              # termino lineal (borde)
        self.cghost = 0.5 * mg @ (self.Q[self.n3i:, self.n3i:] @ mg)

    # ------------------------------------------------------------------ energia
    def energy(self, m_int):
        return 0.5 * m_int @ (self.Qii @ m_int) + self.bvec @ m_int + self.cghost

    def E_uniform(self):
        m = np.zeros(self.n3i)
        m[2::3] = 1.0
        return self.energy(m)

    def initial(self, rho0=6.0, w=None, psi0=None):
        if w is None:
            w = np.sqrt(self.A / self.K)
        if psi0 is None:
            psi0 = (0.0 if self.D > 0 else np.pi) if self.dmi == 'int' else np.pi / 2
        r = self.RRn.ravel()
        th = 2 * np.arctan2(np.sinh(rho0 / w), np.sinh(r / w))
        m = np.zeros((self.Nint, 3))
        m[:, 0] = np.sin(th) * np.cos(psi0)
        m[:, 1] = np.sin(th) * np.sin(psi0)
        m[:, 2] = np.cos(th)
        return m.ravel()

    def relax(self, m0, gtol=1e-8, maxiter=15000):
        E0 = 8 * np.pi * self.A
        def f(v):
            V = v.reshape(-1, 3)
            nv = np.linalg.norm(V, axis=1)
            m = (V / nv[:, None]).ravel()
            g = self.Qii @ m + self.bvec
            E = 0.5 * m @ (self.Qii @ m) + self.bvec @ m
            G3 = g.reshape(-1, 3)
            M3 = m.reshape(-1, 3)
            gv = (G3 - np.sum(G3 * M3, axis=1)[:, None] * M3) / nv[:, None]
            return E / E0, gv.ravel() / E0
        # parada temprana si el skyrmion se expande hasta el borde (strip-out) o colapsa
        cnt = [0]
        area_max = np.pi * (0.45 * self.Rdom)**2

        def cb(xk):
            cnt[0] += 1
            if cnt[0] % 500:
                return
            V = xk.reshape(-1, 3)
            mn = V[:, 2] / np.linalg.norm(V, axis=1)
            area = np.sum(self.wn[mn < 0])
            if area > area_max or mn.min() > 0.5:
                raise StopIteration
        # |v| puede crecer durante L-BFGS y achicar el gradiente (falsa convergencia):
        # se reinicia desde m normalizado hasta que el torque residual sea chico.
        m = m0.copy()
        nit, msg, ok = 0, '', False
        for rs in range(8):
            res = minimize(f, m, jac=True, method='L-BFGS-B', callback=cb,
                           options=dict(maxiter=maxiter, maxfun=2 * maxiter, gtol=gtol, ftol=1e-15,
                                        maxcor=30))
            V = res.x.reshape(-1, 3)
            m = (V / np.linalg.norm(V, axis=1)[:, None]).ravel()
            nit += res.nit
            msg = str(res.message)
            if 'STOP' in msg.upper() or cnt[0] >= maxiter:
                break
            tq = self.torque_max(m)
            if tq < 5e-4 * self.K:
                ok = True
                break
            if nit > 3 * maxiter:
                break
        self.m = m
        self.relax_info = dict(nit=nit, success=ok, msg=msg, restarts=rs)
        return m

    def torque_max(self, m=None):
        m = self.m if m is None else m
        g = (self.Qii @ m + self.bvec).reshape(-1, 3)
        tq = np.cross(m.reshape(-1, 3), g) / self.wn[:, None]
        return np.max(np.linalg.norm(tq, axis=1))        # J/m^3

    # ------------------------------------------------------------------ observables
    def observables(self, m=None):
        m = self.m if m is None else m
        M = m.reshape(self.Nr, self.Nchi, 3)
        mn = M[:, :, 2]
        r = self.rn[:self.Nr]
        rc = np.full(self.Nchi, np.nan)
        for k in range(self.Nchi):
            col = mn[:, k]
            idx = np.where((col[:-1] < 0) & (col[1:] >= 0))[0]
            if len(idx):
                i = idx[0]
                rc[k] = r[i] + (0 - col[i]) / (col[i + 1] - col[i]) * self.h
        out = dict(E=self.energy(m) - self.E_uniform(), mn_min=float(mn.min()))
        if np.all(np.isfinite(rc)):
            F = np.fft.rfft(rc) / self.Nchi
            r0 = F[0].real
            c2, s2 = 2 * F[2].real, -2 * F[2].imag    # rc ~ r0 + c2 cos2chi + s2 sin2chi
            out.update(r0=float(r0), c2=float(c2), s2=float(s2),
                       a_u=float(rc[0]), a_v=float(np.interp(np.pi / 2, self.chi, rc)),
                       ell=float(np.hypot(c2, s2) / r0))
        else:
            out.update(r0=np.nan, c2=np.nan, s2=np.nan, a_u=np.nan, a_v=np.nan, ell=np.nan)
        # helicidad media en el anillo m_n ~ 0
        psi = np.arctan2(M[:, :, 1], M[:, :, 0])
        wgt = np.sin(np.arccos(np.clip(mn, -1, 1)))**4
        out['psi_mean'] = float(np.angle(np.sum(wgt * np.exp(1j * psi))))
        # energia en unidades de 8 pi A (por unidad de espesor)
        out['E_8piA'] = out['E'] / (8 * np.pi * self.A)
        return out

    # ------------------------------------------------------------------ linealizacion
    def tangent_basis(self, m=None):
        m = self.m if m is None else m
        M = m.reshape(-1, 3)
        th = np.arccos(np.clip(M[:, 2], -1, 1))
        ps = np.arctan2(M[:, 1], M[:, 0])
        e1 = np.c_[np.cos(th) * np.cos(ps), np.cos(th) * np.sin(ps), -np.sin(th)]
        e2 = np.cross(M, e1)
        return e1, e2

    def build_linear(self, m=None):
        m = self.m if m is None else m
        N = self.Nint
        e1, e2 = self.tangent_basis(m)
        rows = np.repeat(np.arange(3 * N), 2)
        cols = np.empty(6 * N, int)
        vals = np.empty(6 * N)
        for c in range(3):
            cols[2 * (3 * np.arange(N) + c)] = 2 * np.arange(N)
            cols[2 * (3 * np.arange(N) + c) + 1] = 2 * np.arange(N) + 1
            vals[2 * (3 * np.arange(N) + c)] = e1[:, c]
            vals[2 * (3 * np.arange(N) + c) + 1] = e2[:, c]
        P = sps.csr_matrix((vals, (rows, cols)), shape=(3 * N, 2 * N))
        g = (self.Qii @ m + self.bvec).reshape(-1, 3)
        lam = np.sum(g * m.reshape(-1, 3), axis=1)
        Hc = P.T @ (self.Qii - sps.diags(np.repeat(lam, 3))) @ P
        Hc = 0.5 * (Hc + Hc.T)
        Cn = GAMMA / (self.Ms * self.wn) / (2 * np.pi * 1e9)     # -> GHz
        # J por nodo: (a, b) -> (-b, a)
        Jm = sps.kron(sps.eye(N), sps.csr_matrix(np.array([[0., -1.], [1., 0.]])))
        Cd = sps.diags(np.repeat(Cn, 2))
        self.P, self.Hc, self.Jm, self.Cd, self.lam = P, Hc.tocsr(), Jm.tocsr(), Cd, lam
        self.e1, self.e2 = e1, e2
        self.M0 = (Cd @ Jm @ Hc).tocsc()
        return self.M0

    def modes(self, nev=40, alpha=0.0, sigma=-0.02):
        """Autovalores lambda (GHz) de dx/dt = M x mas cercanos a sigma; lambda = -i f - Gamma."""
        M = self.M0
        if alpha:
            Ia = sps.eye(M.shape[0]) + alpha * self.Jm
            M = ((Ia @ M) / (1 + alpha**2)).tocsc()
        vals, vecs = spla.eigs(M, k=nev, sigma=sigma, which='LM')
        return vals, vecs, M

    def classify(self, vals, vecs, rloc=None):
        """Para cada autovalor con Im<0 (f>0): f, Gamma, espectro azimutal (convencion de Kravchuk:
        dtheta ~ cos(w t + mu chi)), localizacion."""
        N = self.Nint
        if rloc is None:
            rloc = self.rloc
        out = []
        w = self.wn.reshape(self.Nr, self.Nchi)
        inside = (self.RRn < rloc)
        for i, lam in enumerate(vals):
            if lam.imag >= -1e-9 and abs(lam.real) < 1e-6:
                continue
            if lam.imag > 0:
                continue
            x = vecs[:, i]
            a = x[0::2].reshape(self.Nr, self.Nchi)
            b = x[1::2].reshape(self.Nr, self.Nchi)
            Fa = np.fft.fft(a, axis=1)
            Fb = np.fft.fft(b, axis=1)
            pw = np.sum((np.abs(Fa)**2 + np.abs(Fb)**2) * w[:, :1], axis=0)
            pw /= pw.sum()
            nidx = np.fft.fftfreq(self.Nchi, 1.0 / self.Nchi).astype(int)
            mu_w = {int(-n): float(p) for n, p in zip(nidx, pw) if p > 0.02}
            mu = int(-nidx[np.argmax(pw)])
            nrm = np.sum((np.abs(a)**2 + np.abs(b)**2) * w)
            loc = np.sum(((np.abs(a)**2 + np.abs(b)**2) * w)[inside]) / nrm
            out.append(dict(idx=i, f=float(-lam.imag), Gamma=float(-lam.real), mu=mu, mu_w=mu_w,
                            loc=float(loc)))
        out.sort(key=lambda d: d['f'])
        return out

    def drive_vectors(self):
        C = self.CCn.ravel()
        N = self.Nint
        bn = np.zeros((N, 3)); bn[:, 2] = 1
        bu = np.c_[np.cos(C), -np.sin(C), np.zeros(N)]
        bv = np.c_[np.sin(C), np.cos(C), np.zeros(N)]
        return dict(n=bn, u=bu, v=bv)

    def absorption(self, alpha, fgrid, nev=40, sigma=-0.02):
        """Espectro de absorcion P(f) = f Im chi(f) por expansion modal (vectores izquierdos y
        derechos del problema amortiguado).  chi = sum_i w_i b.dm_i (unidades arbitrarias)."""
        vals, vecs, M = self.modes(nev=nev, alpha=alpha, sigma=sigma)
        valsL, vecsL = spla.eigs(M.T.tocsc(), k=nev, sigma=sigma, which='LM')
        # emparejar
        order = [int(np.argmin(np.abs(valsL - v))) for v in vals]
        Y = vecsL[:, order]
        Ia_inv = (sps.eye(M.shape[0]) + alpha * self.Jm) / (1 + alpha**2)
        res = {}
        modal = {}
        for key, B in self.drive_vectors().items():
            bt = np.c_[np.sum(B * self.e1, 1), np.sum(B * self.e2, 1)].ravel()   # P^T b
            F0 = -(GAMMA / (2 * np.pi * 1e9)) * (self.Jm @ bt)                    # GHz por T
            Ft = Ia_inv @ F0
            wt = np.repeat(self.wn, 2)
            chi = np.zeros_like(fgrid, dtype=complex)
            areas = []
            for k in range(len(vals)):
                xk, yk, lk = vecs[:, k], Y[:, k], vals[k]
                ak = (yk @ Ft) / (yk @ xk)
                ck = np.sum(wt * bt * xk)
                term = ck * ak
                contrib = term * (-1.0 / (lk + 1j * fgrid))
                chi += contrib
                # absorcion integrada atribuida al modo k (f > 0)
                areas.append(np.trapezoid(fgrid * contrib.imag, fgrid))
            res[key] = fgrid * chi.imag
            modal[key] = np.array(areas)
        return vals, res, modal


def gap_frequency(mat, H, Delta):
    """Borde del continuo (k = 0) sobre el fondo m = n con curvaturas constantes (GHz)."""
    A, D, K = mat['A'] * 1e18, mat['D'] * 1e9, mat['K']
    ku, kv = H + Delta, H - Delta
    if mat['dmi'] == 'int':
        a = K - A * kv**2 - 2 * D * H
        b = K - A * ku**2 - 2 * D * H
        c = 0.0
    else:
        a = K - A * kv**2
        b = K - A * ku**2
        c = 2 * D * Delta
    det = 4 * a * b - c**2
    return GAMMA / mat['Ms'] * np.sqrt(max(det, 0)) / (2 * np.pi * 1e9)


def solve_point(matkey, H, Delta, metric=True, Rdom=80.0, Nr=200, Nchi=17, m0=None, rho0=None,
                nev=40, alpha=0.02, kap_fn=None, KG=None, want_spectrum=True, fmax=None, nf=1500):
    mat = MATERIALS[matkey] if isinstance(matkey, str) else matkey
    S = CurvedSkyrmion(mat, H=H, Delta=Delta, metric=metric, Rdom=Rdom, Nr=Nr, Nchi=Nchi,
                       kap_fn=kap_fn, KG=KG)
    if m0 is None or len(m0) != S.n3i:
        lw = np.sqrt(S.A / S.K)
        m0 = S.initial(rho0=rho0 if rho0 else lw)
    S.relax(m0)
    obs = S.observables()
    obs['torque'] = float(S.torque_max())
    obs['Rdom'] = S.Rdom
    obs['relax'] = S.relax_info
    fg = gap_frequency(mat, H, Delta)
    obs['f_gap'] = float(fg)
    exists = (obs['mn_min'] < -0.5) and np.isfinite(obs['r0']) and (obs['r0'] < 0.55 * S.Rdom)
    obs['exists'] = bool(exists)
    out = dict(obs=obs, modes=[], m=S.m)
    if not exists:
        return out, S
    S.rloc = obs['r0'] + 3 * np.sqrt(S.A / S.K) + 5
    S.build_linear()
    vals0, vecs0, _ = S.modes(nev=nev, alpha=0.0)
    cl = S.classify(vals0, vecs0)
    # inestabilidad: autovalores con parte real apreciable en el problema conservativo
    unstable = [complex(v) for v in vals0 if abs(v.real) > 1e-3 * max(1.0, abs(v.imag))]
    obs['unstable_eigs'] = [(u.real, u.imag) for u in unstable]
    out['modes'] = cl
    if want_spectrum and alpha:
        fmax = fmax or 1.25 * fg
        fgrid = np.linspace(0.0, fmax, nf)
        valsA, P, modal = S.absorption(alpha, fgrid, nev=nev)
        # anchos de linea: emparejar con autovalores amortiguados
        for d in cl:
            lam0 = vals0[d['idx']]
            j = int(np.argmin(np.abs(valsA - lam0)))
            d['Gamma'] = float(-valsA[j].real)
            d['f_damped'] = float(-valsA[j].imag)
            for key in modal:
                d['w_' + key] = float(modal[key][j])
        out['spectrum'] = dict(f=fgrid, **{k: v for k, v in P.items()})
    return out, S


# ============================================================================ Thiele
def translation_data(S):
    """Generadores de traslacion rigida (u y v) del equilibrio S.m, en la base tangente.
    Devuelve dict con: k_uu, k_vv (rigidez rigida = x^T Hcal x, J/m^3, energia por espesor / nm^2),
    G (= int m.(d_u m x d_v m) dA, adimensional; 4 pi Q), D_uu, D_vv (= int (d_i m)^2 dA, adimensional).
    Requiere S.build_linear()."""
    Nr, Nc = S.Nr, S.Nchi
    M = S.m.reshape(Nr, Nc, 3)
    C, Rr = S.CCn, S.RRn
    # componentes en el marco cartesiano local (u, v, n)
    mu_ = M[:, :, 0] * np.cos(C) - M[:, :, 1] * np.sin(C)
    mv_ = M[:, :, 0] * np.sin(C) + M[:, :, 1] * np.cos(C)
    mn_ = M[:, :, 2]
    Ds = spectral_D(Nc)
    rr = S.rn[:Nr]

    def d_r(F):
        Fe = np.vstack([F, F[-1:]])          # borde
        return np.gradient(Fe, S.rn[:Nr + 1], axis=0)[:Nr]

    def d_c(F):
        return F @ Ds.T

    out = {}
    derivs = {}
    for lab, (cr, cc) in {'u': (np.cos(C), -np.sin(C)), 'v': (np.sin(C), np.cos(C))}.items():
        comps = []
        for F in (mu_, mv_, mn_):
            comps.append(cr * d_r(F) + cc / S.Gn[:Nr][:, None] * d_c(F))
        du, dv, dn = comps
        # de vuelta al marco polar
        dr_ = du * np.cos(C) + dv * np.sin(C)
        dc_ = -du * np.sin(C) + dv * np.cos(C)
        dm = np.stack([dr_, dc_, dn], axis=-1).reshape(-1, 3)
        derivs[lab] = dm
        x = np.c_[np.sum(dm * S.e1, 1), np.sum(dm * S.e2, 1)].ravel()
        out['k_' + lab * 2] = float(x @ (S.Hc @ x))
        out['D_' + lab * 2] = float(np.sum(S.wn * np.sum(dm**2, 1)))
    cr = np.cross(derivs['u'], derivs['v'])
    out['G'] = float(np.sum(S.wn * np.sum(S.m.reshape(-1, 3) * cr, 1)))
    return out
