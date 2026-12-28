"""Análisis espacial de modos en nanotubos (superficie de revolución, eje z).

Marco local (por celda)
-----------------------
    n    : normal exterior, para un perfil R(z): (cosφ, sinφ, −R')/√(1+R'²)
    e_φ  : azimutal, ẑ×r̂ ortogonalizado respecto de n
    e_s  : tangente al meridiano (apunta hacia +z), e_s = n × e_φ
El triedro (e_φ, e_s, n) es dextrógiro.

Coordenadas sobre la superficie alrededor de un skyrmion en (z_c, φ_c)
----------------------------------------------------------------------
    s = longitud de arco a lo largo del meridiano desde z_c (= z − z_c en un cilindro)
    u = R(z)·Δφ  (longitud de arco azimutal, Δφ envuelto a (−π, π])
    r = √(s² + u²),  θ = atan2(s, u)
θ se mide desde e_φ hacia e_s, es decir positivo en sentido antihorario visto
desde fuera del tubo (a lo largo de −n).

Signo de n en los armónicos: con la convención de numpy (e^{-iωt} en la DFT
directa) un mapa complejo A ∝ e^{inθ} a f > 0 corresponde a
δm ∝ cos(nθ + ωt): el patrón gira con dθ/dt = −ω/n, i.e. n > 0 gira en sentido
horario visto desde fuera. Si la DFT de origen usa e^{+iωt}, use conj=True.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

__all__ = [
    "cylinder_normal", "normal_from_profile", "tube_frame", "project_local",
    "magnetic_mask", "SkyrmionCenter", "skyrmion_center", "surface_coords",
    "HarmonicResult", "harmonic_decomposition", "mode_label",
    "amplitude_phase", "unroll_tube",
]


def _normalize(v, eps=1e-30):
    nrm = np.linalg.norm(v, axis=-1, keepdims=True)
    return np.where(nrm > eps, v / np.maximum(nrm, eps), 0.0)


# --------------------------------------------------------------------------- normales y marco
def cylinder_normal(X, Y):
    """Normal radial de un cilindro (R' = 0)."""
    phi = np.arctan2(Y, X)
    return np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)], axis=-1)


def _profile_derivs(zp, Rp):
    dR = np.gradient(Rp, zp)
    return dR


def normal_from_profile(X, Y, Z, zp, Rp):
    """n = (cosφ, sinφ, −R'(z))/√(1+R'²) evaluada en cada celda a partir del perfil (zp, Rp)."""
    phi = np.arctan2(Y, X)
    dR = np.interp(Z, zp, _profile_derivs(zp, Rp))
    nrm = np.sqrt(1 + dR ** 2)
    return np.stack([np.cos(phi) / nrm, np.sin(phi) / nrm, -dR / nrm], axis=-1)


def tube_frame(X, Y, normal):
    """Construye (e_s, e_φ, n) ortonormales por celda a partir de un campo de normales.

    Celdas con |normal| = 0 (fuera del imán) devuelven vectores nulos.
    """
    n = _normalize(np.asarray(normal, float))
    phi = np.arctan2(Y, X)
    ephi0 = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)], axis=-1)
    ephi = ephi0 - np.sum(ephi0 * n, axis=-1, keepdims=True) * n
    ephi = _normalize(ephi)
    es = np.cross(n, ephi)
    valid = (np.linalg.norm(n, axis=-1) > 0.5)[..., None]
    return es * valid, ephi * valid, n * valid


def project_local(dm, frame):
    """Proyecta un campo (real o complejo, (..., 3)) sobre (e_s, e_φ, n) -> (..., 3)."""
    es, ephi, n = frame
    return np.stack([np.sum(dm * es, -1), np.sum(dm * ephi, -1), np.sum(dm * n, -1)], axis=-1)


def magnetic_mask(*fields, tol=1e-6):
    """Celdas magnéticas: donde algún campo dado tiene norma > tol (mumax pone m=0 fuera)."""
    mask = None
    for f in fields:
        if f is None:
            continue
        f = np.asarray(f)
        nr = np.abs(f) if f.ndim == 3 else np.linalg.norm(np.abs(f), axis=-1)
        mk = nr > tol
        mask = mk if mask is None else (mask | mk)
    return mask


# --------------------------------------------------------------------------- skyrmion
@dataclass
class SkyrmionCenter:
    z: float
    phi: float
    rho: float
    n_core: int
    sigma_s: float
    sigma_u: float
    core_sign: int
    mn_min: float = np.nan

    @property
    def radius_estimate(self):
        """Radio aproximado: para un disco uniforme σ = R/2 por eje."""
        return 2.0 * np.sqrt(self.sigma_s * self.sigma_u)

    def to_dict(self):
        return {"z": self.z, "phi": self.phi, "phi_deg": float(np.degrees(self.phi)),
                "rho": self.rho, "n_core": self.n_core, "sigma_s": self.sigma_s,
                "sigma_u": self.sigma_u, "core_sign": self.core_sign,
                "radius_estimate": self.radius_estimate, "mn_min": self.mn_min}


def skyrmion_center(mn, X, Y, Z, mask=None, core_sign="auto"):
    """Centro del skyrmion a partir de m·n (como skyrmion_info.py).

    Núcleo = celdas con signo minoritario de m·n (core_sign='auto') o el signo dado (±1).
    Pesos |m·n| en el núcleo; φ_c por media circular. Devuelve None si no hay núcleo.
    """
    mn = np.asarray(mn, float)
    if mn.ndim == 4:
        mn = mn[..., 0]
    if mask is None:
        mask = mn != 0
    if core_sign == "auto":
        core_sign = -1 if np.mean(mn[mask]) > 0 else 1
    core = mask & (np.sign(mn) == core_sign)
    N = int(core.sum())
    if N == 0:
        return None
    w = np.abs(mn[core])
    phi = np.arctan2(Y[core], X[core])
    phi0 = float(np.angle(np.sum(w * np.exp(1j * phi))))
    dphi = np.angle(np.exp(1j * (phi - phi0)))
    rho = np.hypot(X[core], Y[core])
    zc = float(np.sum(w * Z[core]) / w.sum())
    sz = float(np.sqrt(np.sum(w * (Z[core] - zc) ** 2) / w.sum()))
    su = float(np.sqrt(np.sum(w * (rho * dphi) ** 2) / w.sum()))
    return SkyrmionCenter(zc, phi0, float(np.sum(w * rho) / w.sum()), N, sz, su,
                          int(core_sign), float(mn[mask].min()))


def _slice_mean_rho(X, Y, mask):
    rho = np.hypot(X, Y)
    num = np.sum(np.where(mask, rho, 0), axis=(1, 2))
    cnt = np.sum(mask, axis=(1, 2))
    out = np.where(cnt > 0, num / np.maximum(cnt, 1), np.nan)
    good = np.isfinite(out)
    if good.any() and not good.all():
        idx = np.arange(len(out))
        out = np.interp(idx, idx[good], out[good])
    return out  # por índice z


def surface_coords(X, Y, Z, center, mask, profile=None):
    """(s, u, r, θ) de cada celda respecto del centro (ver docstring del módulo).

    profile : (zp, Rp) opcional. Con perfil, s es longitud de arco del meridiano y
    R(z) el radio del perfil; sin perfil, s = z − z_c y R(z) = ρ medio de las
    celdas magnéticas de cada capa z.
    """
    zc, phic = center.z, center.phi
    if profile is not None:
        zp, Rp = profile
        dR = _profile_derivs(zp, Rp)
        ds = np.sqrt(1 + dR ** 2)
        S = np.concatenate([[0.0], np.cumsum(0.5 * (ds[1:] + ds[:-1]) * np.diff(zp))])
        s = np.interp(Z, zp, S) - np.interp(zc, zp, S)
        Rz = np.interp(Z, zp, Rp)
    else:
        s = Z - zc
        Rz = _slice_mean_rho(X, Y, mask)[:, None, None] * np.ones_like(Z)
    dphi = np.angle(np.exp(1j * (np.arctan2(Y, X) - phic)))
    u = Rz * dphi
    return s, u, np.hypot(s, u), np.arctan2(s, u)


# --------------------------------------------------------------------------- armónicos
_LABELS = {0: "breathing", 1: "gyrotropic", 2: "elliptical", 3: "triangular", 4: "quadrupolar"}


def mode_label(n):
    """Etiqueta del modo según el armónico azimutal dominante."""
    base = _LABELS.get(abs(n), f"|n|={abs(n)}")
    if n == 0:
        return base
    return f"{base} (n={n:+d})"


@dataclass
class HarmonicResult:
    ns: np.ndarray            # armónicos n = −nmax..nmax
    weights: np.ndarray       # |c_n|² normalizados (suma 1)
    ring_r: np.ndarray        # radios de los anillos usados
    ring_coeffs: np.ndarray   # a_n(r), forma (n_rings, len(ns)[, ncomp])
    dominant: int
    purity: float             # peso del armónico dominante
    label: str
    rmax: float
    extra: dict = field(default_factory=dict)

    def to_dict(self):
        return {"ns": [int(n) for n in self.ns],
                "weights": [float(w) for w in self.weights],
                "dominant": int(self.dominant), "purity": float(self.purity),
                "label": self.label, "rmax": float(self.rmax), **self.extra}


def harmonic_decomposition(A, r, theta, mask, rmax, nmax=4, dr=None, conj=False):
    """Descompone un mapa complejo A en armónicos e^{inθ} alrededor del centro.

    Para cada anillo [r, r+dr) dentro de rmax: a_n(r) = ⟨A e^{-inθ}⟩_anillo.
    Peso P_n = Σ_anillos |a_n(r)|² r dr (robusto frente a nodos radiales), normalizado.
    A puede ser (...) o (..., k) (p. ej. las 3 componentes locales): las potencias se suman.
    Anillos con menos de 2·nmax+1 celdas se descartan (no resuelven los armónicos).
    """
    A = np.asarray(A)
    if conj:
        A = np.conj(A)
    if A.ndim == r.ndim:
        A = A[..., None]
    if dr is None:
        dr = rmax / 8  # mejor pasar dr ≈ tamaño de celda
    sel = mask & (r < rmax)
    rv, tv, Av = r[sel], theta[sel], A[sel]  # Av: (Ncell, k)
    ns = np.arange(-nmax, nmax + 1)
    E = np.exp(-1j * np.outer(tv, ns))  # (Ncell, nn)
    edges = np.arange(0.0, rmax + dr, dr)
    rings, coeffs = [], []
    P = np.zeros(len(ns))
    for a, b in zip(edges[:-1], edges[1:]):
        k = (rv >= a) & (rv < b)
        if k.sum() < 2 * nmax + 1:
            continue
        c = np.einsum("in,ik->nk", E[k], Av[k]) / k.sum()  # (nn, k)
        rc = float(rv[k].mean())
        rings.append(rc); coeffs.append(c)
        P += np.sum(np.abs(c) ** 2, axis=1) * rc * (b - a)
    tot = P.sum()
    wts = P / tot if tot > 0 else P
    i = int(np.argmax(wts))
    dom = int(ns[i])
    return HarmonicResult(ns, wts, np.array(rings), np.array(coeffs), dom, float(wts[i]),
                          mode_label(dom), float(rmax))


# --------------------------------------------------------------------------- amplitud / fase
def amplitude_phase(A, mask=None, ref="max"):
    """|A| normalizada a 1 y fase (rad) relativa a la celda de mayor amplitud (ref='max'),
    a un ángulo fijo (ref=float) o absoluta (ref=None)."""
    A = np.asarray(A)
    amp = np.abs(A)
    if mask is not None:
        amp = np.where(mask, amp, 0.0)
    mx = amp.max()
    ph = np.angle(A)
    if ref == "max" and mx > 0:
        ph = np.angle(A * np.exp(-1j * ph.flat[np.argmax(amp)]))
    elif isinstance(ref, (int, float)):
        ph = np.angle(A * np.exp(-1j * ref))
    if mask is not None:
        ph = np.where(mask, ph, np.nan)
        amp = np.where(mask, amp, np.nan)
    return (amp / mx if mx > 0 else amp), ph


def unroll_tube(values, X, Y, Z, mask, nphi=None):
    """Desenrolla un campo escalar (complejo o real) sobre la capa media del tubo.

    En cada capa z se toman las celdas con ρ cerca de ρ_mid = (ρmin+ρmax)/2 y se
    promedian por bin de φ. Devuelve (z_axis, phi_centers, mapa (nz, nphi)) con
    NaN donde no hay datos.
    """
    values = np.asarray(values)
    nz = Z.shape[0]
    h = max(abs(X[0, 0, 1] - X[0, 0, 0]) if X.shape[2] > 1 else 0,
            abs(Y[0, 1, 0] - Y[0, 0, 0]) if Y.shape[1] > 1 else 0)
    rho = np.hypot(X, Y)
    phi = np.arctan2(Y, X)
    rmid = np.full(nz, np.nan)
    for k in range(nz):
        m = mask[k]
        if m.any():
            rmid[k] = 0.5 * (rho[k][m].min() + rho[k][m].max())
    if nphi is None:
        nphi = max(16, int(round(2 * np.pi * np.nanmean(rmid) / (1.25 * h)))) if h > 0 else 64
    edges = np.linspace(-np.pi, np.pi, nphi + 1)
    out = np.full((nz, nphi), np.nan, dtype=complex if np.iscomplexobj(values) else float)
    for k in range(nz):
        m = mask[k]
        if not m.any():
            continue
        d = np.abs(rho[k] - rmid[k])
        thr = max(0.75 * h, d[m].min() * 1.01)
        sel = m & (d <= thr)
        b = np.clip(np.digitize(phi[k][sel], edges) - 1, 0, nphi - 1)
        cnt = np.bincount(b, minlength=nphi)
        v = values[k][sel]
        if np.iscomplexobj(v):
            s = np.bincount(b, v.real, nphi) + 1j * np.bincount(b, v.imag, nphi)
        else:
            s = np.bincount(b, v, nphi)
        good = cnt > 0
        out[k, good] = s[good] / cnt[good]
    z_axis = Z[:, 0, 0]
    return z_axis, 0.5 * (edges[1:] + edges[:-1]), out
