"""Spatial mode analysis on nanotubes (surface of revolution, axis z).

Local frame (per cell)
----------------------
    n    : outward normal; for a profile R(z): (cosφ, sinφ, −R')/√(1+R'²)
    e_φ  : azimuthal, ẑ×r̂ orthogonalized with respect to n
    e_s  : tangent to the meridian (points towards +z), e_s = n × e_φ
The triad (e_φ, e_s, n) is right-handed.

Coordinates on the surface around a skyrmion at (z_c, φ_c)
----------------------------------------------------------
    s = arc length along the meridian from z_c (= z − z_c on a cylinder)
    u = R(z)·Δφ  (azimuthal arc length, Δφ wrapped to (−π, π])
    r = √(s² + u²),  θ = atan2(s, u)
θ is measured from e_φ towards e_s, i.e. positive counter-clockwise seen
from outside the tube (along −n).

Sign of n in the harmonics: with numpy's convention (e^{-iωt} in the forward
DFT) a complex map A ∝ e^{inθ} at f > 0 corresponds to
δm ∝ cos(nθ + ωt): the pattern rotates with dθ/dt = −ω/n, i.e. n > 0 rotates
clockwise seen from outside. If the source DFT uses e^{+iωt}, use conj=True.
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


# --------------------------------------------------------------------------- normals and frame
def cylinder_normal(X, Y):
    """Radial normal of a cylinder (R' = 0)."""
    phi = np.arctan2(Y, X)
    return np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)], axis=-1)


def _profile_derivs(zp, Rp):
    dR = np.gradient(Rp, zp)
    return dR


def normal_from_profile(X, Y, Z, zp, Rp):
    """n = (cosφ, sinφ, −R'(z))/√(1+R'²) evaluated in every cell from the profile (zp, Rp)."""
    phi = np.arctan2(Y, X)
    dR = np.interp(Z, zp, _profile_derivs(zp, Rp))
    nrm = np.sqrt(1 + dR ** 2)
    return np.stack([np.cos(phi) / nrm, np.sin(phi) / nrm, -dR / nrm], axis=-1)


def tube_frame(X, Y, normal):
    """Builds orthonormal (e_s, e_φ, n) per cell from a normal field.

    Cells with |normal| = 0 (outside the magnet) return null vectors.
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
    """Projects a field (real or complex, (..., 3)) onto (e_s, e_φ, n) -> (..., 3)."""
    es, ephi, n = frame
    return np.stack([np.sum(dm * es, -1), np.sum(dm * ephi, -1), np.sum(dm * n, -1)], axis=-1)


def magnetic_mask(*fields, tol=1e-6):
    """Magnetic cells: where any of the given fields has norm > tol (mumax sets m=0 outside)."""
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
        """Approximate radius: for a uniform disk σ = R/2 per axis."""
        return 2.0 * np.sqrt(self.sigma_s * self.sigma_u)

    def to_dict(self):
        return {"z": self.z, "phi": self.phi, "phi_deg": float(np.degrees(self.phi)),
                "rho": self.rho, "n_core": self.n_core, "sigma_s": self.sigma_s,
                "sigma_u": self.sigma_u, "core_sign": self.core_sign,
                "radius_estimate": self.radius_estimate, "mn_min": self.mn_min}


def skyrmion_center(mn, X, Y, Z, mask=None, core_sign="auto"):
    """Skyrmion centre from m·n (as in skyrmion_info.py).

    Core = cells with the minority sign of m·n (core_sign='auto') or the given sign (±1).
    Weights |m·n| in the core; φ_c from a circular mean. Returns None if there is no core.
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
    return out  # indexed by z


def surface_coords(X, Y, Z, center, mask, profile=None):
    """(s, u, r, θ) of every cell relative to the centre (see the module docstring).

    profile : optional (zp, Rp). With a profile, s is the arc length along the meridian and
    R(z) the profile radius; without it, s = z − z_c and R(z) = mean ρ of the
    magnetic cells of each z layer.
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


# --------------------------------------------------------------------------- harmonics
_LABELS = {0: "breathing", 1: "gyrotropic", 2: "elliptical", 3: "triangular", 4: "quadrupolar"}


def mode_label(n):
    """Mode label from the dominant azimuthal harmonic."""
    base = _LABELS.get(abs(n), f"|n|={abs(n)}")
    if n == 0:
        return base
    return f"{base} (n={n:+d})"


@dataclass
class HarmonicResult:
    ns: np.ndarray            # harmonics n = −nmax..nmax
    weights: np.ndarray       # normalized |c_n|² (sum 1)
    ring_r: np.ndarray        # radii of the rings used
    ring_coeffs: np.ndarray   # a_n(r), forma (n_rings, len(ns)[, ncomp])
    dominant: int
    purity: float             # weight of the dominant harmonic
    label: str
    rmax: float
    extra: dict = field(default_factory=dict)

    def to_dict(self):
        return {"ns": [int(n) for n in self.ns],
                "weights": [float(w) for w in self.weights],
                "dominant": int(self.dominant), "purity": float(self.purity),
                "label": self.label, "rmax": float(self.rmax), **self.extra}


def harmonic_decomposition(A, r, theta, mask, rmax, nmax=4, dr=None, conj=False):
    """Decomposes a complex map A into harmonics e^{inθ} around the centre.

    For each ring [r, r+dr) inside rmax: a_n(r) = ⟨A e^{-inθ}⟩_ring.
    Weight P_n = Σ_rings |a_n(r)|² r dr (robust against radial nodes), normalized.
    A can be (...) or (..., k) (e.g. the 3 local components): the powers are summed.
    Rings with fewer than 2·nmax+1 cells are dropped (they cannot resolve the harmonics).
    """
    A = np.asarray(A)
    if conj:
        A = np.conj(A)
    if A.ndim == r.ndim:
        A = A[..., None]
    if dr is None:
        dr = rmax / 8  # better pass dr ≈ cell size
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


# --------------------------------------------------------------------------- amplitude / phase
def amplitude_phase(A, mask=None, ref="max"):
    """|A| normalized to 1 and phase (rad) relative to the cell of largest amplitude (ref='max'),
    to a fixed angle (ref=float) or absolute (ref=None)."""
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
    """Unrolls a scalar field (complex or real) on the middle layer of the tube.

    In each z layer, the cells with ρ near ρ_mid = (ρmin+ρmax)/2 are taken and
    averaged per φ bin. Returns (z_axis, phi_centers, map (nz, nphi)) with
    NaN where there is no data.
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
