"""Spin-wave dispersion ω(k) from mode maps A(r, f) or from snapshot time series m(r, t).

Two routes to the same |A(k, f)|²:

* **Mode maps** (``ext_ModeMaps`` of the fork, or :func:`mmfmr.spectrum.dft_snapshots`): for every frequency f the
  complex amplitude A(r, f) of δm is already known in every cell, so a 1D FFT along a spatial axis gives A(k, f).
  No snapshots are stored and the cost is one FFT per frequency (:func:`dispersion_from_maps`).
* **Time series** (the "standard problem" recipe): snapshots m(x, t) on a line, resampled to an exact uniform dt,
  then a 2D FFT in (t, x) (:func:`dispersion_from_timeseries`).

Sign convention (both routes)
-----------------------------
A wave δm = a cos(k x − 2π f t + φ) travelling towards +x for k > 0 appears at (+k, +f). ``ext_ModeMaps`` stores
A(x, f) = (2/T) ∫ δm e^{−iω(t−t0)} dt, so that wave gives A(x, f) = a e^{−i(kx − ...)} ∝ e^{−ikx}; we therefore
transform with the kernel e^{+ikx}:

    A(k, f) = (1/N) Σ_x w(x) A(x, f) e^{+ikx}.

For the time-domain route S(k, f) = Σ_t Σ_x δm(x, t) e^{−i2πft} e^{+ikx}, which places the same wave at (+k, +f).
With this convention non-reciprocity (f(k) ≠ f(−k)) has a definite sign, which matters for DMI and for
Damon–Eshbach surface waves.

Arrays
------
Mode-map stacks have shape (nf, nz, ny, nx, nc) (OVF order, as :func:`mmfmr.io.read_ovf`). The spatial axis is
given as 'x', 'y' or 'z' (or 0/1/2). Wavevectors are in rad/m, frequencies in Hz; :class:`Dispersion` stores the
fftshifted (ascending) k axis.

Analytic references
-------------------
:func:`kalinikos_slavin` (thin-film n = 0 mode, any in-plane angle; forward-volume variant), :func:`kittel_film`,
:func:`moon_dmi_shift`, and :func:`fd_k2` / :func:`fd_k1` for the finite-difference renormalization of exchange
(k² → 4 sin²(k dx/2)/dx²) and of DMI (k → sin(k dx)/dx) in mumax3.

Example
-------
>>> from mmfmr.dispersion import read_mode_map_stack, dispersion_from_maps, ridge
>>> f, A, step = read_mode_map_stack("run/input.out")
>>> d = dispersion_from_maps(f, A, step, axis="x", components=(2,))
>>> kr, fr, pr = ridge(d, kmin=0, kmax=1e8)          # f of maximum power for each k
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

__all__ = [
    "GAMMA_LL", "MU0", "Dispersion", "read_mode_map_stack", "dispersion_from_maps", "dispersion_from_timeseries",
    "resample_uniform", "ridge", "ridge_k", "peak_parabolic", "compare_curves",
    "kalinikos_slavin", "kalinikos_slavin_fv", "kittel_film", "moon_dmi_shift", "fd_k2", "fd_k1",
    "plot_dispersion",
]

GAMMA_LL = 1.7595e11        # rad/(s T), mumax3's default GammaLL
MU0 = 4e-7 * np.pi
_AXES = {"x": 2, "y": 1, "z": 0, 0: 2, 1: 1, 2: 0}   # user axis -> array axis of (nz, ny, nx, nc)


def _window(n, kind):
    kind = (kind or "none").lower()
    if kind in ("none", "rect", "boxcar"):
        return np.ones(n)
    if kind == "hann":
        return np.hanning(n)
    if kind == "hamming":
        return np.hamming(n)
    if kind.startswith("tukey"):
        from scipy.signal.windows import tukey
        alpha = float(kind.split(":")[1]) if ":" in kind else 0.25
        return tukey(n, alpha)
    raise ValueError(f"unknown window '{kind}' (none, hann, hamming, tukey[:alpha])")


# --------------------------------------------------------------------------- container
@dataclass
class Dispersion:
    """|A(k, f)|² on a (k, f) grid.

    k : (nk,) rad/m, ascending (fftshifted); f : (nf,) Hz; power : (nf, nk); meta: free-form dict.
    """
    k: np.ndarray
    f: np.ndarray
    power: np.ndarray
    meta: dict = field(default_factory=dict)

    def normalized(self, per="global"):
        """power / max (per='global'), or each frequency row normalized to its maximum (per='f')."""
        p = self.power
        if per == "f":
            return p / np.maximum(p.max(axis=1, keepdims=True), 1e-300)
        return p / max(p.max(), 1e-300)

    def crop(self, kmin=None, kmax=None, fmin=None, fmax=None):
        """Sub-grid (copies)."""
        ik = np.ones(self.k.size, bool)
        jf = np.ones(self.f.size, bool)
        if kmin is not None:
            ik &= self.k >= kmin
        if kmax is not None:
            ik &= self.k <= kmax
        if fmin is not None:
            jf &= self.f >= fmin
        if fmax is not None:
            jf &= self.f <= fmax
        return Dispersion(self.k[ik], self.f[jf], self.power[np.ix_(jf, ik)], dict(self.meta))

    def save_npz(self, path):
        np.savez_compressed(path, k=self.k, f=self.f, power=self.power)

    @classmethod
    def load_npz(cls, path):
        d = np.load(path)
        return cls(d["k"], d["f"], d["power"])


# --------------------------------------------------------------------------- input
def read_mode_map_stack(run_dir, pattern="*_re.ovf", fmin=None, fmax=None, box=None, components=None,
                        dtype=np.complex64):
    """Reads every re/im mode-map pair of a run into one array.

    box : optional (z0, z1, y0, y1, x0, x1) cell-index ranges to keep (saves memory).
    Returns (f (nf,), A (nf, nz, ny, nx, nc) complex, step [dx, dy, dz]).
    """
    import glob
    import os
    from .io import find_mode_pairs, read_ovf
    dirs = [run_dir] + sorted(glob.glob(os.path.join(run_dir, "*.out")))
    pairs = []
    for d in dirs:
        pairs = find_mode_pairs(d, pattern)
        if pairs:
            break
    if not pairs:
        raise FileNotFoundError(f"no '{pattern}' re/im pairs in {run_dir} (nor in *.out/)")
    pairs = [p for p in pairs if (fmin is None or p[0] >= fmin) and (fmax is None or p[0] <= fmax)]
    sl = (slice(None),) * 3 if box is None else (slice(box[0], box[1]), slice(box[2], box[3]),
                                                  slice(box[4], box[5]))
    f, A, step = [], None, None
    for i, (fk, fre, fim) in enumerate(pairs):
        re_, _, step = read_ovf(fre)
        im_, _, _ = read_ovf(fim)
        a = re_[sl] + 1j * im_[sl]
        if components is not None:
            a = a[..., list(components)]
        if A is None:
            A = np.empty((len(pairs),) + a.shape, dtype)
        A[i] = a
        f.append(fk)
    return np.array(f), A, step


def _reduce_maps(A, ax, components, select, reduce):
    """Brings A (nf, nz, ny, nx, nc) to (nf, nother, n_axis) lines (coherent pre-average if requested)."""
    A = np.asarray(A)
    if A.ndim == 2:                       # already (nf, n_axis)
        return A[:, None, :]
    if A.ndim == 4:                       # scalar maps (nf, nz, ny, nx)
        A = A[..., None]
    if components is not None:
        A = A[..., list(components)]
    if select is not None:                # boolean mask (nz, ny, nx) of cells to keep: zero the others
        A = A * np.asarray(select)[None, ..., None]
    a = np.moveaxis(A, ax + 1, -1)        # (nf, ..., nc, n_axis)
    nf, n = a.shape[0], a.shape[-1]
    if reduce == "coherent":              # average over the transverse cells first (keeps the uniform part)
        others = tuple(range(1, a.ndim - 2))
        if select is not None:
            w = np.moveaxis(np.asarray(select, float)[..., None] * np.ones(A.shape[-1]), ax, -1)
            cnt = np.maximum(w.sum(axis=tuple(range(w.ndim - 2))), 1)
            a = a.sum(axis=others) / cnt[None]
        else:
            a = a.mean(axis=others)
    return a.reshape(nf, -1, n)


def dispersion_from_maps(f, A, step=None, axis="x", components=None, window="none", pad=1, select=None,
                         reduce="incoherent", d=None):
    """|A(k, f)|² from a stack of mode maps.

    f : (nf,) Hz. A : (nf, nz, ny, nx, nc) complex (or (nf, n) for one line). step : [dx, dy, dz] (or give d).
    axis : spatial axis of the FFT ('x', 'y', 'z'). components : indices of the components to use (None = all).
    window : 'none' (periodic systems), 'hann', 'hamming', 'tukey:0.25' (finite waveguides). pad : zero padding factor.
    select : optional boolean mask (nz, ny, nx) of the cells to use (a region, a line...).
    reduce : 'incoherent' = Σ over transverse cells and components of |A(k)|² (all transverse modes);
             'coherent' = transverse average before the FFT (only the transverse-uniform part, e.g. k_y = 0).
    """
    f = np.asarray(f, float)
    ax = _AXES[axis]
    if d is None:
        if step is None:
            raise ValueError("give step=[dx, dy, dz] or d=")
        d = float(step[{2: 0, 1: 1, 0: 2}[ax]])
    lines = _reduce_maps(A, ax, components, select, reduce)          # (nf, nl, n)
    n = lines.shape[-1]
    w = _window(n, window)
    nfft = int(max(1, pad) * n)
    # kernel e^{+ikx}: numpy's ifft has e^{+i}; multiply by nfft and divide by n -> (1/n) Σ A e^{+ikx}
    Ak = np.fft.ifft(lines * w, n=nfft, axis=-1) * (nfft / n)
    P = np.sum(np.abs(Ak) ** 2, axis=1)                                # (nf, nfft)
    k = 2 * np.pi * np.fft.fftfreq(nfft, d)
    o = np.argsort(k)
    return Dispersion(k[o], f, P[:, o], dict(axis=axis, d=d, window=window, reduce=reduce, source="maps"))


# --------------------------------------------------------------------------- time series
def resample_uniform(t, data, dt, t0=None, t1=None):
    """Linear interpolation of data (nt, ...) sampled at (possibly jittered) times t onto t0 + j·dt exactly."""
    t = np.asarray(t, float)
    o = np.argsort(t, kind="stable")
    t, data = t[o], np.asarray(data)[o]
    keep = np.concatenate([[True], np.diff(t) > 0])
    t, data = t[keep], data[keep]
    t0 = t[0] if t0 is None else t0
    t1 = t[-1] if t1 is None else t1
    n = int(np.floor((t1 - t0) / dt + 1e-9)) + 1
    tu = t0 + dt * np.arange(n)
    j = np.clip(np.searchsorted(t, tu, side="right") - 1, 0, len(t) - 2)
    w = ((tu - t[j]) / (t[j + 1] - t[j])).reshape((-1,) + (1,) * (data.ndim - 1))
    return tu, data[j] * (1 - w) + data[j + 1] * w


def dispersion_from_timeseries(t, m, d, dt=None, window_t="none", window_x="none", pad_t=1, pad_x=1,
                               subtract="first", fmax=None):
    """|S(k, f)|² from snapshots on a line (the 2D-FFT recipe, e.g. Eq. (4) of Venkat et al. 2013).

    t : (nt,) s. m : (nt, nx) or (nt, nx, nc) (components summed incoherently). d : cell size along the line (m).
    dt : uniform resampling step (s); None = median Δt (data are then resampled only if jittered by > 0.1 %).
    subtract : 'first' (δm = m − m(t0)), 'mean' or None. Only f ≥ 0 is returned (up to fmax).
    Normalization: S = (2/(nt·nx)) Σ_t Σ_x δm e^{−i2πft} e^{+ikx}, so a plane wave a cos(kx − 2πft) on the grid gives
    |S| = a at (+k, +f), the same value as dispersion_from_maps applied to ext_ModeMaps output (A = a e^{−ikx}).
    """
    t = np.asarray(t, float)
    m = np.asarray(m, float)
    if m.ndim == 2:
        m = m[..., None]
    if dt is None:
        dts = np.diff(t)
        dt = float(np.median(dts))
        if np.max(np.abs(dts - dt)) > 1e-3 * dt:
            t, m = resample_uniform(t, m, dt)
    else:
        t, m = resample_uniform(t, m, dt)
    if subtract == "first":
        m = m - m[:1]
    elif subtract == "mean":
        m = m - m.mean(axis=0, keepdims=True)
    nt, nx = m.shape[0], m.shape[1]
    wt = _window(nt, window_t)[:, None, None]
    wx = _window(nx, window_x)[None, :, None]
    Nt, Nx = int(max(1, pad_t) * nt), int(max(1, pad_x) * nx)
    S = np.fft.fft(m * wt * wx, n=Nt, axis=0)                     # e^{-iωt}
    S = np.fft.ifft(S, n=Nx, axis=1) * Nx                          # e^{+ikx}
    S *= 2.0 / (nt * nx)
    P = np.sum(np.abs(S) ** 2, axis=-1)
    f = np.fft.fftfreq(Nt, dt)
    k = 2 * np.pi * np.fft.fftfreq(Nx, d)
    jf = f >= 0
    if fmax is not None:
        jf &= f <= fmax
    o = np.argsort(k)
    return Dispersion(k[o], f[jf], P[jf][:, o], dict(d=d, dt=dt, source="timeseries"))


# --------------------------------------------------------------------------- ridges
def peak_parabolic(y, i):
    """Sub-sample position of a maximum at index i: parabola through log y[i-1:i+2]. Returns fractional index."""
    if i <= 0 or i >= len(y) - 1:
        return float(i)
    a, b, c = np.log(np.maximum(y[i - 1:i + 2], 1e-300))
    den = a - 2 * b + c
    return float(i) if den >= 0 else i + 0.5 * (a - c) / den


def ridge(disp, kmin=None, kmax=None, fmin=None, fmax=None, guess=None, halfwidth=None, rel_threshold=0.0):
    """For every k, the frequency of maximum power: (k, f_peak, power_peak).

    guess : optional callable f_guess(k) (Hz); with halfwidth (Hz) the search is limited to |f − f_guess| ≤ halfwidth
            (use it to follow one branch, e.g. the fundamental mode, when several are present).
    rel_threshold : drop points whose peak power is below rel_threshold·max(peak powers).
    The frequency is refined by parabolic interpolation of log power on the frequency grid.
    """
    d = disp.crop(kmin, kmax, fmin, fmax)
    ks, fs, ps = [], [], []
    for j, kj in enumerate(d.k):
        col = d.power[:, j]
        ok = np.ones_like(col, bool)
        if guess is not None and halfwidth is not None:
            ok = np.abs(d.f - guess(kj)) <= halfwidth
        if not ok.any():
            continue
        c = np.where(ok, col, 0.0)
        i = int(np.argmax(c))
        x = peak_parabolic(c, i) if (0 < i < len(c) - 1 and ok[i - 1] and ok[i + 1]) else float(i)
        fs.append(np.interp(x, np.arange(d.f.size), d.f))
        ks.append(kj)
        ps.append(col[i])
    ks, fs, ps = map(np.array, (ks, fs, ps))
    if rel_threshold > 0 and ps.size:
        keep = ps >= rel_threshold * ps.max()
        ks, fs, ps = ks[keep], fs[keep], ps[keep]
    return ks, fs, ps


def ridge_k(disp, fmin=None, fmax=None, sign=+1, kmin_abs=0.0):
    """For every frequency, the wavevector of maximum power on one side (sign=+1: k > 0; −1: k < 0).

    Returns (f, k_peak, power_peak), k refined by parabolic interpolation. Useful when ω(k) is multivalued in k
    (e.g. backward-volume minimum) or for non-reciprocal branches.
    """
    d = disp.crop(fmin=fmin, fmax=fmax)
    side = (d.k * sign) > kmin_abs
    kk = d.k[side]
    o = np.argsort(np.abs(kk))
    kk = kk[o]
    fs, ks, ps = [], [], []
    for i, fi in enumerate(d.f):
        row = d.power[i, side][o]
        j = int(np.argmax(row))
        x = peak_parabolic(row, j)
        ks.append(np.interp(x, np.arange(kk.size), kk))
        fs.append(fi)
        ps.append(row[j])
    return np.array(fs), np.array(ks), np.array(ps)


def compare_curves(f_sim, f_ref, rel=True):
    """Statistics of f_sim − f_ref: dict(max_abs, rms_abs, max_rel, rms_rel, mean_rel) (rel w.r.t. f_ref)."""
    f_sim, f_ref = np.asarray(f_sim, float), np.asarray(f_ref, float)
    e = f_sim - f_ref
    r = e / f_ref
    return dict(max_abs=float(np.max(np.abs(e))), rms_abs=float(np.sqrt(np.mean(e ** 2))),
                max_rel=float(np.max(np.abs(r))), rms_rel=float(np.sqrt(np.mean(r ** 2))),
                mean_rel=float(np.mean(r)), n=int(e.size))


# --------------------------------------------------------------------------- analytic references
def fd_k2(k, dx):
    """Finite-difference exchange: k² → (2/dx)² sin²(k dx/2) (6-neighbour Laplacian of mumax3)."""
    k = np.asarray(k, float)
    return k ** 2 if not dx else (2.0 / dx * np.sin(0.5 * k * dx)) ** 2


def fd_k1(k, dx):
    """Central-difference first derivative (mumax3's DMI): k → sin(k dx)/dx."""
    k = np.asarray(k, float)
    return k if not dx else np.sin(k * dx) / dx


def kalinikos_slavin(k, Ms, A, B, d, phi=np.pi / 2, gamma=GAMMA_LL, dx=None, Bk=0.0):
    """Lowest (n = 0, unpinned) dipole-exchange mode of an in-plane magnetized film, diagonal approximation.

    Kalinikos & Slavin, J. Phys. C 19, 7013 (1986):
        ω² = (ωH + ωM λ k²)(ωH + ωM λ k² + ωM F00),
        F00 = 1 − P cos²φ + ωM P (1 − P) sin²φ / (ωH + ωM λ k²),   P = 1 − (1 − e^{−|k|d}) / (|k|d),
    with ωH = γB (internal field = applied in-plane field), ωM = γμ0Ms, λ = 2A/(μ0Ms²), φ = angle between k and M.
    For φ = π/2 (Damon–Eshbach) this equals Eqs. (46)–(47) of Harms & Duine, arXiv:2109.10597 (n = 0); for φ = 0
    (backward volume) it is Eq. (5) "BV" of Venkat et al., IEEE Trans. Magn. 49, 524 (2013).
    For a uniform profile through the thickness it is exact (it is the thickness average of the dipolar field).
    dx : if given, k² of exchange is replaced by its finite-difference value fd_k2(k, dx).
    Bk : extra effective field added to ωH (T), e.g. an in-plane anisotropy field.
    Returns f (Hz).
    """
    k = np.abs(np.asarray(k, float))
    wM = gamma * MU0 * Ms
    wH = gamma * (B + Bk)
    lam = 2 * A / (MU0 * Ms ** 2)
    kd = np.maximum(k * d, 1e-12)
    P = 1 - (1 - np.exp(-kd)) / kd
    k2 = fd_k2(k, dx) if dx else k ** 2
    Om = wH + wM * lam * k2
    F = 1 - P * np.cos(phi) ** 2 + wM * P * (1 - P) * np.sin(phi) ** 2 / Om
    return np.sqrt(Om * (Om + wM * F)) / (2 * np.pi)


def kalinikos_slavin_fv(k, Ms, A, B, d, gamma=GAMMA_LL, dx=None):
    """Forward-volume n = 0 mode (M and B normal to the film): ω² = Ωi (Ωi + ωM P), Ωi = γ(B − μ0Ms) + ωM λ k²."""
    k = np.abs(np.asarray(k, float))
    wM = gamma * MU0 * Ms
    lam = 2 * A / (MU0 * Ms ** 2)
    kd = np.maximum(k * d, 1e-12)
    P = 1 - (1 - np.exp(-kd)) / kd
    k2 = fd_k2(k, dx) if dx else k ** 2
    Om = gamma * (B - MU0 * Ms) + wM * lam * k2
    return np.sqrt(np.maximum(Om * (Om + wM * P), 0)) / (2 * np.pi)


def kittel_film(Ms, B, gamma=GAMMA_LL, Nx=0.0, Ny=0.0, Nz=1.0):
    """Kittel frequency (Hz) for M ∥ x and B ∥ x: ω = γ sqrt((B + μ0Ms(Ny − Nx))(B + μ0Ms(Nz − Nx)))."""
    m = MU0 * Ms
    return gamma * np.sqrt((B + m * (Ny - Nx)) * (B + m * (Nz - Nx))) / (2 * np.pi)


def moon_dmi_shift(k, D, Ms, gamma=GAMMA_LL, dx=None):
    """Non-reciprocal shift of Moon et al., PRB 88, 184404 (2013), Eq. (21): Δf = f(k) − f(−k) = 2γD k / (π Ms).

    (γμ0D*k/π with D* = 2D/(μ0Ms).) Signed in k. dx : replace k by its central-difference value sin(k dx)/dx.
    """
    kk = fd_k1(k, dx) if dx else np.asarray(k, float)
    return 2 * gamma * D * kk / (np.pi * Ms)


# --------------------------------------------------------------------------- figure
def plot_dispersion(disp, ax=None, log=True, dyn_range=1e-4, per="global", kunit=1e9, funit=1e9, cmap="magma",
                    curves=(), colorbar=True):
    """Colour map of |A(k, f)|² (k in rad/nm, f in GHz by default) with optional curves [(k, f, kwargs), ...]."""
    from .plot import _plt
    plt = _plt()
    if ax is None:
        _, ax = plt.subplots(figsize=(3.4, 2.8))
    p = disp.normalized(per)
    img = np.log10(np.maximum(p, dyn_range)) if log else p
    dk = (disp.k[1] - disp.k[0]) / kunit if disp.k.size > 1 else 1
    df = (disp.f[1] - disp.f[0]) / funit if disp.f.size > 1 else 1
    ext = [disp.k[0] / kunit - dk / 2, disp.k[-1] / kunit + dk / 2, disp.f[0] / funit - df / 2,
           disp.f[-1] / funit + df / 2]
    im = ax.imshow(img, origin="lower", aspect="auto", extent=ext, cmap=cmap,
                   vmin=np.log10(dyn_range) if log else 0, vmax=0 if log else 1, interpolation="nearest")
    for kc, fcur, kw in curves:
        kw = dict(kw)
        kw.setdefault("lw", 0.8)
        ax.plot(np.asarray(kc) / kunit, np.asarray(fcur) / funit, **kw)
    ax.set_xlabel(r"$k$ (rad/nm)" if kunit == 1e9 else "k")
    ax.set_ylabel(r"$f$ (GHz)" if funit == 1e9 else "f")
    if colorbar:
        ax.figure.colorbar(im, ax=ax, label=r"$\log_{10}|A(k,f)|^2$" if log else r"$|A(k,f)|^2$")
    return ax
