"""FMR spectra from time series (table.txt) and DFT of snapshots.

Fourier convention: the FFTs use numpy's, X(f) = Σ x(t) e^{-i 2π f t}.
With it a passive system (e.g. x'' + 2Γx' + ω0² x = F) has Im χ < 0 at
resonance. ``susceptibility(..., convention="physics")`` (the default) returns
the complex conjugate, so that absorption Im χ'' > 0 as in the FMR literature.
The FWHM of Im χ (and of |χ|²) is Δf = Γ/π.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, asdict

import numpy as np

__all__ = [
    "uniform_time", "make_window", "susceptibility", "psd", "Spectrum",
    "Peak", "find_spectrum_peaks", "fit_lorentzian", "lorentzian",
    "dft_snapshots",
]


# --------------------------------------------------------------------------- muestreo
def uniform_time(t, *signals, rel_tol=1e-3, dt=None):
    """Ensures uniform sampling.

    Removes repeated / non-increasing times. If max|Δt - median| > rel_tol·median,
    interpolates linearly onto a uniform grid with dt = median(Δt), or with the given dt
    (e.g. the nominal TableAutoSave interval). A given dt always defines the grid.
    A signal may be a callable f(t) (an analytic pulse): it is evaluated on the final grid
    instead of being interpolated. Returns (t_uniform, dt, [signals...], resampled: bool).
    """
    dt_req = dt
    t = np.asarray(t, float)
    tmax = np.maximum.accumulate(t)
    keep = np.concatenate([[True], t[1:] > tmax[:-1]])  # estrictamente creciente
    t = t[keep]
    sig = [s if callable(s) else np.asarray(s)[keep] for s in signals]
    d = np.diff(t)
    dt = float(np.median(d)) if dt_req is None else float(dt_req)
    if np.max(np.abs(d - dt)) <= rel_tol * dt:
        return t, dt, [s(t) if callable(s) else s for s in sig], False
    n = int(np.floor((t[-1] - t[0]) / dt + 1e-9)) + 1
    tu = t[0] + dt * np.arange(n)
    sig = [s(tu) if callable(s) else np.interp(tu, t, s) for s in sig]
    warnings.warn(f"non-uniform sampling (Δt from {d.min():.3e} to {d.max():.3e} s): "
                  f"interpolated to dt = {dt:.3e} s")
    return tu, dt, sig, True


def make_window(n, kind="none"):
    """Windows: 'none', 'hann' (symmetric) or 'half-hann' (1 at t=0 → 0 at the end;
    useful for pulses at t≈0, since it does not damp the excitation)."""
    kind = (kind or "none").lower()
    if kind in ("none", "rect", "boxcar"):
        return np.ones(n)
    if kind == "hann":
        return np.hanning(n)
    if kind in ("half-hann", "halfhann", "exp-hann"):
        return np.hanning(2 * n)[n:]
    raise ValueError(f"unknown window: {kind}")


def _nfft(n, pad):
    target = int(np.ceil(max(pad, 1) * n))
    return 1 << int(np.ceil(np.log2(target)))


def _baseline(x, subtract):
    if subtract in (None, "none"):
        return x
    if subtract == "first":
        return x - x[0]
    if subtract == "mean":
        return x - x.mean()
    if subtract == "linear":
        i = np.arange(len(x))
        return x - np.polyval(np.polyfit(i, x, 1), i)
    raise ValueError(f"subtract desconocido: {subtract}")


@dataclass
class Spectrum:
    f: np.ndarray            # Hz, frequencies >= 0
    value: np.ndarray        # complex (χ) or real (PSD); NaN where masked
    kind: str                # 'chi' or 'psd'
    dt: float
    n_samples: int
    window: str
    resampled: bool

    def quantity(self, which="imag"):
        """Real quantity to plot / search peaks in: imag, real, abs, abs2 (χ) or psd."""
        v = self.value
        if self.kind == "psd":
            return np.real(v)
        return {"imag": np.imag, "real": np.real, "abs": np.abs,
                "abs2": lambda a: np.abs(a) ** 2}[which](v)


def susceptibility(t, m, b, window="none", pad=1, rel_tol=1e-3, subtract="first",
                   t_min=None, t_max=None, subtract_b=None, convention="physics", dt=None):
    """χ(f) = FFT(δm)/FFT(B) using the real time axis.

    Parameters
    ----------
    t, m, b : 1D arrays (time in s, response, excitation field); b may be a callable b(t).
    dt : resample onto this uniform step (s); default: median step, only if needed.
    window : 'none' | 'hann' | 'half-hann' (applied equally to δm and B).
    pad : zero-padding factor (nfft = power of 2 ≥ pad·N).
    rel_tol : masked (NaN) where |B̃| < rel_tol·max|B̃|.
    subtract : baseline of m ('first', 'mean', 'linear', None).
    subtract_b : likewise for B (default None: B is already just the pulse).
    t_min, t_max : optional time cropping.
    convention : 'physics' (Im χ > 0 for absorption, = conj of the numpy ratio) or 'numpy'.
    """
    t = np.asarray(t, float)
    sel = np.ones(len(t), bool)
    if t_min is not None:
        sel &= t >= t_min
    if t_max is not None:
        sel &= t <= t_max
    b = b if callable(b) else np.asarray(b)[sel]
    t, dt, (m, b), res = uniform_time(t[sel], np.asarray(m)[sel], b, dt=dt)
    w = make_window(len(t), window)
    dm = _baseline(m, subtract) * w
    db = _baseline(b, subtract_b) * w
    nf = _nfft(len(t), pad)
    M = np.fft.rfft(dm, nf)
    B = np.fft.rfft(db, nf)
    f = np.fft.rfftfreq(nf, dt)
    absB = np.abs(B)
    ok = absB >= rel_tol * absB.max()
    chi = np.full(M.shape, np.nan + 1j * np.nan)
    chi[ok] = M[ok] / B[ok]
    if convention == "physics":
        chi = np.conj(chi)
    elif convention != "numpy":
        raise ValueError("convention must be 'physics' or 'numpy'")
    return Spectrum(f, chi, "chi", dt, len(t), window, res)


def psd(t, m, window="hann", pad=1, subtract="mean", t_min=None, t_max=None, dt=None):
    """One-sided power spectral density of δm (units of m²/Hz)."""
    t = np.asarray(t, float)
    sel = np.ones(len(t), bool)
    if t_min is not None:
        sel &= t >= t_min
    if t_max is not None:
        sel &= t <= t_max
    t, dt, (m,), res = uniform_time(t[sel], np.asarray(m)[sel], dt=dt)
    w = make_window(len(t), window)
    x = _baseline(m, subtract) * w
    nf = _nfft(len(t), pad)
    X = np.fft.rfft(x, nf)
    p = 2.0 * dt * np.abs(X) ** 2 / np.sum(w ** 2)
    p[0] /= 2
    return Spectrum(np.fft.rfftfreq(nf, dt), p, "psd", dt, len(t), window, res)


# --------------------------------------------------------------------------- peaks
@dataclass
class Peak:
    f0: float               # Hz (local maximum, or fit centre if fit_ok)
    height: float
    prominence: float
    fwhm: float             # Hz (from the Lorentzian fit if fit_ok, otherwise from peak_widths)
    amplitude: float = np.nan
    offset: float = np.nan
    q_factor: float = np.nan
    fit_ok: bool = False
    f_raw: float = np.nan   # frequency of the discrete maximum

    def to_dict(self):
        return {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in asdict(self).items()}


def lorentzian(f, f0, fwhm, amp, c):
    g = 0.5 * fwhm
    return amp * g * g / ((f - f0) ** 2 + g * g) + c


def fit_lorentzian(f, y, f0, fwhm0, span=3.0):
    """Fits A·(Γ/2)²/((f-f0)²+(Γ/2)²)+c on f0 ± span·fwhm0. Returns (f0, fwhm, A, c) or None."""
    from scipy.optimize import curve_fit
    sel = np.isfinite(y) & (np.abs(f - f0) <= span * max(fwhm0, 2 * (f[1] - f[0])))
    if sel.sum() < 5:
        return None
    ff, yy = f[sel], y[sel]
    i0 = np.argmax(yy)
    p0 = [ff[i0], fwhm0, yy[i0] - yy.min(), yy.min()]
    try:
        p, _ = curve_fit(lorentzian, ff, yy, p0=p0, maxfev=20000)
    except Exception:
        return None
    f0f, wf, A, c = p
    wf = abs(wf)
    if not (ff[0] <= f0f <= ff[-1]) or wf <= 0 or wf > 10 * (ff[-1] - ff[0]):
        return None
    return float(f0f), float(wf), float(A), float(c)


def find_spectrum_peaks(f, y, fmin=None, fmax=None, rel_prominence=0.05,
                        min_distance_hz=None, fit=True, fit_span=3.0, use_abs=True):
    """Finds peaks with scipy.signal.find_peaks (prominence relative to the maximum).

    y : real quantity (e.g. Im χ or PSD). NaN is treated as 0.
    use_abs : search in |y| (useful if the sign of Im χ depends on the convention).
    """
    from scipy.signal import find_peaks, peak_widths
    f = np.asarray(f, float)
    y = np.asarray(y, float)
    sel = np.ones(len(f), bool)
    if fmin is not None:
        sel &= f >= fmin
    if fmax is not None:
        sel &= f <= fmax
    idx = np.nonzero(sel)[0]
    yy = np.nan_to_num(y[idx], nan=0.0)
    if use_abs:
        yy = np.abs(yy)
    ff = f[idx]
    if len(yy) < 3 or yy.max() <= 0:
        return []
    df = ff[1] - ff[0]
    dist = max(1, int(round(min_distance_hz / df))) if min_distance_hz else 1
    pk, props = find_peaks(yy, prominence=rel_prominence * yy.max(), distance=dist)
    if len(pk) == 0:
        return []
    widths = peak_widths(yy, pk, rel_height=0.5)[0] * df
    out = []
    for j, i in enumerate(pk):
        p = Peak(f0=float(ff[i]), height=float(yy[i]), prominence=float(props["prominences"][j]),
                 fwhm=float(widths[j]), f_raw=float(ff[i]))
        if fit:
            r = fit_lorentzian(ff, yy, ff[i], widths[j], span=fit_span)
            if r is not None and abs(r[0] - ff[i]) < max(widths[j], 2 * df):
                p.f0, p.fwhm, p.amplitude, p.offset = r
                p.fit_ok = True
        p.q_factor = p.f0 / p.fwhm if p.fwhm > 0 else np.nan
        out.append(p)
    return out


# --------------------------------------------------------------------------- DFT of snapshots
def dft_snapshots(files, freqs, times=None, dt=None, reference="first", window="none",
                  components=None, loader=None, progress=False):
    """Streaming DFT of a stack of snapshots (OVF or npy) at given frequencies.

    Reads every file only once and accumulates, for each f,
        A_f(r) = Σ_k w_k Δt_k [m_k(r) − m_ref(r)] e^{-i2πf t_k}
    (trapezoidal integration: valid for non-uniform times).

    Times: explicit ``times`` > time in the OVF header > k·dt.
    reference : 'first' (first snapshot), None, or an array (e.g. the relaxed state).
    components : indices of the components to keep (None = all).
    Returns (freqs, maps) with maps of shape (nf, nz, ny, nx, nc) complex128,
    normalized by the total duration T (amplitude ≈ a/2 for a·cos(2πft)).
    """
    from .io import load_field, read_ovf_header
    files = list(files)
    freqs = np.atleast_1d(np.asarray(freqs, float))
    loader = loader or (lambda p: load_field(p)[0])
    if times is None:
        ts = []
        for p in files:
            ts.append(read_ovf_header(p)["time"] if str(p).endswith(".ovf") else None)
        if all(t is not None for t in ts):
            times = np.array(ts, float)
        elif dt is not None:
            times = dt * np.arange(len(files))
        else:
            raise ValueError("no times: pass times=... or dt=... (.npy files carry no time)")
    times = np.asarray(times, float)
    if len(times) != len(files):
        raise ValueError("len(times) != number of files")
    o = np.argsort(times, kind="stable")
    files = [files[i] for i in o]
    times = times[o]
    # trapezoidal weights
    dtk = np.empty_like(times)
    if len(times) > 1:
        d = np.diff(times)
        dtk[1:-1] = 0.5 * (d[1:] + d[:-1])
        dtk[0] = 0.5 * d[0]
        dtk[-1] = 0.5 * d[-1]
    else:
        dtk[:] = 1.0
    T = times[-1] - times[0] if len(times) > 1 else 1.0
    w = make_window(len(times), window) * dtk / T
    ref = None
    if isinstance(reference, np.ndarray):
        ref = reference
    acc = None
    for k, p in enumerate(files):
        m = np.asarray(loader(p), float)
        if components is not None:
            m = m[..., components]
        if k == 0 and isinstance(reference, str) and reference == "first":
            ref = m.copy()
        x = m - ref if ref is not None else m
        if acc is None:
            acc = np.zeros((len(freqs),) + x.shape, complex)
        ph = np.exp(-2j * np.pi * freqs * (times[k] - times[0])) * w[k]
        for j in range(len(freqs)):
            acc[j] += ph[j] * x
        if progress and (k % 100 == 0 or k == len(files) - 1):
            print(f"  DFT snapshots: {k + 1}/{len(files)}", flush=True)
    return freqs, acc
