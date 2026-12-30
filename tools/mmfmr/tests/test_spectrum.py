"""Recovery of the peaks of damped oscillators driven by a sinc pulse."""
import numpy as np

try:
    from . import _common  # noqa: F401
except ImportError:
    import _common  # noqa: F401

from mmfmr.spectrum import susceptibility, psd, find_spectrum_peaks, uniform_time, dft_snapshots

MODES = [(5.0e9, 0.10e9, 1.0), (8.3e9, 0.20e9, 0.6)]  # f0, FWHM (Hz), weight


def _simulate(t_end=20e-9, dt=5e-12, jitter=0.0, seed=0):
    from scipy.signal import lsim
    t = np.arange(0, t_end, dt)
    fc, t0 = 50e9, 0.5e-9
    b = 1e-3 * np.sinc(2 * fc * (t - t0))
    x = np.zeros_like(t)
    for f0, fw, a in MODES:
        w0, G = 2 * np.pi * f0, np.pi * fw     # FWHM = Γ/π
        _, y, _ = lsim(([a * w0 ** 2], [1, 2 * G, w0 ** 2]), b, t)
        x += y
    mz = 0.3 + x
    if jitter:
        rng = np.random.default_rng(seed)
        tj = t + rng.uniform(-jitter, jitter, t.size) * dt
        tj[0] = t[0]
        mz = np.interp(tj, t, mz)
        b = np.interp(tj, t, b)
        t = tj
    return t, mz, b


def _check(peaks, ftol=0.01, wtol=0.15):
    assert len(peaks) >= 2, peaks
    for f0, fw, _ in MODES:
        p = min(peaks, key=lambda p: abs(p.f0 - f0))
        assert abs(p.f0 - f0) / f0 < ftol, (p.f0, f0)
        if wtol is not None:
            assert p.fit_ok
            assert abs(p.fwhm - fw) / fw < wtol, (p.fwhm, fw)


def test_damped_oscillator_chi():
    t, mz, b = _simulate()
    sp = susceptibility(t, mz, b, window="none", pad=4)
    assert not sp.resampled
    pk = find_spectrum_peaks(sp.f, sp.quantity("imag"), fmin=1e9, fmax=20e9, rel_prominence=0.05)
    _check(pk, ftol=0.005, wtol=0.10)
    # Im χ > 0 at resonance with convention='physics' (default) and < 0 with 'numpy'
    i = np.argmin(abs(sp.f - 5e9))
    assert np.imag(sp.value[i]) > 0
    sp2 = susceptibility(t, mz, b, convention="numpy")
    assert np.imag(sp2.value[np.argmin(abs(sp2.f - 5e9))]) < 0


def test_masking_outside_bandwidth():
    t, mz, b = _simulate()
    sp = susceptibility(t, mz, b, rel_tol=1e-2)
    bad = np.isnan(sp.value.real)
    assert bad.any() and not bad[np.argmin(abs(sp.f - 5e9))]
    assert np.all(bad[sp.f > 60e9])


def test_nonuniform_and_window():
    import warnings
    t, mz, b = _simulate(jitter=0.2)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        sp = susceptibility(t, mz, b, window="half-hann", pad=4)
    assert sp.resampled
    pk = find_spectrum_peaks(sp.f, sp.quantity("imag"), fmin=1e9, fmax=20e9)
    _check(pk, ftol=0.01, wtol=None)


def test_psd_peaks():
    t, mz, _ = _simulate()
    sp = psd(t, mz, window="none", pad=4)
    pk = find_spectrum_peaks(sp.f, sp.quantity(), fmin=1e9, fmax=20e9, rel_prominence=0.01)
    _check(pk, ftol=0.005, wtol=0.10)


def test_uniform_time_drops_duplicates():
    t = np.array([0, 1, 1, 2, 3, 2.5, 4.0])
    tu, dt, (x,), res = uniform_time(t, t * 2)
    assert np.allclose(tu, [0, 1, 2, 3, 4]) and dt == 1 and not res
    assert np.allclose(x, 2 * tu)


def test_dft_snapshots_npy():
    tmp = _common.tmpdir("snap")
    import os
    f0, dt, N = 4e9, 10e-12, 501   # T = (N-1)dt = 5 ns -> exactly 20 periods
    ny, nx = 4, 6
    phase = np.linspace(0, np.pi, nx)[None, None, :, None] * np.ones((1, ny, nx, 3))
    files = []
    for k in range(N):
        m = 0.5 + 0.1 * np.cos(2 * np.pi * f0 * k * dt + phase)
        p = os.path.join(tmp, f"m{k:06d}.npy")
        np.save(p, m)
        files.append(p)
    fr, A = dft_snapshots(files, [f0], dt=dt, reference=None)
    a = A[0]
    assert np.allclose(np.abs(a), 0.05, rtol=0.02)
    dph = np.angle(a[0, 0, :, 0] * np.conj(a[0, 0, 0, 0]))
    # cos(ωt + φ) -> e^{+iφ}/2 with numpy's convention
    assert np.allclose(np.unwrap(dph), np.linspace(0, np.pi, nx), atol=0.02)


if __name__ == "__main__":
    _common.run_all(dict(globals()))


def test_pulse_field_matches_mumax_sinc():
    """--pulse sinc uses mumax3's sinc(x) = sin(x)/x with x = 2π fc (t - t0)."""
    from mmfmr.__main__ import pulse_field
    fc, t0, b = 40e9, 75e-12, 2e-3
    t = np.array([t0, t0 + 1 / (2 * fc), t0 + 0.3e-12])
    x = 2 * np.pi * fc * (t[2] - t0)
    np.testing.assert_allclose(pulse_field(f"sinc:fc={fc},t0={t0},b={b}", t), [b, 0, b * np.sin(x) / x], atol=1e-15)


def test_uniform_time_given_dt_and_callable():
    """A given dt defines the grid; a callable signal is evaluated on it, not interpolated."""
    from mmfmr.spectrum import uniform_time
    rng = np.random.default_rng(0)
    t = 5e-12 * np.arange(200) + rng.uniform(0, 5e-13, 200)      # TableAutoSave-like jitter
    f = lambda tt: np.sin(2 * np.pi * 40e9 * tt)
    tu, dt, (a, b), res = uniform_time(t, np.cos(1e9 * t), f, dt=5e-12)
    assert res and dt == 5e-12
    np.testing.assert_allclose(np.diff(tu), 5e-12, rtol=1e-9)
    np.testing.assert_allclose(b, f(tu))
