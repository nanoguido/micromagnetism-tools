"""Dispersion from synthetic plane waves with known (k, f): sign convention, ridges, both routes, analytics."""
import os

import numpy as np

try:
    from . import _common  # noqa: F401
except ImportError:
    import _common  # noqa: F401

from mmfmr.dispersion import (dispersion_from_maps, dispersion_from_timeseries, ridge, ridge_k, resample_uniform,
                              read_mode_map_stack, kalinikos_slavin, kalinikos_slavin_fv, moon_dmi_shift, fd_k2,
                              compare_curves, MU0, GAMMA_LL)
from mmfmr.io import write_ovf

NX, DX = 256, 2e-9
L = NX * DX
X = (np.arange(NX) - 0.5 * (NX - 1)) * DX


def _kn(n):
    return 2 * np.pi * n / L


def test_maps_sign_and_amplitude():
    # wave a cos(k x - ωt + φ) -> ext_ModeMaps gives A(x, f) = a e^{-i(kx - φ)}: must appear at +k with |A(k)| = a
    f = np.array([4e9, 5e9, 6e9])
    a, n = 0.02, 10
    A = np.zeros((3, NX), complex)
    A[1] = a * np.exp(-1j * (_kn(n) * X - 0.3))
    d = dispersion_from_maps(f, A, d=DX)
    j = np.unravel_index(np.argmax(d.power), d.power.shape)
    assert j[0] == 1
    assert np.isclose(d.k[j[1]], _kn(n), rtol=1e-9)
    assert np.isclose(np.sqrt(d.power.max()), a, rtol=1e-9)


def test_maps_stack_5d_components_and_coherent():
    # stack (nf, nz, ny, nx, nc); a y-uniform wave in m_z plus a y-antisymmetric wave in m_y
    nf, ny = 4, 6
    f = np.arange(1, nf + 1) * 1e9
    A = np.zeros((nf, 1, ny, NX, 3), complex)
    A[2, 0, :, :, 2] = np.exp(-1j * _kn(5) * X)[None, :]
    A[3, 0, :, :, 1] = (np.arange(ny) - 2.5)[:, None] * np.exp(1j * _kn(7) * X)[None, :]   # k = -7 Δk
    d_all = dispersion_from_maps(f, A, step=[DX, DX, DX], axis="x")
    d_coh = dispersion_from_maps(f, A, step=[DX, DX, DX], axis="x", reduce="coherent")
    d_z = dispersion_from_maps(f, A, step=[DX, DX, DX], axis="x", components=(2,))
    i7 = np.argmin(np.abs(d_all.k + _kn(7)))
    assert d_all.power[3, i7] > 0.1 * d_all.power.max()
    assert d_coh.power[3].max() < 1e-20                 # antisymmetric across y: removed by the coherent average
    assert d_z.power[3].max() < 1e-20
    i5 = np.argmin(np.abs(d_z.k - _kn(5)))
    assert np.isclose(d_z.power[2, i5], ny * 1.0)       # incoherent: Σ over the ny lines of |1|²


def test_ridge_follows_quadratic_branch():
    # A(x, f) for a dispersion f(k) = f0 + c k², Lorentzian lines of width 0.2 GHz
    f0, c = 5e9, 1e-7                       # Hz·m²: 18 GHz above f0 at k = 35·2π/L
    freqs = np.arange(1e9, 30e9, 0.25e9)
    ns = np.arange(-40, 41)
    A = np.zeros((freqs.size, NX), complex)
    for n in ns:
        fk = f0 + c * _kn(n) ** 2
        A += (1 / (1 + 1j * (freqs - fk) / 0.1e9))[:, None] * np.exp(-1j * _kn(n) * X)[None, :]
    d = dispersion_from_maps(freqs, A, d=DX)
    kr, fr, _ = ridge(d, kmin=_kn(-35), kmax=_kn(35))
    err = fr - (f0 + c * kr ** 2)
    assert np.max(np.abs(err)) < 0.05e9, np.max(np.abs(err))   # parabolic interpolation: < 1/5 of the 0.25 GHz grid
    # same branch read the other way (k for each f, k > 0)
    fs, ks, _ = ridge_k(d, fmin=f0 + 0.5e9, fmax=f0 + c * _kn(30) ** 2, sign=+1)
    assert np.max(np.abs(ks - np.sqrt((fs - f0) / c))) < 1.0 * (2 * np.pi / L)


def test_guided_ridge_selects_branch():
    freqs = np.arange(1e9, 20e9, 0.2e9)
    A = np.zeros((freqs.size, NX), complex)
    for n in range(-20, 21):
        for fb, amp in ((5e9, 1.0), (12e9, 3.0)):     # two flat branches, the upper one stronger
            A += amp / (1 + 1j * (freqs - fb) / 0.1e9)[:, None] * np.exp(-1j * _kn(n) * X)[None, :]
    d = dispersion_from_maps(freqs, A, d=DX)
    _, fr, _ = ridge(d, kmin=_kn(-15), kmax=_kn(15), guess=lambda k: 5e9, halfwidth=2e9)
    assert np.allclose(fr, 5e9, atol=0.02e9)


def test_timeseries_matches_maps_and_handles_jitter():
    # two counter-propagating waves of different frequency (non-reciprocal), sampled with jittered times
    rng = np.random.default_rng(1)
    dt = 10e-12
    t = np.arange(0, 6e-9, dt)
    tj = t + rng.uniform(-0.02, 0.02, t.size) * dt
    tj[0] = 0
    k1, f1, k2, f2 = _kn(12), 7.0e9, -_kn(12), 9.0e9
    m = (0.01 * np.cos(k1 * X[None, :] - 2 * np.pi * f1 * tj[:, None])
         + 0.005 * np.cos(k2 * X[None, :] - 2 * np.pi * f2 * tj[:, None]))
    d = dispersion_from_timeseries(tj, m, DX, dt=dt, subtract=None)
    for kk, ff, a in ((k1, f1, 0.01), (k2, f2, 0.005)):
        ik = np.argmin(np.abs(d.k - kk))
        jf = np.argmin(np.abs(d.f - ff))
        assert d.power[jf, ik] == d.power[:, ik].max()
        assert abs(np.sqrt(d.power[jf, ik]) - a) < 0.05 * a
    # +k at 7 GHz must not show up at -k
    assert d.power[np.argmin(np.abs(d.f - f1)), np.argmin(np.abs(d.k + k1))] < 1e-3 * d.power.max()


def test_resample_uniform_linear():
    t = np.array([0.0, 1.1, 1.9, 3.05, 4.0])
    y = 2 * t + 1
    tu, yu = resample_uniform(t, y, 1.0)
    assert np.allclose(tu, [0, 1, 2, 3, 4]) and np.allclose(yu, 2 * tu + 1)


def test_read_mode_map_stack_roundtrip():
    d = _common.tmpdir("disp")
    for fk in (1.5, 2.0):
        a = np.zeros((1, 1, NX, 3))
        a[0, 0, :, 2] = np.cos(_kn(3) * X) * fk
        b = np.zeros_like(a)
        b[0, 0, :, 2] = -np.sin(_kn(3) * X) * fk
        write_ovf(os.path.join(d, f"modemap_f{fk:.4f}GHz_re.ovf"), a, [DX, 20e-9, 1e-9])
        write_ovf(os.path.join(d, f"modemap_f{fk:.4f}GHz_im.ovf"), b, [DX, 20e-9, 1e-9])
    f, A, step = read_mode_map_stack(d)
    assert np.allclose(f, [1.5e9, 2.0e9]) and A.shape == (2, 1, 1, NX, 3)
    disp = dispersion_from_maps(f, A, step, components=(2,))
    ik = np.argmax(disp.power[1])
    assert np.isclose(disp.k[ik], _kn(3)) and np.isclose(np.sqrt(disp.power[1, ik]), 2.0, rtol=1e-5)


def test_cli_dispersion_maps_and_snapshots():
    from mmfmr.__main__ import main
    d = _common.tmpdir("disp_cli")
    kk = _kn(4)
    for fk in (2.0, 3.0, 4.0):
        amp = 1.0 if fk == 3.0 else 0.01
        a = np.zeros((1, 2, NX, 3))
        a[0, :, :, 2] = amp * np.cos(kk * X)
        b = np.zeros_like(a)
        b[0, :, :, 2] = -amp * np.sin(kk * X)
        write_ovf(os.path.join(d, f"modemap_f{fk:.4f}GHz_re.ovf"), a, [DX, DX, 1e-9])
        write_ovf(os.path.join(d, f"modemap_f{fk:.4f}GHz_im.ovf"), b, [DX, DX, 1e-9])
    for i, t in enumerate(np.arange(0, 2e-9, 20e-12)):
        m = np.zeros((1, 1, NX, 3))
        m[0, 0, :, 2] = 0.01 * np.cos(kk * X - 2 * np.pi * 5e9 * t)
        write_ovf(os.path.join(d, f"m_line{i:06d}.ovf"), m, [DX, DX, 1e-9], time=t)
    main(["dispersion", d, "--comp", "z", "--cells", ":,0:1,:", "--ridge", "--analytic", "de:d=1e-9"])
    dm = np.load(os.path.join(d, "analysis", "dispersion_maps.npz"))
    j = np.unravel_index(np.argmax(dm["power"]), dm["power"].shape)
    assert np.isclose(dm["f"][j[0]], 3e9) and np.isclose(dm["k"][j[1]], kk)
    assert os.path.exists(os.path.join(d, "analysis", "dispersion_maps_ridge.csv"))
    main(["dispersion", d, "--snapshots", "m_line*.ovf", "--comp", "z"])
    ds = np.load(os.path.join(d, "analysis", "dispersion_snapshots.npz"))
    j = np.unravel_index(np.argmax(ds["power"]), ds["power"].shape)
    assert abs(ds["f"][j[0]] - 5e9) <= 0.06e9 and np.isclose(ds["k"][j[1]], kk)   # f grid: 1/(100·20 ps)


def test_analytic_limits():
    Ms, A, B, d = 800e3, 13e-12, 0.1, 10e-9
    wM, wH = GAMMA_LL * MU0 * Ms, GAMMA_LL * B
    k0 = 1e3
    kittel = np.sqrt(wH * (wH + wM)) / (2 * np.pi)
    for phi in (0, np.pi / 4, np.pi / 2):
        assert np.isclose(kalinikos_slavin(k0, Ms, A, B, d, phi), kittel, rtol=1e-4)
    # Damon-Eshbach without exchange, thin film: ω² = ωH(ωH+ωM) + ωM² P(1-P)
    k = 2e7
    P = 1 - (1 - np.exp(-k * d)) / (k * d)
    de = np.sqrt(wH * (wH + wM) + wM ** 2 * P * (1 - P)) / (2 * np.pi)
    assert np.isclose(kalinikos_slavin(k, Ms, 0.0, B, d, np.pi / 2), de, rtol=1e-12)
    # BV below DE at finite k (dipolar), equal exchange; FV at k -> 0: γ(B - μ0Ms) for B > μ0Ms
    assert kalinikos_slavin(k, Ms, A, B, d, 0) < kalinikos_slavin(k, Ms, A, B, d, np.pi / 2)
    assert np.isclose(kalinikos_slavin_fv(k0, Ms, A, 1.5, d), GAMMA_LL * (1.5 - MU0 * Ms) / (2 * np.pi), rtol=1e-4)
    # Moon Eq. (21) example: Ms = 800 kA/m, γ = 1.76e11, 2π/k = 1 µm, D = 1 mJ/m² -> ≈ 880 MHz
    assert abs(moon_dmi_shift(2 * np.pi / 1e-6, 1e-3, 800e3, gamma=1.76e11) - 0.88e9) < 0.01e9
    assert np.isclose(fd_k2(1e7, 2e-9), 1e14, rtol=1e-4)
    s = compare_curves([1.0, 2.1], [1.0, 2.0])
    assert np.isclose(s["max_rel"], 0.05)


if __name__ == "__main__":
    _common.run_all(dict(globals()))
