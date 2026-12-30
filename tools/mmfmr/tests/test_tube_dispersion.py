"""Tests of mmfmr.tube_dispersion with synthetic travelling waves of known k, n and f on a tube mesh."""
import os

import numpy as np

import _common  # noqa: F401
from mmfmr.io import Mesh, write_ovf
from mmfmr.tube_dispersion import ring_average, tube_kn_spectrum, ridge, asymmetry, load_tube_maps


def _tube(nx=40, nz=256, dx=1.5e-9, dz=4e-9, r=20e-9, R=30e-9):
    mesh = Mesh((nx, nx, nz), (dx, dx, dz))
    X, Y, Z = mesh.grids()
    rho = np.hypot(X, Y)
    return mesh, X, Y, Z, (rho >= r) & (rho <= R)


def _wave(X, Y, Z, k, n, a=1.0):
    """A of δq = a cos(ωt - kz - nφ) for ext_ModeMaps' e^{-iωt} kernel: a e^{-i(kz + nφ)}."""
    return a * np.exp(-1j * (k * Z + n * np.arctan2(Y, X)))


def test_ring_average_phase():
    mesh, X, Y, Z, mask = _tube()
    A = _wave(X, Y, Z, 0.0, 2)
    phi, R = ring_average(A, X, Y, mask, 32)
    assert R.shape == (256, 32)
    err = np.abs(R[10] - np.exp(-2j * phi)).max()
    assert err < 0.08, err        # binning on a staircase ring


def test_kn_sign_convention():
    mesh, X, Y, Z, mask = _tube()
    k0 = 2 * np.pi / 128e-9
    for (k, n) in [(k0, 0), (-k0, 0), (k0, 1), (-2 * k0, -1)]:
        A = _wave(X, Y, Z, k, n)
        phi, R = ring_average(A, X, Y, mask, 32)
        nv, kk, P = tube_kn_spectrum(R[None], Z[:, 0, 0], phi, pad=8, nmax=3)
        i, j = np.unravel_index(np.argmax(P[0]), P[0].shape)
        assert nv[i] == n, (n, nv[i])
        assert abs(kk[j] - k) < 0.02 * abs(k0), (k, kk[j])


def test_ridge_and_asymmetry():
    # a synthetic asymmetric dispersion f(k) = f0 + c k² + s k sampled with Lorentzian lines
    mesh, X, Y, Z, mask = _tube(nz=512)
    z = Z[:, 0, 0]
    f = np.arange(2e9, 20e9, 0.1e9)
    f0, c, s, gamma = 6e9, 6e9 / (1e8) ** 2, 1e9 / 1e8, 0.15e9
    ks = np.linspace(-1.5e8, 1.5e8, 1201)   # dense: a continuum of k
    maps = np.zeros((f.size, z.size, 1), complex)
    for kv in ks:
        fk = f0 + c * kv ** 2 + s * kv
        lor = 1.0 / (f - fk - 1j * gamma)
        maps[:, :, 0] += lor[:, None] * np.exp(-1j * kv * z)[None, :]
    nv, kk, P = tube_kn_spectrum(maps, z, np.array([0.0]), pad=4)
    fr = ridge(P[:, 0], f, kk, rel=1e-3)
    kp, df = asymmetry(kk, fr)
    sel = (kp > 0.3e8) & (kp < 1.3e8)
    assert np.nanmax(np.abs(df[sel] - 2 * s * kp[sel])) < 0.1e9, np.nanmax(np.abs(df[sel] - 2 * s * kp[sel]))


def test_load_tube_maps_roundtrip():
    mesh, X, Y, Z, mask = _tube(nz=128)
    d = _common.tmpdir("tube")
    k0 = 2 * np.pi / 64e-9
    for fghz in (5.0, 6.0):
        A = _wave(X, Y, Z, k0 if fghz == 5.0 else -k0, 1) * mask
        v = np.zeros(X.shape + (3,), complex)
        v[..., 2] = A
        write_ovf(os.path.join(d, f"modemap_f{fghz:.4f}GHz_re.ovf"), v.real, mesh.step)
        write_ovf(os.path.join(d, f"modemap_f{fghz:.4f}GHz_im.ovf"), v.imag, mesh.step)
    f, z, phi, R = load_tube_maps(d, comp=2)
    assert np.allclose(f, [5e9, 6e9])
    nv, kk, P = tube_kn_spectrum(R, z, phi, pad=8, nmax=2)
    for i, ks in enumerate((k0, -k0)):
        a, b = np.unravel_index(np.argmax(P[i]), P[i].shape)
        assert nv[a] == 1 and abs(kk[b] - ks) < 0.05 * k0


if __name__ == "__main__":
    _common.run_all(dict(globals()))
