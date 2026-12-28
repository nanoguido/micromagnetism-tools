"""Marco local del tubo y descomposición azimutal alrededor de un skyrmion sintético."""
import numpy as np

try:
    from . import _common  # noqa: F401
except ImportError:
    import _common  # noqa: F401

from mmfmr.io import Mesh
from mmfmr.modes import (cylinder_normal, normal_from_profile, tube_frame, project_local,
                         skyrmion_center, surface_coords, harmonic_decomposition, unroll_tube,
                         amplitude_phase)

NM = 1e-9


def _tube(R=40 * NM, t=4 * NM, h=2 * NM, L=120 * NM, profile=None):
    nx = ny = int(np.ceil(2 * (R + t + 2 * h) / h))
    nz = int(L / h)
    mesh = Mesh((nx, ny, nz), (h, h, h))
    X, Y, Z = mesh.grids()
    rho = np.hypot(X, Y)
    Rz = R if profile is None else np.interp(Z, *profile)
    mask = (rho >= Rz) & (rho < Rz + t)
    return mesh, X, Y, Z, mask


def test_frame_orthonormal_profile():
    zp = np.linspace(-100, 100, 801) * NM
    Rp = (50 + 10 * np.cos(2 * np.pi * zp / (200 * NM))) * NM
    mesh, X, Y, Z, mask = _tube(R=50 * NM, L=200 * NM, profile=(zp, Rp))
    n = normal_from_profile(X, Y, Z, zp, Rp)
    es, ephi, nn = tube_frame(X, Y, n)
    F = np.stack([es, ephi, nn], -2)[mask]          # (N, 3, 3)
    G = np.einsum("nik,njk->nij", F, F)
    assert np.allclose(G, np.eye(3), atol=1e-10)
    # dextrógiro (e_φ, e_s, n), e_s hacia +z, n analítica
    assert np.allclose(np.cross(ephi[mask], es[mask]), nn[mask], atol=1e-10)
    assert np.all(es[mask][:, 2] > 0)
    phi = np.arctan2(Y, X)[mask]
    dR = np.interp(Z[mask], zp, np.gradient(Rp, zp))
    ref = np.stack([np.cos(phi), np.sin(phi), -dR], -1) / np.sqrt(1 + dR ** 2)[:, None]
    assert np.allclose(nn[mask], ref, atol=1e-10)
    # proyección: un vector = n da (0, 0, 1)
    loc = project_local(nn, (es, ephi, nn))[mask]
    assert np.allclose(loc, [0, 0, 1], atol=1e-10)


def _synthetic(nh, zc=10 * NM, phic=np.radians(30), sigma=8 * NM, noise=0.0, seed=1):
    mesh, X, Y, Z, mask = _tube()
    n = cylinder_normal(X, Y)
    R = 40 * NM
    s = Z - zc
    u = R * np.angle(np.exp(1j * (np.arctan2(Y, X) - phic)))
    r, th = np.hypot(s, u), np.arctan2(s, u)
    mn = np.where(mask, 1 - 2 * np.exp(-r ** 2 / (2 * sigma ** 2)), 0.0)
    radial = (r / sigma) ** abs(nh) * np.exp(-r ** 2 / (2 * (1.5 * sigma) ** 2))
    An = radial * np.exp(1j * nh * th)
    if noise:
        rng = np.random.default_rng(seed)
        An = An + noise * (rng.normal(size=An.shape) + 1j * rng.normal(size=An.shape))
    dm = np.where(mask[..., None], An[..., None] * n, 0)  # δm ∥ n
    return X, Y, Z, mask, n, mn, dm


def test_harmonic_decomposition_recovers_n():
    for nh in (-3, -2, -1, 0, 1, 2, 3):
        X, Y, Z, mask, n, mn, dm = _synthetic(nh, noise=0.02)
        c = skyrmion_center(mn, X, Y, Z, mask)
        assert abs(c.z - 10 * NM) < 1 * NM and abs(np.degrees(c.phi) - 30) < 2, c
        _, _, r, th = surface_coords(X, Y, Z, c, mask)
        loc = project_local(dm, tube_frame(X, Y, n))
        res = harmonic_decomposition(loc[..., 2], r, th, mask, rmax=30 * NM, nmax=4, dr=2 * NM)
        assert res.dominant == nh, (nh, res.dominant, res.weights)
        assert res.purity > 0.8, (nh, res.purity)
        # en el plano no hay nada -> pesos válidos pero potencia ~0 no rompe
        assert np.isclose(res.weights.sum(), 1)


def test_harmonic_seam_crossing():
    # skyrmion sobre la costura φ = ±π
    X, Y, Z, mask, n, mn, dm = _synthetic(2, phic=np.radians(179))
    c = skyrmion_center(mn, X, Y, Z, mask)
    _, _, r, th = surface_coords(X, Y, Z, c, mask)
    res = harmonic_decomposition(np.sum(dm * n, -1), r, th, mask, 30 * NM, dr=2 * NM)
    assert res.dominant == 2 and res.purity > 0.8


def test_unroll_and_amplitude():
    X, Y, Z, mask, n, mn, dm = _synthetic(1)
    A = np.sum(dm * n, -1)
    amp, ph = amplitude_phase(A, mask)
    assert np.isclose(np.nanmax(amp), 1)
    z, phi, U = unroll_tube(A, X, Y, Z, mask)
    assert U.shape == (Z.shape[0], len(phi))
    assert np.isfinite(U).mean() > 0.8


if __name__ == "__main__":
    _common.run_all(dict(globals()))
