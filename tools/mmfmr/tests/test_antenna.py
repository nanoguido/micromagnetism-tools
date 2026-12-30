"""Tests of mmfmr.antenna: closed-form bar field against Biot-Savart quadrature, known limits, Ampère's law."""
import numpy as np

import _common  # noqa: F401
from mmfmr.antenna import (MU0, bar_field, antenna_field, cpw, microstrip, field_on_mesh, k_spectrum,
                           spectrum_peaks)


def _quad_bar(x, z, x1, x2, z1, z2, I, n=400):
    """Midpoint-rule Biot-Savart for a rectangular bar (reference)."""
    xs = x1 + (np.arange(n) + 0.5) * (x2 - x1) / n
    zs = z1 + (np.arange(n // 8) + 0.5) * (z2 - z1) / (n // 8)
    Xs, Zs = np.meshgrid(xs, zs)
    dI = I / Xs.size
    u, v = x - Xs, z - Zs
    r2 = u * u + v * v
    return (MU0 * dI / (2 * np.pi) * (v / r2)).sum(), (-MU0 * dI / (2 * np.pi) * (u / r2)).sum()


def test_bar_vs_quadrature():
    for (x, z) in [(0.3e-6, -50e-9), (-2e-6, -20e-9), (1.1e-6, 300e-9), (5e-6, 1e-6)]:
        bx, bz = bar_field(x, z, -1e-6, 1e-6, 0, 100e-9, 1e-3)
        qx, qz = _quad_bar(x, z, -1e-6, 1e-6, 0, 100e-9, 1e-3)
        assert abs(bx - qx) < 2e-3 * max(abs(qx), abs(qz)), (x, z, bx, qx)
        assert abs(bz - qz) < 2e-3 * max(abs(qx), abs(qz)), (x, z, bz, qz)


def test_far_field_line_current():
    I = 1e-3
    for (x, z) in [(200e-6, 0), (0, -300e-6), (150e-6, 150e-6)]:
        bx, bz = bar_field(x, z, -1e-6, 1e-6, -50e-9, 50e-9, I)
        r = np.hypot(x, z)
        assert abs(np.hypot(bx, bz) / (MU0 * I / (2 * np.pi * r)) - 1) < 1e-4
        # direction: B = mu0 I/(2 pi r) y x r_hat -> (z, -x)/r
        assert abs(bx * x + bz * z) < 1e-3 * np.hypot(bx, bz) * r


def test_wide_strip_sheet_limit():
    # just below the centre of a wide thin strip: B_x = -mu0 K / 2 with K = I / w
    I, w = 1e-2, 100e-6
    bx, bz = bar_field(0.0, -10e-9, -w / 2, w / 2, 0, 10e-9, I)
    assert abs(bx / (-MU0 * I / (2 * w)) - 1) < 1e-3
    assert abs(bz) < 1e-6 * abs(bx)


def test_ampere_law():
    # ∮ B·dl around the conductor = mu0 I (circle of radius 3 um around a 2 um x 0.1 um bar)
    I = 2e-3
    th = np.linspace(0, 2 * np.pi, 4001)[:-1]
    R = 3e-6
    x, z = R * np.cos(th), R * np.sin(th)
    bx, bz = bar_field(x, z, -1e-6, 1e-6, -50e-9, 50e-9, I)
    # dl for counter-clockwise in the (x, z) plane; with current along +y the circulation is mu0 I for the
    # orientation y = z x x, i.e. clockwise in (x, z) -> use -dl
    dlx, dlz = -R * np.sin(th), R * np.cos(th)
    circ = -np.sum(bx * dlx + bz * dlz) * (2 * np.pi / th.size)
    assert abs(circ / (MU0 * I) - 1) < 1e-6, circ / (MU0 * I)
    # a loop that does not enclose the bar gives zero
    x2, z2 = 10e-6 + 2e-6 * np.cos(th), 2e-6 * np.sin(th)
    bx, bz = bar_field(x2, z2, -1e-6, 1e-6, -50e-9, 50e-9, I)
    circ2 = np.sum(bx * (-2e-6 * np.sin(th)) + bz * (2e-6 * np.cos(th))) * (2 * np.pi / th.size)
    assert abs(circ2) < 1e-9 * MU0 * I


def test_cpw_net_current_and_symmetry():
    c = cpw(2e-6, 1.6e-6, 2e-6, 120e-9, 1.0)
    assert abs(sum(q.current for q in c)) < 1e-15
    x = np.linspace(-20e-6, 20e-6, 2001)
    bx, bz = antenna_field(x, -20e-9, c, 0.0)
    assert np.allclose(bx, bx[::-1], atol=1e-12 * abs(bx).max())   # B_x even in x
    assert np.allclose(bz, -bz[::-1], atol=1e-12 * abs(bx).max())  # B_z odd in x
    # far field of a CPW decays faster than 1/r (zero net current)
    bxf, bzf = antenna_field(np.array([200e-6]), -20e-9, c, 0.0)
    bxm, bzm = antenna_field(np.array([200e-6]), -20e-9, c[1:2], 0.0)
    assert np.hypot(bxf, bzf)[0] < 0.05 * np.hypot(bxm, bzm)[0]


def test_edge_distribution_conserves_current():
    I = 1e-3
    bxu, bzu = antenna_field(np.array([300e-6]), 0.0, microstrip(2e-6, 100e-9, I), 0.0, "uniform")
    bxe, bze = antenna_field(np.array([300e-6]), 0.0, microstrip(2e-6, 100e-9, I), 0.0, "edge")
    assert abs(np.hypot(bxe, bze)[0] / np.hypot(bxu, bzu)[0] - 1) < 1e-4


def test_mesh_and_k_spectrum():
    n, step = (4096, 1, 1), (50e-9, 50e-9, 40e-9)
    f = field_on_mesh(n, step, microstrip(4e-6, 120e-9, 1e-3), gap=0.0, peak=1e-3)
    assert f.shape == (1, 1, 4096, 3)
    assert abs(np.abs(f[..., 0]).max() - 1e-3) < 1e-12
    x = (np.arange(n[0]) - 0.5 * (n[0] - 1)) * step[0]
    k, r = k_spectrum(x, f[0, 0, :, 0])
    # a microstrip of width w has zeros of its spectrum near k = 2 pi m / w (sinc-like); first zero ~1.57 rad/um
    i0 = np.argmax(r < 0.05 * r[0])
    assert 1.2e6 < k[i0] < 2.0e6, k[i0]
    assert np.argmax(r) == 0   # main lobe at k = 0
    pk = spectrum_peaks(k, r, kmax=10e6)
    assert len(pk) >= 1 and 1.5e6 < pk[0][0] < 3.0e6, pk   # first side lobe


if __name__ == "__main__":
    _common.run_all(dict(globals()))
