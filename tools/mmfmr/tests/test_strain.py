"""Tests of mmfmr.strain: rotations, invariants, straight-tube limits, shell equilibrium, OVF output."""
import os

import numpy as np

import _common  # noqa: F401
from _common import tmpdir, run_all
from mmfmr.io import Mesh, read_ovf
from mmfmr import strain as S

NM = 1e-9
EL = S.Elastic(200e9, 0.3)


def gaussian(z, R0=100 * NM, A=-20 * NM, B=400 * NM):
    return R0 + A * np.exp(-(z / B) ** 2)


def test_frame_orthonormal_and_normal_convention():
    th, ph = np.array([0.0, 0.3, -0.2]), np.array([0.0, 1.0, 2.5])
    es, ep, en = S.frame(th, ph)
    for a in (es, ep, en):
        assert np.allclose(np.linalg.norm(a, axis=-1), 1)
    assert np.allclose(np.sum(es * ep, -1), 0) and np.allclose(np.sum(es * en, -1), 0)
    assert np.allclose(np.sum(ep * en, -1), 0)
    # right-handed: e_s x e_phi = -e_n  is irrelevant; check the normal of ext_NormalFromProfile: (e_rho - R' e_z)
    Rp = np.tan(th)
    ref = np.stack([np.cos(ph), np.sin(ph), -Rp], -1) / np.sqrt(1 + Rp ** 2)[:, None]
    assert np.allclose(en, ref)


def test_rotation_invariants_and_eigenvalues():
    rng = np.random.default_rng(1)
    for _ in range(20):
        th, ph = rng.uniform(-1, 1), rng.uniform(-np.pi, np.pi)
        loc = rng.normal(size=6) * 1e-3
        c = S.local_to_cartesian(*loc[:3], th, ph, e_sp=loc[3], e_sn=loc[4], e_pn=loc[5])
        T = S.tensor(c)
        L = np.array([[loc[0], loc[3], loc[4]], [loc[3], loc[1], loc[5]], [loc[4], loc[5], loc[2]]])
        assert np.isclose(np.trace(T), np.trace(L))
        assert np.allclose(np.linalg.eigvalsh(T), np.linalg.eigvalsh(L))
        # back-projection: e_a . T . e_b = L_ab
        basis = [b for b in S.frame(th, ph)]
        for a in range(3):
            for b in range(3):
                assert np.isclose(basis[a] @ T @ basis[b], L[a, b])


def test_rotation_special_angles():
    c = S.local_to_cartesian(1.0, 2.0, 3.0, 0.0, 0.0)       # phi = 0: n = x, phi = y, s = z
    assert np.allclose([c["exx"], c["eyy"], c["ezz"]], [3, 2, 1]) and np.allclose([c["exy"], c["exz"], c["eyz"]], 0)
    c = S.local_to_cartesian(1.0, 2.0, 3.0, 0.0, np.pi / 2)  # phi = 90°: n = y, phi = -x
    assert np.allclose([c["exx"], c["eyy"], c["ezz"]], [2, 3, 1])
    c = S.local_to_cartesian(1.0, 2.0, 3.0, 0.0, np.pi / 4)  # tensor shear: exy = (e_nn - e_pp)/2
    assert np.isclose(c["exy"], 0.5) and np.isclose(c["exx"], 2.5)


def test_isotropic_energy_is_frame_invariant():
    rng = np.random.default_rng(2)
    th, ph = 0.2, 0.7
    loc = (1e-3, -3e-4, -2e-4)
    c = S.local_to_cartesian(*loc, th, ph)
    es, ep, en = S.frame(th, ph)
    B = 7e6
    for _ in range(5):
        a = rng.normal(size=3)
        m = a[0] * es + a[1] * ep + a[2] * en
        m /= np.linalg.norm(m)
        al = np.array([m @ es, m @ ep, m @ en])
        e_loc = B * (loc[0] * al[0] ** 2 + loc[1] * al[1] ** 2 + loc[2] * al[2] ** 2)
        assert np.isclose(S.magnetoelastic_energy_density(m, c, B, B), e_loc)
        # field = -dE/dM consistency (finite differences on m, at fixed |m| ignored: E quadratic form)
        Ms = 1e6
        Bf = S.magnetoelastic_field(m, c, B, B, Ms)
        g = np.zeros(3)
        for i in range(3):
            d = np.zeros(3)
            d[i] = 1e-6
            g[i] = (S.magnetoelastic_energy_density(m + d, c, B, B) - S.magnetoelastic_energy_density(m - d, c, B, B)) / 2e-6
        assert np.allclose(Bf, -g / Ms, rtol=1e-6, atol=1e-12)


def test_straight_tube_limit():
    z = np.linspace(-200, 200, 801) * NM
    R = np.full_like(z, 100 * NM)
    thk = 10 * NM
    st = S.axial_shell(z, R, thk, eps0=1e-3, elastic=EL)
    assert np.allclose(st.e_ss, 1e-3) and np.allclose(st.e_pp, -0.3e-3) and np.allclose(st.e_nn, -0.3e-3)
    assert np.isclose(st.force, 1e-3 * 200e9 * 2 * np.pi * 95 * NM * thk)
    assert np.allclose(st.sig_phi, 0, atol=1e-9 * st.sig_s.max())
    same = S.axial_shell(z, R, thk, force=st.force, elastic=EL)
    assert np.allclose(same.e_ss, st.e_ss)
    stress = S.axial_shell(z, R, thk, stress=200e6, elastic=EL)
    assert np.allclose(stress.e_ss, 1e-3)
    u_rho, uz = S.displacements(st)
    assert np.allclose(u_rho, -0.3e-3 * 95 * NM)
    assert np.allclose(uz, 1e-3 * z, atol=1e-15)
    zz, Rn = S.deformed_profile(st)
    assert np.allclose(Rn[100:-100], 100 * NM - 0.3e-3 * 100 * NM, rtol=0, atol=1e-14)


def test_modulated_shell_equilibrium_and_scaling():
    z = np.linspace(-300, 300, 2401) * NM
    R = gaussian(z)
    thk = 10 * NM
    st = S.axial_shell(z, R, thk, eps0=1e-3, R0=100 * NM, elastic=EL)
    # axial equilibrium of every cut
    assert np.allclose(st.N_s * np.cos(st.theta) * 2 * np.pi * st.r, st.force)
    # normal equilibrium
    assert np.allclose(st.N_s * st.kappa_s + st.N_phi * st.kappa_phi, 0, atol=1e-12 * abs(st.N_s).max() / NM)
    # at the neck centre the meridional strain is amplified by r0/r (plus a small hoop correction)
    c = st.at(0)
    assert np.isclose(c["N_s"] * 2 * np.pi * c["r"], st.force)
    ratio = c["e_ss"] / 1e-3
    assert 1.2 < ratio < 1.3, ratio            # r0/r = 95/75 = 1.267
    # meridional curvature of the neck centre: kappa_s = -R'' = -2|A|/B^2 < 0  -> hoop TENSION
    assert c["kappa_s"] < 0 and c["N_phi"] > 0
    assert np.isclose(c["kappa_s"], -2 * 20 / 400 ** 2 / NM, rtol=1e-3)
    assert np.isclose(c["N_phi"] / c["N_s"], -c["kappa_s"] / c["kappa_phi"], rtol=1e-9)
    # bulge: hoop compression
    sb = S.axial_shell(z, gaussian(z, A=20 * NM), thk, eps0=1e-3, R0=100 * NM, elastic=EL)
    assert sb.at(0)["N_phi"] < 0 and sb.at(0)["e_ss"] < 1e-3


def test_displacement_compatibility_modulated():
    # u_rho = r e_pp exactly and u_z integrates e_ss along the meridian; for small strain the deformed meridian
    # length of a segment must equal (1 + e_ss) times the original one
    z = np.linspace(-300, 300, 6001) * NM
    R = gaussian(z, A=-30 * NM, B=100 * NM)
    st = S.axial_shell(z, R, 10 * NM, eps0=2e-3, R0=100 * NM, elastic=EL)
    u_rho, uz = S.displacements(st)
    r0, r1 = st.r, st.r + u_rho
    z1 = z + uz
    ds0 = np.hypot(np.diff(r0), np.diff(z))
    ds1 = np.hypot(np.diff(r1), np.diff(z1))
    e_num = ds1 / ds0 - 1
    e_mid = 0.5 * (st.e_ss[1:] + st.e_ss[:-1])
    assert np.allclose(e_num[50:-50], e_mid[50:-50], rtol=2e-3, atol=2e-7)


def test_mesh_strain_and_ovf_roundtrip():
    mesh = Mesh((64, 64, 8), (2 * NM, 2 * NM, 2 * NM))
    z = np.linspace(-20, 20, 81) * NM
    R = np.full_like(z, 50 * NM)
    st = S.axial_shell(z, R, 10 * NM, eps0=1e-3, elastic=EL)
    comps = S.tube_strain_on_mesh(mesh, st)
    rho, phi, Z = mesh.cylindrical()
    inside = (rho > 42 * NM) & (rho < 48 * NM)
    assert np.allclose(comps["ezz"][inside], 1e-3)
    assert np.allclose((comps["exx"] + comps["eyy"])[inside], -0.6e-3)
    assert np.allclose(comps["exy"][inside], 0, atol=1e-15)   # e_pp = e_nn: in-plane isotropic
    assert np.all(comps["ezz"][rho < 35 * NM] == 0)
    d = tmpdir("strain")
    S.write_strain_ovfs(d, comps, mesh.step)
    data, n, step = read_ovf(os.path.join(d, "ezz.ovf"))
    assert n == [64, 64, 8] and np.allclose(data[..., 0], comps["ezz"], atol=1e-10)


def test_bending_and_film_and_buckling():
    mesh = Mesh((64, 64, 4), (2 * NM, 2 * NM, 2 * NM))
    z = np.linspace(-10, 10, 41) * NM
    R = np.full_like(z, 50 * NM)
    c = S.bending_strain_on_mesh(mesh, z, R, 10 * NM, curvature=1e4, elastic=EL, mask=False)
    X, _, _ = mesh.grids()
    assert np.allclose(c["ezz"], -1e4 * X) and np.allclose(c["exx"] + c["eyy"] + c["ezz"], (1 - 0.6) * c["ezz"])
    cm = S.bending_strain_on_mesh(mesh, z, R, 10 * NM, moment=1e-12, elastic=EL, mask=False)
    kb = 1e-12 / (200e9 * np.pi * (45 * NM) ** 3 * 10 * NM)
    assert np.allclose(cm["ezz"], -kb * X)
    f = S.film_strain((1, 2, 3), 1e-3, "x", 0.3)
    assert np.allclose(f["exx"], 1e-3) and np.allclose(f["ezz"], -3e-4) and np.allclose(f["exy"], 0)
    s = S.buckling_stress(95 * NM, 10 * NM, EL)
    assert np.isclose(s, 200e9 * 10 / (95 * np.sqrt(3 * 0.91)))


def test_cli_axial_and_profile():
    d = tmpdir("strain_cli")
    prof = os.path.join(d, "p.txt")
    z = np.linspace(-40, 40, 321) * NM
    np.savetxt(prof, np.column_stack([z, gaussian(z, R0=40 * NM, A=-5 * NM, B=40 * NM)]))
    assert S.main(["axial", "--profile", prof, "--R0", "40", "--thk", "6", "--grid", "48", "48", "16",
                   "--cell", "2", "2", "2", "--eps0", "1e-3", "-o", os.path.join(d, "o")]) == 0
    for k in S.COMPONENTS:
        assert os.path.exists(os.path.join(d, "o", k + ".ovf"))
    assert S.main(["profile", "--profile", prof, "--R0", "40", "--thk", "6", "--eps0", "1e-3",
                   "-o", os.path.join(d, "def.txt")]) == 0
    zz, Rn = np.loadtxt(os.path.join(d, "def.txt")).T
    assert np.all(Rn[20:-20] < np.interp(zz[20:-20], z, gaussian(z, R0=40 * NM, A=-5 * NM, B=40 * NM)))


if __name__ == "__main__":
    run_all(globals())
