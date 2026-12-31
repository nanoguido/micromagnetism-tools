"""Analytic strain fields of (modulated) magnetic nanotubes for mumax3's magnetoelastic coupling.

The chain is  load (axial force F, end stress or a reference strain)  ->  membrane equilibrium of a thin shell of
revolution  ->  Hooke's law (isotropic E, nu, plane stress)  ->  strain tensor in the local frame (s, phi, n)  ->
rotation to Cartesian per cell  ->  the six OVF files exx ... eyz that mumax3 loads with
``exx.Add(LoadFile("exx.ovf"), 1)``.  The same strain also gives the displacement of the mid-surface and hence the
deformed radius profile R(z) + u_rho, so that "magnetostriction only" and "geometry change only" can be separated.

mumax3 is one-way here: the strain is prescribed and enters only through the magnetoelastic field
(engine/ext_magnetoelastic.go, cuda/magnetoelasticfield.cu); there is no elastic solver and no back-action of the
magnetization on the strain. The elasticity is solved analytically in this module (thin-shell membrane theory).

Conventions
-----------
* Geometry as in ``ext_ProfileTube``: the shell occupies R(z) - thk <= rho <= R(z) (thickness measured radially),
  R(z) is the OUTER radius. Mechanics uses the mid-surface radius r(z) = R(z) - thk/2 and the normal thickness
  h = thk cos(theta).
* Local frame (the same normal as ``ext_NormalFromProfile``), with tan(theta) = dR/dz:
      e_s   = ( sin(th) cos(phi),  sin(th) sin(phi),  cos(th))      meridian tangent (towards +z)
      e_phi = (-sin(phi),          cos(phi),          0      )      azimuthal tangent
      e_n   = ( cos(th) cos(phi),  cos(th) sin(phi), -sin(th))      outward normal
* Curvatures (positive for a convex outward surface such as a cylinder or the top of a bulge):
      kappa_s   = -R'' / (1 + R'^2)^(3/2)      (meridian)
      kappa_phi =  cos(th) / r                 (parallel circle)
* Membrane equilibrium of a shell of revolution without surface load, carrying an axial force F:
      N_s   = F / (2 pi r cos(th))            (axial equilibrium of the cut z = const)
      N_phi = -N_s kappa_s / kappa_phi        (normal equilibrium N_s kappa_s + N_phi kappa_phi = p_n = 0)
  (membrane theory of shells of revolution, N_s/r1 + N_phi/r2 = p_n; e.g. Timoshenko & Woinowsky-Krieger,
  Theory of Plates and Shells, ch. 14.)  Stresses sigma = N / h; Hooke (plane stress, sigma_nn = 0):
      e_ss = (s_s - nu s_phi)/E,  e_pp = (s_phi - nu s_s)/E,  e_nn = -nu (s_s + s_phi)/E,  e_sp = e_sn = e_pn = 0.
  For a straight tube this reduces to e_zz = eps, e_rr = e_pp = -nu eps with eps = F/(2 pi r thk E).
* Shear strain: TENSOR components eps_ij = (d_i u_j + d_j u_i)/2, NOT engineering strain gamma_ij = 2 eps_ij.
  This is what mumax3's kernel expects: B_x = -(2/Ms) [B1 m_x e_xx + B2 (m_y e_xy + m_z e_xz)], i.e. the field of
  the energy density  B1 sum_i e_ii m_i^2 + B2 sum_{i != j} e_ij m_i m_j.  With B1 = B2 = B (isotropic material)
  this is B m.eps.m, invariant under the rotation from the local frame.
  Note: the upstream energy routine (AddMagnetoelasticEnergyDensity) weights the B2 part with -B.M instead of
  -B.M/2, so Edens_mel/E_mel report twice the shear (B2) energy; the field and hence the dynamics are unaffected.
  See benchmarks/E1_magnetoelastic_kittel.
* Units: SI throughout (m, N, Pa). Arrays on the mumax3 mesh have shape (nz, ny, nx) as in ``mmfmr.io``.

Command line (lengths in nm, forces in N, stresses in Pa, Young's modulus in GPa)
------------
    python -m mmfmr.strain axial   --profile R.txt --thk 10 --grid 250 250 200 --cell 1 1 1 --force 1e-6 -o dir
    python -m mmfmr.strain axial   --R0 100 --profile R.txt ... --eps0 1e-3   (force that strains the cylinder R0)
    python -m mmfmr.strain bending --R0 100 --thk 10 ... --curvature 1e3      (or --moment M)
    python -m mmfmr.strain profile --profile R.txt --thk 10 --R0 100 --eps0 1e-3 -o deformed.txt
    python -m mmfmr.strain film    --grid 1 1 1 --cell 4 4 10 --eps 1e-3 --axis x -o dir
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass

import numpy as np

from .io import Mesh, read_profile, write_ovf

__all__ = [
    "COMPONENTS", "Elastic", "COBALT", "ShellState", "axial_shell", "force_from_eps0", "frame",
    "local_to_cartesian", "tensor", "tube_strain_on_mesh", "bending_strain_on_mesh", "film_strain",
    "shell_mask", "displacements", "deformed_profile", "write_strain_ovfs", "magnetoelastic_energy_density",
    "magnetoelastic_field", "buckling_stress",
]

COMPONENTS = ("exx", "eyy", "ezz", "exy", "exz", "eyz")
_IJ = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
NM = 1e-9


@dataclass(frozen=True)
class Elastic:
    """Isotropic elastic constants of the shell."""
    E: float = 209e9    # Young's modulus (Pa)
    nu: float = 0.31    # Poisson ratio

    @property
    def G(self):
        return self.E / (2 * (1 + self.nu))


COBALT = Elastic(209e9, 0.31)   # polycrystalline Co (handbook values)


# --------------------------------------------------------------------------- frames and rotations
def frame(theta, phi):
    """Unit vectors e_s, e_phi, e_n (each shape (..., 3)) for slope angle theta and azimuth phi."""
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    st, ct, sp, cp = np.sin(theta), np.cos(theta), np.sin(phi), np.cos(phi)
    es = np.stack([st * cp, st * sp, ct], -1)
    ep = np.stack([-sp, cp, np.zeros_like(cp)], -1)
    en = np.stack([ct * cp, ct * sp, -st], -1)
    return es, ep, en


def local_to_cartesian(e_ss, e_pp, e_nn, theta, phi, e_sp=0.0, e_sn=0.0, e_pn=0.0):
    """Rotates a strain tensor given in the local frame (s, phi, n) to Cartesian tensor components.

    eps_cart = sum_ab eps_ab e_a e_b^T. Returns a dict exx ... eyz (tensor shear). Inputs broadcast together.
    """
    basis = frame(theta, phi)
    shape = basis[0].shape[:-1]
    loc = {(0, 0): e_ss, (1, 1): e_pp, (2, 2): e_nn, (0, 1): e_sp, (0, 2): e_sn, (1, 2): e_pn}
    out = {}
    for name, (i, j) in zip(COMPONENTS, _IJ):
        acc = np.zeros(shape)
        for (a, b), v in loc.items():
            v = np.asarray(v, float)
            if not np.any(v):
                continue
            term = basis[a][..., i] * basis[b][..., j]
            if a != b:
                term = term + basis[b][..., i] * basis[a][..., j]
            acc = acc + v * term
        out[name] = acc
    return out


def tensor(comps):
    """Dict of six components -> array (..., 3, 3)."""
    xx, yy, zz, xy, xz, yz = np.broadcast_arrays(*(np.asarray(comps[k], float) for k in COMPONENTS))
    return np.stack([np.stack([xx, xy, xz], -1), np.stack([xy, yy, yz], -1), np.stack([xz, yz, zz], -1)], -2)


# --------------------------------------------------------------------------- shell mechanics
@dataclass
class ShellState:
    """Membrane state along the profile (all arrays sampled at z)."""
    z: np.ndarray
    R: np.ndarray          # outer radius (profile)
    r: np.ndarray          # mid-surface radius R - thk/2
    theta: np.ndarray      # slope angle, tan(theta) = dR/dz
    kappa_s: np.ndarray    # meridian curvature (1/m)
    kappa_phi: np.ndarray  # parallel-circle curvature cos(theta)/r (1/m)
    N_s: np.ndarray        # meridional stress resultant (N/m)
    N_phi: np.ndarray      # hoop stress resultant (N/m)
    sig_s: np.ndarray      # meridional stress (Pa)
    sig_phi: np.ndarray    # hoop stress (Pa)
    e_ss: np.ndarray
    e_pp: np.ndarray
    e_nn: np.ndarray
    force: float
    thk: float
    elastic: Elastic

    def at(self, z0=0.0):
        """Values at z0 (linear interpolation) as a dict."""
        keys = ("R", "r", "theta", "kappa_s", "kappa_phi", "N_s", "N_phi", "sig_s", "sig_phi", "e_ss", "e_pp",
                "e_nn")
        return {k: float(np.interp(z0, self.z, getattr(self, k))) for k in keys}

    def summary(self):
        d = {"force_N": self.force, "thk_m": self.thk, "E_Pa": self.elastic.E, "nu": self.elastic.nu}
        d.update({k + "_z0": v for k, v in self.at(0.0).items()})
        d.update(e_ss_min=float(self.e_ss.min()), e_ss_max=float(self.e_ss.max()))
        return d


def _derivatives(z, R):
    d1 = np.gradient(R, z, edge_order=2)
    d2 = np.gradient(d1, z, edge_order=2)
    return d1, d2


def force_from_eps0(eps0, R0, thk, elastic=COBALT):
    """Axial force that strains a straight tube of outer radius R0 by eps0 (membrane, sigma_phi = 0)."""
    return eps0 * elastic.E * 2 * np.pi * (R0 - thk / 2) * thk


def axial_shell(z, R, thk, force=None, stress=None, eps0=None, R0=None, elastic=COBALT):
    """Membrane strain of a shell of revolution with outer radius R(z) under an axial force.

    Give exactly one load: ``force`` (N, > 0 tension), ``stress`` (Pa, axial stress of the reference cylinder R0)
    or ``eps0`` (axial strain of the reference cylinder R0; R0 defaults to the profile's first radius).
    """
    z, R = np.asarray(z, float), np.asarray(R, float)
    if R0 is None:
        R0 = float(R[0])
    if sum(v is not None for v in (force, stress, eps0)) != 1:
        raise ValueError("give exactly one of force, stress, eps0")
    if eps0 is not None:
        force = force_from_eps0(eps0, R0, thk, elastic)
    elif stress is not None:
        force = stress * 2 * np.pi * (R0 - thk / 2) * thk
    d1, d2 = _derivatives(z, R)
    theta = np.arctan(d1)
    r = R - thk / 2
    kappa_s = -d2 / (1 + d1 ** 2) ** 1.5
    kappa_phi = np.cos(theta) / r
    N_s = force / (2 * np.pi * r * np.cos(theta))
    N_phi = -N_s * kappa_s / kappa_phi
    h = thk * np.cos(theta)
    sig_s, sig_phi = N_s / h, N_phi / h
    E, nu = elastic.E, elastic.nu
    e_ss = (sig_s - nu * sig_phi) / E
    e_pp = (sig_phi - nu * sig_s) / E
    e_nn = -nu * (sig_s + sig_phi) / E
    return ShellState(z, R, r, theta, kappa_s, kappa_phi, N_s, N_phi, sig_s, sig_phi, e_ss, e_pp, e_nn,
                      float(force), float(thk), elastic)


def displacements(st: ShellState):
    """Mid-surface displacement (u_rho, u_z) of an axisymmetric shell from its membrane strains.

    u_rho = r e_pp (exact for axisymmetric deformation); u_z from e_ss = t.du/ds with ds = dz/cos(theta):
        du_z/dz = (e_ss - sin(th) cos(th) du_rho/dz) / cos(th)^2,   u_z(z = 0) = 0.
    """
    u_rho = st.r * st.e_pp
    du_rho = np.gradient(u_rho, st.z, edge_order=2)
    c, s = np.cos(st.theta), np.sin(st.theta)
    duz = (st.e_ss - s * c * du_rho) / c ** 2
    uz = np.concatenate([[0.0], np.cumsum(0.5 * (duz[1:] + duz[:-1]) * np.diff(st.z))])
    uz -= np.interp(0.0, st.z, uz)
    return u_rho, uz


def deformed_profile(st: ShellState, through_thickness=True):
    """Deformed OUTER radius profile resampled on the original z grid: returns (z, R_new).

    The outer surface moves radially by u_rho(mid) + (thk/2) e_nn cos(theta) (the second term, the thickness
    change, is optional) and axially by u_z. The mesh and the profile range stay fixed (the end displacement of
    a window is lost; for strains of 1e-3 it is < 0.1 nm over 100 nm).
    """
    u_rho, uz = displacements(st)
    R_out = st.R + u_rho + (0.5 * st.thk * st.e_nn * np.cos(st.theta) if through_thickness else 0.0)
    z_new = st.z + uz
    return st.z.copy(), np.interp(st.z, z_new, R_out)


def buckling_stress(R, thk, elastic=COBALT):
    """Classical axial buckling stress of a thin cylindrical shell, sigma_cr = E h / (R sqrt(3 (1 - nu^2))).

    Upper bound: real shells buckle at a fraction (knock-down factor ~0.2-0.6) of it because of imperfections.
    R is the mid-surface radius.
    """
    return elastic.E * thk / (R * np.sqrt(3 * (1 - elastic.nu ** 2)))


# --------------------------------------------------------------------------- on the mumax3 mesh
def shell_mask(mesh: Mesh, z, R, thk, margin=1.0):
    """Cells with R - thk - margin*dx <= rho <= R + margin*dx (covers the EdgeSmooth boundary cells)."""
    rho, _, Z = mesh.cylindrical()
    Rz = np.interp(Z, z, R)
    pad = margin * max(mesh.step[0], mesh.step[1])
    return (rho >= Rz - thk - pad) & (rho <= Rz + pad)


def tube_strain_on_mesh(mesh: Mesh, st: ShellState, mask=True, margin=1.0):
    """Cartesian strain of the shell state on every cell of the mesh (zero outside the shell if mask).

    The membrane strain is uniform through the thickness; z outside the profile range takes the end values.
    """
    _, phi, Z = mesh.cylindrical()
    interp = lambda a: np.interp(Z, st.z, a)  # noqa: E731
    comps = local_to_cartesian(interp(st.e_ss), interp(st.e_pp), interp(st.e_nn), interp(st.theta), phi)
    if mask:
        m = shell_mask(mesh, st.z, st.R, st.thk, margin)
        for k in comps:
            comps[k] = np.where(m, comps[k], 0.0)
    return comps


def bending_strain_on_mesh(mesh: Mesh, z, R, thk, curvature=None, moment=None, elastic=COBALT, mask=True,
                           margin=1.0):
    """Pure bending about the y axis (Euler-Bernoulli): e_zz = -kappa_b x, e_xx = e_yy = nu kappa_b x.

    ``curvature`` kappa_b (1/m) is uniform, or ``moment`` M (N m) gives kappa_b(z) = M / (E I(z)) with the thin-tube
    second moment I = pi r^3 thk (r = mid-surface radius), so that a neck bends more. The modulation slope is
    neglected (straight-beam formula), valid for |R'| << 1. Returns the Cartesian dict. (Uniaxial stress
    sigma_zz: the transverse strains are -nu e_zz in every direction, so the tensor is diagonal in Cartesian axes.)
    """
    if (curvature is None) == (moment is None):
        raise ValueError("give exactly one of curvature, moment")
    X, _, Z = mesh.grids()
    if moment is not None:
        r = np.interp(Z, z, np.asarray(R) - thk / 2)
        kb = moment / (elastic.E * np.pi * r ** 3 * thk)
    else:
        kb = np.full(X.shape, float(curvature))
    ezz = -kb * X
    zero = np.zeros_like(X)
    comps = dict(exx=-elastic.nu * ezz, eyy=-elastic.nu * ezz, ezz=ezz, exy=zero, exz=zero.copy(),
                 eyz=zero.copy())
    if mask:
        m = shell_mask(mesh, z, R, thk, margin)
        for k in comps:
            comps[k] = np.where(m, comps[k], 0.0)
    return comps


def film_strain(shape, eps, axis="x", nu=COBALT.nu):
    """Uniform strain of a film under uniaxial in-plane stress along ``axis`` (the film normal is stress free):
    e_aa = eps, the two other diagonal components -nu eps (the local state of an axially loaded straight tube)."""
    comps = {k: np.zeros(shape) for k in COMPONENTS}
    for c in "xyz":
        comps["e" + c + c] = np.full(shape, eps if c == axis else -nu * eps)
    return comps


def write_strain_ovfs(outdir, comps, step, prefix=""):
    os.makedirs(outdir, exist_ok=True)
    paths = []
    for k in COMPONENTS:
        p = os.path.join(outdir, f"{prefix}{k}.ovf")
        write_ovf(p, comps[k], step, title=k, labels=[k], units=["1"])
        paths.append(p)
    return paths


# --------------------------------------------------------------------------- reference formulas (checks)
def magnetoelastic_energy_density(m, comps, B1, B2):
    """Energy density consistent with mumax3's field: B1 sum e_ii m_i^2 + B2 sum_{i!=j} e_ij m_i m_j (J/m^3)."""
    mx, my, mz = m[..., 0], m[..., 1], m[..., 2]
    c = {k: np.asarray(v, float) for k, v in comps.items()}
    return (B1 * (c["exx"] * mx ** 2 + c["eyy"] * my ** 2 + c["ezz"] * mz ** 2)
            + 2 * B2 * (c["exy"] * mx * my + c["exz"] * mx * mz + c["eyz"] * my * mz))


def magnetoelastic_field(m, comps, B1, B2, Ms):
    """B_mel (T) of mumax3's kernel (cuda/magnetoelasticfield.cu)."""
    mx, my, mz = m[..., 0], m[..., 1], m[..., 2]
    c = {k: np.asarray(v, float) for k, v in comps.items()}
    bx = -2 / Ms * (B1 * mx * c["exx"] + B2 * (my * c["exy"] + mz * c["exz"]))
    by = -2 / Ms * (B1 * my * c["eyy"] + B2 * (mx * c["exy"] + mz * c["eyz"]))
    bz = -2 / Ms * (B1 * mz * c["ezz"] + B2 * (mx * c["exz"] + my * c["eyz"]))
    return np.stack([bx, by, bz], -1)


# --------------------------------------------------------------------------- CLI
def _mesh(a):
    return Mesh(tuple(a.grid), tuple(c * NM for c in a.cell))


def _profile(a, mesh=None):
    if a.profile:
        return read_profile(a.profile)
    if a.R0 is None:
        raise SystemExit("give --profile or --R0")
    half = (0.5 * mesh.n[2] * mesh.step[2] + 2 * mesh.step[2]) if mesh is not None else 1e-6
    z = np.linspace(-half, half, 2001)
    return z, np.full_like(z, a.R0 * NM)


def _elastic(a):
    return Elastic(a.E_GPa * 1e9, a.nu)


def _load(a, z, R, thk):
    R0 = a.R0 * NM if a.R0 is not None else None
    return axial_shell(z, R, thk, force=a.force, stress=a.stress, eps0=a.eps0, R0=R0, elastic=_elastic(a))


def main(argv=None):
    p = argparse.ArgumentParser(prog="python -m mmfmr.strain", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def geom(sp, mesh=True):
        sp.add_argument("--profile", help="z R profile file (m), as for ext_ProfileTube")
        sp.add_argument("--R0", type=float, help="outer radius of a straight tube, or reference radius (nm)")
        sp.add_argument("--thk", type=float, required=True, help="radial shell thickness (nm)")
        sp.add_argument("--E-GPa", type=float, default=COBALT.E / 1e9, help="Young's modulus (GPa), default Co")
        sp.add_argument("--nu", type=float, default=COBALT.nu, help="Poisson ratio, default Co")
        if mesh:
            sp.add_argument("--grid", type=int, nargs=3, required=True, metavar=("NX", "NY", "NZ"))
            sp.add_argument("--cell", type=float, nargs=3, required=True, metavar=("DX", "DY", "DZ"), help="nm")
            sp.add_argument("--no-mask", action="store_true", help="strain also outside the shell")
            sp.add_argument("--prefix", default="")

    def load(sp):
        g = sp.add_mutually_exclusive_group(required=True)
        g.add_argument("--force", type=float, help="axial force (N), > 0 tension")
        g.add_argument("--stress", type=float, help="axial stress of the reference cylinder R0 (Pa)")
        g.add_argument("--eps0", type=float, help="axial strain of the reference cylinder R0 (e.g. 1e-3)")

    a1 = sub.add_parser("axial", help="axial force on a (modulated) tube -> six strain OVFs")
    geom(a1)
    load(a1)
    a1.add_argument("-o", "--outdir", required=True)
    a2 = sub.add_parser("bending", help="pure bending about y -> six strain OVFs")
    geom(a2)
    g = a2.add_mutually_exclusive_group(required=True)
    g.add_argument("--curvature", type=float, help="bending curvature (1/m)")
    g.add_argument("--moment", type=float, help="bending moment (N m)")
    a2.add_argument("-o", "--outdir", required=True)
    a3 = sub.add_parser("profile", help="deformed outer-radius profile under an axial force")
    geom(a3, mesh=False)
    load(a3)
    a3.add_argument("--no-thickness", action="store_true", help="ignore the thickness change e_nn")
    a3.add_argument("-o", "--out", required=True)
    a4 = sub.add_parser("film", help="uniform film strain (uniaxial in-plane stress)")
    a4.add_argument("--grid", type=int, nargs=3, required=True)
    a4.add_argument("--cell", type=float, nargs=3, required=True, help="nm")
    a4.add_argument("--eps", type=float, required=True)
    a4.add_argument("--axis", default="x", choices="xyz")
    a4.add_argument("--nu", type=float, default=COBALT.nu)
    a4.add_argument("-o", "--outdir", required=True)

    a = p.parse_args(argv)
    cmdline = " ".join(sys.argv[1:] if argv is None else argv)
    if a.cmd == "film":
        mesh = _mesh(a)
        comps = film_strain(mesh.n[::-1], a.eps, a.axis, a.nu)
        write_strain_ovfs(a.outdir, comps, mesh.step)
        print(f"wrote {a.outdir}/e??.ovf: e_{a.axis}{a.axis} = {a.eps:g}, others {-a.nu * a.eps:g}")
        return 0
    thk = a.thk * NM
    if a.cmd == "profile":
        z, R = _profile(a)
        st = _load(a, z, R, thk)
        zn, Rn = deformed_profile(st, through_thickness=not a.no_thickness)
        hdr = f"deformed profile: python -m mmfmr.strain {cmdline}\n{json.dumps(st.summary())}\nz(m) R(m)"
        np.savetxt(a.out, np.column_stack([zn, Rn]), header=hdr)
        u_rho, uz = displacements(st)
        print(f"force {st.force:.4g} N; e_ss(z=0) = {st.at(0)['e_ss']:.4e}; max|u_rho| = {abs(u_rho).max() * 1e12:.2f}"
              f" pm, max|R_new - R| = {abs(Rn - R).max() * 1e12:.2f} pm, u_z range = {np.ptp(uz) * 1e12:.2f} pm"
              f" -> {a.out}")
        return 0
    mesh = _mesh(a)
    z, R = _profile(a, mesh)
    if a.cmd == "axial":
        st = _load(a, z, R, thk)
        comps = tube_strain_on_mesh(mesh, st, mask=not a.no_mask)
        info = st.summary()
        info["sigma_buckling_classical_Pa_at_z0"] = float(buckling_stress(st.at(0)["r"], thk, st.elastic))
    else:
        comps = bending_strain_on_mesh(mesh, z, R, thk, curvature=a.curvature, moment=a.moment,
                                       elastic=_elastic(a), mask=not a.no_mask)
        info = dict(curvature=a.curvature, moment=a.moment)
    write_strain_ovfs(a.outdir, comps, mesh.step, a.prefix)
    info.update(cmd=cmdline, max_abs={k: float(np.abs(v).max()) for k, v in comps.items()})
    with open(os.path.join(a.outdir, f"{a.prefix}strain_info.json"), "w") as f:
        json.dump(info, f, indent=1)
    print(json.dumps(info, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
