"""Oersted field of microwave antennas (stripline / microstrip, coplanar waveguide) on a mumax3 mesh.

Geometry and conventions
------------------------
The antenna lines run along **y**; spin waves are launched along **x**. The magnetic film occupies the mumax3
mesh (cell centres x_i = (i - (Nx-1)/2) dx, likewise z), with its top surface at z_top = Nz dz / 2. The
conductors sit above the film, their bottom face at z_top + gap. A current I flowing along +y in a conductor
of rectangular cross-section [x1, x2] x [z1, z2] with uniform current density J = I / ((x2-x1)(z2-z1)) produces
the two-dimensional field (Biot-Savart for infinitely long conductors)

    B_x(x, z) = mu0 J / (2 pi) ∫∫ (z - z') / ((x - x')² + (z - z')²) dx' dz'
    B_z(x, z) = -mu0 J / (2 pi) ∫∫ (x - x') / ((x - x')² + (z - z')²) dx' dz'

which is evaluated in closed form with the antiderivative
G(u, v) = u ln(u² + v²) / 2 - u + v atan(u / v) of v / (u² + v²) (the same closed form as the field of a
rectangular current bar / Karlqvist-type head field). Below a wide strip B_x -> -mu0 I / (2 w) (sheet limit);
far away B -> mu0 I / (2 pi r). With ``distribution="edge"`` the current of every conductor is redistributed
across its width as K(x) ∝ 1/sqrt(1 - (2x/w)²) (current crowding at the edges of a thin strip at microwave
frequencies) by splitting it into sub-strips.

Antennas
--------
* microstrip / stripline: one conductor of width w carrying I (return path far away).
* coplanar waveguide (CPW): signal line of width ws carrying +I between two ground lines of width wgnd,
  separated by gaps wg, each carrying -I/2.

The excitation spectrum of an antenna is the spatial Fourier transform of its field profile in the film,
rho(k) = ∫ h(x) e^{-ikx} dx (Qin et al., arXiv:1810.04973, Eq. 1-2 and Fig. 2). ``k_spectrum`` returns |rho(k)|
of B_x (in-plane, perpendicular to the lines) and B_z.

Use in mumax3
-------------
    B_ext = vector(0, B0, 0)                                 // bias along the lines: Damon-Eshbach
    B_ext.Add(LoadFile("antenna.ovf"), sin(2*pi*f*t))         // CW
    B_ext.Add(LoadFile("antenna.ovf"), sinc(2*pi*fc*(t-t0)))  // broadband pulse

Command line
------------
    python -m mmfmr.antenna cpw --ws 2e-6 --wg 1.6e-6 --wgnd 2e-6 --thick 120e-9 --gap 20e-9 \\
        --nx 8192 --dx 50e-9 --nz 1 --dz 40e-9 --peak 1e-3 -o antenna.ovf --spectrum antenna_k
"""
from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass

import numpy as np

MU0 = 4e-7 * np.pi

__all__ = ["Conductor", "microstrip", "cpw", "bar_field", "antenna_field", "field_on_mesh",
           "k_spectrum", "spectrum_peaks", "write_antenna_ovf"]


@dataclass
class Conductor:
    """Infinitely long conductor along y: centre x0, width w, thickness t (m), current I (A, along +y)."""
    x0: float
    w: float
    t: float
    current: float


def microstrip(w, t, current=1.0, x0=0.0):
    """Single stripline (microstrip antenna) of width w and thickness t centred at x0."""
    return [Conductor(x0, w, t, current)]


def cpw(ws, wg, wgnd, t, current=1.0, x0=0.0):
    """Coplanar waveguide: signal (+I) centred at x0, two grounds (-I/2 each) at distance wg from its edges."""
    off = ws / 2 + wg + wgnd / 2
    return [Conductor(x0 - off, wgnd, t, -current / 2), Conductor(x0, ws, t, current),
            Conductor(x0 + off, wgnd, t, -current / 2)]


def _G(u, v):
    """Antiderivative of v/(u²+v²) in u and v (both directions), regular at u = 0 or v = 0."""
    u = np.asarray(u, float)
    v = np.asarray(v, float)
    r2 = u * u + v * v
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(r2 > 0, np.log(np.where(r2 > 0, r2, 1.0)), 0.0)
        at = np.where(v != 0, np.arctan(u / np.where(v != 0, v, 1.0)), 0.0)
    return 0.5 * u * lg - u + v * at


def bar_field(x, z, x1, x2, z1, z2, current):
    """(B_x, B_z) in T of a rectangular bar [x1,x2]x[z1,z2] carrying ``current`` (A) along +y, uniform J.

    x, z: arrays (broadcast) of field points (m). Valid inside and outside the bar.
    """
    x = np.asarray(x, float)
    z = np.asarray(z, float)
    J = current / ((x2 - x1) * (z2 - z1))
    pref = MU0 * J / (2 * np.pi)
    # ∫_{x1}^{x2} dx' ∫_{z1}^{z2} dz' f(x - x', z - z') = Σ ± G(u, v) with u = x - x', v = z - z'
    bx = np.zeros(np.broadcast(x, z).shape)
    bz = np.zeros_like(bx)
    for xs, sx in ((x1, -1.0), (x2, 1.0)):
        for zs, sz in ((z1, -1.0), (z2, 1.0)):
            u = x - xs
            v = z - zs
            s = sx * sz   # d/dx' = -d/du, d/dz' = -d/dv: the two minus signs cancel
            bx += s * _G(u, v)
            bz += s * _G(v, u)
    return pref * bx, -pref * bz


def _edge_weights(n):
    """Fractions of the current in n equal sub-strips for K(x) ∝ 1/sqrt(1-(2x/w)²)."""
    e = np.linspace(-1.0, 1.0, n + 1)
    return np.diff(np.arcsin(e)) / np.pi


def antenna_field(x, z, conductors, z_bottom, distribution="uniform", n_sub=64):
    """Total (B_x, B_z) of a list of conductors whose bottom face is at height z_bottom (m)."""
    bx = np.zeros(np.broadcast(np.asarray(x, float), np.asarray(z, float)).shape)
    bz = np.zeros_like(bx)
    for c in conductors:
        z1, z2 = z_bottom, z_bottom + c.t
        if distribution == "uniform":
            parts = [(c.x0 - c.w / 2, c.x0 + c.w / 2, c.current)]
        elif distribution == "edge":
            e = np.linspace(c.x0 - c.w / 2, c.x0 + c.w / 2, n_sub + 1)
            parts = [(e[i], e[i + 1], c.current * wi) for i, wi in enumerate(_edge_weights(n_sub))]
        else:
            raise ValueError("distribution must be 'uniform' or 'edge'")
        for a, b, I in parts:
            fx, fz = bar_field(x, z, a, b, z1, z2, I)
            bx += fx
            bz += fz
    return bx, bz


def field_on_mesh(n, step, conductors, gap=0.0, distribution="uniform", peak=None, n_sub=64):
    """Antenna field at the cell centres of a mumax3 mesh -> array (nz, ny, nx, 3) in T.

    n = (nx, ny, nz), step = (dx, dy, dz). The film fills the mesh; the conductors' bottom face is ``gap`` above
    its top surface. The field does not depend on y. With ``peak`` the field is rescaled so that max|B_x| = peak
    (then the current only sets the shape); otherwise it is the field of the given currents.
    """
    nx, ny, nz = n
    dx, dy, dz = step
    x = (np.arange(nx) - 0.5 * (nx - 1)) * dx
    z = (np.arange(nz) - 0.5 * (nz - 1)) * dz
    z_top = 0.5 * nz * dz
    Z, X = np.meshgrid(z, x, indexing="ij")
    bx, bz = antenna_field(X, Z, conductors, z_top + gap, distribution, n_sub)
    if peak is not None:
        s = peak / np.abs(bx).max()
        bx, bz = bx * s, bz * s
    out = np.zeros((nz, ny, nx, 3))
    out[..., 0] = bx[:, None, :]
    out[..., 2] = bz[:, None, :]
    return out


def k_spectrum(x, b, pad=8):
    """|rho(k)| = |∫ b(x) e^{-ikx} dx| on k >= 0 (rad/m); b may be (..., nx), the last axis is x."""
    x = np.asarray(x, float)
    dx = x[1] - x[0]
    nfft = int(2 ** np.ceil(np.log2(pad * x.size)))
    rho = np.fft.rfft(np.asarray(b), n=nfft, axis=-1) * dx
    k = 2 * np.pi * np.fft.rfftfreq(nfft, dx)
    return k, np.abs(rho)


def spectrum_peaks(k, rho, rel=0.02, kmax=None):
    """Local maxima of |rho(k)| above rel·max, with parabolic interpolation -> list of (k, amplitude)."""
    a = np.asarray(rho, float)
    sel = np.ones_like(a, bool) if kmax is None else (k <= kmax)
    thr = rel * a[sel].max()
    out = []
    for i in range(1, a.size - 1):
        if not sel[i] or a[i] < thr or not (a[i] >= a[i - 1] and a[i] > a[i + 1]):
            continue
        y0, y1, y2 = a[i - 1], a[i], a[i + 1]
        den = y0 - 2 * y1 + y2
        d = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        out.append((k[i] + d * (k[1] - k[0]), y1 - 0.25 * (y0 - y2) * d))
    return out


def write_antenna_ovf(fname, field, step, title="B_antenna"):
    from .io import write_ovf
    write_ovf(fname, field, step, title=title, labels=["Bx", "By", "Bz"], units=["T", "T", "T"])


# --------------------------------------------------------------------------- CLI
def _main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m mmfmr.antenna",
                                 description="Write the Oersted field of a microstrip or CPW antenna as OVF")
    ap.add_argument("kind", choices=["microstrip", "cpw"])
    ap.add_argument("--ws", type=float, required=True, help="signal (or strip) width (m)")
    ap.add_argument("--wg", type=float, default=0.0, help="CPW gap (m)")
    ap.add_argument("--wgnd", type=float, default=None, help="CPW ground width (m); default = ws")
    ap.add_argument("--thick", type=float, default=100e-9, help="conductor thickness (m)")
    ap.add_argument("--gap", type=float, default=0.0, help="spacer between film top and conductor (m)")
    ap.add_argument("--x0", type=float, default=0.0, help="antenna centre (m, mumax3 centred coordinates)")
    ap.add_argument("--current", type=float, default=1e-3, help="current in the signal line (A)")
    ap.add_argument("--peak", type=float, default=None, help="rescale to max|Bx| = peak (T)")
    ap.add_argument("--edge", action="store_true", help="edge-crowded current distribution")
    ap.add_argument("--nx", type=int, required=True)
    ap.add_argument("--ny", type=int, default=1)
    ap.add_argument("--nz", type=int, default=1)
    ap.add_argument("--dx", type=float, required=True)
    ap.add_argument("--dy", type=float, default=None)
    ap.add_argument("--dz", type=float, required=True)
    ap.add_argument("-o", "--output", default="antenna.ovf")
    ap.add_argument("--spectrum", default=None, help="basename for the k-spectrum csv/json/png")
    a = ap.parse_args(argv)
    if a.kind == "microstrip":
        cond = microstrip(a.ws, a.thick, a.current, a.x0)
    else:
        cond = cpw(a.ws, a.wg, a.wgnd if a.wgnd else a.ws, a.thick, a.current, a.x0)
    step = (a.dx, a.dy if a.dy else a.dx, a.dz)
    fld = field_on_mesh((a.nx, a.ny, a.nz), step, cond, a.gap, "edge" if a.edge else "uniform", a.peak)
    write_antenna_ovf(a.output, fld, step)
    print(f"{a.output}: max|Bx| = {np.abs(fld[..., 0]).max():.4e} T, max|Bz| = {np.abs(fld[..., 2]).max():.4e} T")
    if a.spectrum:
        x = (np.arange(a.nx) - 0.5 * (a.nx - 1)) * a.dx
        bx = fld[:, 0, :, 0].mean(axis=0)
        bz = fld[:, 0, :, 2].mean(axis=0)
        k, rx = k_spectrum(x, bx)
        _, rz = k_spectrum(x, bz)
        pk = spectrum_peaks(k, rx, kmax=30e6)
        np.savetxt(a.spectrum + ".csv", np.c_[k * 1e-6, rx / rx.max(), rz / rx.max()], delimiter=",",
                   header="k_rad_per_um,rho_x_norm,rho_z_norm", comments="")
        with open(a.spectrum + ".json", "w") as fh:
            json.dump({"peaks_k_rad_per_um": [p[0] * 1e-6 for p in pk],
                       "peaks_rel_amplitude": [p[1] / rx.max() for p in pk]}, fh, indent=1)
        print("k-spectrum peaks (rad/um):", ", ".join(f"{p[0] * 1e-6:.3f}" for p in pk[:8]))
    return 0


if __name__ == "__main__":
    sys.exit(_main())
