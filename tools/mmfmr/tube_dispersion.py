"""Spin-wave dispersion f(k, n) of nanotubes from mode maps A(r, f).

A tube along z is sampled on a Cartesian mesh. For every frequency f of ``ext_ModeMaps`` the complex amplitude
A(r, f) is averaged over the shell thickness in N_phi azimuthal bins, giving A(z, phi, f), and then Fourier
transformed along z and phi:

    C(k, n, f) = Σ_z Σ_phi w(z) A(z, phi, f) exp(+i (k z + n phi))

Sign convention. ``ext_ModeMaps`` stores A = (2/T) ∫ δq e^{-iω(t-t0)} dt, so δq = a cos(ωt - kz - nφ) (a wave
whose phase travels towards +z for k > 0 and turns towards +φ for n > 0) gives A = a e^{-i(kz + nφ)}, and the
projection above peaks at (+k, +n). So in this module k > 0 means propagation (phase velocity) towards +z and
n > 0 a pattern rotating in the +φ sense (counter-clockwise seen from +z), for f > 0.
If the source DFT uses e^{+iωt}, pass ``conj=True``.

Functions
---------
ring_average(values, X, Y, mask, nphi, rmin, rmax) -> A(z, phi)
tube_kn_spectrum(maps, z, nphi_axis...)            -> P(f, n, k) = |C|²
ridge(P, f, k)                                       -> f_peak(k) per k (parabolic interpolation)
asymmetry(k, fk)                                     -> Δf(k) = f(k) - f(-k) for k > 0

Command line (on the run directory with modemap_f*_re/_im.ovf of a tube along z):

    python -m mmfmr.tube_dispersion run.out --rmin 20e-9 --rmax 30e-9 --zmin -1e-6 --zmax 1e-6 \\
        --comp 2 --nmax 3 -o disp.npz
"""
from __future__ import annotations

import argparse
import sys

import numpy as np

__all__ = ["ring_average", "tube_kn_spectrum", "ridge", "asymmetry", "load_tube_maps"]


def ring_average(values, X, Y, mask, nphi, rmin=None, rmax=None):
    """Average a (complex) scalar field over the shell in nphi azimuthal bins, layer by layer.

    values, X, Y, mask: arrays (nz, ny, nx). Only cells with mask and rmin <= rho <= rmax are used.
    Returns (phi_centres, A (nz, nphi)); empty bins are filled by periodic linear interpolation in phi.
    """
    values = np.asarray(values)
    rho = np.hypot(X, Y)
    phi = np.arctan2(Y, X)
    sel = mask.copy()
    if rmin is not None:
        sel &= rho >= rmin
    if rmax is not None:
        sel &= rho <= rmax
    edges = np.linspace(-np.pi, np.pi, nphi + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    b = np.clip(np.digitize(phi, edges) - 1, 0, nphi - 1)
    nz = values.shape[0]
    out = np.zeros((nz, nphi), dtype=complex)
    for k in range(nz):
        s = sel[k]
        bb = b[k][s]
        v = values[k][s]
        cnt = np.bincount(bb, minlength=nphi)
        acc = np.bincount(bb, v.real, nphi) + 1j * np.bincount(bb, v.imag, nphi)
        good = cnt > 0
        if not good.any():
            continue
        row = np.zeros(nphi, complex)
        row[good] = acc[good] / cnt[good]
        if not good.all():
            xp = np.r_[centres[good] - 2 * np.pi, centres[good], centres[good] + 2 * np.pi]
            fp = np.tile(row[good], 3)
            row[~good] = np.interp(centres[~good], xp, fp.real) + 1j * np.interp(centres[~good], xp, fp.imag)
        out[k] = row
    return centres, out


def tube_kn_spectrum(maps, z, phi, window="hann", pad=4, nmax=None, conj=False):
    """P(f, n, k) = |Σ_z Σ_phi w(z) A e^{+i(kz + nφ)}|² from maps (nf, nz, nphi) on a uniform z grid.

    Returns (n_values, k (rad/m, ascending, centred on 0), P with shape (nf, len(n_values), nk)).
    """
    A = np.asarray(maps)
    if conj:
        A = np.conj(A)
    nf, nz, nphi = A.shape
    dz = z[1] - z[0]
    if window == "hann":
        w = np.hanning(nz)
    elif window in (None, "none"):
        w = np.ones(nz)
    else:
        raise ValueError("window must be 'hann' or 'none'")
    A = A * w[None, :, None]
    # azimuthal index: e^{+inφ} projection = nphi * ifft along phi (phi centres start at -pi + dphi/2)
    Cn = np.fft.ifft(A, axis=2) * nphi
    nvals = np.fft.fftfreq(nphi, 1.0 / nphi).astype(int)
    # correct for the phase origin phi0 = phi[0]: Σ A e^{in(φ0 + j dφ)} = e^{inφ0} Σ A e^{in j dφ}
    Cn = Cn * np.exp(1j * nvals * phi[0])[None, None, :]
    nfft = int(2 ** np.ceil(np.log2(pad * nz)))
    C = np.fft.ifft(Cn, n=nfft, axis=1) * nfft   # e^{+ikz} projection
    kk = 2 * np.pi * np.fft.fftfreq(nfft, dz)
    C = C * np.exp(1j * kk * z[0])[None, :, None]
    order_k = np.argsort(kk)
    order_n = np.argsort(nvals)
    P = np.abs(C[:, order_k][:, :, order_n]) ** 2      # (nf, nk, nn)
    P = np.transpose(P, (0, 2, 1))                       # (nf, nn, nk)
    nvals = nvals[order_n]
    kk = kk[order_k]
    if nmax is not None:
        s = np.abs(nvals) <= nmax
        P, nvals = P[:, s], nvals[s]
    return nvals, kk, P


def ridge(P, f, k, rel=0.02, fmin=None, fmax=None):
    """For each k, the frequency of maximum P(f, k) with parabolic interpolation in f.

    P: (nf, nk). Points whose peak is below rel·max(P) are NaN. Returns f_peak (nk,).
    """
    P = np.asarray(P, float)
    f = np.asarray(f, float)
    sel = np.ones(f.size, bool)
    if fmin is not None:
        sel &= f >= fmin
    if fmax is not None:
        sel &= f <= fmax
    idx = np.nonzero(sel)[0]
    Ps = P[idx]
    thr = rel * Ps.max()
    out = np.full(P.shape[1], np.nan)
    df = f[1] - f[0]
    for j in range(P.shape[1]):
        i = int(np.argmax(Ps[:, j]))
        if Ps[i, j] < thr:
            continue
        if 0 < i < len(idx) - 1:
            y0, y1, y2 = Ps[i - 1, j], Ps[i, j], Ps[i + 1, j]
            den = y0 - 2 * y1 + y2
            d = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        else:
            d = 0.0
        out[j] = f[idx[i]] + d * df
    return out


def asymmetry(k, fk):
    """Δf(k) = f(k) - f(-k) for the k > 0 values whose mirror -k is on the grid (k ascending, centred)."""
    k = np.asarray(k)
    fk = np.asarray(fk)
    kp = k[k > 0]
    out = np.full(kp.size, np.nan)
    for i, kv in enumerate(kp):
        j = np.argmin(np.abs(k + kv))
        if abs(k[j] + kv) < 1e-6 * abs(kv):
            out[i] = fk[k == kv][0] - fk[j]
    return kp, out


def load_tube_maps(run_dir, comp=2, rmin=None, rmax=None, zmin=None, zmax=None, nphi=None, pattern="*_re.ovf",
                   frame=None):
    """Read modemap pairs of a tube along z -> (f, z, phi, A (nf, nz, nphi)).

    comp: Cartesian component index (0, 1, 2), or 'rho' / 'phi' for the cylindrical components of a vector map.
    The quantity may be cropped (any mesh); coordinates are centred on the cropped mesh, so give rmin/rmax
    relative to the axis of the cropped box (crop symmetrically in x and y).
    """
    from .io import find_mode_pairs, read_ovf, Mesh
    pairs = find_mode_pairs(run_dir, pattern)
    if not pairs:
        raise FileNotFoundError(f"no mode maps '{pattern}' in {run_dir}")
    f = np.array([p[0] for p in pairs])
    d0, n, step = read_ovf(pairs[0][1])
    mesh = Mesh(tuple(n), tuple(step))
    X, Y, Z = mesh.grids()
    z = Z[:, 0, 0]
    zs = np.ones(z.size, bool)
    if zmin is not None:
        zs &= z >= zmin
    if zmax is not None:
        zs &= z <= zmax
    rho = np.hypot(X, Y)
    rho_max = rmax if rmax is not None else rho.max()
    if nphi is None:
        nphi = int(2 ** np.round(np.log2(2 * np.pi * rho_max / step[0])))
    out = []
    mask = None
    for _, fre, fim in pairs:
        re, _, _ = read_ovf(fre)
        im, _, _ = read_ovf(fim)
        a = re + 1j * im
        if comp in ("rho", "phi"):
            ph = np.arctan2(Y, X)
            if comp == "rho":
                v = a[..., 0] * np.cos(ph) + a[..., 1] * np.sin(ph)
            else:
                v = -a[..., 0] * np.sin(ph) + a[..., 1] * np.cos(ph)
        else:
            v = a[..., int(comp)] if a.shape[-1] > 1 else a[..., 0]
        if mask is None:   # magnetic cells: mumax3 writes exactly 0 outside the geometry
            mask = (np.abs(re).sum(-1) + np.abs(im).sum(-1)) > 0
            if rmin is not None or rmax is not None:
                mask = np.ones(X.shape, bool)
        phi, A = ring_average(v[zs], X[zs], Y[zs], mask[zs], nphi, rmin, rmax)
        out.append(A)
    return f, z[zs], phi, np.array(out)


def _main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m mmfmr.tube_dispersion",
                                 description="f(k, n) of a tube along z from ext_ModeMaps output")
    ap.add_argument("run_dir")
    ap.add_argument("--comp", default="2", help="0, 1, 2 (Cartesian), rho or phi")
    ap.add_argument("--rmin", type=float, default=None)
    ap.add_argument("--rmax", type=float, default=None)
    ap.add_argument("--zmin", type=float, default=None)
    ap.add_argument("--zmax", type=float, default=None)
    ap.add_argument("--nphi", type=int, default=None)
    ap.add_argument("--nmax", type=int, default=3)
    ap.add_argument("--pad", type=int, default=4)
    ap.add_argument("--pattern", default="*_re.ovf")
    ap.add_argument("-o", "--output", default="tube_dispersion.npz")
    a = ap.parse_args(argv)
    comp = a.comp if a.comp in ("rho", "phi") else int(a.comp)
    f, z, phi, A = load_tube_maps(a.run_dir, comp, a.rmin, a.rmax, a.zmin, a.zmax, a.nphi, a.pattern)
    n, k, P = tube_kn_spectrum(A, z, phi, pad=a.pad, nmax=a.nmax)
    ridges = {f"ridge_n{nv}": ridge(P[:, i], f, k) for i, nv in enumerate(n)}
    np.savez_compressed(a.output, f=f, k=k, n=n, P=P.astype(np.float32), **ridges)
    print(f"{a.output}: {f.size} frequencies, {k.size} k, n = {list(n)}")
    return 0


if __name__ == "__main__":
    sys.exit(_main())
