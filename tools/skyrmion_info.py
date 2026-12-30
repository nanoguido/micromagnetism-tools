#!/usr/bin/env python3
"""Locates a skyrmion on a nanotube from mn = m·n (mumax3 OVF2).

Usage: skyrmion_info.py <run_dir>/input.out/mn_relaxed.ovf [more files...]

Core = cells with m·n < 0. Reports the number of core cells, the centre (z, φ),
the axial and azimuthal extent (standard deviation, in nm and nm of arc) and min(m·n).
"""
import sys

import numpy as np


def read_ovf(fname):
    hdr = {}
    with open(fname, "rb") as f:
        while True:
            line = f.readline().decode("latin-1").strip()
            if line.startswith("# Begin: Data"):
                fmt = line.split("Data")[1].strip()
                break
            if line.startswith("#") and ":" in line:
                k, v = line[1:].split(":", 1)
                hdr[k.strip().lower()] = v.strip()
        n = [int(hdr[k]) for k in ("xnodes", "ynodes", "znodes")]
        dim = int(hdr.get("valuedim", 1))
        cnt = n[0] * n[1] * n[2] * dim
        if fmt.startswith("Binary 4"):
            check = np.frombuffer(f.read(4), "<f4")[0]
            assert abs(check - 1234567.0) < 1e-3, "OVF binary4 check value"
            data = np.frombuffer(f.read(4 * cnt), "<f4")
        elif fmt.startswith("Binary 8"):
            np.frombuffer(f.read(8), "<f8")
            data = np.frombuffer(f.read(8 * cnt), "<f8")
        else:
            data = np.loadtxt(f, max_rows=n[0] * n[1] * n[2]).ravel()
    data = data.reshape(n[2], n[1], n[0], dim)  # z, y, x, comp
    step = [float(hdr[k]) for k in ("xstepsize", "ystepsize", "zstepsize")]
    return data, n, step


def info(fname):
    mn, n, c = read_ovf(fname)
    mn = mn[..., 0]
    # centred coordinates, as in mumax3
    x = (np.arange(n[0]) - 0.5 * (n[0] - 1)) * c[0]
    y = (np.arange(n[1]) - 0.5 * (n[1] - 1)) * c[1]
    z = (np.arange(n[2]) - 0.5 * (n[2] - 1)) * c[2]
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    core = mn < -0.0  # cells outside the geometry have m = 0 -> mn = 0
    N = int(core.sum())
    if N == 0:
        return f"{fname}: no skyrmion (no cell with m·n < 0)"
    phi = np.arctan2(Y[core], X[core])
    w = -mn[core]
    phi0 = np.angle(np.sum(w * np.exp(1j * phi)))
    dphi = np.angle(np.exp(1j * (phi - phi0)))
    rho = np.hypot(X[core], Y[core])
    zc = np.sum(w * Z[core]) / w.sum()
    sz = np.sqrt(np.sum(w * (Z[core] - zc) ** 2) / w.sum())
    sarc = np.sqrt(np.sum(w * (rho * dphi) ** 2) / w.sum())
    return (f"{fname}:\n  core cells {N},  min(m·n) {mn.min():+.3f}\n"
            f"  centre z = {zc * 1e9:+.2f} nm, φ = {np.degrees(phi0):+.1f}°, mean ρ = {rho.mean() * 1e9:.1f} nm\n"
            f"  axial width σz = {sz * 1e9:.2f} nm, azimuthal width σarc = {sarc * 1e9:.2f} nm, ratio {sz / sarc:.3f}")


if __name__ == "__main__":
    for f in sys.argv[1:]:
        print(info(f))
