#!/usr/bin/env python3
"""Figura del skyrmion relajado en un nanotubo.

Uso: skyrmion_plot.py <run_dir> [<run_dir> ...] -o fig.png [--titles "a;b;c"]

Por cada corrida (fila):
  (1) corte x-z (y = 0) con la pared del tubo coloreada por m·n y flechas de m (mx, mz),
  (2) mapa desenrollado m·n(z, arco) promediado en el espesor, centrado en el skyrmion,
  (3) perfiles m·n a lo largo del eje (z) y del arco (R·φ) por el centro.
Necesita input.out/m_relaxed.ovf y input.out/normal.ovf (o mn_relaxed.ovf).
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from skyrmion_info import read_ovf  # noqa: E402


def load(run):
    out = os.path.join(run, "input.out")
    m, n, c = read_ovf(os.path.join(out, "m_relaxed.ovf"))
    if os.path.exists(os.path.join(out, "normal.ovf")):
        nn, _, _ = read_ovf(os.path.join(out, "normal.ovf"))
        mn = (m * nn).sum(-1)
    else:
        mn = read_ovf(os.path.join(out, "mn_relaxed.ovf"))[0][..., 0]
    inside = np.linalg.norm(m, axis=-1) > 0
    x = (np.arange(n[0]) - 0.5 * (n[0] - 1)) * c[0] * 1e9
    y = (np.arange(n[1]) - 0.5 * (n[1] - 1)) * c[1] * 1e9
    z = (np.arange(n[2]) - 0.5 * (n[2] - 1)) * c[2] * 1e9
    return m, mn, inside, x, y, z


def row(axs, run, title):
    m, mn, inside, x, y, z = load(run)
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    core = inside & (mn < 0)
    w = np.where(core, -mn, 0)
    if w.sum() > 0:
        phi = np.arctan2(Y, X)
        phi0 = np.angle((w * np.exp(1j * phi)).sum())
        z0 = (w * Z).sum() / w.sum()
    else:
        phi0, z0 = 0.0, 0.0
    # rotar para que el skyrmion quede en phi = 0
    phi = np.angle(np.exp(1j * (np.arctan2(Y, X) - phi0)))
    rho = np.hypot(X, Y)

    # (1) corte en el plano que contiene al skyrmion (phi = 0 y phi = pi): usamos celdas con |phi| < 1 celda
    ax = axs[0]
    zs = np.abs(Z[:, 0, 0] - z0) < 60
    sel = inside & (np.abs(np.sin(phi)) * rho < 0.6) & (np.cos(phi) > 0)
    zz, rr = Z[sel], rho[sel]
    near = np.abs(zz - z0) < 60
    sc = ax.scatter(zz[near], rr[near], c=mn[sel][near], cmap="RdBu_r", vmin=-1, vmax=1, s=6, marker="s", lw=0)
    # flechas: componente (m_z, m_rho) en el plano
    mr = (m[..., 0] * np.cos(phi + phi0) + m[..., 1] * np.sin(phi + phi0))[sel][near]
    mz = m[..., 2][sel][near]
    k = slice(None, None, 2)
    ax.quiver(zz[near][k], rr[near][k], mz[k], mr[k], scale=40, width=0.003, color="k", alpha=0.8)
    ax.set_xlabel("z (nm)"); ax.set_ylabel("ρ (nm)")
    ax.set_title(f"{title}\ncorte por el skyrmion (ρ exagerado ×2)", fontsize=9)
    ax.set_xlim(z0 - 40, z0 + 40)
    ax.set_ylim(rr[near].min() - 2, rr[near].max() + 2)
    ax.set_aspect(2.0)

    # (2) mapa desenrollado: promedio en el espesor por bins (z, arco)
    ax = axs[1]
    Rm = np.zeros(len(z))
    for i in range(len(z)):
        s = inside[i]
        Rm[i] = rho[i][s].mean() if s.any() else np.nan
    zb = z
    arc_edges = np.arange(-60, 61, 1.0)
    img = np.full((len(arc_edges) - 1, len(zb)), np.nan)
    for i in range(len(zb)):
        s = inside[i]
        if not s.any():
            continue
        arc = (phi[i] * Rm[i])[s]
        v = mn[i][s]
        h, _ = np.histogram(arc, arc_edges, weights=v)
        cnt, _ = np.histogram(arc, arc_edges)
        with np.errstate(invalid="ignore"):
            img[:, i] = h / cnt
    im = ax.imshow(img, origin="lower", aspect="equal", cmap="RdBu_r", vmin=-1, vmax=1,
                   extent=[zb[0] - 0.5, zb[-1] + 0.5, arc_edges[0], arc_edges[-1]])
    ax.set_xlim(z0 - 40, z0 + 40); ax.set_ylim(-40, 40)
    ax.set_xlabel("z (nm)"); ax.set_ylabel("arco R·φ (nm)")
    ax.set_title("m·n desenrollado (promedio en el espesor)", fontsize=9)

    # (3) perfiles por el centro
    ax = axs[2]
    iz0 = np.argmin(np.abs(zb - z0))
    ia0 = np.argmin(np.abs(0.5 * (arc_edges[1:] + arc_edges[:-1])))
    ac = 0.5 * (arc_edges[1:] + arc_edges[:-1])
    ax.plot(zb - z0, img[ia0, :], "-", label="a lo largo de z")
    ax.plot(ac, img[:, iz0], "--", label="a lo largo del arco")
    ax.axhline(0, color="0.6", lw=0.6)
    ax.set_xlim(-40, 40); ax.set_ylim(-1.05, 1.05)
    ax.set_xlabel("distancia al centro (nm)"); ax.set_ylabel("m·n")
    # radio m·n = 0
    def r0(prof, coord):
        s = np.where(np.diff(np.sign(np.nan_to_num(prof, nan=1.0))) != 0)[0]
        return coord[s] if len(s) else []
    rz = r0(img[ia0, :], zb - z0); ra = r0(img[:, iz0], ac)
    if len(rz) >= 2 and len(ra) >= 2:
        ax.set_title(f"diámetro (m·n=0): z {np.ptp(rz):.1f} nm, arco {np.ptp(ra):.1f} nm", fontsize=9)
    ax.legend(fontsize=7, loc="lower right")
    return sc


def main():
    p = argparse.ArgumentParser()
    p.add_argument("runs", nargs="+")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--titles", default=None)
    a = p.parse_args()
    titles = a.titles.split(";") if a.titles else [os.path.basename(r.rstrip("/")) for r in a.runs]
    fig, axs = plt.subplots(len(a.runs), 3, figsize=(13, 3.6 * len(a.runs)), squeeze=False,
                            gridspec_kw={"width_ratios": [1.1, 1.1, 1]})
    for r, t, ax in zip(a.runs, titles, axs):
        sc = row(ax, r, t)
    fig.subplots_adjust(hspace=0.55, wspace=0.35)
    fig.colorbar(sc, ax=axs[:, 1].ravel().tolist(), label="m·n", shrink=0.5, pad=0.02)
    fig.savefig(a.out, dpi=160, bbox_inches="tight")
    print("figura:", a.out)


if __name__ == "__main__":
    main()
