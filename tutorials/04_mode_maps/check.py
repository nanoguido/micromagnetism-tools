"""Tutorial 04: mode maps around a skyrmion in a flat film.

Reads the mode maps written by ext_ModeMaps (modemap_f<f>GHz_re/_im.ovf) and the relaxed state, and makes
  localization.png : spectrum on the skyrmion (r < 2 r_sk) and far from it (r > 5 r_sk)
  n_spectrum.png   : weight of each azimuthal number n of δm_z around the skyrmion, against frequency
  maps.png         : amplitude and phase of δm_z for the main modes, with their dominant n
  modes.csv        : the modes found, with the weight of every n

Convention. ext_ModeMaps stores A(r, f) = (2/T) ∫ δm(r, t) e^{-iω(t - t0)} dt, so a signal a·cos(ωt + φ) gives
A = a·e^{iφ}. A pattern δm_z ∝ cos(ωt - nθ) turns counter-clockwise (CCW) for n > 0 and gives A ∝ e^{-inθ};
we therefore project on e^{+inθ}: c_n = <A(θ) e^{inθ}>_θ. n = 0 is breathing, n = +1 CCW and n = -1 CW gyration.

Usage: python check.py input.out [-o results]
"""
import argparse
import os
import sys

import numpy as np
from scipy.ndimage import map_coordinates

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))  # mag-tools: mmfmr
from mmfmr.io import read_ovf, find_mode_pairs  # noqa: E402
from mmfmr.spectrum import find_spectrum_peaks  # noqa: E402
from mmfmr.plot import _plt, style, save  # noqa: E402

NMAX = 4
F_KITTEL = 1.7595e11 / (2 * np.pi) * 0.5      # uniform mode of the film (see tutorial 03)


def ring_harmonics(a, x0, y0, step, radii, nmax=NMAX):
    """|c_n|² summed over rings (weighted by r) of a complex 2D map a[y, x]; returns weights for n = -nmax..nmax."""
    th = np.linspace(0, 2 * np.pi, 256, endpoint=False)
    w = np.zeros(2 * nmax + 1)
    ns = np.arange(-nmax, nmax + 1)
    for r in radii:
        xi = x0 + r * np.cos(th) / step
        yi = y0 + r * np.sin(th) / step
        v = map_coordinates(a.real, [yi, xi], order=1) + 1j * map_coordinates(a.imag, [yi, xi], order=1)
        c = np.array([np.mean(v * np.exp(1j * n * th)) for n in ns])
        w += r * np.abs(c) ** 2
    return ns, w


def nlabel(n):
    return "0" if n == 0 else f"{n:+d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_dir", help="the input.out folder written by mumax3")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()

    # --- ground state: skyrmion centre and radius (middle layer)
    m0, n, step = read_ovf(os.path.join(a.out_dir, "m_relaxed.ovf"))
    kz = n[2] // 2
    mz0 = m0[kz, :, :, 2]
    dx = step[0]
    core = mz0 < 0
    yy, xx = np.indices(mz0.shape)
    x0, y0 = xx[core].mean(), yy[core].mean()           # centre (cells)
    r_sk = np.sqrt(core.sum() * dx * dx / np.pi)
    rr = np.hypot(xx - x0, yy - y0) * dx
    near, far = rr < 2 * r_sk, rr > 5 * r_sk
    print(f"skyrmion: centre ({x0 * dx * 1e9:.1f}, {y0 * dx * 1e9:.1f}) nm, r_sk = {r_sk * 1e9:.1f} nm")

    # --- every mode map: local power and azimuthal weights
    pairs = find_mode_pairs(a.out_dir)
    print(f"{len(pairs)} mode maps, {pairs[0][0] * 1e-9:.1f} to {pairs[-1][0] * 1e-9:.1f} GHz")
    radii = np.linspace(0.5, 1.5, 6) * r_sk
    f = np.array([p[0] for p in pairs])
    p_near, p_far, W, keep = [], [], [], {}
    for fk, fre, fim in pairs:
        re_, _, _ = read_ovf(fre)
        im_, _, _ = read_ovf(fim)
        A = re_[kz] + 1j * im_[kz]                       # (ny, nx, 3) complex, middle layer
        pw = np.sum(np.abs(A) ** 2, axis=-1)
        p_near.append(pw[near].mean())
        p_far.append(pw[far].mean())
        ns, w = ring_harmonics(A[..., 2], x0, y0, dx, radii)
        W.append(w)
        keep[fk] = A[..., 2]
    p_near, p_far, W = map(np.array, (p_near, p_far, W))

    # --- modes localized on the skyrmion: peaks of the near-field power
    peaks = find_spectrum_peaks(f, p_near, fmin=0.5e9, fmax=f[-1], rel_prominence=0.02, fit=False)
    rows = []
    for p in peaks:
        k = int(np.argmin(np.abs(f - p.f0)))
        frac = W[k] / W[k].sum()
        loc = p_near[k] / max(p_far[k], 1e-300)
        rows.append((f[k], ns[np.argmax(frac)], frac, loc, p_near[k] / p_near.max()))
    rows = [r for r in rows if r[4] > 0.01]
    print("\n f (GHz)  dominant n  weight   near/far power   rel. height")
    for fk, nd, frac, loc, h in rows:
        print(f"  {fk * 1e-9:6.2f}      {nd:+d}       {frac.max():.2f}     {loc:10.1f}      {h:.3f}")
    with open(os.path.join(a.results, "modes.csv"), "w") as fh:
        fh.write("f_GHz,dominant_n,near_over_far," + ",".join(f"w_n{n:+d}" for n in ns) + "\n")
        for fk, nd, frac, loc, _ in rows:
            fh.write(f"{fk * 1e-9:.2f},{nd},{loc:.2f}," + ",".join(f"{x:.3f}" for x in frac) + "\n")

    with style():
        # localization spectrum
        fig, ax = plt.subplots(figsize=(5.2, 2.6))
        ax.semilogy(f * 1e-9, p_near / p_near.max(), color="C3", lw=1.2, label=r"on the skyrmion ($r < 2r_\mathrm{sk}$)")
        ax.semilogy(f * 1e-9, p_far / p_near.max(), color="0.4", lw=1.2, ls="--",
                    label=r"far from it ($r > 5r_\mathrm{sk}$)")
        ax.axvline(F_KITTEL * 1e-9, color="0.6", lw=0.6, ls=":")
        for fk, nd, *_ in rows:
            ax.annotate(f"n = {nlabel(nd)}", (fk * 1e-9, 1.3), ha="center", fontsize=6.5, color="C3")
        ax.set_xlabel("frequency (GHz)"); ax.set_ylabel(r"$\langle|\mathbf{A}|^2\rangle$ (normalized)")
        ax.set_ylim(1e-5, 4); ax.set_xlim(0, f[-1] * 1e-9)
        ax.legend(fontsize=7, loc="lower left")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "localization"))

        # azimutal spectrum
        fig, ax = plt.subplots(figsize=(5.2, 2.6))
        img = W.T / W.max()
        im = ax.imshow(np.log10(img + 1e-6), origin="lower", aspect="auto", cmap="magma", vmin=-4, vmax=0,
                       extent=[f[0] * 1e-9 - 0.1, f[-1] * 1e-9 + 0.1, ns[0] - 0.5, ns[-1] + 0.5])
        ax.set_xlabel("frequency (GHz)"); ax.set_ylabel("azimuthal number n")
        ax.set_yticks(ns)
        fig.colorbar(im, ax=ax, label=r"$\log_{10}\,|c_n|^2$ (normalized)")
        ax.axvline(F_KITTEL * 1e-9, color="w", lw=0.6, ls=":")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "n_spectrum"))

        # maps of the main modes
        sel = sorted(rows, key=lambda r: -r[4])[:4]
        sel = sorted(sel, key=lambda r: r[0])
        h = int(3 * r_sk / dx)
        i0, j0 = int(round(x0)), int(round(y0))
        ext = np.array([-h, h, -h, h]) * dx * 1e9
        fig, axs = plt.subplots(2, len(sel), figsize=(1.9 * len(sel), 3.9), squeeze=False)
        for c, (fk, nd, frac, loc, _) in enumerate(sel):
            Az = keep[fk][j0 - h:j0 + h, i0 - h:i0 + h]
            amp = np.abs(Az)
            ph = np.angle(Az * np.exp(-1j * np.angle(Az.flat[np.argmax(amp)])))
            ph = np.where(amp > 0.05 * amp.max(), ph, np.nan)
            axs[0, c].imshow(amp / amp.max(), origin="lower", extent=ext, cmap="magma", vmin=0, vmax=1)
            axs[1, c].imshow(ph, origin="lower", extent=ext, cmap="twilight", vmin=-np.pi, vmax=np.pi)
            for r in (0, 1):
                axs[r, c].contour(np.linspace(ext[0], ext[1], 2 * h), np.linspace(ext[2], ext[3], 2 * h),
                                  mz0[j0 - h:j0 + h, i0 - h:i0 + h], levels=[0], colors="w", linewidths=0.7)
                axs[r, c].set_xticks([]); axs[r, c].set_yticks([])
            axs[0, c].set_title(f"{fk * 1e-9:.1f} GHz, n = {nlabel(nd)}", fontsize=8)
        axs[0, 0].set_ylabel(r"$|A_z|$", fontsize=9)
        axs[1, 0].set_ylabel(r"phase of $A_z$", fontsize=9)
        fig.text(0.5, 0.01, rf"window $\pm 3 r_\mathrm{{sk}}$; white circle: $m_z = 0$ of the relaxed skyrmion",
                 ha="center", fontsize=7, color="0.3")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "maps"))
    print(f"\nresults in {a.results}/: localization.png, n_spectrum.png, maps.png, modes.csv")


if __name__ == "__main__":
    main()
