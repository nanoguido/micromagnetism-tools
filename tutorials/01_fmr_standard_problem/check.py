"""Tutorial 01: FMR standard problem (Baker et al. 2017).

Reads the output of input.mx3 and makes
  spectrum.png : power spectrum of m_y with the two methods of the paper
                 (1: FFT of the spatially averaged <m_y>(t); 2: mean over cells of |A_y(r, f)|²)
  profiles.png : amplitude and phase of m_y at the two resonances (the "mode profiles")
  peaks.csv    : peak frequencies, widths and quality factors
and compares the peaks with the paper (8.25 and 11.25 GHz).

Usage: python check.py <input.out> [-o results]
"""
import argparse
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))  # mag-tools: mmfmr
from mmfmr.io import read_table, read_ovf, find_mode_pairs  # noqa: E402
from mmfmr.spectrum import psd, find_spectrum_peaks  # noqa: E402
from mmfmr.plot import _plt, style, save  # noqa: E402

REFERENCE = {"bulk": 8.25e9, "edge": 11.25e9}   # Baker et al. (2017), OOMMF, Δf = 0.05 GHz
TOL = 0.1e9                                      # two frequency bins


def mode_map(re_file, im_file, comp=1):
    """Complex amplitude A(x, y) of one component, averaged over the z layers."""
    re, n, step = read_ovf(re_file)
    im, _, _ = read_ovf(im_file)
    a = (re[..., comp] + 1j * im[..., comp]).mean(axis=0)   # (ny, nx)
    return a, n, step


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_dir", help="the input.out folder written by mumax3")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()

    # --- method 1: spectrum of the spatially averaged signal <m_y>(t) from table.txt
    tab = read_table(os.path.join(a.out_dir, "table.txt"))
    sp = psd(tab["t"], tab["my"], window="none")
    f1, p1 = sp.f, sp.quantity()
    peaks = find_spectrum_peaks(f1, p1, fmin=1e9, fmax=20e9, rel_prominence=0.01)

    # --- method 2: per-cell spectrum from the mode maps written by ext_ModeMaps
    pairs = find_mode_pairs(a.out_dir)          # [(f, re_file, im_file), ...] sorted by f
    f2 = np.array([p[0] for p in pairs])
    p2 = np.array([np.mean(np.abs(mode_map(r, i)[0]) ** 2) for _, r, i in pairs])

    # --- comparison with the paper
    rows, ok = [], True
    print("mode   reference   this run    FWHM      Q")
    for name, fref in REFERENCE.items():
        p = min(peaks, key=lambda q: abs(q.f0 - fref))
        good = abs(p.f0 - fref) <= TOL
        ok &= good
        rows.append((name, fref, p.f0, p.fwhm, p.q_factor))
        print(f"{name:5s}  {fref * 1e-9:6.2f} GHz  {p.f0 * 1e-9:6.3f} GHz  {p.fwhm * 1e-9:5.3f} GHz  {p.q_factor:5.1f}"
              f"   {'OK' if good else 'FAIL'}")
    with open(os.path.join(a.results, "peaks.csv"), "w") as fh:
        fh.write("mode,f_ref_GHz,f0_GHz,fwhm_GHz,Q\n")
        for r in rows:
            fh.write(f"{r[0]},{r[1] * 1e-9:.3f},{r[2] * 1e-9:.4f},{r[3] * 1e-9:.4f},{r[4]:.1f}\n")

    with style():
        # spectrum: both methods, normalized to their maximum
        fig, ax = plt.subplots(figsize=(3.4, 2.4))
        sel = (f1 > 1e9) & (f1 < 16e9)
        ax.semilogy(f1[sel] * 1e-9, p1[sel] / p1[sel].max(), lw=1, label=r"method 1: FFT of $\langle m_y\rangle(t)$")
        sel2 = (f2 > 1e9) & (f2 < 16e9)
        ax.semilogy(f2[sel2] * 1e-9, p2[sel2] / p2[sel2].max(), lw=1, ls="--",
                    label=r"method 2: $\langle |A_y(\mathbf{r},f)|^2\rangle$ (mode maps)")
        for fref in REFERENCE.values():
            ax.axvline(fref * 1e-9, color="0.6", lw=0.6, zorder=0)
        ax.set_xlabel("frequency (GHz)")
        ax.set_ylabel("power (normalized)")
        ax.set_ylim(1e-5, 2)
        ax.legend(frameon=False, fontsize=6.5, loc="lower left")
        save(fig, os.path.join(a.results, "spectrum"))

        # mode profiles at the two resonances: |A_y| and arg(A_y)
        fig, axes = plt.subplots(2, 2, figsize=(3.6, 3.4), constrained_layout=True)
        for col, (name, fref) in enumerate(REFERENCE.items()):
            k = int(np.argmin(np.abs(f2 - fref)))
            A, n, step = mode_map(pairs[k][1], pairs[k][2])
            ext = [0, n[0] * step[0] * 1e9, 0, n[1] * step[1] * 1e9]
            amp = np.abs(A) / np.abs(A).max()
            ph = np.angle(A * np.exp(-1j * np.angle(A.flat[np.argmax(np.abs(A))])))
            ph = np.where(amp > 0.02, ph, np.nan)
            im0 = axes[0, col].imshow(amp, origin="lower", extent=ext, cmap="magma", vmin=0, vmax=1)
            im1 = axes[1, col].imshow(ph, origin="lower", extent=ext, cmap="twilight", vmin=-np.pi, vmax=np.pi)
            axes[0, col].set_title(f"{name}: {f2[k] * 1e-9:.2f} GHz")
            for ax in axes[:, col]:
                ax.set_xticks([0, 60, 120]); ax.set_yticks([0, 60, 120])
            axes[1, col].set_xlabel("x (nm)")
        axes[0, 0].set_ylabel(r"$|A_y|$" "\n" "y (nm)")
        axes[1, 0].set_ylabel(r"phase of $A_y$" "\n" "y (nm)")
        fig.colorbar(im0, ax=axes[0, :], shrink=0.8, label="normalized")
        cb = fig.colorbar(im1, ax=axes[1, :], shrink=0.8, label="rad")
        cb.set_ticks([-np.pi, 0, np.pi]); cb.set_ticklabels([r"$-\pi$", "0", r"$\pi$"])
        save(fig, os.path.join(a.results, "profiles"))

    print(f"figures in {a.results}/: spectrum.png, profiles.png, peaks.csv")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
