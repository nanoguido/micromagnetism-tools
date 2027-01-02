"""Tutorial 03: the modes of a Néel skyrmion in a flat film.

Reads the output of skyrmion.mx3 and uniform.mx3 and makes
  skyrmion.png : the relaxed skyrmion (m_z in the middle layer) and its radial profile
  spectra.png  : dynamic susceptibility χ''_zz (pulse along z) and χ''_xx (pulse along x), with and without the
                 skyrmion, and the Kittel frequency of the uniform film
  peaks.csv    : peak frequencies, widths and quality factors
and checks that the uniform film resonates at the Kittel frequency, and that the skyrmion adds a mode below it.

The tables have no B_ext column: the pulse is rebuilt from its parameters, B(t) = b sin(x)/x, x = 2π fc (t - t0),
and χ = FFT(δm)/FFT(B) on a uniform 5 ps grid.

Usage: python check.py --skyrmion skyrmion.out --uniform uniform.out [-o results]
"""
import argparse
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))  # mag-tools: mmfmr
from mmfmr.io import read_table, read_ovf  # noqa: E402
from mmfmr.spectrum import susceptibility, find_spectrum_peaks  # noqa: E402
from mmfmr.plot import _plt, style, save  # noqa: E402

# pulse of the .mx3 files
FC, T0, B0 = 40e9, 75e-12, 2e-3
# material: the uniform state precesses at the Kittel frequency of a perpendicular film,
# f_K = γ/2π · μ0 H_k,eff with μ0 H_k,eff = 2K/Ms - μ0 Ms = mu0Hk of the .mx3 (the shape anisotropy cancels)
GAMMA_2PI = 1.7595e11 / (2 * np.pi)      # mumax3's GammaLL / 2π (Hz/T)
F_KITTEL = GAMMA_2PI * 0.5
TOL = 0.15e9                              # about one frequency bin (0.125 GHz)


def pulse(t):
    return B0 * np.sinc(2 * FC * (t - T0))   # numpy sinc(x) = sin(πx)/(πx)


def chi(out_dir, comp):
    """Im χ_cc(f) from table.txt, with the analytic pulse evaluated on a 5 ps grid."""
    tab = read_table(os.path.join(out_dir, "table.txt"))
    sp = susceptibility(tab["t"], tab[comp], pulse, dt=5e-12, subtract="linear")
    return sp.f, sp.quantity("imag")


def peaks_of(f, y, fmin=0.5e9, fmax=20e9):
    return find_spectrum_peaks(f, y, fmin=fmin, fmax=fmax, rel_prominence=0.02)


def skyrmion_profile(out_dir):
    m, n, step = read_ovf(os.path.join(out_dir, "m_relaxed.ovf"))
    mz = m[n[2] // 2, :, :, 2]                               # middle layer, (ny, nx)
    area = (mz < 0).sum() * step[0] * step[1]
    j0, i0 = np.unravel_index(np.argmin(mz), mz.shape)
    x = (np.arange(n[0]) - i0) * step[0]
    return mz, step, np.sqrt(area / np.pi), x, mz[j0, :]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--skyrmion", required=True, help="output folder of skyrmion.mx3")
    ap.add_argument("--uniform", required=True, help="output folder of uniform.mx3")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()

    spectra, rows, ok = {}, [], True
    warnings.simplefilter("ignore")   # the tables are resampled onto 5 ps: expected, not a problem
    for run, d, comps in (("skyrmion", a.skyrmion, ("mz", "mx")),
                          ("uniform", a.uniform, ("mx",))):    # uniform film: a pulse along z ∥ m excites nothing
        for comp in comps:
            f, y = chi(d, comp)
            sign = np.sign(y[np.nanargmax(np.abs(np.where(f > 0.5e9, y, 0)))])   # main peak positive
            y = sign * y
            spectra[run, comp] = (f, y)
            for p in peaks_of(f, y):
                rows.append((run, comp, p.f0, p.fwhm, p.q_factor, p.height))

    print("run       response  f0 (GHz)  FWHM (GHz)    Q   relative height")
    for run, comp, f0, fw, q, h in rows:
        hmax = max(r[5] for r in rows if r[0] == run and r[1] == comp)
        print(f"{run:9s} chi''_{comp[1]}{comp[1]}   {f0 * 1e-9:7.3f}    {fw * 1e-9:6.3f}    {q:5.1f}   {h / hmax:5.2f}")
    with open(os.path.join(a.results, "peaks.csv"), "w") as fh:
        fh.write("run,response,f0_GHz,fwhm_GHz,Q\n")
        for run, comp, f0, fw, q, _ in rows:
            fh.write(f"{run},chi_{comp[1]}{comp[1]},{f0 * 1e-9:.4f},{fw * 1e-9:.4f},{q:.1f}\n")

    # checks
    uni = [r for r in rows if r[0] == "uniform" and r[1] == "mx"]
    fu = max(uni, key=lambda r: r[5])[2]
    good = abs(fu - F_KITTEL) <= TOL
    ok &= good
    print(f"\nuniform film, in-plane mode: {fu * 1e-9:.3f} GHz, Kittel {F_KITTEL * 1e-9:.3f} GHz   "
          f"{'OK' if good else 'FAIL'}")
    sky = [r for r in rows if r[0] == "skyrmion" and r[1] == "mz"]
    fb = max(sky, key=lambda r: r[5])[2]
    good = fb < F_KITTEL - TOL
    ok &= good
    print(f"skyrmion, main out-of-plane mode (breathing): {fb * 1e-9:.3f} GHz, below the Kittel gap   "
          f"{'OK' if good else 'FAIL'}")

    mz, step, r_sk, x, line = skyrmion_profile(a.skyrmion)
    print(f"skyrmion radius (m_z < 0, middle layer): {r_sk * 1e9:.1f} nm")

    with style():
        # skyrmion
        fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.6), gridspec_kw={"width_ratios": [1, 1.3]})
        ny, nx = mz.shape
        j0, i0 = np.unravel_index(np.argmin(mz), mz.shape)
        h = 25                                     # cells on each side of the centre
        win = mz[j0 - h:j0 + h, i0 - h:i0 + h]
        ext = np.array([-h, h, -h, h]) * step[0] * 1e9
        im = ax[0].imshow(win, origin="lower", extent=ext, cmap="RdBu_r", vmin=-1, vmax=1)
        ax[0].set_xlabel("x (nm)"); ax[0].set_ylabel("y (nm)")
        fig.colorbar(im, ax=ax[0], shrink=0.8, label=r"$m_z$")
        sel = np.abs(x) < 60e-9
        ax[1].plot(x[sel] * 1e9, line[sel], "o-", ms=2.5, lw=1)
        ax[1].axhline(0, color="0.6", lw=0.6)
        for s in (-1, 1):
            ax[1].axvline(s * r_sk * 1e9, color="0.6", lw=0.6, ls="--")
        ax[1].set_xlabel("x through the centre (nm)"); ax[1].set_ylabel(r"$m_z$")
        ax[1].set_title(rf"$r_\mathrm{{sk}}$ = {r_sk * 1e9:.1f} nm", fontsize=9)
        fig.tight_layout()
        save(fig, os.path.join(a.results, "skyrmion"))

        # spectra
        fig, axes = plt.subplots(2, 1, figsize=(5.2, 4.6))
        for ax, comp, fmax, lab in ((axes[0], "mz", 6, r"$\chi''_{zz}$ (pulse along $z$)"),
                                    (axes[1], "mx", 20, r"$\chi''_{xx}$ (pulse along $x$)")):
            for run, col, ls, name in (("skyrmion", "C3", "-", "with skyrmion"),
                                       ("uniform", "0.4", "--", "uniform film")):
                if (run, comp) not in spectra:
                    continue
                f, y = spectra[run, comp]
                s = (f > 0.25e9) & (f < fmax * 1e9)
                ax.plot(f[s] * 1e-9, y[s] / np.nanmax(y[s]), color=col, ls=ls, lw=1.2, label=name)
            for r in rows:
                if r[0] == "skyrmion" and r[1] == comp and r[2] < fmax * 1e9:
                    ax.annotate(f"{r[2] * 1e-9:.2f}", (r[2] * 1e-9, 1.02), ha="center", fontsize=7, color="C3")
            if F_KITTEL < fmax * 1e9:
                ax.axvline(F_KITTEL * 1e-9, color="0.6", lw=0.6, ls=":")
                ax.text(F_KITTEL * 1e-9 + 0.2, 0.55, "Kittel", fontsize=7, color="0.4")
            if comp == "mz":
                ax.text(0.98, 0.55, "uniform film: no response\n(pulse parallel to m)", transform=ax.transAxes,
                        ha="right", fontsize=7, color="0.4")
            ax.set_xlim(0, fmax); ax.set_ylim(-0.1, 1.15)
            ax.set_ylabel(lab + "\n(normalized)", fontsize=8)
        axes[1].set_xlabel("frequency (GHz)")
        axes[1].legend(fontsize=7, loc="upper left")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "spectra"))

    print(f"\n{'PASS' if ok else 'FAIL'}   results in {a.results}/: skyrmion.png, spectra.png, peaks.csv")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
