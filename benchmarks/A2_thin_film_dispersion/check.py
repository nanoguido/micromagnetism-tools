"""Benchmark A2: thin-film dipole-exchange dispersion (Damon-Eshbach and backward volume) vs Kalinikos-Slavin.

Reads the mode maps of the two runs (de.mx3, bv.mx3), Fourier transforms them along x, extracts the frequency of
maximum |A(k, f)|² for every k (the n = 0 branch is the only one below 50 GHz) and compares it with the n = 0
dipole-exchange mode of Kalinikos & Slavin (1986), mmfmr.dispersion.kalinikos_slavin, evaluated with the
finite-difference exchange k² -> 4 sin²(k dx/2)/dx² of the 2.5 nm grid.

PASS if, for 2Δk ≤ |k| ≤ K_MAX (both signs), max |f_sim - f_KS| / f_KS ≤ TOL in both geometries.

Usage: python check.py <de run>/input.out <bv run>/input.out [-o results]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.dispersion import (read_mode_map_stack, dispersion_from_maps, ridge, kalinikos_slavin,  # noqa: E402
                              compare_curves, plot_dispersion)
from mmfmr.plot import _plt, style, save  # noqa: E402

MS, AEX, B0, D, DX = 800e3, 13e-12, 0.1, 10e-9, 2.5e-9
K_MAX = 0.2e9          # rad/m: f_KS(0.2 rad/nm) ≈ 52 GHz (DE), just above the 50 GHz band
TOL = 0.02             # 2 %
CASES = (("de", r"Damon–Eshbach ($k \perp M$)", np.pi / 2, (0, 2)),
         ("bv", r"backward volume ($k \parallel M$)", 0.0, (1, 2)))


def analyse(out_dir, phi, comps):
    f, A, step = read_mode_map_stack(out_dir)
    disp = dispersion_from_maps(f, A, step, axis="x", components=comps, reduce="coherent")
    dk = disp.k[1] - disp.k[0]
    kr, fr, pr = ridge(disp, kmin=-K_MAX, kmax=K_MAX)
    sel = (np.abs(kr) >= 2 * dk - 1e-3 * dk) & (fr < f[-1] - 1e9)
    kr, fr = kr[sel], fr[sel]
    fks = kalinikos_slavin(kr, MS, AEX, B0, D, phi, dx=DX)
    return disp, kr, fr, fks, dk


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("de_out")
    ap.add_argument("bv_out")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()
    summary, ok_all, res = {}, True, {}
    for (tag, title, phi, comps), out in zip(CASES, (a.de_out, a.bv_out)):
        disp, kr, fr, fks, dk = analyse(out, phi, comps)
        st = compare_curves(fr, fks)
        st_cont = compare_curves(fr, kalinikos_slavin(kr, MS, AEX, B0, D, phi))
        # reciprocity of the simulated branch (uniform-thickness n = 0 mode of a symmetric film is reciprocal)
        idx = np.rint(kr / dk).astype(int)
        lut = dict(zip(idx, fr))
        diffs = [lut[i] - lut[-i] for i in idx if i > 0 and -i in lut]
        asym = float(np.max(np.abs(diffs))) if diffs else np.nan
        ok = st["max_rel"] <= TOL
        ok_all &= ok
        summary[tag] = dict(max_rel_err_vs_KS_fd=st["max_rel"], rms_rel_err=st["rms_rel"], mean_rel_err=st["mean_rel"],
                            max_rel_err_vs_KS_continuum=st_cont["max_rel"], max_abs_err_GHz=st["max_abs"] * 1e-9,
                            max_f_k_minus_f_minus_k_GHz=asym * 1e-9, n_points=st["n"], dk_rad_per_nm=dk * 1e-9,
                            passed=bool(ok))
        res[tag] = (disp, kr, fr, fks, title, phi)
        print(f"{tag}: {st['n']} k points, |k| ≤ {K_MAX * 1e-9:.2f} rad/nm: max |Δf|/f = {st['max_rel'] * 100:.2f} % "
              f"(rms {st['rms_rel'] * 100:.2f} %, continuum KS: {st_cont['max_rel'] * 100:.2f} %), "
              f"max |f(k)-f(-k)| = {asym * 1e-9:.3f} GHz  -> {'PASS' if ok else 'FAIL'}")
        np.savetxt(os.path.join(a.results, f"ridge_{tag}.csv"), np.c_[kr * 1e-9, fr * 1e-9, fks * 1e-9],
                   delimiter=",", header="k_rad_per_nm,f_sim_GHz,f_KS_fd_GHz", comments="")
    with open(os.path.join(a.results, "summary.json"), "w") as fh:
        json.dump(dict(tolerance_rel=TOL, k_max_rad_per_nm=K_MAX * 1e-9, cases=summary), fh, indent=1)

    with style():
        fig, axs = plt.subplots(2, 2, figsize=(6.8, 4.6), gridspec_kw=dict(height_ratios=[3, 1.2]), sharex="col")
        kk = np.linspace(-0.25e9, 0.25e9, 801)
        for c, tag in enumerate(("de", "bv")):
            disp, kr, fr, fks, title, phi = res[tag]
            ax = axs[0, c]
            plot_dispersion(disp.crop(-0.25e9, 0.25e9), ax=ax, colorbar=False,
                            curves=[(kk, kalinikos_slavin(kk, MS, AEX, B0, D, phi, dx=DX),
                                     dict(color="c", ls="--", lw=0.9, label="Kalinikos–Slavin"))])
            ax.plot(kr * 1e-9, fr * 1e-9, ".", ms=1.6, color="w", label="mumax3 ridge")
            ax.set_title(title, fontsize=8)
            ax.set_ylim(0, 50)
            ax.set_xlim(-0.25, 0.25)
            ax.set_xlabel("")
            ax.legend(fontsize=6.5, loc="upper center", framealpha=0.6)
            r = axs[1, c]
            r.plot(kr * 1e-9, (fr - fks) / fks * 100, ".", ms=2, color="C0")
            r.axhline(0, color="0.5", lw=0.6)
            for s in (-1, 1):
                r.axhline(s * TOL * 100, color="C3", lw=0.6, ls=":")
            r.set_ylim(-3 * TOL * 100, 3 * TOL * 100)
            r.set_xlabel(r"$k$ (rad/nm)")
            r.set_ylabel(r"$\Delta f/f$ (%)")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "dispersion_A2"))
    print("A2 thin-film dispersion:", "PASS" if ok_all else "FAIL", f"(tolerance {TOL * 100:.0f} %)")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
