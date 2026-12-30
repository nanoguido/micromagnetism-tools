"""Benchmark A3: DMI-induced non-reciprocity of Damon-Eshbach spin waves vs Moon et al., PRB 88, 184404 (2013).

For every run (one value of D) the mode maps are Fourier transformed along x, the frequency of maximum |A(k, f)|² is
taken for every k, and
  Δf(k) = f(k) - f(-k)            is compared with Eq. (21), Δf = 2γD k/(π Ms), with the central-difference
                                  wavevector sin(k dx)/dx of mumax3's DMI discretization (continuum value also shown);
  f̄(k) = [f(k) + f(-k)]/2         is compared with the D = 0 film dispersion (Kalinikos-Slavin, Damon-Eshbach,
                                  uniform profile through the 1 nm thickness, finite-difference exchange).
The scale factor R = Σ Δf_sim Δf_th / Σ Δf_th² (least squares) measures the slope.

PASS if, for every D ≠ 0: | |R| - 1 | ≤ TOL_SLOPE; for D = 0: max |Δf| ≤ TOL_ZERO; for all D: max |f̄ - f_KS|/f_KS ≤
TOL_SYM; and R has the same sign for every D (Δf flips with D).

Usage: python check.py <run D=0>/input.out <run D=0.5>/input.out ... [-o results]
       (D is read from each run's input.mx3, line "D0 := ...")
"""
import argparse
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.dispersion import (read_mode_map_stack, dispersion_from_maps, ridge, kalinikos_slavin,  # noqa: E402
                              moon_dmi_shift, plot_dispersion, GAMMA_LL)
from mmfmr.plot import _plt, style, save  # noqa: E402

MS, AEX, B0, D_FILM, DX = 800e3, 13e-12, 0.1, 1e-9, 2e-9
K_MAX = 0.12e9         # rad/m: keeps f(±k) inside the 50 GHz band for |D| ≤ 1.5 mJ/m²
TOL_SLOPE = 0.02       # 2 % on the slope of Δf(k)
TOL_ZERO = 0.05e9      # 50 MHz residual non-reciprocity for D = 0
TOL_SYM = 0.02         # 2 % on the reciprocal part


def read_D(out_dir):
    for cand in (os.path.join(out_dir, "..", "input.mx3"), out_dir.replace(".out", ".mx3")):
        if os.path.exists(cand):
            m = re.search(r"^D0\s*:=\s*([-+0-9.eE]+)", open(cand).read(), re.M)
            if m:
                return float(m.group(1))
    raise ValueError(f"cannot read D0 from the input of {out_dir}")


def analyse(out_dir):
    f, A, step = read_mode_map_stack(out_dir)
    disp = dispersion_from_maps(f, A, step, axis="x", components=(0, 2))
    dk = disp.k[1] - disp.k[0]
    kr, fr, _ = ridge(disp, kmin=-K_MAX - dk / 2, kmax=K_MAX + dk / 2)
    idx = np.rint(kr / dk).astype(int)
    lut = dict(zip(idx, fr))
    n = np.array(sorted(i for i in idx if i >= 2 and -i in lut))
    k = n * dk
    fp = np.array([lut[i] for i in n])
    fm = np.array([lut[-i] for i in n])
    return disp, k, fp, fm


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_dirs", nargs="+")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()
    runs = sorted(((read_D(o), o) for o in a.out_dirs), key=lambda t: t[0])
    rows, res, ok_all, signs = [], {}, True, {}
    for D, out in runs:
        disp, k, fp, fm = analyse(out)
        dfs = fp - fm
        dth = moon_dmi_shift(k, D, MS, dx=DX)
        dth_c = moon_dmi_shift(k, D, MS)
        fsym = 0.5 * (fp + fm)
        fks = kalinikos_slavin(k, MS, AEX, B0, D_FILM, np.pi / 2, dx=DX)
        sym_err = float(np.max(np.abs(fsym - fks) / fks))
        if D != 0:
            R = float(np.sum(dfs * dth) / np.sum(dth ** 2))
            Rc = float(np.sum(dfs * dth_c) / np.sum(dth_c ** 2))
            ok = abs(abs(R) - 1) <= TOL_SLOPE and sym_err <= TOL_SYM
            signs[D] = np.sign(R)
        else:
            R = Rc = float("nan")
            ok = np.max(np.abs(dfs)) <= TOL_ZERO and sym_err <= TOL_SYM
        ok_all &= ok
        slope = np.polyfit(k, dfs, 1)[0] if k.size > 2 else np.nan       # Hz·m/rad = MHz per rad/µm
        row = dict(D_mJ_m2=D * 1e3, R_fd=R, R_continuum=Rc, slope_sim_MHz_per_rad_per_um=float(slope),
                   slope_moon_continuum_MHz_per_rad_per_um=2 * GAMMA_LL * D / (np.pi * MS),
                   max_abs_df_dev_GHz=float(np.max(np.abs(np.abs(dfs) - np.abs(dth)))) * 1e-9,
                   df_at_kmax_sim_GHz=float(dfs[-1]) * 1e-9, df_at_kmax_moon_fd_GHz=float(dth[-1]) * 1e-9,
                   max_rel_err_reciprocal_part=sym_err, n_k=int(k.size), passed=bool(ok))
        rows.append(row)
        res[D] = (disp, k, fp, fm, dth)
        print(f"D = {D * 1e3:+.1f} mJ/m²: Δf(k={k[-1] * 1e-9:.3f} rad/nm) = {dfs[-1] * 1e-9:+.3f} GHz "
              f"(Moon Eq. 21, FD k: {dth[-1] * 1e-9:+.3f}; continuum: {dth_c[-1] * 1e-9:+.3f}); R = {R:+.4f} "
              f"(continuum {Rc:+.4f}); reciprocal part vs KS: {sym_err * 100:.2f} %  -> {'PASS' if ok else 'FAIL'}")
        np.savetxt(os.path.join(a.results, f"nonreciprocity_D{D * 1e3:+.1f}.csv"),
                   np.c_[k * 1e-9, fp * 1e-9, fm * 1e-9, dfs * 1e-9, dth * 1e-9, dth_c * 1e-9, fks * 1e-9],
                   delimiter=",", comments="",
                   header="k_rad_per_nm,f_plus_k_GHz,f_minus_k_GHz,df_sim_GHz,df_moon_fd_GHz,df_moon_cont_GHz,f_KS_GHz")
    # R carries the sign of D already: the same sign for every D means Δf = sgn · Eq. (21)(D_ind)
    sign_ok = len(set(signs.values())) == 1
    sgn = list(signs.values())[0] if signs else 1.0
    ok_all &= sign_ok
    print(f"sign: Δf = f(k) - f(-k) = {'+' if sgn > 0 else '-'}2γ D_ind k/(π Ms) for M ∥ +y, k ∥ x "
          f"(mumax3 D_ind = -D of Moon et al., so Eq. (21) with p = +1 predicts '-'); "
          f"{'same sign for all D' if sign_ok else 'INCONSISTENT between runs'}")
    with open(os.path.join(a.results, "summary.json"), "w") as fh:
        json.dump(dict(tol_slope=TOL_SLOPE, tol_zero_GHz=TOL_ZERO * 1e-9, tol_sym=TOL_SYM,
                       k_max_rad_per_nm=K_MAX * 1e-9, sign_of_df_relative_to_D=int(sgn), sign_consistent=bool(sign_ok),
                       runs=rows), fh, indent=1)

    with style():
        fig = plt.figure(figsize=(6.8, 2.9))
        gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.15, 1.0])
        kk = np.linspace(-K_MAX, K_MAX, 401)
        fks_line = kalinikos_slavin(kk, MS, AEX, B0, D_FILM, np.pi / 2, dx=DX)
        for c, D in enumerate([0.0, max(res)] if 0.0 in res else list(res)[:2]):
            ax = fig.add_subplot(gs[0, c])
            disp = res[D][0]
            sh = moon_dmi_shift(kk, D, MS, dx=DX) * sgn / 2
            plot_dispersion(disp.crop(-0.15e9, 0.15e9, 0, 50e9), ax=ax, colorbar=False,
                            curves=[(kk, fks_line + sh, dict(color="c", ls="--", lw=0.9, label="KS + Moon Eq. (21)"))])
            ax.set_title(f"D = {D * 1e3:.1f} mJ/m²", fontsize=8)
            ax.set_xlim(-0.15, 0.15)
            ax.legend(fontsize=6, loc="upper center", framealpha=0.6)
        ax = fig.add_subplot(gs[0, 2])
        for i, (D, (disp, k, fp, fm, dth)) in enumerate(sorted(res.items())):
            col = f"C{i}"
            ax.plot(k * 1e-9, (fp - fm) * 1e-9, "o", ms=2.6, mfc="none", mew=0.6, color=col, label=f"{D * 1e3:+.1f}")
            ax.plot(k * 1e-9, sgn * dth * 1e-9, "-", lw=0.8, color=col)
        ax.set_xlabel(r"$k$ (rad/nm)")
        ax.set_ylabel(r"$f(k)-f(-k)$ (GHz)")
        ax.set_title("symbols: mumax3; lines: Eq. (21)", fontsize=7)
        ax.legend(title=r"$D$ (mJ/m$^2$)", fontsize=6, title_fontsize=6, loc="upper left")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "nonreciprocity_A3"))
    print("A3 DMI non-reciprocity:", "PASS" if ok_all else "FAIL",
          f"(slope tolerance {TOL_SLOPE * 100:.0f} %, D = 0 tolerance {TOL_ZERO * 1e-9 * 1e3:.0f} MHz, "
          f"reciprocal part {TOL_SYM * 100:.0f} %)")
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
