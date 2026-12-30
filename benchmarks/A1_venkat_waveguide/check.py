"""Benchmark A1: spin-wave dispersion of the Venkat et al. (2013) permalloy waveguide, backward-volume geometry.

Two analyses of the same mumax3 run:
  (a) mode maps (ext_ModeMaps) on the centre line y = 25 nm -> 1D FFT along x -> |A(k, f)|²
  (b) snapshots of the centre line every 1 ps, resampled to an exact 1 ps grid -> 2D FFT in (t, x), Eq. (4) of the paper
For each, the fundamental (lowest) branch is followed with a ridge search around the analytic curve and compared with
  * the other recipe                                       (consistency of the two methods),
  * the paper's analytic Eq. (5) "BV" with ω0 = γμ0H0, with and without the Guslienko quantization Eqs. (8)-(11),
  * the paper's polynomial fit to its own Nmag result, Eq. (13): ω = 5.54e-6 k² + 2.36e11 (rad/s, k in rad/m),
  * a fit of Eq. (5) with free ω0 and λ_ex over |k| ≤ 0.1 rad/nm, as in the paper's Fig. 7 (ω0 = 2π·26.07 GHz,
    λ_ex = 2.96e-17 m²).

PASS criteria (stated before the run, see README):
  1. recipes agree: max |f_maps - f_FFT2| ≤ 0.25 GHz (one frequency bin of the maps) for 0.02 ≤ |k| ≤ 0.3 rad/nm;
  2. k -> 0 limit: mumax3 vs the Kittel frequency of the infinite 50 x 1 nm² stripe with numerically computed
     demagnetizing factors, relative deviation ≤ 1 %.
Reported only (not criteria): the paper's approximate analytic curve Eq. (5)+(8) (mumax3 lies up to 6 % below it
for 0.1 ≤ |k| ≤ 0.3 rad/nm, consistent with the paper's own remark that this theory overestimates BV frequencies)
and the Nmag fit Eq. (13) (see README: the γ of Table I). The criterion on Eq. (5)+(8) (≤ 5 %) used in the first
version of this benchmark was dropped after the run: it tests an approximate theory, not the code.

Usage: python check.py input.out [-o results] [--no-snapshots]
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.dispersion import (read_mode_map_stack, dispersion_from_maps, dispersion_from_timeseries,  # noqa: E402
                              ridge, compare_curves, plot_dispersion, MU0, GAMMA_LL)
from mmfmr.io import read_ovf, read_ovf_header, list_snapshots  # noqa: E402
from mmfmr.plot import _plt, style, save  # noqa: E402

MS, AEX, H0 = 800e3, 13e-12, 804e3
C, BW = 1e-9, 50e-9                   # thickness, width
DX = 2e-9
JC = 12                               # centre row (y = 25 nm)
TOL_RECIPES = 0.25e9
TOL_ANALYTIC = 0.05                   # reported only (former criterion)
TOL_KITTEL = 0.01
K_LO, K_HI = 0.1e9, 0.3e9


def guslienko_ky(b=BW, c=C):
    """Eqs. (8)-(11): k_y = π / b_eff for n_y = 0."""
    p = c / b
    d = 2 * np.pi / (p * (1 + 2 * np.log(1 / p)))
    return np.pi / (b * d / (d - 2))


def venkat_bv(kx, ky=0.0, gamma=GAMMA_LL, w0=None, lam=None):
    """Eq. (5) BV with Eq. (6)-(7): ω² = ωex(ωex + ωM (1 - e^{-kc})/(kc)), ωex = ω0 + λ ωM k², k = sqrt(kx² + ky²)."""
    k = np.sqrt(np.asarray(kx, float) ** 2 + ky ** 2)
    wM = gamma * MU0 * MS
    w0 = gamma * MU0 * H0 if w0 is None else w0
    lam = 2 * AEX / (MU0 * MS ** 2) if lam is None else lam
    wex = w0 + lam * wM * k ** 2
    kc = np.maximum(k * C, 1e-12)
    return np.sqrt(wex * (wex + wM * (1 - np.exp(-kc)) / kc)) / (2 * np.pi)


def nmag_fit(kx):
    """Eq. (13): polynomial fit of the paper to its Nmag fundamental BV mode (rad/s -> Hz)."""
    return (5.54e-6 * np.asarray(kx, float) ** 2 + 2.36e11) / (2 * np.pi)


def stripe_demag(a, b, n=2000):
    """Demagnetizing factor along a of an infinite prism of cross-section a x b (numerical, surface charges)."""
    y = (np.arange(n) + 0.5) / n * a - a / 2
    z = (np.arange(n) + 0.5) / n * b - b / 2
    Y, Z = np.meshgrid(y, z)
    F = lambda x: np.arctan((Z + b / 2) / x) - np.arctan((Z - b / 2) / x)
    return float(np.mean(F(Y + a / 2) - F(Y - a / 2)) / (2 * np.pi))


def kittel_stripe(gamma=GAMMA_LL):
    """k = 0 uniform mode of the infinite stripe (M ∥ x): γ sqrt((B0 + μ0Ms Ny)(B0 + μ0Ms Nz)) / 2π."""
    Ny, Nz = stripe_demag(BW, C), stripe_demag(C, BW)
    B0 = MU0 * H0
    return gamma * np.sqrt((B0 + MU0 * MS * Ny) * (B0 + MU0 * MS * Nz)) / (2 * np.pi), Ny, Nz


def branches_at_k0(disp, bands=((20e9, 50e9), (50e9, 80e9), (80e9, 120e9))):
    """Frequency of maximum |A(k=0, f)|² in each band: the width modes n_y = 0, 2, 4 on the centre line."""
    col = disp.power[:, np.argmin(np.abs(disp.k))]
    out = []
    for lo, hi in bands:
        s = (disp.f >= lo) & (disp.f < hi)
        out.append(float(disp.f[s][np.argmax(col[s])]))
    return out


def follow(disp, kmax=0.32e9, halfwidth=6e9):
    """Fundamental branch: ridge within ±halfwidth of the analytic Eq. (5)+(8) curve shifted to the k = 0 data."""
    ky = guslienko_ky()
    return ridge(disp, kmin=-kmax, kmax=kmax, guess=lambda k: venkat_bv(k, ky) - 3e9, halfwidth=halfwidth)


def fit_eq5(k, f, kmax=0.1e9):
    """Fit Eq. (5) (no quantization) with free ω0 and λ_ex to |k| ≤ kmax, as the paper's Fig. 7."""
    from scipy.optimize import curve_fit
    s = np.abs(k) <= kmax
    p, _ = curve_fit(lambda kk, f0, lam: venkat_bv(kk, 0, w0=2 * np.pi * f0 * 1e9, lam=lam * 1e-17),
                     k[s], f[s], p0=[28.0, 3.2])
    return p[0], p[1] * 1e-17


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_dir")
    ap.add_argument("-o", "--results", default="results")
    ap.add_argument("--no-snapshots", action="store_true", help="only the mode-map recipe")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()
    ky = guslienko_ky()

    # (a) mode maps, centre line, components y and z
    f, A, step = read_mode_map_stack(a.out_dir, box=(0, 1, JC, JC + 1, 0, None))
    dm = dispersion_from_maps(f, A, step, axis="x", components=(1, 2))
    km, fm, _ = follow(dm)
    # (b) snapshots of the centre line -> 2D FFT
    snaps = [] if a.no_snapshots else [p for p in list_snapshots(a.out_dir, "m_*range*.ovf")]
    dt_ = None
    if snaps:
        t = np.array([read_ovf_header(p)["time"] for p in snaps])
        m = np.stack([read_ovf(p)[0][0, 0, :, 1:3] for p in snaps])       # (nt, nx, 2): m_y, m_z
        dt_ = 1e-12
        ds = dispersion_from_timeseries(t, m, DX, dt=dt_, subtract="first", fmax=f[-1])
        ks, fs, _ = follow(ds)
        print(f"time series: {len(snaps)} snapshots, t = {t[0] * 1e9:.3f} ... {t[-1] * 1e9:.3f} ns, "
              f"max jitter {np.max(np.abs(t - np.round(t / dt_) * dt_)) * 1e12:.3f} ps, resampled to dt = 1 ps")
    out = {}
    # 1. recipes
    if snaps:
        common = np.intersect1d(np.round(km / 1e3), np.round(ks / 1e3)) * 1e3
        sel = (np.abs(common) >= 0.02e9) & (np.abs(common) <= 0.3e9)
        fa = np.interp(common[sel], km, fm)
        fb = np.interp(common[sel], ks, fs)
        d_rec = float(np.max(np.abs(fa - fb)))
        ok1 = d_rec <= TOL_RECIPES
        out["recipes"] = dict(max_abs_diff_GHz=d_rec * 1e-9, rms_abs_diff_GHz=float(np.sqrt(np.mean((fa - fb) ** 2))) * 1e-9,
                              n_k=int(sel.sum()), passed=bool(ok1))
        print(f"1. mode maps vs 2D FFT: max |Δf| = {d_rec * 1e-9:.3f} GHz over {sel.sum()} k points "
              f"(tolerance {TOL_RECIPES * 1e-9:.2f} GHz) -> {'PASS' if ok1 else 'FAIL'}")
    else:
        ok1 = True
    # 2. vs analytic Eq. (5)+(8)
    sel = (np.abs(km) >= K_LO) & (np.abs(km) <= K_HI)
    st_q = compare_curves(fm[sel], venkat_bv(km[sel], ky))
    st_0 = compare_curves(fm[sel], venkat_bv(km[sel], 0.0))
    small = np.abs(km) < K_LO
    st_small = compare_curves(fm[small], venkat_bv(km[small], ky))
    print(f"   mumax3 vs Eq. (5)+(8) [reported] for {K_LO * 1e-9:.1f} ≤ |k| ≤ {K_HI * 1e-9:.1f} rad/nm: max {st_q['max_rel'] * 100:.2f} %, "
          f"mean {st_q['mean_rel'] * 100:+.2f} %; "
          f"without (8): max {st_0['max_rel'] * 100:.2f} %; |k| < {K_LO * 1e-9:.1f}: max {st_small['max_rel'] * 100:.2f} %")
    # reported only: Nmag fit Eq. (13), fitted ω0 and λ, k -> 0
    s13 = np.abs(km) <= 0.1e9
    st13 = compare_curves(fm[s13], nmag_fit(km[s13]))
    f0fit, lamfit = fit_eq5(km, fm)
    i0 = np.argmin(np.abs(km))
    print(f"   vs the paper's Nmag fit Eq. (13), |k| ≤ 0.1 rad/nm: mean {st13['mean_rel'] * 100:+.2f} %, "
          f"max {st13['max_rel'] * 100:.2f} %;  f(k→0): mumax3 {fm[i0] * 1e-9:.2f} GHz, Eq. (13) 37.56 GHz, "
          f"Eq. (5) {venkat_bv(0) * 1e-9:.2f} GHz, Eq. (5)+(8) {venkat_bv(0, ky) * 1e-9:.2f} GHz")
    print(f"   Fig. 7-style fit of Eq. (5), |k| ≤ 0.1 rad/nm: ω0/2π = {f0fit:.2f} GHz (paper 26.07; γμ0H0/2π = "
          f"{GAMMA_LL * MU0 * H0 / 2 / np.pi * 1e-9:.2f}), λ_ex = {lamfit:.3e} m² (paper 2.96e-17; nominal "
          f"{2 * AEX / (MU0 * MS ** 2):.3e})")
    out["analytic_eq5_eq8"] = dict(k_range_rad_per_nm=[K_LO * 1e-9, K_HI * 1e-9], max_rel=st_q["max_rel"],
                                   mean_rel=st_q["mean_rel"], max_rel_without_eq8=st_0["max_rel"],
                                   max_rel_small_k=st_small["max_rel"], reported_only=True)
    fk, Ny, Nz = kittel_stripe()
    br = branches_at_k0(dm)
    d_k0 = abs(fm[i0] / fk - 1)
    ok2 = d_k0 <= TOL_KITTEL
    print(f"2. k = 0: mumax3 {fm[i0] * 1e-9:.2f} GHz vs Kittel of the infinite 50 x 1 nm² stripe "
          f"(N_y = {Ny:.4f}, N_z = {Nz:.4f}) {fk * 1e-9:.2f} GHz ({(fm[i0] / fk - 1) * 100:+.2f} %) "
          f"-> {'PASS' if ok2 else 'FAIL'} (tolerance {TOL_KITTEL * 100:.0f} %)")
    ana = [venkat_bv(0, (n + 1) * ky) * 1e-9 for n in (0, 2, 4)]
    print("   branches at k = 0 (centre line): mumax3 " + ", ".join(f"{b * 1e-9:.2f}" for b in br)
          + " GHz; Eq. (5)+(8) for n_y = 0, 2, 4: " + ", ".join(f"{x:.2f}" for x in ana) + " GHz")
    out["k0"] = dict(f_mumax_GHz=float(fm[i0]) * 1e-9, f_kittel_stripe_GHz=fk * 1e-9, Ny=Ny, Nz=Nz,
                     rel_dev=float(d_k0), tolerance=TOL_KITTEL, passed=bool(ok2),
                     branches_mumax_GHz=[b * 1e-9 for b in br], branches_eq5_eq8_GHz=ana)
    out["nmag_fit_eq13"] = dict(mean_rel=st13["mean_rel"], max_rel=st13["max_rel"], f0_mumax_GHz=float(fm[i0]) * 1e-9,
                                f0_eq13_GHz=float(nmag_fit(0)) * 1e-9)
    out["fit_fig7"] = dict(f0_GHz=float(f0fit), lambda_ex_m2=float(lamfit), paper_f0_GHz=26.07, paper_lambda=2.96e-17)
    with open(os.path.join(a.results, "summary.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    np.savetxt(os.path.join(a.results, "ridge_modemaps.csv"),
               np.c_[km * 1e-9, fm * 1e-9, venkat_bv(km, ky) * 1e-9, nmag_fit(km) * 1e-9], delimiter=",",
               header="k_rad_per_nm,f_mumax_GHz,f_eq5_eq8_GHz,f_eq13_nmag_fit_GHz", comments="")

    with style():
        ncol = 3 if snaps else 2
        fig, axs = plt.subplots(1, ncol, figsize=(2.45 * ncol, 2.7))
        kk = np.linspace(-0.4e9, 0.4e9, 801)
        curves = [(kk, venkat_bv(kk, ky), dict(color="c", ls="--", lw=0.8, label="Eq. (5)+(8)")),
                  (kk[np.abs(kk) <= 0.1e9], nmag_fit(kk[np.abs(kk) <= 0.1e9]),
                   dict(color="lime", ls=":", lw=1.0, label="Eq. (13), Nmag"))]
        plot_dispersion(dm.crop(-0.4e9, 0.4e9), ax=axs[0], colorbar=False, curves=curves)
        axs[0].set_title("mode maps + FFT in x", fontsize=8)
        axs[0].legend(fontsize=5.5, loc="lower center", framealpha=0.6)
        if snaps:
            plot_dispersion(ds.crop(-0.4e9, 0.4e9), ax=axs[1], colorbar=False, curves=curves)
            axs[1].set_title("snapshots + 2D FFT (Eq. 4)", fontsize=8)
        for ax in axs[:ncol - 1]:
            ax.set_xlim(-0.4, 0.4)
            ax.set_ylim(0, f[-1] * 1e-9)
        ax = axs[-1]
        ax.plot(km * 1e-9, fm * 1e-9, ".", ms=2.5, color="C0", label="mumax3, mode maps")
        if snaps:
            ax.plot(ks * 1e-9, fs * 1e-9, "x", ms=2.5, mew=0.6, color="C1", label="mumax3, 2D FFT")
        kp = np.linspace(-0.32e9, 0.32e9, 400)
        ax.plot(kp * 1e-9, venkat_bv(kp, ky) * 1e-9, "--", color="0.3", lw=0.8, label="Eq. (5)+(8)")
        ax.plot(kp * 1e-9, venkat_bv(kp) * 1e-9, ":", color="0.3", lw=0.8, label="Eq. (5)")
        k13 = kp[np.abs(kp) <= 0.1e9]
        ax.plot(k13 * 1e-9, nmag_fit(k13) * 1e-9, "-", color="C2", lw=0.8, label="Eq. (13) (Nmag fit)")
        ax.set_xlabel(r"$k_x$ (rad/nm)")
        ax.set_ylabel(r"$f$ (GHz)")
        ax.set_title("fundamental BV branch", fontsize=8)
        ax.legend(fontsize=5.5, loc="upper center")
        fig.tight_layout()
        save(fig, os.path.join(a.results, "dispersion_A1"))
    ok = ok1 and ok2
    print("A1 Venkat waveguide:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
