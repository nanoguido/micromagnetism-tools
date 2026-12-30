"""Benchmark A4: antenna excitation of Damon-Eshbach spin waves in thin YIG.

Three checks (each prints PASS/FAIL with its tolerance):

  antenna   k-spectrum of the CPW / microstrip fields of mmfmr.antenna vs the CST simulations of Qin et al.
            (arXiv:1810.04973, Fig. 2(e,f)): CPW 2/1.6/2 um -> main k1 = 0.76 rad/um; 4-um microstrip -> side
            lobes k2 ~ 2.0 and k3 ~ 3.8 rad/um. Needs no simulation.
  qin       broadband CPW excitation of a 40-nm YIG film at 15.5 mT (qin40_iso.mx3 and/or qin40_aniso.mx3) and 30 mT
            (qin40_iso_30mT.mx3): dispersion k(f) from the phase of the mode maps vs the Kalinikos-Slavin formula with
            the simulation parameters, group velocity from the period of the antenna-2 pickup (delta_f = v_g / s,
            Qin Eq. 5) vs the analytic v_g, and v_g(k1) vs the measured values.
  decay     CW excitation at 6 GHz of a 38-nm film (tala38_cw.mx3): attenuation length and wave vector from the
            mode map vs the analytic L = v_g / Gamma and Eq. (7) of Talalaevskij et al., PRB 95, 064409 (2017),
            and vs the measured 2.7 +- 0.2 um.

Usage:
  python check.py antenna [-o results]
  python check.py qin --iso RUN.out [--aniso RUN.out] [--iso30 RUN.out] [-o results]
  python check.py decay RUN.out [-o results]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, HERE)
from mmfmr.antenna import cpw, microstrip, antenna_field, k_spectrum, spectrum_peaks  # noqa: E402
import analytic as an  # noqa: E402

# ---------------------------------------------------------------------------------------------- references
QIN_CST = {"cpw_k1": 0.76e6, "ms_k2": 2.0e6, "ms_k3": 3.8e6}       # Qin Fig. 2(e,f) (CST), rad/m
QIN_FIT = {"k1": 0.72e6, "k2": 1.87e6}                               # Qin Sec. IV A (fit of S12), rad/m
QIN_VG = {0.0: 3.0e3, 30e-3: 1.0e3}                                  # Qin Sec. IV C: v_g(k1) at ~0 and 30 mT, m/s
QIN_VG_35NM_10MT = 1.67e3                                            # Qin Sec. V, 35 nm, 10 mT, CPW
TALA_L = {"measured": 2.7e-6, "err": 0.2e-6, "eq7_paper": 3.0e-6}    # Talalaevskij Table II, 38 nm
TOL_ANT_K1, TOL_ANT_MS = 0.10, 0.15
TOL_DISP_F = 0.005         # rms relative deviation of f_KS(k_sim) from f (k itself is ill-conditioned near the FMR)
TOL_VG = 0.10              # v_g from pickup period vs analytic
TOL_VG_EXP = 0.20          # v_g vs Qin's measured values (reported, separate verdict)
TOL_L = 0.10               # attenuation length vs analytic v_g / Gamma
TOL_L_EXP = 0.25           # vs measured


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6, "lines.linewidth": 1.0})
    return plt


def _save(fig, base):
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(base + ".pdf", bbox_inches="tight")


def verdict(name, ok, msg):
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    return ok


# ---------------------------------------------------------------------------------------------- antenna
def check_antenna(out):
    plt = _plt()
    x = (np.arange(32768) - 16383.5) * 12.5e-9
    z = -20e-9                      # middle of the 40-nm film, conductors (Ta 3 + Au 120 nm) on its top surface
    cases = {"CPW 2/1.6/2 um": cpw(2e-6, 1.6e-6, 2e-6, 123e-9), "microstrip 4 um": microstrip(4e-6, 123e-9)}
    res, ok = {}, True
    fig, axes = plt.subplots(2, 2, figsize=(6.4, 4.0), constrained_layout=True)
    for row, (name, c) in enumerate(cases.items()):
        for dist, ls in (("uniform", "-"), ("edge", "--")):
            bx, bz = antenna_field(x, z, c, 0.0, dist)
            k, r = k_spectrum(x, bx)
            pk = spectrum_peaks(k, r, rel=0.01, kmax=12e6)
            res[f"{name} ({dist})"] = [p[0] * 1e-6 for p in pk[:6]]
            s = np.abs(x) < 12e-6
            axes[row, 0].plot(x[s] * 1e6, bx[s] / np.abs(bx).max(), ls=ls, color="C0", label=rf"$h_x$ ({dist})")
            axes[row, 0].plot(x[s] * 1e6, bz[s] / np.abs(bx).max(), ls=ls, color="C3", label=rf"$h_z$ ({dist})")
            sk = k < 12e6
            axes[row, 1].plot(k[sk] * 1e-6, r[sk] / r.max(), ls=ls, color="k", label=dist)
        axes[row, 0].set_title(name)
        axes[row, 0].set_ylabel("field (norm.)")
        axes[row, 1].set_ylabel(r"$|\rho(k)|$ of $h_x$ (norm.)")
        axes[row, 0].legend(frameon=False, fontsize=6)
    axes[0, 1].axvline(QIN_CST["cpw_k1"] * 1e-6, color="C2", lw=0.8, label="Qin CST $k_1$")
    axes[0, 1].axvline(QIN_FIT["k1"] * 1e-6, color="C2", lw=0.8, ls=":", label="Qin fit $k_1$, $k_2$")
    axes[0, 1].axvline(QIN_FIT["k2"] * 1e-6, color="C2", lw=0.8, ls=":")
    for kk in (QIN_CST["ms_k2"], QIN_CST["ms_k3"]):
        axes[1, 1].axvline(kk * 1e-6, color="C2", lw=0.8)
    axes[0, 1].legend(frameon=False, fontsize=6)
    for a in axes[1]:
        a.set_xlabel(r"x ($\mu$m)" if a is axes[1, 0] else r"k (rad/$\mu$m)")
    _save(fig, os.path.join(out, "antenna_spectra"))
    print("k-spectrum peaks (rad/um):")
    for kname, v in res.items():
        print(f"  {kname:28s} " + ", ".join(f"{q:.2f}" for q in v))
    k1 = res["CPW 2/1.6/2 um (uniform)"][0] * 1e6
    ok &= verdict("antenna CPW k1", abs(k1 / QIN_CST["cpw_k1"] - 1) < TOL_ANT_K1,
                  f"{k1 * 1e-6:.3f} vs CST {QIN_CST['cpw_k1'] * 1e-6} rad/um (tol {TOL_ANT_K1:.0%}); "
                  f"fit of the measured S12: {QIN_FIT['k1'] * 1e-6}")
    ms = res["microstrip 4 um (uniform)"]
    ok &= verdict("antenna microstrip k2,k3",
                  abs(ms[0] * 1e6 / QIN_CST["ms_k2"] - 1) < TOL_ANT_MS and abs(ms[1] * 1e6 / QIN_CST["ms_k3"] - 1) < TOL_ANT_MS,
                  f"{ms[0]:.2f}, {ms[1]:.2f} vs CST ~2.0, ~3.8 rad/um (tol {TOL_ANT_MS:.0%})")
    with open(os.path.join(out, "antenna_peaks.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return ok


# ---------------------------------------------------------------------------------------------- qin
def _load(run):
    from mmfmr.dispersion import read_mode_map_stack
    f, A, step = read_mode_map_stack(run)
    A = A[:, 0, 0, :, :]                       # (nf, nx, 3)
    nx = A.shape[1]
    x = (np.arange(nx) - 0.5 * (nx - 1)) * step[0]
    return f, x, A, step


def _phase_k(x, A, x0, x1):
    """k(f) = -d arg A / dx (A ∝ e^{-ikx} for a wave towards +x), weighted linear fit over [x0, x1]."""
    s = (x >= x0) & (x <= x1)
    ph = np.unwrap(np.angle(A[:, s]), axis=1)
    w = np.abs(A[:, s])
    k = np.empty(A.shape[0])
    for i in range(A.shape[0]):
        p = np.polyfit(x[s], ph[i], 1, w=w[i])
        k[i] = -p[0]
    return k


def _pickup(x, A, x_ant, cond_kw):
    """Inductive pickup of a CPW at x_ant (reciprocity): V(f) ∝ ∫ (h_x A_x + h_z A_z) dx."""
    c = cpw(x0=x_ant, **cond_kw)
    hx, hz = antenna_field(x, -20e-9, c, 0.0)
    return (A[:, :, 0] * hx[None] + A[:, :, 2] * hz[None]).sum(axis=1)


def analyze_qin(run, label, B, Ms, Meff, out, plt):
    f, x, A, step = _load(run)
    d, Aex, g = 40e-9, 3.5e-12, 2 * np.pi * 28e9
    x1, x2, s = -22.5e-6, 22.5e-6, 45e-6
    kw = dict(ws=2e-6, wg=1.6e-6, wgnd=2e-6, t=120e-9)
    # dispersion from the phase over 10 ... 110 um beyond antenna 1
    ksim = _phase_k(x, A[:, :, 2], x1 + 10e-6, x1 + 110e-6)
    amp = np.abs(A[:, (x > x1 + 10e-6) & (x < x1 + 110e-6), 2]).mean(axis=1)
    kth = an.ks_k_of_f(f, B, Ms, Meff, d, Aex, g)
    good = np.isfinite(kth) & (amp > 0.02 * amp.max()) & (kth > 0.3e6) & (kth < 8e6)
    rms = np.sqrt(np.mean(((ksim[good] - kth[good]) / kth[good]) ** 2))
    fth_k = an.ks_omega(ksim, B, Ms, Meff, d, Aex, g) / (2 * np.pi)
    df_rms = np.sqrt(np.mean((f[good] - fth_k[good]) ** 2))
    df_rel = np.sqrt(np.mean(((f[good] - fth_k[good]) / f[good]) ** 2))
    # pickup at antenna 2 and at antenna 1 (envelope ~ excitation spectrum)
    V12 = _pickup(x, A, x2, kw)
    V11 = _pickup(x, A, x1, kw)
    ph = np.unwrap(np.angle(V12))
    # group velocity from the pickup phase: d phi / d omega = s / v_g  ->  v_g = s 2 pi / (d phi / d f)
    dphi = np.gradient(ph, f)
    vg_pick = np.abs(2 * np.pi * s / dphi)
    vg_th = an.ks_vg(np.where(np.isfinite(kth), kth, 1e3), B, Ms, Meff, d, Aex, g)
    # k1 band: frequencies whose wave vector lies in the main lobe of the CPW spectrum (|rho(k)| > 0.5 max)
    hx1, _ = antenna_field(x, -20e-9, cpw(x0=0.0, **kw), 0.0)
    kr, rho = k_spectrum(x, hx1)
    pk = spectrum_peaks(kr, rho, rel=0.05, kmax=10e6)
    k1_ant = pk[0][0]
    rho_f = np.interp(ksim, kr, rho / rho.max())
    i1 = int(np.argmin(np.abs(np.where(good, ksim, np.inf) - k1_ant)))     # f at which k_sim = k1 of the antenna
    band = good & (rho_f > 0.5) & (np.abs(ksim - k1_ant) < 0.6 * k1_ant)
    sel = np.nonzero(band)[0]
    vg_band = np.median(vg_pick[sel])
    vg_band_th = np.median(vg_th[sel])
    k1_sim = ksim[i1]
    i_peak = int(np.argmax(np.abs(V12)))
    # periods delta_f between successive maxima of Im V12 in the band (Qin's method)
    im = np.imag(V12)
    mx = [i for i in sel[1:-1] if im[i] > im[i - 1] and im[i] >= im[i + 1]]
    dfp = np.diff(f[mx]) if len(mx) > 1 else np.array([np.nan])
    res = dict(label=label, B_T=B, Ms=Ms, Meff=Meff, k_rms_rel=float(rms), f_rms_Hz=float(df_rms), f_rms_rel=float(df_rel),
               f_k1_Hz=float(f[i1]), k1_sim_rad_per_m=float(k1_sim), k1_antenna=float(k1_ant),
               f_peak_V12_Hz=float(f[i_peak]), k_at_peak_V12=float(ksim[i_peak]), vg_pickup=float(vg_band),
               vg_analytic=float(vg_band_th), delta_f_mean_Hz=float(np.nanmean(dfp)),
               vg_delta_f=float(np.nanmean(dfp) * s), fmr_Hz=float(an.ks_omega(0, B, Ms, Meff, d, Aex, g) / (2 * np.pi)))
    # figure
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.4), constrained_layout=True)
    kk = np.linspace(0, 10e6, 300)
    ax[0].plot(kk * 1e-6, an.ks_omega(kk, B, Ms, Meff, d, Aex, g) * 1e-9 / (2 * np.pi), "k-", lw=0.8,
               label="Kalinikos-Slavin")
    gg = amp > 0.02 * amp.max()
    ax[0].plot(ksim[gg] * 1e-6, f[gg] * 1e-9, ".", ms=1.5, color="C3", label="mumax3 (phase of A)")
    ax[0].set_xlabel(r"k (rad/$\mu$m)")
    ax[0].set_ylabel("f (GHz)")
    ax[0].legend(frameon=False, fontsize=6)
    ax[1].plot(f * 1e-9, np.imag(V12) / np.abs(V12).max(), lw=0.6, label=r"Im $V_{12}$")
    ax[1].plot(f * 1e-9, np.abs(V12) / np.abs(V12).max(), "k", lw=0.6, label=r"$|V_{12}|$")
    ax[1].plot(f * 1e-9, np.abs(V11) / np.abs(V11).max(), "C2--", lw=0.6, label=r"$|V_{11}|$")
    ax[1].set_xlim(f[0] * 1e-9, min(f[-1], 3.2e9) * 1e-9)
    ax[1].set_xlabel("f (GHz)")
    ax[1].legend(frameon=False, fontsize=6)
    ax[2].plot(f[gg] * 1e-9, vg_th[gg] * 1e-3, "k-", lw=0.8, label=r"analytic $d\omega/dk$")
    ax[2].plot(f[gg] * 1e-9, vg_pick[gg] * 1e-3, ".", ms=1.5, color="C3", label=r"pickup phase $2\pi s/(d\phi/df)$")
    ax[2].set_ylim(0, 1.5 * np.nanmax(vg_th[gg]) * 1e-3)
    ax[2].set_xlabel("f (GHz)")
    ax[2].set_ylabel(r"$v_g$ (km/s)")
    ax[2].legend(frameon=False, fontsize=6)
    fig.suptitle(f"{label}: {B * 1e3:.1f} mT, Ms = {Ms * 1e-3:.0f} kA/m, Meff = {Meff * 1e-3:.0f} kA/m", fontsize=8)
    _save(fig, os.path.join(out, f"qin_{label}"))
    np.savetxt(os.path.join(out, f"qin_{label}.csv"),
               np.c_[f, ksim, kth, np.real(V12), np.imag(V12), np.abs(V11), vg_pick, vg_th], delimiter=",",
               header="f_Hz,k_sim,k_KS,ReV12,ImV12,absV11,vg_pickup,vg_KS", comments="")
    return res


def check_qin(a, out):
    plt = _plt()
    ok, allres = True, []
    runs = [(a.iso, "iso", 15.5e-3, 184e3, 184e3), (a.aniso, "aniso", 15.5e-3, 115e3, 184e3),
            (a.iso30, "iso_30mT", 30e-3, 184e3, 184e3)]
    for run, label, B, Ms, Meff in runs:
        if not run:
            continue
        r = analyze_qin(run, label, B, Ms, Meff, out, plt)
        allres.append(r)
        print(f"[{label}] FMR {r['fmr_Hz'] * 1e-9:.3f} GHz; k1 of the CPW {r['k1_antenna'] * 1e-6:.3f} rad/um is reached at "
              f"f = {r['f_k1_Hz'] * 1e-9:.3f} GHz; max |V12| at {r['f_peak_V12_Hz'] * 1e-9:.3f} GHz "
              f"(k = {r['k_at_peak_V12'] * 1e-6:.3f} rad/um)")
        ok &= verdict(f"qin {label} dispersion", r["f_rms_rel"] < TOL_DISP_F,
                      f"rms |f_KS(k_sim) - f| / f = {r['f_rms_rel']:.3%} ({r['f_rms_Hz'] * 1e-6:.1f} MHz; tol {TOL_DISP_F:.1%}); "
                      f"rms |k_sim - k_KS| / k_KS = {r['k_rms_rel']:.2%}")
        ok &= verdict(f"qin {label} v_g (pickup phase vs analytic)",
                      abs(r["vg_pickup"] / r["vg_analytic"] - 1) < TOL_VG,
                      f"{r['vg_pickup']:.0f} vs {r['vg_analytic']:.0f} m/s in the k1 band (tol {TOL_VG:.0%}); "
                      f"delta_f * s = {r['vg_delta_f']:.0f} m/s (delta_f = {r['delta_f_mean_Hz'] * 1e-6:.1f} MHz)")
        print(f"      wave vector at max |V12|: {r['k_at_peak_V12'] * 1e-6:.2f} rad/um vs Qin fit {QIN_FIT['k1'] * 1e-6} "
              f"(CST {QIN_CST['cpw_k1'] * 1e-6})")
        if label == "iso_30mT":
            ref = QIN_VG[30e-3]
            verdict("qin v_g(k1) at 30 mT vs experiment", abs(r["vg_pickup"] / ref - 1) < TOL_VG_EXP,
                    f"{r['vg_pickup']:.0f} vs measured {ref:.0f} m/s (tol {TOL_VG_EXP:.0%}; reported, not part of the code check)")
    # analytic extrapolation of v_g(k1) to the measured fields for both parameter sets
    print("analytic v_g(k1 = 0.72 rad/um) vs Qin's measurements:")
    for lab, Ms in (("iso (Ms = Meff = 184 kA/m)", 184e3), ("aniso (Ms = 115 kA/m)", 115e3)):
        v0 = an.ks_vg(0.72e6, 0.5e-3, Ms, 184e3, 40e-9, 3.5e-12, 2 * np.pi * 28e9)
        v30 = an.ks_vg(0.72e6, 30e-3, Ms, 184e3, 40e-9, 3.5e-12, 2 * np.pi * 28e9)
        v35 = an.ks_vg(0.34e6, 10e-3, Ms * 190 / 184, 190e3, 35e-9, 3.5e-12, 2 * np.pi * 28e9)
        print(f"  {lab:28s}: 0.5 mT {v0:5.0f} (meas. 3000)  30 mT {v30:5.0f} (meas. 1000)  "
              f"35 nm/10 mT/k=0.34: {v35:5.0f} (meas. 1670) m/s")
    with open(os.path.join(out, "qin_results.json"), "w") as fh:
        json.dump(allres, fh, indent=1)
    return ok


# ---------------------------------------------------------------------------------------------- decay
def check_decay(run, out):
    plt = _plt()
    f, x, A, step = _load(run)
    t = an.TALA38
    B = 121.33e-3
    xa = -25e-6
    az = A[0, :, 2].astype(complex)
    # The antenna also drives a local, non-propagating response that follows its field (power-law tails), which
    # dominates far from the CPW where the wave has decayed. Fit A_z = a e^{-(ik + 1/L) x'} + b h_x + c h_z over
    # 6-25 um from the CPW centre (variable projection: linear in a, b, c; least squares in k, L).
    from scipy.optimize import least_squares
    hx, hz = antenna_field(x, -t["d"] / 2 - 31e-9, cpw(2e-6, 1.5e-6, 2e-6, 150e-9, x0=xa), 0.0)
    s = (x > xa + 6e-6) & (x < xa + 25e-6)
    xx = x[s] - xa

    def _basis(p):
        return np.c_[np.exp(-1j * p[0] * 1e6 * xx - xx / (p[1] * 1e-6)), hx[s], hz[s]]

    def _res(p):
        B_ = _basis(p)
        co, *_ = np.linalg.lstsq(B_, az[s], rcond=None)
        r = az[s] - B_ @ co
        return np.r_[r.real, r.imag] / np.abs(az[s]).max()

    sol = least_squares(_res, [0.8, 2.5])
    k_sim, L_sim = sol.x[0] * 1e6, sol.x[1] * 1e-6
    co, *_ = np.linalg.lstsq(_basis(sol.x), az[s], rcond=None)
    # simple fits for comparison: log|A| slope and Talalaevskij's damped-oscillator fit of a snapshot (Eq. 4)
    pL = np.polyfit(x[s], np.log(np.abs(az[s])), 1)
    L_abs = -1 / pL[0]
    from scipy.optimize import curve_fit
    snap = np.real(az[s])
    p0 = [np.abs(az[s][0]), -k_sim, np.angle(az[s][0]) + np.pi / 2, L_sim, 0.0]
    try:
        popt, _ = curve_fit(lambda X, a0, k, ph, L, b: a0 * np.sin(k * X + ph) * np.exp(-X / L) + b, xx, snap,
                            p0=p0, maxfev=20000)
        L_fit, k_fit = abs(popt[3]), abs(popt[1])
    except RuntimeError:
        L_fit = k_fit = float("nan")
    L_th = an.ks_decay_length(k_sim, B, t["Ms"], t["Meff"], t["d"], t["alpha"], t["Aex"], t["gamma"])
    L_eq7 = an.de_latt(k_sim, B, t["Meff"], t["d"], t["alpha"], t["gamma"])
    k_th = an.ks_k_of_f(6e9, B, t["Ms"], t["Meff"], t["d"], t["Aex"], t["gamma"])[0]
    f_at_k = an.ks_omega(k_sim, B, t["Ms"], t["Meff"], t["d"], t["Aex"], t["gamma"]) / (2 * np.pi)
    ok = verdict("decay dispersion at 6 GHz", abs(f_at_k / 6e9 - 1) < TOL_DISP_F,
                 f"k_sim = {k_sim * 1e-6:.3f} rad/um (KS: {k_th * 1e-6:.3f}); f_KS(k_sim) = {f_at_k * 1e-9:.4f} GHz vs 6 GHz "
                 f"(tol {TOL_DISP_F:.1%}; 6 GHz is only {(6e9 - an.ks_omega(0, B, t['Ms'], t['Meff'], t['d'], t['Aex'], t['gamma']) / (2 * np.pi)) * 1e-6:.0f} MHz above the FMR, so k is ill-conditioned)")
    ok &= verdict("decay length vs analytic v_g/Gamma", abs(L_sim / L_th - 1) < TOL_L,
                  f"{L_sim * 1e6:.2f} um (wave + local-response fit; plain log|A| fit {L_abs * 1e6:.2f}, snapshot fit Eq. 4 "
                  f"{L_fit * 1e6:.2f} um) vs {L_th * 1e6:.2f} um "
                  f"(tol {TOL_L:.0%})")
    print(f"      Talalaevskij Eq. (7) at k_sim: {L_eq7 * 1e6:.2f} um (paper's Eq. 7 value: 3.0 um)")
    verdict("decay length vs experiment", abs(L_sim / TALA_L["measured"] - 1) < TOL_L_EXP,
            f"{L_sim * 1e6:.2f} vs measured {TALA_L['measured'] * 1e6:.1f} +- {TALA_L['err'] * 1e6:.1f} um "
            f"(tol {TOL_L_EXP:.0%}; reported, not part of the code check)")
    fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.4), constrained_layout=True)
    sp = (x > xa - 8e-6) & (x < xa + 30e-6)
    nrm = np.abs(az[sp]).max()
    d_ = (x[sp] - xa) * 1e6
    axs[0].plot(d_, np.real(az[sp]) / nrm, lw=0.6, color="C0", label=r"Re $A_z$ (snapshot)")
    axs[0].plot(d_, np.abs(az[sp]) / nrm, lw=0.8, color="k", label=r"$|A_z|$")
    axs[0].set_ylabel("amplitude (norm.)")
    axs[1].semilogy(d_, np.abs(az[sp]) / nrm, lw=0.8, color="k", label=r"$|A_z|$ (mumax3)")
    axs[1].semilogy(xx * 1e6, np.abs(co[0]) * np.exp(-xx / L_sim) / nrm, "C3--", lw=0.8,
                    label=rf"fitted wave, L = {L_sim * 1e6:.2f} $\mu$m")
    axs[1].semilogy(xx * 1e6, np.abs(co[1] * hx[s] + co[2] * hz[s]) / nrm, "C2:", lw=0.8,
                    label="fitted local response")
    axs[1].set_ylim(1e-6, 2)
    for a_ in axs:
        a_.axvspan(-4.5, 4.5, color="0.9", zorder=0)
        a_.set_xlabel(r"distance from the CPW centre ($\mu$m)")
        a_.legend(frameon=False, fontsize=6)
    axs[0].set_title("38-nm YIG, 6 GHz CW (grey: CPW)", fontsize=8)
    _save(fig, os.path.join(out, "decay_tala38"))
    with open(os.path.join(out, "decay_results.json"), "w") as fh:
        json.dump(dict(L_sim=L_sim, L_abs_fit=L_abs, L_snapshot_fit=L_fit, f_KS_at_k_sim=f_at_k, k_sim=k_sim, k_snapshot_fit=k_fit, k_KS=k_th, L_KS=L_th,
                       L_eq7=L_eq7, L_measured=TALA_L["measured"], B=B), fh, indent=1)
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("antenna")
    p.add_argument("-o", "--results", default="results")
    p = sub.add_parser("qin")
    p.add_argument("--iso")
    p.add_argument("--aniso")
    p.add_argument("--iso30")
    p.add_argument("-o", "--results", default="results")
    p = sub.add_parser("decay")
    p.add_argument("run")
    p.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    if a.cmd == "antenna":
        ok = check_antenna(a.results)
    elif a.cmd == "qin":
        ok = check_qin(a, a.results)
    else:
        ok = check_decay(a.run, a.results)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
