"""Benchmark B1: curvature-induced asymmetric spin-wave dispersion of a permalloy nanotube in the vortex state.

Reads the output of tube_vortex.mx3 (mode maps of m_z in the central 1.6 um of the tube), averages them over the
shell in azimuthal bins, Fourier-transforms along z and phi (mmfmr.tube_dispersion) and compares the n = 0 branch
with the analytic dispersion of Otálora et al., PRL 117, 227203 (2016), Eqs. (1)-(3) (analytic.py), and the
asymmetry Δf(k) = f(k) - f(-k) with their Eq. (5).

Checks (tolerances below):
  * vortex state: <m . e_phi> over the tube > 0.99
  * n = 0 branch: rms relative deviation of f_sim(k) from Eq. (1) for 10 <= |k| <= 120 rad/um
  * asymmetry: max |Δf| and the k where it occurs vs Eq. (5); sign of Δf vs the circulation (reported)

Usage: python check.py <input.out> [-o results]
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, HERE)
from mmfmr.io import read_ovf, Mesh  # noqa: E402
from mmfmr.tube_dispersion import load_tube_maps, tube_kn_spectrum, ridge, asymmetry  # noqa: E402
import analytic as an  # noqa: E402

P = dict(r=20e-9, R=30e-9, Ms=1.0 / an.MU0, Aex=13e-12, B0=0.080)
KMIN, KMAX = 10e6, 120e6
TOL_VORTEX = 0.99
TOL_F = 0.05          # rms relative deviation of the n = 0 branch
TOL_DF = 0.20         # max |Δf| relative
TOL_KDF = 0.25        # k of max |Δf| relative
TOL_TX = 0.05         # rms relative deviation from TetraX (m = 0)


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.6})
    return plt


def _save(fig, base):
    fig.savefig(base + ".png", dpi=200, bbox_inches="tight")
    fig.savefig(base + ".pdf", bbox_inches="tight")


def verdict(name, ok, msg):
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {msg}")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_dir")
    ap.add_argument("-o", "--results", default="results")
    ap.add_argument("--nphi", type=int, default=64)
    ap.add_argument("--tetrax", default=os.path.join(HERE, "figures", "tetrax_dispersion.csv"),
                    help="TetraX dispersion from tetrax_tube.py (optional third comparison)")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    ok = True

    # ---- vortex state
    m0, n, step = read_ovf(os.path.join(a.out_dir, "m_relaxed.ovf"))
    X, Y, Z = Mesh(tuple(n), tuple(step)).grids()
    mag = np.linalg.norm(m0, axis=-1) > 0.5
    ph = np.arctan2(Y, X)
    mphi = (-m0[..., 0] * np.sin(ph) + m0[..., 1] * np.cos(ph))[mag].mean()
    ok &= verdict("vortex state", mphi > TOL_VORTEX, f"<m . e_phi> = {mphi:.4f} (> {TOL_VORTEX})")
    circulation = np.sign(mphi)

    # ---- f(k, n) from the mode maps
    f, z, phi, A = load_tube_maps(a.out_dir, comp=2, rmin=P["r"] - 0.1e-9, rmax=P["R"] + 0.1e-9, nphi=a.nphi)
    nv, k, Pw = tube_kn_spectrum(A, z, phi, window="hann", pad=4, nmax=3)
    np.savez_compressed(os.path.join(a.results, "fkn.npz"), f=f, k=k, n=nv, P=Pw.astype(np.float32))
    i0 = int(np.nonzero(nv == 0)[0][0])
    sel = np.abs(k) <= 160e6
    fr = ridge(Pw[:, i0][:, sel], f, k[sel], rel=1e-4, fmin=2e9)
    ks = k[sel]

    ker = an.TubeKernels(P["r"], P["R"])
    fth = an.dispersion(ks, P["r"], P["R"], P["Ms"], P["Aex"], P["B0"], kernels=ker)
    band = (np.abs(ks) >= KMIN) & (np.abs(ks) <= KMAX) & np.isfinite(fr)
    rel = (fr[band] - fth[band]) / fth[band]
    rms = np.sqrt(np.mean(rel ** 2))
    # with the opposite chirality convention the analytic curve is mirrored: report which one fits
    fth_m = fth[::-1] if np.allclose(ks, -ks[::-1]) else an.dispersion(-ks, **{kk: P[kk] for kk in ("r", "R", "Ms", "Aex")},
                                                                        B0=P["B0"], kernels=ker)
    rms_m = np.sqrt(np.mean(((fr[band] - fth_m[band]) / fth_m[band]) ** 2))
    mirrored = rms_m < rms
    print(f"n = 0 branch: rms deviation from Eq. (1) = {rms:.2%} (as printed), {rms_m:.2%} (kz -> -kz)")
    best = min(rms, rms_m)
    ok &= verdict("n = 0 dispersion", best < TOL_F,
                  f"rms |f_sim - f_Eq1| / f_Eq1 = {best:.2%} for {KMIN * 1e-6:.0f} <= |k| <= {KMAX * 1e-6:.0f} rad/um "
                  f"(tol {TOL_F:.0%}){'; analytic curve mirrored' if mirrored else ''}")
    f0_sim = fr[np.argmin(np.abs(ks))]
    print(f"      k = 0: f_sim = {f0_sim * 1e-9:.2f} GHz, Eq. (1) {an.fmr_limit(P['r'], P['R'], P['Ms'], P['Aex'], P['B0']) * 1e-9:.2f} GHz")

    # ---- asymmetry Δf(k) = f(k) - f(-k)
    kp, dfs = asymmetry(ks, fr)
    dft = an.asymmetry(kp, P["r"], P["R"], P["Ms"], kernels=ker)
    if mirrored:
        dft = -dft
    s = (kp >= KMIN) & (kp <= KMAX) & np.isfinite(dfs)
    i_s = np.argmax(np.abs(np.where(s, dfs, 0)))
    i_t = np.argmax(np.abs(np.where(s, dft, 0)))
    print(f"asymmetry: sim max |Δf| = {abs(dfs[i_s]) * 1e-9:.2f} GHz at k = {kp[i_s] * 1e-6:.1f} rad/um; "
          f"Eq. (5): {abs(dft[i_t]) * 1e-9:.2f} GHz at k = {kp[i_t] * 1e-6:.1f} rad/um")
    ok &= verdict("asymmetry amplitude", abs(abs(dfs[i_s]) / abs(dft[i_t]) - 1) < TOL_DF,
                  f"max |Δf| {abs(dfs[i_s]) * 1e-9:.2f} vs {abs(dft[i_t]) * 1e-9:.2f} GHz (tol {TOL_DF:.0%})")
    ok &= verdict("asymmetry position", abs(kp[i_s] / kp[i_t] - 1) < TOL_KDF,
                  f"k(max|Δf|) {kp[i_s] * 1e-6:.1f} vs {kp[i_t] * 1e-6:.1f} rad/um (tol {TOL_KDF:.0%})")
    sgn = np.sign(np.nanmedian(dfs[s]))
    print(f"      sign: f(k) {'>' if sgn > 0 else '<'} f(-k) for k > 0 (k > 0 = propagation towards +z), "
          f"circulation of m {'+phi (counter-clockwise from +z)' if circulation > 0 else '-phi'}")
    np.savetxt(os.path.join(a.results, "asymmetry.csv"), np.c_[kp, dfs, dft], delimiter=",",
               header="k_rad_per_m,df_sim_Hz,df_Eq5_Hz", comments="")
    np.savetxt(os.path.join(a.results, "dispersion_n0.csv"), np.c_[ks, fr, fth], delimiter=",",
               header="k_rad_per_m,f_sim_Hz,f_Eq1_Hz", comments="")

    # ---- TetraX (finite-element dynamic matrix, same circulation +phi and field): an independent code
    tx = None
    if a.tetrax and os.path.exists(a.tetrax):
        d = np.genfromtxt(a.tetrax, delimiter=",", skip_header=1)
        tx = d[d[:, 1] == 0][:, [0, 2]]
        tx = tx[np.argsort(tx[:, 0])]
        ftx = np.interp(ks, tx[:, 0], tx[:, 1], left=np.nan, right=np.nan)
        m_ = band & np.isfinite(ftx)
        rms_tx = np.sqrt(np.mean(((fr[m_] - ftx[m_]) / ftx[m_]) ** 2))
        sgn_tx = np.sign(np.nanmedian(np.interp(kp[s], tx[:, 0], tx[:, 1]) - np.interp(-kp[s], tx[:, 0], tx[:, 1])))
        ok &= verdict("n = 0 dispersion vs TetraX", rms_tx < TOL_TX,
                      f"rms |f_sim - f_TetraX| / f_TetraX = {rms_tx:.2%} (tol {TOL_TX:.0%})")
        ok &= verdict("sign of the asymmetry vs TetraX", sgn_tx == sgn,
                      f"mumax3 {'f(k) > f(-k)' if sgn > 0 else 'f(k) < f(-k)'}, TetraX "
                      f"{'f(k) > f(-k)' if sgn_tx > 0 else 'f(k) < f(-k)'} (k > 0 along +z, same circulation)")

    # ---- figures
    plt = _plt()
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.6), constrained_layout=True)
    for ax, nn in zip(axes, (0, 1, -1)):
        j = int(np.nonzero(nv == nn)[0][0])
        img = Pw[:, j][:, sel]
        img = np.log10(img / max(img.max(), 1e-300) + 1e-12)   # each n normalized to its own maximum
        ax.pcolormesh(ks * 1e-6, f * 1e-9, img, vmin=-5, vmax=0, cmap="magma", shading="auto", rasterized=True)
        ax.set_title(f"n = {nn:+d}" if nn else "n = 0")
        ax.set_xlabel(r"$k_z$ (rad/$\mu$m)")
        ax.set_xlim(-150, 150)
        ax.set_ylim(f[0] * 1e-9, f[-1] * 1e-9)
    kk = np.linspace(-150e6, 150e6, 301)
    ff = an.dispersion(-kk if mirrored else kk, P["r"], P["R"], P["Ms"], P["Aex"], P["B0"], kernels=ker)
    axes[0].plot(kk * 1e-6, ff * 1e-9, "c--", lw=0.8, label="Otálora Eq. (1)")
    if tx is not None:
        axes[0].plot(tx[:, 0] * 1e-6, tx[:, 1] * 1e-9, ":", color="lime", lw=0.9, label="TetraX")
    axes[0].plot(ks[band] * 1e-6, fr[band] * 1e-9, "w.", ms=1.5, label="mumax3 ridge")
    axes[0].legend(frameon=False, fontsize=6, labelcolor="w", loc="lower center")
    axes[0].set_ylabel("f (GHz)")
    _save(fig, os.path.join(a.results, "dispersion_fkn"))

    fig, ax = plt.subplots(figsize=(3.4, 2.4), constrained_layout=True)
    kq = np.linspace(1e6, 150e6, 150)
    dq = an.asymmetry(kq, P["r"], P["R"], P["Ms"], kernels=ker) * (-1 if mirrored else 1)
    ax.plot(kq * 1e-6, dq * 1e-9, "k-", lw=0.8, label="Eq. (5)")
    if tx is not None:
        kt = kq
        ax.plot(kt * 1e-6, (np.interp(kt, tx[:, 0], tx[:, 1]) - np.interp(-kt, tx[:, 0], tx[:, 1])) * 1e-9,
                "--", color="C2", lw=0.9, label="TetraX")
    ax.plot(kp[s] * 1e-6, dfs[s] * 1e-9, "o", ms=2, color="C3", label="mumax3")
    ax.axhline(0, color="0.7", lw=0.5)
    ax.set_xlabel(r"$k_z$ (rad/$\mu$m)")
    ax.set_ylabel(r"$\Delta f = f(k_z) - f(-k_z)$ (GHz)")
    ax.legend(frameon=False, fontsize=7)
    _save(fig, os.path.join(a.results, "asymmetry"))

    res = dict(vortex_mphi=float(mphi), rms_rel=float(best), mirrored=bool(mirrored), f0_sim=float(f0_sim),
               max_df_sim=float(abs(dfs[i_s])), k_max_df_sim=float(kp[i_s]), max_df_eq5=float(abs(dft[i_t])),
               k_max_df_eq5=float(kp[i_t]), sign_df=float(sgn))
    with open(os.path.join(a.results, "results.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"figures in {a.results}/: dispersion_fkn.png, asymmetry.png")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
