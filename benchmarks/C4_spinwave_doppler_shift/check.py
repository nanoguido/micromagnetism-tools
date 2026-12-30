"""Benchmark C4: current-induced spin-wave Doppler shift in a permalloy film (Zhang-Li torque).

Reads the mode maps of the four runs doppler_j{+1e12,-1e12,+2e12,-2e12}.mx3, computes f(k) for every run (spatial
FFT of the mode maps along x, frequency of maximum power for every k, tools/mmfmr/dispersion.py), and the
current-odd part

    δf(k) = [f_{+J}(k) - f_{-J}(k)] / 2,

which removes any current-independent non-reciprocity and the bias of the peak finder. The reference
(Vlaminck & Bailleul 2008; Eq. (1) of Haidar et al., arXiv:1311.0676) is δf = -u k / 2π with
u = μ_B P J / (|e| Ms) (mumax3: divided by 1 + ξ², here 1 + 1e-6). The drift velocity u_sim is the slope of
-2π δf(k) for 2Δk ≤ |k| ≤ K_MAX.

PASS if |u_sim / u_ref - 1| ≤ TOL for both current densities (this also checks δf ∝ J).

Usage: python check.py --p1 <+1e12 out> --m1 <-1e12 out> --p2 <+2e12 out> --m2 <-2e12 out> [-o figures]
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.dispersion import read_mode_map_stack, dispersion_from_maps, ridge, kalinikos_slavin, fd_k1  # noqa: E402
from mmfmr.current import MUB, QE  # noqa: E402

MS, AEX, B0, D, DX, POL, XI = 800e3, 13e-12, 0.1, 10e-9, 2.5e-9, 0.52, 0.001
K_MAX = 0.15e9      # rad/m, f_KS(K_MAX) ≈ 38 GHz, below the 40 GHz band of the mode maps
TOL = 0.03
K_EXP = (1.4e6, 7.8e6)   # rad/m, wave vectors of the experiment of Haidar et al. (10 and 40 nm films)


def branch(out):
    f, A, step = read_mode_map_stack(out)
    disp = dispersion_from_maps(f, A, step, axis="x", components=(0, 2), reduce="coherent")
    dk = disp.k[1] - disp.k[0]
    kr, fr, _ = ridge(disp, kmin=-K_MAX - dk / 2, kmax=K_MAX + dk / 2)
    idx = np.rint(kr / dk).astype(int)
    return dict(zip(idx, fr)), dk, disp


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("p1", "m1", "p2", "m2"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("-o", "--figures", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)

    res, ok = {}, True
    for J, (pp, mm) in ((1e12, (a.p1, a.m1)), (2e12, (a.p2, a.m2))):
        bp, dk, dp = branch(pp)
        bm, _, _ = branch(mm)
        idx = np.array(sorted(i for i in bp if i in bm and abs(i) >= 2))
        k = idx * dk
        df = np.array([(bp[i] - bm[i]) / 2 for i in idx])
        fav = np.array([(bp[i] + bm[i]) / 2 for i in idx])
        slope = np.sum(k * df) / np.sum(k * k)          # least squares through the origin
        u_sim = -2 * np.pi * slope
        # the Zhang-Li kernel uses central differences: (u·∇) -> i u sin(k dx)/dx on the grid
        kf = fd_k1(k, DX)
        u_fd = -2 * np.pi * np.sum(kf * df) / np.sum(kf * kf)
        u_ref = MUB * POL * J / (QE * MS * (1 + XI * XI))
        rel = u_sim / u_ref - 1
        resid = df - slope * k
        rel_fd = u_fd / (MUB * POL * J / (QE * MS * (1 + XI * XI))) - 1
        good = abs(rel) <= TOL
        ok &= good
        fks = kalinikos_slavin(k, MS, AEX, B0, D, np.pi / 2, dx=DX)
        res[J] = dict(k=k, df=df, u_sim=u_sim, u_ref=u_ref, fav=fav, fks=fks, dk=dk)
        print(f"[{'PASS' if good else 'FAIL'}] J = {J:.0e} A/m²: u_sim = {u_sim:.3f} m/s, u_ref = μB P J/(e Ms) = "
              f"{u_ref:.3f} m/s ({100 * rel:+.2f} %); rms residual of δf = -u k/2π: {np.sqrt(np.mean(resid ** 2)) / 1e6:.1f} MHz "
              f"({len(k)} k points, |k| ≤ {K_MAX / 1e9:.2f} rad/nm)")
        print(f"       fitted against sin(k dx)/dx (central-difference gradient of the Zhang-Li kernel): "
              f"u = {u_fd:.3f} m/s ({100 * rel_fd:+.2f} %)")
        print(f"       current-even part vs Kalinikos-Slavin (fd exchange): max |Δf|/f = "
              f"{np.max(np.abs(fav / fks - 1)) * 100:.2f} %")
    r = res[2e12]["u_sim"] / res[1e12]["u_sim"]
    print(f"[info] u(2e12)/u(1e12) = {r:.4f} (linear in J: 2)")
    # the experimental P from the simulated slope (as one would analyse a measurement with Eq. (1))
    for J in res:
        P_fit = res[J]["u_sim"] * QE * MS / (MUB * J)
        print(f"[info] P from the simulated shift (Eq. (1) of Haidar et al.), J = {J:.0e}: {P_fit:.4f} (input 0.52)")
    s = -MUB * POL / (2 * np.pi * QE * MS)
    print(f"[info] Doppler coefficient δf/(J k) = {s:.4e} Hz m³/(A rad); at J = 1e11 A/m² and k = 7.8 µm⁻¹ "
          f"(experimental range): δf = {s * 1e11 * K_EXP[1] / 1e6:.2f} MHz")

    try:
        from mmfmr.plot import _plt, style, save
        plt = _plt()
        style()
        fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
        for c, J in zip(("C0", "C1"), sorted(res)):
            rr = res[J]
            ax[0].plot(rr["k"] / 1e6, rr["df"] / 1e6, "o", ms=3, color=c, label=f"J = {J:.0e} A/m² (simulation)")
            kk = np.linspace(-K_MAX, K_MAX, 50)
            ax[0].plot(kk / 1e6, -rr["u_ref"] * kk / (2 * np.pi) / 1e6, "-", color=c, lw=1,
                       label=r"$-u k/2\pi$, $u = \mu_B P J/(e M_s)$")
        ax[0].axvspan(-K_EXP[1] / 1e6, K_EXP[1] / 1e6, color="0.9", zorder=0, label="experimental k range")
        ax[0].set_xlabel(r"$k$ (rad/µm)")
        ax[0].set_ylabel(r"$\delta f = [f_{+J}(k) - f_{-J}(k)]/2$ (MHz)")
        ax[0].legend(fontsize=6)
        rr = res[2e12]
        ax[1].plot(rr["k"] / 1e6, rr["fav"] / 1e9, ".", ms=3, label="simulation, current-even part")
        ax[1].plot(rr["k"] / 1e6, rr["fks"] / 1e9, "-", lw=1, label="Kalinikos–Slavin (DE)")
        ax[1].set_xlabel(r"$k$ (rad/µm)")
        ax[1].set_ylabel("f (GHz)")
        ax[1].legend(fontsize=7)
        fig.tight_layout()
        save(fig, os.path.join(a.figures, "doppler_shift"))
    except Exception as e:
        print("no figure:", e)

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
