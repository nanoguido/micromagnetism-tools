"""Benchmark C1: SOT-driven Néel skyrmion in a flat film vs the Thiele equation.

Reads the output folder of input.mx3 and
  * computes the Thiele prediction (vx, vy) from the relaxed skyrmion (gyrotensor G, dissipation D and SOT force F
    integrated numerically from m_relaxed.ovf, see tools/mmfmr/current.py);
  * fits the simulated velocity of every case (ext_bubblepos, 0.2-1 ns after the current is switched on);
  * checks that the fork's ext_Jhm (curvilinear SOT with n = z) reproduces the standard mumax3 recipe
    (J = (0,0,j), FixedLayer = (0,1,0), Pol = θ_SH) trajectory point by point.
Writes figures/velocity_vs_j.(png|pdf), results.csv and prints PASS/FAIL.

Usage: python check.py input.out [-o figures]
"""
import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.io import read_table, read_ovf  # noqa: E402
from mmfmr.current import thiele_sot, sot_field, fit_velocity  # noqa: E402

# parameters of input.mx3
MS, ALPHA, THETA, THK = 580e3, 0.3, 0.1, 0.4e-9
P = (0.0, 1.0, 0.0)          # polarization z × x
T_SKIP = 0.2e-9              # transient skipped in the fit

TOL_V = 0.10                 # |v_sim - v_Thiele| / |v_Thiele| (j <= 2e11)
TOL_ANGLE = 3.0              # deg, skyrmion Hall angle
TOL_SAME = 1e-3              # max |Δr| / travelled distance between ext_Jhm and the standard recipe,
TOL_SAME_ABS = 20e-12        # or 20 pm (2 % of a cell), the level of adaptive time-step differences


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", help="output folder of input.mx3 (input.out)")
    ap.add_argument("-o", "--figures", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)

    m, n, step = read_ovf(os.path.join(a.out, "m_relaxed.ovf"))
    m2 = m[0]                                    # (ny, nx, 3)
    tab = read_table(os.path.join(a.out, "table.txt"))
    t, case, jcol = tab["t"], tab["case"], tab["j"]
    x, y = tab["ext_bubbleposx"], tab["ext_bubbleposy"]

    rows, traj = [], {}
    for c in np.unique(case[case >= 0]).astype(int):
        s = case == c
        # the first row of every case is the switch-on time (TableSave in input.mx3)
        tc, xc, yc = t[s] - t[s][0], x[s] - x[s][0], y[s] - y[s][0]
        j = jcol[s][0]
        vx, ex = fit_velocity(tc, xc, tmin=T_SKIP)
        vy, ey = fit_velocity(tc, yc, tmin=T_SKIP)
        (tvx, tvy), tens, F = thiele_sot(m2, step, ALPHA, P, sot_field(j, THETA, MS, THK), periodic=True)
        method = "ext_Jhm" if c % 2 == 0 else "FixedLayer"
        rows.append(dict(case=c, method=method, j=j, vx=vx, vy=vy, vx_thiele=tvx, vy_thiele=tvy,
                         angle=np.degrees(np.arctan2(vy, vx)), angle_thiele=np.degrees(np.arctan2(tvy, tvx))))
        traj[c] = (tc, xc, yc)

    print(f"relaxed skyrmion: Q = {tens['Q']:+.3f}, D/(4π) = {tens['D'] / (4 * np.pi):.3f}, "
          f"D_xx/D_yy = {tens['Dxx'] / tens['Dyy']:.4f}, area(mz<0) radius = "
          f"{np.sqrt((m2[..., 2] < 0).sum() * step[0] * step[1] / np.pi) * 1e9:.2f} nm")
    print(f"Thiele: tan θ_SkH = G/(α D) = {tens['Gxy'] / (ALPHA * tens['D']):+.3f}")
    print(f"{'case':>4} {'method':>10} {'j (A/m²)':>9} {'vx':>8} {'vy':>8} {'vx_Th':>8} {'vy_Th':>8} "
          f"{'θ_SkH':>7} {'θ_Th':>7}")
    for r in rows:
        print(f"{r['case']:4d} {r['method']:>10} {r['j']:9.2e} {r['vx']:8.2f} {r['vy']:8.2f} {r['vx_thiele']:8.2f} "
              f"{r['vy_thiele']:8.2f} {r['angle']:7.2f} {r['angle_thiele']:7.2f}")

    with open(os.path.join(a.figures, "..", "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    ok = True
    # 1. Thiele agreement (rigid-skyrmion regime)
    for r in rows:
        if r["j"] > 2.01e11:
            continue
        v, vt = np.hypot(r["vx"], r["vy"]), np.hypot(r["vx_thiele"], r["vy_thiele"])
        good = abs(v - vt) / vt < TOL_V and abs(r["angle"] - r["angle_thiele"]) < TOL_ANGLE
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] case {r['case']} ({r['method']}, j={r['j']:.1e}): |v| = {v:.2f} m/s "
              f"vs Thiele {vt:.2f} m/s ({100 * (v / vt - 1):+.1f} %), θ_SkH = {r['angle']:.2f}° vs {r['angle_thiele']:.2f}°")
    # 2. ext_Jhm == standard recipe
    for c in sorted(traj):
        if c % 2:
            continue
        t0, x0, y0 = traj[c]
        t1, x1, y1 = traj[c + 1]
        # compare at the times since switch-on present in both tables (each case starts at a multiple of 1 ns,
        # but the autosave rows of the first 20 ps differ: interpolating across the initial transient is not exact)
        common = np.intersect1d(np.round(t0 * 1e13), np.round(t1 * 1e13))
        i0 = np.searchsorted(np.round(t0 * 1e13), common)
        i1 = np.searchsorted(np.round(t1 * 1e13), common)
        tt = t0[i0]
        dx, dy = x0[i0] - x1[i1], y0[i0] - y1[i1]
        dist = np.hypot(np.interp(tt[-1], t0, x0), np.interp(tt[-1], t0, y0))
        dev = np.max(np.hypot(dx, dy))
        good = dev < max(TOL_SAME * dist, TOL_SAME_ABS)
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] ext_Jhm vs FixedLayer recipe, j={rows[c]['j']:.1e}: max |Δr| = "
              f"{dev * 1e12:.3f} pm over {dist * 1e9:.1f} nm")
    # 3. linearity v ∝ j of the fork's runs
    js = np.array([r["j"] for r in rows if r["method"] == "ext_Jhm"])
    vs = np.array([np.hypot(r["vx"], r["vy"]) for r in rows if r["method"] == "ext_Jhm"])
    mob = vs / js
    lin = (mob.max() - mob.min()) / mob.mean()
    print(f"[info] mobility |v|/j = {', '.join(f'{v:.3e}' for v in mob)} m³/(A s) (spread {100 * lin:.1f} %)")

    try:
        from mmfmr.plot import _plt, style, save
        plt = _plt()
        style()
        fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
        jj = np.linspace(0, js.max() * 1.05, 50)
        r0 = rows[0]
        kx, ky = r0["vx_thiele"] / r0["j"], r0["vy_thiele"] / r0["j"]
        for meth, mk in (("ext_Jhm", "o"), ("FixedLayer", "x")):
            sel = [r for r in rows if r["method"] == meth]
            ax[0].plot([r["j"] / 1e11 for r in sel], [r["vx"] for r in sel], mk, color="C0", label=f"$v_x$ {meth}")
            ax[0].plot([r["j"] / 1e11 for r in sel], [r["vy"] for r in sel], mk, color="C1", label=f"$v_y$ {meth}")
        ax[0].plot(jj / 1e11, kx * jj, "-", color="C0", lw=1, label="Thiele")
        ax[0].plot(jj / 1e11, ky * jj, "-", color="C1", lw=1)
        ax[0].set_xlabel(r"$j$ ($10^{11}$ A/m$^2$)")
        ax[0].set_ylabel("velocity (m/s)")
        ax[0].legend(fontsize=7)
        for c in sorted(traj):
            if c % 2 == 0:
                tc, xc, yc = traj[c]
                ax[1].plot(xc * 1e9, yc * 1e9, label=f"j={rows[c]['j']:.1e}")
        ax[1].set_xlabel("x (nm)")
        ax[1].set_ylabel("y (nm)")
        ax[1].set_aspect("equal", "datalim")
        ax[1].legend(fontsize=7)
        fig.tight_layout()
        save(fig, os.path.join(a.figures, "velocity_vs_j"))
    except Exception as e:  # figures are optional
        print("no figure:", e)

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
