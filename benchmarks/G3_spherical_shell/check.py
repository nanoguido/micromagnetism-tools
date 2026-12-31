"""Benchmark G3: curvature-stabilized states of a thin spherical shell (Kravchuk et al., PRB 94, 144402 (2016)).

Reads the output folders of input.mx3 (0.5 nm cells, 4 cells through the 2 nm shell) and input_fine.mx3 (1/3 nm,
6 cells) and compares with the axially symmetric solutions of sphere_reference.py (reference.csv):
  * hedgehog m = n: E = E_BP = 8π A t exactly (any R, any t);
  * onion energy E_onion(R) and the radius R0 where it equals the hedgehog energy (paper: 1.842 l);
  * for R > R1 (paper 2.458 l) the onion seeded with a reversed cap relaxes to a skyrmion (no DMI), lower in
    energy than the symmetric onion; its lateral radius (m·n = 0) vs the 1D solution.
Energies are in units of E_BP with t_eff = V/(4πR²). The staircase error is ∝ cell size, so results are
extrapolated linearly to zero cell size: X_0 = 3 X(1/3 nm) - 2 X(1/2 nm).
Writes figures/g3_sphere.(png|pdf), results.csv and prints PASS/FAIL.

Usage: python check.py <input.out of input.mx3> <input.out of input_fine.mx3> [-o figures]
"""
import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.io import read_ovf  # noqa: E402

ELL, AEX = 10e-9, 1e-11
TOL_HH = 0.02       # hedgehog energy (extrapolated) vs E_BP, relative
TOL_E = 0.03        # onion and skyrmion energies (extrapolated) vs 1D, relative
TOL_R0 = 0.03       # R0, relative
TOL_RS = 0.08       # skyrmion lateral radius (extrapolated) vs 1D, relative
R0_PAPER, R1_PAPER = 1.842, 2.458


def load(out, grid=None, res=None):
    """results.txt -> {(R, state): ...}; with grid set, only rows of that grid (last column) of a combined run."""
    res = {} if res is None else res
    for line in open(os.path.join(out, "results.txt")):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        Rl, st = float(f[0]), f[1]
        if grid is not None and int(f[8]) != grid:
            continue
        E, Eex, V, K = float(f[2]), float(f[3]), float(f[5]), float(f[7])
        teff = V / (4 * np.pi * (Rl * ELL) ** 2)
        res[(Rl, st)] = dict(E=(E + K * V) / (8 * np.pi * AEX * teff), Eex=Eex / (8 * np.pi * AEX * teff), V=V)
    return res


def lateral_radius(mnfile, Rl):
    """Lateral radius (l) of the m·n = 0 line from an m·n map (azimuthal average vs polar angle)."""
    mn, n, step = read_ovf(mnfile)
    mn = mn[..., 0]
    nz, ny, nx = mn.shape
    c = step[0]
    ax = [(np.arange(k) - 0.5 * (k - 1)) * c for k in (nx, ny, nz)]
    Z, Y, X = np.meshgrid(ax[2], ax[1], ax[0], indexing="ij")
    ins = mn != 0
    w = mn[ins]
    P = np.stack([X[ins], Y[ins], Z[ins]])
    P /= np.linalg.norm(P, axis=0)
    # the texture can rotate as a whole on the sphere (zero mode): use the axis through the m·n < 0 core
    c = np.sum(P * np.clip(-w, 0, None), axis=1)
    axis = -c / np.linalg.norm(c) if np.linalg.norm(c) > 0 else np.array([0, 0, 1.0])
    th = np.arccos(np.clip(axis @ P, -1, 1))    # polar angle from the pole opposite to the core
    edges = np.linspace(0, np.pi, 181)
    k = np.digitize(th, edges)
    tc = np.array([th[k == i].mean() for i in range(1, len(edges)) if np.count_nonzero(k == i) > 3])
    mc = np.array([w[k == i].mean() for i in range(1, len(edges)) if np.count_nonzero(k == i) > 3])
    j = np.nonzero(np.sign(mc[1:]) != np.sign(mc[:-1]))[0]
    zs = [tc[i] + (tc[i + 1] - tc[i]) * (-mc[i]) / (mc[i + 1] - mc[i]) for i in j]
    return [Rl * np.sin(t) for t in zs], tc, mc, -axis


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("coarse")
    ap.add_argument("fine")
    ap.add_argument("skyrmion", help="input.out of input_skyrmion.mx3 (overrides the skyrmion states)")
    ap.add_argument("-o", "--figures", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)
    ref = np.loadtxt(os.path.join(HERE, "reference.csv"), delimiter=",")
    refd = {round(r[0], 3): r for r in ref}
    R0_ref = float(open(os.path.join(HERE, "reference.csv")).readline().split("=")[1])
    rc, rf = load(a.coarse), load(a.fine)
    for k in [k for k in list(rc) + list(rf) if k[1] == "skyrmion"]:
        rc.pop(k, None), rf.pop(k, None)       # first attempt (reversed cap) was in the hedgehog sector
    load(a.skyrmion, 0, rc)
    load(a.skyrmion, 1, rf)
    Rs_all = sorted({k[0] for k in rc if k[1] == "onion"})
    Rs = [R for R in Rs_all if (R, "onion") in rf and (R, "hedgehog") in rf]
    ex = lambda key: 3 * rf[key]["E"] - 2 * rc[key]["E"]

    rows, ok, checks = [], True, []
    print(f"{'R/l':>5} {'hedgehog c/f/extr':>22} {'onion c/f/extr':>22} {'onion 1D':>8} {'skyrm extr':>10} "
          f"{'sky 1D':>7} {'r_sky c/f/extr (l)':>22} {'r 1D':>6}")
    for R in Rs:
        hh = [rc[(R, "hedgehog")]["E"], rf[(R, "hedgehog")]["E"], ex((R, "hedgehog"))]
        on = [rc[(R, "onion")]["E"], rf[(R, "onion")]["E"], ex((R, "onion"))]
        if (R, "skyrmion") in rc and (R, "skyrmion") in rf:
            sk = [rc[(R, "skyrmion")]["E"], rf[(R, "skyrmion")]["E"], ex((R, "skyrmion"))]
        else:
            sk = [np.nan] * 3
        i = [k for k in refd if abs(k - R) < 1e-6]
        r1d = refd[i[0]] if i else [R, np.nan, np.nan, np.nan]
        isky = sk[2] < on[2] - 0.01
        radii = []
        for g in (0, 1):
            f = os.path.join(a.skyrmion, f"mn_skyrmion_{Rs_all.index(R)}_g{g}.ovf")
            zs = []
            if os.path.exists(f):
                zs, _, _, ax_ = lateral_radius(f, R)
                if g == 1:
                    print(f"      R={R}: core axis on the 1/3 nm grid: ({ax_[0]:+.2f}, {ax_[1]:+.2f}, {ax_[2]:+.2f})")
            radii.append(min(zs) if zs else np.nan)
        radii.append(3 * radii[1] - 2 * radii[0])
        print(f"{R:>5.2f} {hh[0]:>7.4f}{hh[1]:>7.4f}{hh[2]:>8.4f} {on[0]:>7.4f}{on[1]:>7.4f}{on[2]:>8.4f} "
              f"{r1d[1]:>8.4f} {sk[2]:>10.4f} {r1d[2]:>7.4f} {radii[0]:>7.3f}{radii[1]:>7.3f}{radii[2]:>8.3f} "
              f"{r1d[3]:>6.3f}")
        rows.append(dict(R_l=R, E_hedgehog_c=hh[0], E_hedgehog_f=hh[1], E_hedgehog_extrap=hh[2],
                         E_onion_c=on[0], E_onion_f=on[1], E_onion_extrap=on[2], E_onion_1d=r1d[1],
                         E_skyrmion_c=sk[0], E_skyrmion_f=sk[1], E_skyrmion_extrap=sk[2], E_skyrmion_1d=r1d[2],
                         skyrmion_formed=isky, r_sky_c=radii[0], r_sky_f=radii[1], r_sky_extrap=radii[2],
                         r_sky_1d=r1d[3]))
        checks.append((f"R={R}: hedgehog E = {hh[2]:.4f} vs E_BP", abs(hh[2] - 1), TOL_HH))
        if np.isfinite(r1d[1]):
            checks.append((f"R={R}: onion E = {on[2]:.4f} vs 1D {r1d[1]:.4f}", abs(on[2] / r1d[1] - 1), TOL_E))
        if np.isfinite(r1d[3]):
            checks.append((f"R={R}: skyrmion formed (E_sky < E_onion)", 0 if isky else 1, 0))
            checks.append((f"R={R}: skyrmion E = {sk[2]:.4f} vs 1D {r1d[2]:.4f}", abs(sk[2] / r1d[2] - 1), TOL_E))
            checks.append((f"R={R}: skyrmion radius {radii[2]:.3f} l vs 1D {r1d[3]:.3f} l",
                           abs(radii[2] / r1d[3] - 1), TOL_RS))
        elif np.isfinite(sk[2]):
            print(f"      R={R} < R1 (1D): on the 0.5 nm grid the asymmetric seed gives "
                  f"{'a skyrmion below the onion' if sk[0] < on[0] else 'no state below the onion'} "
                  "(reported, not gated: the staircase exchange deficit shifts R1 on each grid)")
    # R0: zero of E_onion - E_hedgehog (both from the simulation, extrapolated), linear interpolation
    x = np.array(Rs)
    y = np.array([r["E_onion_extrap"] - r["E_hedgehog_extrap"] for r in rows])
    k = np.nonzero((y[:-1] < 0) & (y[1:] >= 0))[0]
    R0 = x[k[0]] - y[k[0]] * (x[k[0] + 1] - x[k[0]]) / (y[k[0] + 1] - y[k[0]]) if len(k) else np.nan
    print(f"R0 (onion = hedgehog): {R0:.4f} l; 1D {R0_ref:.4f} l; paper {R0_PAPER} l")
    checks.append((f"R0 = {R0:.4f} l vs {R0_ref:.4f} l", abs(R0 / R0_ref - 1), TOL_R0))
    # ext_ProfileTube sphere (radial thickness): hedgehog energy, both grids
    for lab, r in (("0.5 nm", rc), ("1/3 nm", rf)):
        p = r.get((2.0, "hedgehog_profiletube_seed"))
        if p:
            # t_eff of the ProfileTube shell computed with its own volume
            print(f"ext_ProfileTube sphere (R = 2 l, radial thickness) {lab}: E_exch(m=n)/E_BP = "
                  f"{p['Eex']:.4f} (Ellipsoid shell: {r[(2.0, 'hedgehog_seed')]['Eex']:.4f}; exact 1)")
    for name, err, tol in checks:
        good = err <= tol
        ok &= good
        print(f"  {'ok  ' if good else 'FAIL'} {name}: {err:.3g} (tol {tol:g})")

    with open(os.path.join(HERE, "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    ax[0].plot(ref[:, 0], ref[:, 1], "k-", label="onion, 1D")
    ax[0].plot(ref[:, 0], ref[:, 2], "k--", label="skyrmion, 1D")
    ax[0].axhline(1, color="0.5", lw=1, label="hedgehog, exact (E_BP)")
    for key, mk, lab in (("E_onion", "o", "onion"), ("E_skyrmion", "s", "skyrmion"), ("E_hedgehog", "^", "hedgehog")):
        ax[0].plot(x, [r[key + "_c"] for r in rows], mk, mfc="none", color="C0", label=f"{lab}, 0.5 nm")
        ax[0].plot(x, [r[key + "_extrap"] for r in rows], mk, color="C3", label=f"{lab}, extrapolated")
    ax[0].axvline(R0_ref, color="k", ls=":", lw=1)
    ax[0].set_xlabel("sphere radius R (l)")
    ax[0].set_ylabel("E / E_BP")
    ax[0].legend(fontsize=7)
    ax[1].plot(ref[:, 0], ref[:, 3], "k-", label="1D")
    ax[1].plot(x, [r["r_sky_c"] for r in rows], "o", mfc="none", label="0.5 nm")
    ax[1].plot(x, [r["r_sky_f"] for r in rows], "o", mfc="none", label="1/3 nm")
    ax[1].plot(x, [r["r_sky_extrap"] for r in rows], "o", color="C3", label="extrapolated")
    ax[1].axvline(R1_PAPER, color="k", ls=":", lw=1, label="R1 (paper)")
    ax[1].set_xlabel("sphere radius R (l)")
    ax[1].set_ylabel("lateral radius of the m·n = 0 line (l)")
    ax[1].legend(fontsize=7)
    fig.suptitle("G3 · thin spherical shell, D = 0 (Kravchuk et al. 2016)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(a.figures, f"g3_sphere.{ext}"), dpi=150)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
