"""Benchmark G1: flat limit of the height-field films of the fork (ext_ProfileHeight, ext_NormalFromHeight).

Reads the output folder of input.mx3 (results.txt, mn_case*.ovf) and, for every case,
  * the skyrmion energy ΔE = E_skyrmion - E_uniform (edges cancel), in units of E_BP = 8π A t;
  * the skyrmion radius R (m·n = 0), measured in the film plane: azimuthal average of m·n around the
    skyrmion centre as a function of the in-film distance, linear interpolation of the zero crossing.
Compares the h = const film with the plain mumax3 film (must be identical), the tilted films with the flat one
(staircase discretization) and the flat film with the continuum solution of the radial skyrmion equation.
Writes figures/g1_flat_limit.(png|pdf), results.csv and prints PASS/FAIL.

Usage: python check.py input.out [-o figures]
"""
import argparse
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.io import read_ovf  # noqa: E402

# parameters of input.mx3
AEX, KU, THICK = 15e-12, 0.3e6, 3e-9
ELL = np.sqrt(AEX / KU)
EBP = 8 * np.pi * AEX * THICK
H0 = {1: 0.3e-9}                        # h = const offset of case 1
# continuum reference (radial skyrmion equation, flat film, d = 1.0; G2's kravchuk_reference.py with A = 0)
DE_CONT, R_CONT = 0.6857, 1.402         # E_BP, l

TOL_SAME = 1e-5     # case 1 (h = const) vs case 0 (plain mumax3), relative energy
TOL_SAME_R = 1e-3   # same, radius (relaxation noise of the soft breathing mode)
TOL_TILT_E = 0.05   # tilted vs flat, relative, skyrmion energy
TOL_TILT_R = 0.05   # tilted vs flat, relative, radius
TOL_CONT = 0.03     # flat film vs continuum, relative energy (finite cells and box)
TOL_CONT_R = 0.08   # flat film vs continuum, relative radius (R is very sensitive to the discretized d)


def load_results(path):
    rows = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        bc = int(f[7]) if len(f) > 7 else 0
        rows[(bc, int(f[0]), f[2])] = dict(theta=float(f[1]), E=float(f[3]), Eex=float(f[4]), Nmag=float(f[6]))
    return rows


def radius(mn, step, theta, h0=0.0):
    """Skyrmion radius (m) from m·n on the grid of a plane z = h0 + tan(theta) x."""
    nz, ny, nx = mn.shape
    dx, dy, dz = step
    x = (np.arange(nx) - 0.5 * (nx - 1)) * dx
    y = (np.arange(ny) - 0.5 * (ny - 1)) * dy
    z = (np.arange(nz) - 0.5 * (nz - 1)) * dz
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    s = np.tan(theta)
    q = np.sqrt(1 + s * s)
    d = (Z - h0 - s * X) / q                       # normal distance to the plane
    u = X + d * s / q                              # foot point (lateral), n = (-s, 0, 1)/q
    inside = mn != 0
    a, b, w = u[inside] * q, Y[inside], mn[inside]  # in-film coordinates (along the slope, along y)
    core = (1 - w) / 2
    a0, b0 = np.sum(a * core) / np.sum(core), np.sum(b * core) / np.sum(core)
    r = np.hypot(a - a0, b - b0)
    edges = np.arange(0, 30e-9, 0.5e-9)
    idx = np.digitize(r, edges)
    rc, mc = [], []
    for i in range(1, len(edges)):
        sel = idx == i
        if np.count_nonzero(sel) > 3:
            rc.append(np.mean(r[sel]))
            mc.append(np.mean(w[sel]))
    rc, mc = np.array(rc), np.array(mc)
    k = np.nonzero((mc[:-1] < 0) & (mc[1:] >= 0))[0]
    if len(k) == 0:
        return np.nan, rc, mc, (a0, b0)
    k = k[0]
    R = rc[k] + (rc[k + 1] - rc[k]) * (0 - mc[k]) / (mc[k + 1] - mc[k])
    return R, rc, mc, (a0, b0)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out", help="output folder of input.mx3 (input.out)")
    ap.add_argument("-o", "--figures", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)

    res = load_results(os.path.join(a.out, "results.txt"))
    allrows, profiles = [], {}
    for bc in sorted({k[0] for k in res}):
        cases = sorted({k[1] for k in res if k[0] == bc})
        for c in cases:
            u, s_ = res[(bc, c, "uniform")], res[(bc, c, "skyrmion")]
            th = np.radians(u["theta"])
            dE = (s_["E"] - u["E"]) / EBP
            mn, n, step = read_ovf(os.path.join(a.out, f"mn_case{c}_bc{bc}.ovf"))
            R, rc, mc, ctr = radius(mn[..., 0], step, th, H0.get(c, 0.0))
            profiles[(bc, c)] = (rc, mc)
            cellnm = step[0] * 1e9
            vol = u["Nmag"] * np.prod(step)
            vol_exact = 96e-9 * 96e-9 * THICK / np.cos(th)   # normal thickness t over the 96 x 96 nm box
            allrows.append(dict(OpenBC=bc, case=c, theta_deg=round(np.degrees(th), 3), dE_EBP=dE, R_nm=R * 1e9,
                                R_l=R / ELL, E_exch_uniform_per_V=u["Eex"] / vol,
                                centre_nm=f"{ctr[0]*1e9:.2f} {ctr[1]*1e9:.2f}", volume_ratio=vol / vol_exact))

    ok = True
    for bc in (0, 1):
        rows = [r for r in allrows if r["OpenBC"] == bc]
        if not rows:
            continue
        ref = rows[0]
        print(f"\nOpenBC = {bool(bc)}  ({'DMI boundary condition in ghost cells' if bc == 0 else 'no ghost cells'})")
        print(f"{'case':>4} {'theta':>6} {'dE/E_BP':>9} {'R (nm)':>8} {'R/l':>6} {'vs flat dE':>10} {'vs flat R':>9} "
              f"{'V/V_exact':>9} {'E_ex(unif)/V':>13}")
        for r in rows:
            r["dE_vs_flat"] = r["dE_EBP"] / ref["dE_EBP"] - 1
            r["R_vs_flat"] = r["R_nm"] / ref["R_nm"] - 1
            print(f"{r['case']:>4} {r['theta_deg']:>6.1f} {r['dE_EBP']:>9.4f} {r['R_nm']:>8.3f} {r['R_l']:>6.3f} "
                  f"{100*r['dE_vs_flat']:>9.2f}% {100*r['R_vs_flat']:>8.2f}% {r['volume_ratio']:>9.4f} "
                  f"{r['E_exch_uniform_per_V']:>13.4e}")
        checks = []
        c1 = rows[1]
        checks.append(("h = const film == plain mumax3 film (dE)", abs(c1["dE_vs_flat"]), TOL_SAME))
        checks.append(("h = const film == plain mumax3 film (R)", abs(c1["R_vs_flat"]), TOL_SAME_R))
        for r in rows[2:]:
            checks.append((f"tilted {r['theta_deg']:.0f}°: dE vs flat", abs(r["dE_vs_flat"]), TOL_TILT_E))
            checks.append((f"tilted {r['theta_deg']:.0f}°: R vs flat", abs(r["R_vs_flat"]), TOL_TILT_R))
        checks.append(("flat film vs continuum (dE)", abs(ref["dE_EBP"] / DE_CONT - 1), TOL_CONT))
        checks.append(("flat film vs continuum (R)", abs(ref["R_l"] / R_CONT - 1), TOL_CONT_R))
        for name, err, tol in checks:
            good = err <= tol
            if bc == 1:        # the recommended setting is the one that has to pass
                ok &= good
            print(f"  {'ok  ' if good else ('FAIL' if bc == 1 else 'bad ')} {name}: {err:.2e} (tol {tol:g})")
    print(f"continuum (radial equation, infinite flat film): dE = {DE_CONT} E_BP, R = {R_CONT} l")
    rows = allrows

    with open(os.path.join(HERE, "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(allrows[0]))
        w.writeheader()
        w.writerows(allrows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
    for bc, ax in ((0, axs[0]), (1, axs[1])):
        for r in [r for r in allrows if r["OpenBC"] == bc]:
            rc, mc = profiles[(bc, r["case"])]
            lab = "plain mumax3" if r["case"] == 0 else ("h = const" if r["case"] == 1 else f"tilted {r['theta_deg']:.0f}°")
            ax.plot(rc / ELL, mc, "-" if r["case"] < 2 else "--", label=lab)
        ax.axhline(0, color="k", lw=0.5)
        ax.axvline(R_CONT, color="k", ls=":", lw=1, label="continuum R")
        ax.set_xlabel("in-film distance from the skyrmion centre (l)")
        ax.set_ylabel("⟨m·n⟩ (azimuthal average)")
        ax.set_xlim(0, 3.5)
        ax.set_title("OpenBC = true (recommended)" if bc else "OpenBC = false (default)")
        ax.legend(fontsize=8)
    ax = axs[2]
    for bc, mk in ((0, "o"), (1, "s")):
        rr = [r for r in allrows if r["OpenBC"] == bc][1:]
        th = [r["theta_deg"] for r in rr]
        lbl = "OpenBC" if bc else "default"
        ax.plot(th, [100 * r["R_vs_flat"] for r in rr], mk + "-", label=f"radius R ({lbl})")
        ax.plot(th, [100 * r["dE_vs_flat"] for r in rr], mk + "--", label=f"skyrmion energy ΔE ({lbl})")
    ax.axhspan(-100 * TOL_TILT_E, 100 * TOL_TILT_E, color="0.9", zorder=0)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("tilt angle θ (deg)")
    ax.set_ylabel("deviation from the flat film (%)")
    ax.legend(fontsize=7)
    fig.suptitle(f"G1 · height-field film vs flat film ({cellnm:g} nm cells, t = 3 nm, l = 7.07 nm)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(a.figures, f"g1_flat_limit.{ext}"), dpi=150)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
