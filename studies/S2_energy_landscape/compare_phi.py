#!/usr/bin/env python3
"""Same rigid ansatz at phi = 0 (grid scan) and phi = 45 deg (relaxed skyrmion erased) on the
same geometry: lattice (staircase / EdgeSmooth) dependence of E(r, w) and of its minimum.
Also checks the phi0ctrl run (phi = 0 through the rotated-ansatz code path) against the grid."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analyze import load, AT, ZJ, TITLE, HERE, FIG


def table(d):
    rel = np.char.startswith(d["label"], "relaxed")
    Eref = d["Etot"][rel].mean() if rel.any() else None
    out = {}
    for i, lab in enumerate(d["label"]):
        if lab.startswith("r"):
            out[(d["r"][i], d["w"][i])] = d["Etot"][i]
        if lab.startswith("fit"):
            out["fit"] = d["Etot"][i]
    return out, Eref


def rmin(rs, E):
    """Parabolic refinement of the minimum of E(r) sampled at rs."""
    k = int(np.argmin(E))
    k = min(max(k, 1), len(rs) - 2)
    p = np.polyfit(rs[k - 1:k + 2], E[k - 1:k + 2], 2)
    return -p[1] / (2 * p[0]), np.polyval(p, -p[1] / (2 * p[0]))


def main():
    lines = []
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    for k, g in enumerate(("A0", "Ap10")):
        d0, d45 = load(g, "grid"), load(g, "phi45")
        if d0 is None or d45 is None:
            continue
        t0, E0 = table(d0)
        t45, E45 = table(d45)
        lines.append(f"== {g}: E_relaxed (phi=0 relaxed state, loaded in both jobs): {E0:.10e} / {E45:.10e}")
        if "fit" in t45:
            lines.append(f"   ansatz at the relaxed (r, w): phi=0 {(t0['fit']-E0)/AT:+.4f} At, phi=45 {(t45['fit']-E45)/AT:+.4f} At")
        ax = axs[k]
        for w in (7.0, 8.0, 9.0):
            rs = np.array(sorted(kk[0] for kk in t45 if isinstance(kk, tuple) and kk[1] == w and kk in t0))
            e0 = np.array([t0[(r, w)] - E0 for r in rs]) / AT
            e45 = np.array([t45[(r, w)] - E45 for r in rs]) / AT
            r0, m0 = rmin(rs, e0)
            r45, m45 = rmin(rs, e45)
            lines.append(f"   w={w:g}: min r phi=0 {r0:.2f} nm ({m0:+.4f} At), phi=45 {r45:.2f} nm ({m45:+.4f} At); "
                         f"E45-E0 over r: {np.round(e45 - e0, 4).tolist()}")
            ax.plot(rs, e0, "o-", ms=3, label=f"w={w:g}, phi=0")
            ax.plot(rs, e45, "s--", ms=3, label=f"w={w:g}, phi=45")
        ax.set_title(TITLE.get(g, g), fontsize=9)
        ax.set_xlabel("r (nm)")
        ax.set_ylabel(r"$\Delta E$ / (A t)")
        ax.set_ylim(-0.1, 0.6)
        ax.legend(fontsize=6)
    c = load("A0", "phi0ctrl")
    if c is not None:
        t0, E0 = table(load("A0", "grid"))
        tc, _ = table(c)
        for key, v in tc.items():
            if key in t0:
                lines.append(f"   control A0 phi=0 via rotated path {key}: dE = {(v - t0[key]):+.2e} J")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "rigid_phi0_vs_phi45.png"), dpi=130)
    txt = "\n".join(lines)
    print(txt)
    open(os.path.join(HERE, "summary_phi45.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
