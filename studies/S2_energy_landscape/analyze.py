#!/usr/bin/env python3
"""Plots and tables of the S2 energy landscape (run on the cluster; writes small PNG/TXT).

Usage: analyze.py [geom ...]   (default A0 Ap10 Ap20, plus Ap5 if present)
Reads results/<geom>_grid.txt (+ results/<geom>_fine.txt if present) and
results/constrained_summary.txt (from collect_constrained.py) if present.
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import RectBivariateSpline

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
FIG = os.path.join(HERE, "figures")
f = 0.9 / 7.9
A0 = (5.3e-3 / 4) ** 2 / (0.5 * 6e5 / 2)
AT = f * A0 * 10e-9          # A t  (J)
ZJ = 1e-21
MEV = 1.602176634e-22
COLS = ["label", "r", "w", "eps", "Etot", "Eex", "Ean", "Edm", "Eze", "Eex0", "tq"]
TITLE = {"A0": "A = 0 (R = 100 nm)", "Ap5": "A = +5 nm", "Ap10": "A = +10 nm", "Ap20": "A = +20 nm"}
RELAXED = {}  # filled from measure output: (r_fit, w_fit) nm


def load(g, tag):
    p = os.path.join(RES, f"{g}_{tag}.txt")
    if not os.path.exists(p):
        return None
    rows = [ln.split() for ln in open(p) if ln.strip()]
    d = {c: [] for c in COLS}
    for r in rows:
        for c, v in zip(COLS, r):
            d[c].append(v)
    out = {"label": np.array(d["label"])}
    for c in COLS[1:]:
        out[c] = np.array(d[c], float)
    return out


def landscape(g):
    d = load(g, "grid")
    if d is None:
        return None
    rel = np.char.startswith(d["label"], "relaxed")
    fit = np.char.startswith(d["label"], "fit")
    grid = ~rel & ~fit
    Eref = d["Etot"][rel].mean()
    noise = d["Etot"][rel].std()
    rs, ws = np.unique(d["r"][grid]), np.unique(d["w"][grid])
    E = np.full((len(rs), len(ws)), np.nan)
    parts = {k: np.full_like(E, np.nan) for k in ("Eex0", "Edmi", "Ean", "Edm")}
    for i in np.where(grid)[0]:
        a, b = np.searchsorted(rs, d["r"][i]), np.searchsorted(ws, d["w"][i])
        E[a, b] = d["Etot"][i] - Eref
        parts["Eex0"][a, b] = d["Eex0"][i] - d["Eex0"][rel].mean()
        parts["Edmi"][a, b] = (d["Eex"][i] - d["Eex0"][i]) - (d["Eex"][rel] - d["Eex0"][rel]).mean()
        parts["Ean"][a, b] = d["Ean"][i] - d["Ean"][rel].mean()
        parts["Edm"][a, b] = d["Edm"][i] - d["Edm"][rel].mean()
    Efit = d["Etot"][fit].mean() - Eref
    # partial grids (Ap5): keep the largest complete rectangle
    ok = np.isfinite(E)
    cols = np.where(ok.sum(0) == ok.sum(0).max())[0]
    rows = np.where(ok[:, cols].all(1))[0]
    rs, ws, E = rs[rows], ws[cols], E[np.ix_(rows, cols)]
    parts = {k: v[np.ix_(rows, cols)] for k, v in parts.items()}
    return dict(rs=rs, ws=ws, E=E, parts=parts, Eref=Eref, noise=noise, Efit=Efit,
                rfit=d["r"][fit][0], wfit=d["w"][fit][0])


def local_minima(E):
    out = []
    for i in range(E.shape[0]):
        for j in range(E.shape[1]):
            v = E[i, j]
            nb = E[max(i - 1, 0):i + 2, max(j - 1, 0):j + 2]
            if np.isfinite(v) and v <= np.nanmin(nb):
                out.append((i, j))
    return out


def main():
    geoms = sys.argv[1:] or [g for g in ("A0", "Ap5", "Ap10", "Ap20") if os.path.exists(os.path.join(RES, f"{g}_grid.txt"))]
    os.makedirs(FIG, exist_ok=True)
    L = {g: landscape(g) for g in geoms}
    L = {g: v for g, v in L.items() if v is not None}
    summ = open(os.path.join(HERE, "summary_rigid.txt"), "w")

    def say(*a):
        print(*a)
        print(*a, file=summ)

    say(f"A t = {AT:.4e} J = {AT / MEV:.2f} meV; energies relative to the relaxed state (mean of 3 loads)")
    n = len(L)
    fig, axs = plt.subplots(1, n, figsize=(4.2 * n, 3.8), squeeze=False)
    fig2, ax2 = plt.subplots(figsize=(5.5, 4))
    for k, (g, d) in enumerate(L.items()):
        rs, ws, E = d["rs"], d["ws"], d["E"]
        spl = RectBivariateSpline(rs, ws, E / AT, kx=3, ky=3)
        rf, wf = np.linspace(rs[0], rs[-1], 400), np.linspace(ws[0], ws[-1], 300)
        Ef = spl(rf, wf)
        i, j = np.unravel_index(np.argmin(Ef), Ef.shape)
        mins = local_minima(E)
        say(f"\n== {g}: E_relaxed = {d['Eref']:.6e} J, noise (std of 3 loads) = {d['noise']:.2e} J = {d['noise'] / AT:.1e} At")
        say(f"   ansatz at fitted relaxed (r, w) = ({d['rfit']:.2f}, {d['wfit']:.2f}) nm: dE = {d['Efit'] / AT:+.4f} At = {d['Efit'] / ZJ:+.3f} zJ")
        say(f"   grid minimum: r = {rs[np.nanargmin(E) // E.shape[1]]:g}, w = {ws[np.nanargmin(E) % E.shape[1]]:g} nm, dE = {np.nanmin(E) / AT:+.4f} At")
        say(f"   spline minimum: r = {rf[i]:.2f}, w = {wf[j]:.2f} nm, dE = {Ef[i, j]:+.4f} At = {Ef[i, j] * AT / ZJ:+.3f} zJ")
        say(f"   grid local minima: {[(rs[a], ws[b], round(E[a, b] / AT, 4)) for a, b in mins]}")
        Emin_w = np.nanmin(E, axis=1)
        wbest = ws[np.nanargmin(E, axis=1)]
        say("   r  w*(r)  E_min_w(r) [At]  [zJ]")
        for r, wb, e in zip(rs, wbest, Emin_w):
            say(f"   {r:5.1f} {wb:5.1f} {e / AT:+9.4f} {e / ZJ:+9.3f}")
        # minima of the 1D curve
        m1 = [r for a, r in enumerate(rs) if 0 < a < len(rs) - 1 and Emin_w[a] < Emin_w[a - 1] and Emin_w[a] < Emin_w[a + 1]]
        say(f"   local minima of min_w E(r): {m1}")
        ax = axs[0, k]
        e0 = np.nanmin(Ef)
        lev = np.concatenate([[0], np.geomspace(0.005, 8, 24)])
        from matplotlib.colors import BoundaryNorm
        cs = ax.contourf(rf, wf, Ef.T - e0, levels=lev, cmap="viridis", extend="max",
                         norm=BoundaryNorm(lev, 256, extend="max"))
        ax.contour(rf, wf, Ef.T - e0, levels=[0.01, 0.05, 0.2, 1, 4], colors="w", linewidths=0.7)
        ax.plot(rf[i], wf[j], "r+", ms=10, mew=2, label="rigid min")
        ax.plot(d["rfit"], d["wfit"], "wo", mfc="none", ms=8, mew=1.5, label="free relaxation")
        ax.set_title(TITLE.get(g, g))
        ax.set_xlabel("r (nm)")
        ax.set_ylabel("w (nm)")
        fig.colorbar(cs, ax=ax, label=r"$E - E_{min}$ / (A t)  (contours 0.01, 0.05, 0.2, 1, 4)", ticks=[0.01, 0.05, 0.2, 1, 4, 8])
        if k == 0:
            ax.legend(fontsize=7, loc="upper left")
        ax2.plot(rs, Emin_w / AT, "o-", ms=3, label=TITLE.get(g, g))
        ax2.plot(d["rfit"], d["Efit"] / AT, "k*", ms=7)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "rigid_maps.png"), dpi=130)
    ax2.set_xlabel("r (nm)")
    ax2.set_ylabel(r"min$_w$ $\Delta E$ / (A t)")
    ax2.set_ylim(-0.2, 3)
    ax2.axhline(0, color="gray", lw=0.5)
    ax2.legend(fontsize=8)
    ax2.set_title("rigid ansatz, min over w (* = ansatz at free-relaxation r, w)", fontsize=9)
    fig2.tight_layout()
    fig2.savefig(os.path.join(FIG, "rigid_Er.png"), dpi=130)
    # energy decomposition along the valley
    fig3, axs3 = plt.subplots(1, n, figsize=(4.2 * n, 3.5), squeeze=False)
    for k, (g, d) in enumerate(L.items()):
        jb = np.full(len(d["rs"]), np.argmin(np.abs(d["ws"] - d["wfit"])))
        ii = np.arange(len(d["rs"]))
        ax = axs3[0, k]
        for key, lab in (("Eex0", "exchange"), ("Edmi", "DMI"), ("Ean", "anisotropy"), ("Edm", "demag")):
            ax.plot(d["rs"], d["parts"][key][ii, jb] / AT, label=lab)
        ax.plot(d["rs"], d["E"][ii, jb] / AT, "k", lw=2, label="total")
        ax.set_title(TITLE.get(g, g) + f" (w = {d['ws'][jb[0]]:g} nm)", fontsize=9)
        ax.set_xlabel("r (nm)")
        ax.set_ylabel(r"$\Delta E$ / (A t)")
        if k == 0:
            ax.legend(fontsize=7)
    fig3.tight_layout()
    fig3.savefig(os.path.join(FIG, "rigid_parts.png"), dpi=130)
    summ.close()


if __name__ == "__main__":
    main()
