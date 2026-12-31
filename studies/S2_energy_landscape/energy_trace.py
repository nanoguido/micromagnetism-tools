#!/usr/bin/env python3
"""E_total(t) of damped (alpha = 0.5) relaxations: is E_total a Lyapunov function of the dynamics?
For each run: minimum of E_total along the trajectory, final E_total, and the rise after the minimum.
Usage: energy_trace.py <run_dir> [...]   (writes figures/energy_traces.png)"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
AT = 0.9 / 7.9 * (5.3e-3 / 4) ** 2 / (0.5 * 6e5 / 2) * 10e-9
HERE = os.path.dirname(os.path.abspath(__file__))
fig, ax = plt.subplots(figsize=(6.5, 4))
for d in sys.argv[1:]:
    f = os.path.join(d, "input.out", "table.txt")
    hdr = open(f).readline().lstrip("# ").split("\t")
    tab = np.loadtxt(f)
    if tab.ndim < 2 or len(tab) < 3:
        continue
    iE = [i for i, h in enumerate(hdr) if h.startswith("E_total")][0]
    t, E = tab[:, 0], tab[:, iE]
    k = np.argmin(E)
    name = os.path.basename(d.rstrip("/"))[16:-9]
    print(f"{name:40s} t_end={t[-1]*1e9:.3f} ns  E_min={E[k]:.8e} at {t[k]*1e9:.3f} ns  E_end={E[-1]:.8e}  "
          f"rise after min = {(E[-1]-E[k]):.2e} J = {(E[-1]-E[k])/AT:.4f} At")
    sel = t > 0.03e-9
    ax.plot(t[sel] * 1e9, (E[sel] - E[k]) / AT, label=name)
ax.set_xlabel("t (ns)")
ax.set_ylabel(r"$E_{total} - \min_t E_{total}$ / (A t)")
ax.set_ylim(-0.005, 0.1)
ax.legend(fontsize=6)
ax.set_title("damped dynamics, alpha = 0.5: E_total is not monotonic", fontsize=9)
fig.tight_layout()
os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
fig.savefig(os.path.join(HERE, "figures", "energy_traces.png"), dpi=130)
