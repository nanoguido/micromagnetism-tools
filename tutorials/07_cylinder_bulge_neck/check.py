"""Tutorial 07: spectra of a skyrmion on a cylinder, a bulge and a neck, for a Néel and a Bloch skyrmion.

For every run (a relaxation followed by a ringdown, as written by input.mx3 or by the production template
studies/S1_strain_sensor/tube.mx3.tmpl) it reads
  * the relaxed state (mn_relaxed.ovf, m·n per cell): size and shape of the skyrmion. The core is the set of cells
    with m·n < 0; r_eq = sqrt(core area / pi) with core area = core volume / shell thickness; sigma_z and
    sigma_arc are the axial and azimuthal standard deviations of the core (as tools/skyrmion_info.py);
  * the ringdown (the table rows after the last time reset, or the whole table if there is none): Im chi of the
    magnetization averaged over a box around the skyrmion (m.region1x ~ normal n, m.region1z ~ axial s, because the
    skyrmion sits at phi = 0), for the sinc pulse (fc = 40 GHz, t0 = 75 ps, 2 mT), dt = 5 ps, linear baseline;
  * the mode frequencies, from Lorentzian fits of Im chi (zero padding x8) and from the matrix-pencil decomposition
    of the free ringdown (sum of damped sinusoids, sub-bin precision).

Then it makes
  spectra.png    Im chi_nn and Im chi_ss for A = -20, 0, +20 nm, Néel and Bloch
  shifts.png     mode frequencies and skyrmion size/aspect against A, with the even/odd split of the shift
  skyrmions.png  unrolled m·n around the skyrmion for the six cases
  summary.json, modes.csv, sizes.csv

Usage (on the cluster, next to the data):
  python check.py --run neel:-20:DIR --run neel:0:DIR --run neel:20:DIR \
                  --run bloch:-20:DIR --run bloch:0:DIR --run bloch:20:DIR -o results
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("MM_TOOLS", os.path.join(HERE, "..", "..", "tools")))
from mmfmr.io import read_table, read_ovf  # noqa: E402
from mmfmr.spectrum import susceptibility, find_spectrum_peaks  # noqa: E402

THK = 10e-9
DT = 5e-12
FC, T0, B0 = 40e9, 75e-12, 2e-3
COMPS = {"n": "m.region1x", "s": "m.region1z"}
COLORS = {-20: "#1f5fbf", 0: "0.15", 20: "#c8322d", -10: "#7fa6e0", 10: "#e8918d"}
NAMES = {-20: "neck", 0: "cylinder", 20: "bulge", -10: "neck", 10: "bulge"}


def pulse(t):
    return B0 * np.sinc(2 * FC * (t - T0))


def find_out(run):
    return run if os.path.exists(os.path.join(run, "table.txt")) else os.path.join(run, "input.out")


def ringdown(t):
    r = [i for i in range(1, len(t)) if t[i] < t[i - 1] - 1e-15]
    return slice(r[-1], len(t)) if r else slice(0, len(t))


def matrix_pencil(x, dt, order=24):
    """x_n = sum_k a_k z_k^n (Hua & Sarkar 1990) -> [(f, tau, |a|)], f > 0."""
    N = len(x)
    L = N // 3
    Y = np.array([x[i:i + L + 1] for i in range(N - L)])
    _, s, Vh = np.linalg.svd(Y, full_matrices=False)
    V = Vh[:min(order, len(s))].conj().T
    z = np.linalg.eigvals(np.linalg.pinv(V[:-1]) @ V[1:])
    a = np.linalg.lstsq(np.vander(z, N, increasing=True).T, x.astype(complex), rcond=None)[0]
    out = []
    for zk, ak in zip(z, a):
        f = np.angle(zk) / (2 * np.pi * dt)
        if f > 0:
            tau = -dt / np.log(np.abs(zk)) if np.abs(zk) < 1 else np.inf
            out.append((float(f), float(tau), float(2 * np.abs(ak))))
    return sorted(out)


def grids(n, step):
    x = (np.arange(n[0]) - 0.5 * (n[0] - 1)) * step[0]
    y = (np.arange(n[1]) - 0.5 * (n[1] - 1)) * step[1]
    z = (np.arange(n[2]) - 0.5 * (n[2] - 1)) * step[2]
    return np.meshgrid(z, y, x, indexing="ij")          # Z, Y, X with shape (nz, ny, nx)


def skyrmion(out):
    mn, n, step = read_ovf(os.path.join(out, "mn_relaxed.ovf"))
    mn = mn[..., 0]
    Z, Y, X = grids(n, step)
    core = mn < 0
    vol = step[0] * step[1] * step[2]
    phi = np.arctan2(Y, X)
    w = -mn[core]
    ph0 = np.angle(np.sum(w * np.exp(1j * phi[core])))
    rho = np.hypot(X, Y)
    arc = rho[core] * np.angle(np.exp(1j * (phi[core] - ph0)))
    zc = np.sum(w * Z[core]) / w.sum()
    res = dict(core_cells=int(core.sum()), r_eq_nm=float(np.sqrt(core.sum() * vol / THK / np.pi) * 1e9),
               sig_z_nm=float(np.sqrt(np.sum(w * (Z[core] - zc) ** 2) / w.sum()) * 1e9),
               sig_arc_nm=float(np.sqrt(np.sum(w * arc ** 2) / w.sum()) * 1e9),
               z_c_nm=float(zc * 1e9), phi_c_deg=float(np.degrees(ph0)), rho_mean_nm=float(rho[core].mean() * 1e9),
               cell_nm=[s * 1e9 for s in step])
    res["aspect"] = res["sig_z_nm"] / res["sig_arc_nm"]
    # unrolled map of m·n on the mid-surface: average over the shell along rho, bins of z and arc length
    mag = mn != 0
    rbar = rho[core].mean()
    s_arc = rbar * np.angle(np.exp(1j * (phi - ph0)))
    zb = np.arange(n[2] + 1) * step[2] - 0.5 * n[2] * step[2]
    sb = np.arange(-60e-9, 60.01e-9, step[2])
    num, _, _ = np.histogram2d(Z[mag], s_arc[mag], bins=[zb, sb], weights=mn[mag])
    cnt, _, _ = np.histogram2d(Z[mag], s_arc[mag], bins=[zb, sb])
    with np.errstate(invalid="ignore"):
        umap = num / cnt
    return res, (zb, sb, umap)


def spectra(out):
    tab = read_table(os.path.join(out, "table.txt"))
    t = tab["t"]
    r = ringdown(t)
    tt = t[r]
    spec, peaks, pencil = {}, {}, {}
    for name, col in COMPS.items():
        x = tab[col][r]
        sp = susceptibility(tt, x, pulse, pad=8, subtract="linear", dt=DT, rel_tol=1e-3)
        pk = find_spectrum_peaks(sp.f, sp.quantity("imag"), fmin=0.5e9, fmax=15e9, rel_prominence=0.05)
        peaks[name] = [dict(f_GHz=p.f0 * 1e-9, fwhm_GHz=p.fwhm * 1e-9, height=float(p.height)) for p in pk]
        spw = susceptibility(tt, x, pulse, pad=8, subtract="linear", dt=DT, rel_tol=1e-3, window="half-hann")
        spec[name] = (spw.f, spw.quantity("imag"))
        sel = tt > 0.25e-9                       # free ringdown after the pulse
        tu = np.arange(tt[sel][0], tt[sel][-1], DT)
        xu = np.interp(tu, tt, x)
        xu = xu - np.polyval(np.polyfit(tu, xu, 1), tu)
        pencil[name] = [dict(f_GHz=f * 1e-9, tau_ns=tau * 1e9, amp=a) for f, tau, a in matrix_pencil(xu, DT)
                        if 0.5e9 < f < 15e9]
    return dict(ringdown_ns=float(tt[-1] * 1e9)), spec, peaks, pencil


def track(c):
    """Main modes of a run from the matrix pencil: breathing = strongest line of the normal response; second = the
    strongest normal line above 1.4 x breathing (and > 1 % of it); in-plane = strongest line of the axial response."""
    pn = [p for p in c["pencil"]["n"] if p["f_GHz"] < 9]
    ps = [p for p in c["pencil"]["s"] if p["f_GHz"] < 14]
    out = {}
    if pn:
        b = max(pn, key=lambda p: p["amp"])
        out["breathing"] = b["f_GHz"]
        up = [p for p in pn if p["f_GHz"] > 1.4 * b["f_GHz"] and p["amp"] > 0.01 * b["amp"]]
        if up:
            out["second"] = max(up, key=lambda p: p["amp"])["f_GHz"]
    if ps:
        out["in-plane"] = max(ps, key=lambda p: p["amp"])["f_GHz"]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", action="append", required=True, help="material:A_nm:run_dir")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cases = []
    for spec_ in a.run:
        mat, A, d = spec_.split(":", 2)
        out = find_out(d)
        sk, umap = skyrmion(out)
        info, sp, pk, mp = spectra(out)
        cases.append(dict(material=mat, A=int(float(A)), run=os.path.basename(os.path.abspath(d).rstrip("/")),
                          skyrmion=sk, peaks=pk, pencil=mp, **info, _spec=sp, _umap=umap))
        c = cases[-1]
        print(f"{mat:5s} A = {c['A']:+3d}: r_eq = {sk['r_eq_nm']:.1f} nm, sigma_z/sigma_arc = {sk['aspect']:.2f}, "
              f"ringdown {c['ringdown_ns']:.1f} ns")
        for comp in COMPS:
            print(f"   chi_{comp}{comp}: " + ", ".join(f"{p['f_GHz']:.2f}" for p in pk[comp]) + " GHz (fit);  pencil: "
                  + ", ".join(f"{p['f_GHz']:.2f}({p['amp']:.1e})" for p in mp[comp] if p["f_GHz"] < 12) + " GHz")
    mats = [m for m in ("neel", "bloch") if any(c["material"] == m for c in cases)]

    # ---------------- spectra
    fmax = {"n": 7, "s": 12}
    fig, axs = plt.subplots(2, len(mats), figsize=(4.2 * len(mats), 5.4), squeeze=False)
    for j, mat in enumerate(mats):
        for i, comp in enumerate(COMPS):
            ax = axs[i, j]
            for c in sorted([c for c in cases if c["material"] == mat], key=lambda c: c["A"]):
                f, y = c["_spec"][comp]
                sel = (f > 0.3e9) & (f < fmax[comp] * 1e9) & np.isfinite(y)
                ref = max(np.nanmax(np.abs(cc["_spec"][comp][1][sel])) for cc in cases if cc["material"] == mat)
                ax.plot(f[sel] * 1e-9, y[sel] / ref, color=COLORS[c["A"]], lw=1.3,
                        label=f"{NAMES[c['A']]}, A = {c['A']:+d} nm")
            ax.axhline(0, color="0.6", lw=0.5)
            ax.set_xlim(0, fmax[comp])
            ax.set_xlabel("frequency (GHz)")
            ax.set_ylabel(rf"Im $\chi_{{{comp}{comp}}}$ (norm.)")
            ax.set_title(("Néel" if mat == "neel" else "Bloch") + (", normal response" if comp == "n" else
                                                                   ", axial response"), fontsize=9, loc="left")
            ax.grid(alpha=0.3)
        axs[0, j].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "spectra.png"), dpi=150)

    # ---------------- skyrmions
    fig, axs = plt.subplots(len(mats), 3, figsize=(8, 2.6 * len(mats)), squeeze=False)
    for j, mat in enumerate(mats):
        for k, A in enumerate((-20, 0, 20)):
            ax = axs[j, k]
            cc = [c for c in cases if c["material"] == mat and c["A"] == A]
            if not cc:
                ax.axis("off")
                continue
            c = cc[0]
            zb, sb, um = c["_umap"]
            ax.pcolormesh(zb * 1e9, sb * 1e9, um.T, cmap="RdBu_r", vmin=-1, vmax=1, shading="flat")
            ax.contour(0.5 * (zb[1:] + zb[:-1]) * 1e9, 0.5 * (sb[1:] + sb[:-1]) * 1e9, um.T, levels=[0],
                       colors="k", linewidths=0.6)
            ax.set_aspect("equal")
            ax.set_xlim(-50, 50); ax.set_ylim(-50, 50)
            s = c["skyrmion"]
            ax.set_title(f"{'Néel' if mat == 'neel' else 'Bloch'}, {NAMES[A]} (A = {A:+d})\n"
                         f"r = {s['r_eq_nm']:.1f} nm, $\\sigma_z/\\sigma_{{arc}}$ = {s['aspect']:.2f}", fontsize=8)
            if k == 0:
                ax.set_ylabel(r"arc length $R\varphi$ (nm)")
            if j == len(mats) - 1:
                ax.set_xlabel("z (nm)")
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "skyrmions.png"), dpi=150)

    # ---------------- tables
    with open(os.path.join(a.results, "sizes.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["material", "A_nm", "core_cells", "r_eq_nm", "sigma_z_nm", "sigma_arc_nm", "aspect", "run"])
        for c in cases:
            s = c["skyrmion"]
            w.writerow([c["material"], c["A"], s["core_cells"], f"{s['r_eq_nm']:.2f}", f"{s['sig_z_nm']:.2f}",
                        f"{s['sig_arc_nm']:.2f}", f"{s['aspect']:.3f}", c["run"]])
    with open(os.path.join(a.results, "modes.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["material", "A_nm", "component", "method", "f_GHz", "fwhm_or_tau", "height_or_amp"])
        for c in cases:
            for comp in COMPS:
                for p in c["peaks"][comp]:
                    w.writerow([c["material"], c["A"], comp, "lorentz", f"{p['f_GHz']:.4f}", f"{p['fwhm_GHz']:.4f}",
                                f"{p['height']:.4e}"])
                for p in c["pencil"][comp]:
                    w.writerow([c["material"], c["A"], comp, "pencil", f"{p['f_GHz']:.4f}", f"{p['tau_ns']:.3f}",
                                f"{p['amp']:.3e}"])
    # ---------------- mode tracking, parity of the shift with the sign of A
    for c in cases:
        c["modes"] = track(c)
    rows = []
    print("\nshift with A (matrix pencil):  f(-20)  f(0)  f(+20)  |  odd = (f(+)-f(-))/2   even = (f(+)+f(-))/2 - f(0)")
    for mat in mats:
        by = {c["A"]: c for c in cases if c["material"] == mat}
        for mode in ("breathing", "second", "in-plane"):
            fA = {A: by[A]["modes"].get(mode) for A in by}
            if not all(fA.get(A) for A in (-20, 0, 20)):
                if any(fA.values()):
                    print(f"  {mat:5s} {mode:9s} " + "  ".join(f"{A:+d}: {v:.3f}" for A, v in fA.items() if v))
                continue
            odd = 0.5 * (fA[20] - fA[-20])
            even = 0.5 * (fA[20] + fA[-20]) - fA[0]
            rows.append(dict(material=mat, mode=mode, f_m20=fA[-20], f_0=fA[0], f_p20=fA[20], odd=odd, even=even))
            print(f"  {mat:5s} {mode:9s} {fA[-20]:6.3f} {fA[0]:6.3f} {fA[20]:6.3f}  |  {odd:+.3f}  {even:+.3f} GHz")
    with open(os.path.join(a.results, "parity.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["material", "mode", "f_A-20_GHz", "f_A0_GHz", "f_A+20_GHz", "odd_GHz", "even_GHz"])
        for r_ in rows:
            w.writerow([r_["material"], r_["mode"]] + [f"{r_[k]:.3f}" for k in ("f_m20", "f_0", "f_p20", "odd", "even")])
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.1))
    mk = {"breathing": "o", "second": "s", "in-plane": "^"}
    for mat, ls in (("neel", "-"), ("bloch", "--")):
        cc = sorted([c for c in cases if c["material"] == mat], key=lambda c: c["A"])
        c0 = [c for c in cc if c["A"] == 0]
        if not c0:
            continue
        c0 = c0[0]
        col = "#0b8a5a" if mat == "neel" else "#7a3fc4"
        lab = "Néel" if mat == "neel" else "Bloch"
        for mode in ("breathing", "second", "in-plane"):
            pts = [(c["A"], c["modes"][mode] - c0["modes"][mode]) for c in cc
                   if mode in c["modes"] and mode in c0["modes"]]
            if len(pts) < 2:
                continue
            axs[0].plot(*zip(*pts), ls=ls, marker=mk[mode], color=col, label=f"{lab}, {mode} ({c0['modes'][mode]:.2f} GHz)")
        axs[1].plot([c["A"] for c in cc], [c["skyrmion"]["r_eq_nm"] for c in cc], ls=ls, marker="o", color=col,
                    label=lab)
        axs[2].plot([c["A"] for c in cc], [c["skyrmion"]["aspect"] for c in cc], ls=ls, marker="o", color=col,
                    label=lab)
    axs[0].axhline(0, color="0.6", lw=0.5)
    axs[0].set_ylabel(r"$f(A) - f(0)$ (GHz)"); axs[0].set_title("shift from the cylinder", fontsize=9, loc="left")
    axs[1].set_ylabel(r"$r_\mathrm{eq}$ (nm)"); axs[1].set_title("skyrmion radius", fontsize=9, loc="left")
    axs[2].set_ylabel(r"$\sigma_z/\sigma_\mathrm{arc}$"); axs[2].set_title("elongation along z", fontsize=9, loc="left")
    for ax in axs:
        ax.set_xlabel("A (nm)   [neck < 0 < bulge]"); ax.set_xticks([-20, 0, 20]); ax.grid(alpha=0.3)
        ax.legend(fontsize=6.5)
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "shifts.png"), dpi=150)

    with open(os.path.join(a.results, "summary.json"), "w") as fh:
        json.dump([{k: v for k, v in c.items() if not k.startswith("_")} for c in cases], fh, indent=1)
    print(f"results in {a.results}/: spectra.png, shifts.png, skyrmions.png, sizes.csv, modes.csv, parity.csv, summary.json")


if __name__ == "__main__":
    main()
