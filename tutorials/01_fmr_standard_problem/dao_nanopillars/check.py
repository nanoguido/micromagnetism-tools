"""Tutorial 01, part 2: dynamic susceptibility of nanopillars (Dao et al., Nanotechnology 15, S634 (2004)).

Reads the runs of make_inputs.py, computes chi(f) = Ms m_x(w) / H(w) with the exponential pulse
H(t) = 1000 exp(-1e9 t) A/m (the same definition as the paper), and makes
  chi_pillars.png  : Im chi for Co and Py pillars with AS = 3 and 6 (the paper's Figs. 2 and 3)
  peak_vs_AS.png   : high-frequency peak vs aspect ratio, pillars, with Kittel's spheroid (Fig. 4)
  spheroids.png    : Co spheroids vs Kittel (Fig. 6)
  results.csv      : peak frequencies
and prints PASS/FAIL against Kittel and against the values of the paper.

Usage: python check.py <run dir> [<run dir> ...] [-o figures]     (run dirs named ..._pillar_co_AS3_..., etc.)
"""
import argparse
import csv
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))  # mag-tools: mmfmr
from mmfmr.io import read_table  # noqa: E402
from mmfmr.spectrum import find_spectrum_peaks  # noqa: E402

GAMMA0 = 2.21e5                  # m/(A s), as in the paper (mumax3: mu0 * 1.7595e11 = 2.211e5)
MS = {"co": 1.4e6, "py": 8.6e5}
H0 = {"co": 2 * 4.5e5 / (4e-7 * np.pi * 1.4e6), "py": 2 * -500.0 / (4e-7 * np.pi * 8.6e5)}  # 2K1/(mu0 Ms), A/m
DT = 5e-12

# Values quoted in the text of Dao et al. and read from their Figs. 4 and 6 by eye (about +-0.3 GHz)
DAO_TEXT = {("pillar_co", 20): 42.2, ("pillar_py", 20): 14.8, ("sph_co", 2): 29.1}
DAO_FIG4 = {"pillar_co": {2: 34.1, 3: 37.1, 4: 38.9, 6: 40.4, 10: 41.5, 20: 42.2},
            "pillar_py": {2: 9.8, 3: 11.8, 4: 12.8, 6: 13.8, 10: 14.5, 20: 14.9}}
DAO_FIG6 = {1: 18.0, 2: 29.1, 3: 34.0, 4: 36.2, 6: 38.9, 10: 40.5, 20: 41.5}
TOL_KITTEL = 0.03    # spheroids vs Kittel (Dao: 2.3 % at AS = 2 with 5 nm cells)
TOL_DAO = 0.03       # pillars vs the values of Dao et al.


def nz_prolate(q):
    """Demagnetizing factor along the long axis of a prolate spheroid, q = c/a (eq. 3 of the paper)."""
    q = np.asarray(q, float)
    out = np.full(q.shape, 1 / 3)
    m = q > 1 + 1e-9
    qq = q[m]
    out[m] = (qq / np.sqrt(qq**2 - 1) * np.log(qq + np.sqrt(qq**2 - 1)) - 1) / (qq**2 - 1)
    return out


def kittel(mat, q):
    """Eq. (6): f = gamma0/(2 pi) [H0 + (Nx - Nz) Ms], Nx = (1 - Nz)/2."""
    nz = nz_prolate(q)
    return GAMMA0 / (2 * np.pi) * (H0[mat] + ((1 - nz) / 2 - nz) * MS[mat])


def pulse(t):
    return 4e-7 * np.pi * 1000.0 * np.exp(-1e9 * np.asarray(t)) * (np.asarray(t) >= 0)


def chi_of_run(run, mat, pad=8):
    """chi(f) = Ms m_x(w) / H(w). The pulse jumps at t = 0, so its discrete Fourier transform takes half of the
    first sample (trapezoidal rule); without it the step adds a phase error of about w dt / 2 (0.6 rad at 40 GHz)
    that mixes Re chi into Im chi and produces a negative dip above each peak."""
    tab = read_table(os.path.join(run, "input.out", "table.txt"))
    t = tab["t"]
    r = [i for i in range(1, len(t)) if t[i] < t[i - 1] - 1e-15]
    tr, mr = t[r[-1]:], tab["mx"][r[-1]:]
    tu = np.arange(0.0, tr[-1], DT)
    m = np.interp(tu, tr, mr)
    m = m - m[0]                      # m_x is continuous at t = 0
    b = pulse(tu)
    b[0] *= 0.5                       # trapezoidal weight of the step
    nf = 1 << int(np.ceil(np.log2(pad * len(tu))))
    f = np.fft.rfftfreq(nf, DT)
    # physics convention (Im chi > 0 for absorption): conjugate of the numpy ratio
    chi = np.conj(np.fft.rfft(m, nf) / np.fft.rfft(b, nf)) * 4e-7 * np.pi * MS[mat]
    return f, chi


def high_peak(f, y):
    pk = find_spectrum_peaks(f, y, fmin=1e9, fmax=80e9, rel_prominence=0.05, use_abs=False)
    big = [p for p in pk if p.height > 0.2 * max(q.height for q in pk)]
    p = max(big, key=lambda p: p.f0)
    return p.f0, [q.f0 for q in pk]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("-o", "--out", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    data = {}
    for run in a.runs:
        m = re.search(r"(pillar_co|pillar_py|sph_co)_AS(\d+)", run)
        if not m:
            continue
        fam, q = m.group(1), int(m.group(2))
        f, chi = chi_of_run(run, fam.split("_")[1])
        data[(fam, q)] = (f, chi)

    rows, ok = [], True
    for (fam, q), (f, chi) in sorted(data.items()):
        mat = fam.split("_")[1]
        fh, allp = high_peak(f, chi.imag)
        fk = float(kittel(mat, q))
        ref = DAO_FIG4.get(fam, {}).get(q) if fam.startswith("pillar") else DAO_FIG6.get(q)
        rows.append(dict(case=f"{fam}_AS{q}", f_high_GHz=fh / 1e9, kittel_GHz=fk / 1e9,
                         dao_GHz=ref, peaks_GHz=" ".join(f"{x/1e9:.2f}" for x in allp)))
    with open(os.path.join(a.out, "results.csv"), "w", newline="") as fh_:
        w = csv.DictWriter(fh_, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print(f"{'case':<18}{'f_high':>9}{'Kittel':>9}{'Dao':>8}   peaks (GHz)")
    for r in rows:
        dao = f"{r['dao_GHz']:.1f}" if r["dao_GHz"] else "-"
        print(f"{r['case']:<18}{r['f_high_GHz']:9.2f}{r['kittel_GHz']:9.2f}{dao:>8}   {r['peaks_GHz']}")

    # checks fixed before the runs
    print()
    for r in rows:
        fam, q = r["case"].rsplit("_AS", 1)
        q = int(q)
        if fam == "sph_co" and q >= 2:
            e = r["f_high_GHz"] / r["kittel_GHz"] - 1
            good = abs(e) < TOL_KITTEL
            ok &= good
            print(f"{'PASS' if good else 'FAIL'}  spheroid AS={q}: {e:+.1%} vs Kittel (tol {TOL_KITTEL:.0%})")
        if (fam, q) in DAO_TEXT:
            e = r["f_high_GHz"] / DAO_TEXT[(fam, q)] - 1
            good = abs(e) < TOL_DAO
            ok &= good
            print(f"{'PASS' if good else 'FAIL'}  {fam} AS={q}: {e:+.1%} vs Dao et al. {DAO_TEXT[(fam, q)]} GHz "
                  f"(tol {TOL_DAO:.0%})")
    print("PASS" if ok else "FAIL")

    figures(data, rows, a.out)
    return 0 if ok else 1


def figures(data, rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.linewidth": 1.3})

    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
    for k, (fam, title, xl) in enumerate((("pillar_co", "Cobalt pillars (Dao Fig. 2)", (1e10, 1e11)),
                                          ("pillar_py", "Permalloy pillars (Dao Fig. 3)", (1e9, 4e10)))):
        for q, col, mk in ((3, "blue", None), (6, "red", "o")):
            if (fam, q) not in data:
                continue
            f, chi = data[(fam, q)]
            sel = (f > xl[0]) & (f < min(xl[1], 0.8 / (2 * DT)))   # stop below the Nyquist frequency (100 GHz)
            ax[k].plot(f[sel], chi.imag[sel], color=col, lw=1.8, marker=mk, ms=3, markevery=6, mfc="none",
                       label=f"AS = {q}")
        ax[k].set_xscale("log")
        ax[k].set_xlim(*xl)
        ax[k].set_xlabel("Frequency (Hz)")
        ax[k].set_ylabel("Susceptibility (Im χ)")
        ax[k].set_title(title, fontsize=10.5, loc="left")
        ax[k].legend(frameon=False)
        ax[k].tick_params(direction="in", which="both")
    fig.savefig(os.path.join(out, "chi_pillars.png"), dpi=150)

    qq = np.linspace(1, 21, 400)
    fig, ax = plt.subplots(2, 1, figsize=(5.2, 6.2), sharex=True, constrained_layout=True)
    for k, (fam, mat, col, mk, lab) in enumerate((("pillar_co", "co", "blue", "s", "Co pillar"),
                                                  ("pillar_py", "py", "red", "o", r"Ni$_{80}$Fe$_{20}$ pillar"))):
        r = sorted((int(x["case"].rsplit("AS", 1)[1]), x["f_high_GHz"]) for x in rows if x["case"].startswith(fam))
        if r:
            ax[k].plot(*zip(*r), marker=mk, color=col, mfc="none", lw=1.5, label=lab + " (this work)")
        ref = DAO_FIG4[fam]
        ax[k].plot(list(ref), list(ref.values()), "x", color="k", label="Dao et al. (Fig. 4, read by eye)")
        ax[k].plot(qq, kittel(mat, qq) / 1e9, color="purple", lw=1.5, label="Kittel spheroid")
        ax[k].set_ylabel("Frequency (GHz)")
        ax[k].legend(frameon=False, fontsize=8.5)
        ax[k].tick_params(direction="in")
    ax[1].set_xlabel("Aspect ratio")
    fig.savefig(os.path.join(out, "peak_vs_AS.png"), dpi=150)

    fig, ax = plt.subplots(figsize=(5.2, 3.6), constrained_layout=True)
    r = sorted((int(x["case"].rsplit("AS", 1)[1]), x["f_high_GHz"]) for x in rows if x["case"].startswith("sph_co"))
    if r:
        ax.plot(*zip(*r), "s-", color="blue", mfc="none", label="Co spheroid (this work)")
    ax.plot(list(DAO_FIG6), list(DAO_FIG6.values()), "x", color="k", label="Dao et al. (Fig. 6, read by eye)")
    ax.plot(qq, kittel("co", qq) / 1e9, color="purple", lw=1.5, label="Kittel")
    ax.set_xlabel("Aspect ratio")
    ax.set_ylabel("Frequency (GHz)")
    ax.legend(frameon=False, fontsize=9)
    ax.tick_params(direction="in")
    fig.savefig(os.path.join(out, "spheroids.png"), dpi=150)


if __name__ == "__main__":
    sys.exit(main())
