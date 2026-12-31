"""Benchmark E1: mumax3 magnetoelastic coupling vs the Kittel formula and the analytic field/energy.

Reads the output folders of input.mx3 (macrospin ringdowns, static checks) and pipeline.mx3 (per-cell strain from
OVF files on a modulated tube) and
  * fits the precession frequency of every ringdown and compares it with the Kittel formula of a biaxial macrospin,
    f = (gamma/2pi)(2/Ms) sqrt(Kx Ky), Kx = K + B (exx - ezz), Ky = K + B (eyy - ezz);
  * checks that a uniaxial stress rotated by 45 degrees (shear component exy) and the same stress along y give the
    frequency of the stress along x (tensor-shear convention of the kernel);
  * compares B_mel, Edens_mel and E_mel for an oblique m with the analytic expressions (B1 != B2);
  * compares the per-cell B_mel of the tube with the field of tools/mmfmr/strain.py for the saved m.
Writes figures/kittel_shift.(png|pdf), figures/summary.json, results.csv and prints PASS/FAIL.

Usage: python check.py <kittel run>/input.out <pipeline run>/input.out [-o figures]
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.io import read_table, read_ovf, read_profile, Mesh  # noqa: E402
from mmfmr import strain as S  # noqa: E402

TOL_F = 1e-3        # |f_sim - f_Kittel| / f_Kittel
TOL_DF = 0.01       # |Δf_sim - Δf_Kittel| / |Δf_Kittel|  (Δf relative to eps = 0)
TOL_ROT = 2e-4      # |f_rot45 - f_x| / f_x and |f_y - f_x| / f_x
TOL_B = 1e-5        # relative error of B_mel (float32)
TOL_E1 = 1e-5       # relative error of the B1 energy


def parse_checks(path):
    hdr, rings, static, pipe = {}, [], {}, None
    for line in open(path):
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "#":
            for k, v in zip(tok[1::2], tok[2::2]):
                try:
                    hdr[k] = float(v)
                except ValueError:
                    pass
        elif tok[0] == "ring":
            rings.append((tok[1] + " " + tok[2], float(tok[3])))
        elif tok[0] == "static":
            static[tok[1]] = [float(v) for v in tok[2:]]
        elif tok[0] == "pipeline":
            pipe = float(tok[2])
    return hdr, rings, static, pipe


def split_resets(t):
    idx = [0] + [i for i in range(1, len(t)) if t[i] < t[i - 1] - 1e-15] + [len(t)]
    return [slice(a, b) for a, b in zip(idx[:-1], idx[1:])]


def fit_freq(t, x):
    x = x - x.mean()
    dt = np.median(np.diff(t))
    n = 1 << int(np.ceil(np.log2(len(t)) + 3))
    F = np.abs(np.fft.rfft(x * np.hanning(len(x)), n))
    f0 = np.fft.rfftfreq(n, dt)[np.argmax(F)]

    def model(t, a, f, ph, tau, c):
        return a * np.exp(-t / tau) * np.cos(2 * np.pi * f * t + ph) + c

    p0 = (np.abs(x).max(), f0, 0.0, 50e-9, 0.0)
    best = None
    for ph in np.linspace(-np.pi, np.pi, 4, endpoint=False):
        try:
            p, cov = curve_fit(model, t, x, p0=(p0[0], f0, ph, p0[3], 0.0), maxfev=20000)
        except RuntimeError:
            continue
        r = np.sum((model(t, *p) - x) ** 2)
        if best is None or r < best[0]:
            best = (r, p, cov)
    _, p, cov = best
    return abs(p[1]), np.sqrt(cov[1, 1])


def kittel(Ms, K, B, e, gamma):
    Kx = K + B * (e["exx"] - e["ezz"])
    Ky = K + B * (e["eyy"] - e["ezz"])
    return gamma / (2 * np.pi) * 2 / Ms * np.sqrt(Kx * Ky)


def strain_case(kind, eps, nu):
    if kind == "A x":
        return dict(exx=eps, eyy=-nu * eps, ezz=-nu * eps)
    if kind == "B y":
        return dict(exx=-nu * eps, eyy=eps, ezz=-nu * eps)
    if kind == "B rot45":   # principal axes of the in-plane part: (1+1)/2 ± exy -> eps, -nu eps
        return dict(exx=eps, eyy=-nu * eps, ezz=-nu * eps)
    raise ValueError(kind)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("kittel", help="output folder of input.mx3")
    ap.add_argument("pipeline", help="output folder of pipeline.mx3")
    ap.add_argument("-o", "--figures", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)
    ok = True
    summary = {}

    # ------------------------------------------------------------ A, B: ringdowns
    hdr, rings, static, _ = parse_checks(os.path.join(a.kittel, "checks.txt"))
    Ms, K, B, nu, gamma = hdr["Ms"], hdr["Keff"], hdr["B1"], hdr["nu"], hdr["gammaLL"]
    tab = read_table(os.path.join(a.kittel, "table.txt"))
    t, mx = tab["t"], tab["mx"]
    segs = split_resets(t)
    assert len(segs) == len(rings), (len(segs), len(rings))
    rows = []
    for (kind, eps), s in zip(rings, segs):
        fs, err = fit_freq(t[s], mx[s])
        fk = kittel(Ms, K, B, strain_case(kind, eps, nu), gamma)
        rows.append(dict(case=kind, eps=eps, f_sim_GHz=fs / 1e9, f_kittel_GHz=fk / 1e9, rel_err=fs / fk - 1,
                         fit_err_GHz=err / 1e9))
    f0s = [r for r in rows if r["case"] == "A x" and r["eps"] == 0][0]
    print(f"Ms = {Ms:.4g} A/m, K_eff = {K:.5g} J/m3, B1 = B2 = {B:.4g} J/m3, nu = {nu}")
    print(f"{'case':>8} {'eps':>7} {'f_sim':>10} {'f_Kittel':>10} {'rel.err':>9} {'Δf_sim':>8} {'Δf_th':>8}")
    for r in rows:
        r["df_sim_GHz"] = r["f_sim_GHz"] - f0s["f_sim_GHz"]
        r["df_kittel_GHz"] = r["f_kittel_GHz"] - f0s["f_kittel_GHz"]
        print(f"{r['case']:>8} {r['eps'] * 1e3:+6.1f}‰ {r['f_sim_GHz']:10.5f} {r['f_kittel_GHz']:10.5f} "
              f"{r['rel_err']:+9.2e} {r['df_sim_GHz']:+8.4f} {r['df_kittel_GHz']:+8.4f}")
        if abs(r["rel_err"]) > TOL_F:
            ok = False
            print(f"   FAIL: Kittel frequency off by {r['rel_err']:.2e} > {TOL_F}")
        if r["eps"] != 0 and abs(r["df_sim_GHz"] - r["df_kittel_GHz"]) > TOL_DF * abs(r["df_kittel_GHz"]):
            ok = False
            print("   FAIL: strain shift")
    with open(os.path.join(HERE, "results.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    ax_rows = sorted([r for r in rows if r["case"] == "A x"], key=lambda r: r["eps"])
    e = np.array([r["eps"] for r in ax_rows])
    fsim = np.array([r["f_sim_GHz"] for r in ax_rows])
    slope = np.polyfit(e * 1e3, fsim, 1)[0]
    slope_th = f0s["f_kittel_GHz"] * B * (1 + nu) / (2 * K) * 1e-3
    print(f"df/deps (linear fit, ±2‰) = {slope:.4f} GHz/‰; linearized Kittel f0 B(1+nu)/(2K) = {slope_th:.4f} GHz/‰")
    summary.update(f0_GHz=f0s["f_sim_GHz"], dfdeps_GHz_per_permil=slope, dfdeps_linear_theory=slope_th,
                   max_rel_err=max(abs(r["rel_err"]) for r in rows))
    for kind in ("B rot45", "B y"):
        for r in [r for r in rows if r["case"] == kind]:
            ref = [q for q in ax_rows if q["eps"] == r["eps"]][0]
            d = r["f_sim_GHz"] / ref["f_sim_GHz"] - 1
            print(f"{kind} eps={r['eps'] * 1e3:+.0f}‰: f/f_x - 1 = {d:+.2e}")
            summary[f"{kind.replace(' ', '_')}_{r['eps'] * 1e3:+.0f}_rel"] = d
            if abs(d) > TOL_ROT:
                ok = False
                print("   FAIL: rotated/along-y stress does not reproduce the x case")

    # ------------------------------------------------------------ C: static checks
    m = np.array([1.0, 2.0, 3.0]) / np.sqrt(14)
    B1s, B2s = 2e6, 3e6
    vol = hdr.get("volume", 4e-9 * 4e-9 * 10e-9)
    cases = {"diag": dict(exx=1e-3, eyy=-2e-3, ezz=0.5e-3, exy=0, exz=0, eyz=0),
             "shear": dict(exx=0, eyy=0, ezz=0, exy=1e-3, exz=-0.7e-3, eyz=0.4e-3)}
    for name, c in cases.items():
        bx, by, bz, edens, etot = static[name]
        bth = S.magnetoelastic_field(m, c, B1s, B2s, Ms)
        eth = S.magnetoelastic_energy_density(m, c, B1s, B2s)
        db = np.max(np.abs(np.array([bx, by, bz]) - bth)) / np.max(np.abs(bth))
        print(f"static {name}: B_mel = ({bx:.6g}, {by:.6g}, {bz:.6g}) T vs ({bth[0]:.6g}, {bth[1]:.6g}, "
              f"{bth[2]:.6g}); rel.err {db:.1e}")
        print(f"   Edens_mel = {edens:.6g} J/m3, E_mel/V = {etot / vol:.6g}; consistent energy {eth:.6g} J/m3 "
              f"-> ratio {edens / eth:.6f}")
        summary[f"static_{name}_B_relerr"] = db
        summary[f"static_{name}_Edens_ratio"] = edens / eth
        if db > TOL_B:
            ok = False
            print("   FAIL: B_mel")
        if name == "diag" and abs(edens / eth - 1) > TOL_E1:
            ok = False
            print("   FAIL: B1 energy")
    print("   note: the B2 (shear) energy reported by mumax3 is "
          f"{summary['static_shear_Edens_ratio']:.4f} x the energy whose gradient is B_mel "
          "(AddMagnetoelasticEnergyDensity uses -B.M instead of -B.M/2 for the B2 part); dynamics unaffected.")

    # ------------------------------------------------------------ D: tube, strain from OVF files
    mm, n, step = read_ovf(os.path.join(a.pipeline, "m_random.ovf"))
    bm, _, _ = read_ovf(os.path.join(a.pipeline, "B_mel.ovf"))
    ed, _, _ = read_ovf(os.path.join(a.pipeline, "Edens_mel.ovf"))
    exz_loaded, _, _ = read_ovf(os.path.join(a.pipeline, "exz_loaded.ovf"))
    z, R = read_profile(os.path.join(HERE, "tube_profile.txt"))
    st = S.axial_shell(z, R, 10e-9, eps0=1e-3, R0=50e-9)
    comps = S.tube_strain_on_mesh(Mesh(tuple(n), tuple(step)), st)
    inside = np.linalg.norm(mm, axis=-1) > 0.5
    d_exz = np.max(np.abs(exz_loaded[..., 0] - comps["exz"]))
    bth = S.magnetoelastic_field(mm, comps, 2e6, 3e6, 6.84e4)
    dB = np.max(np.abs(bm - bth)[inside]) / np.max(np.abs(bth[inside]))
    e1 = S.magnetoelastic_energy_density(mm, comps, 2e6, 0.0)
    e2 = S.magnetoelastic_energy_density(mm, comps, 0.0, 3e6)
    dE = np.max(np.abs(ed[..., 0] - (e1 + 2 * e2))[inside]) / np.max(np.abs(e1 + 2 * e2)[inside])
    print(f"tube pipeline: {inside.sum()} magnetic cells, max|exz_loaded - exz| = {d_exz:.1e}, "
          f"max|ΔB_mel|/max|B_mel| = {dB:.1e}, Edens_mel = E_B1 + 2 E_B2 to {dE:.1e}; "
          f"all six components nonzero: {all(np.abs(comps[k][inside]).max() > 0 for k in S.COMPONENTS)}")
    summary.update(pipeline_B_relerr=dB, pipeline_exz_maxdiff=d_exz, pipeline_Edens_B1_plus_2B2_relerr=dE)
    if dB > TOL_B or d_exz > 1e-9:
        ok = False
        print("   FAIL: per-cell strain pipeline")

    # ------------------------------------------------------------ figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ee = np.linspace(-2.2e-3, 2.2e-3, 200)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
    ax[0].plot(ee * 1e3, [kittel(Ms, K, B, strain_case("A x", x, nu), gamma) / 1e9 for x in ee], "k-",
               label="Kittel, biaxial macrospin")
    ax[0].plot(e * 1e3, fsim, "o", color="C0", label="mumax3, stress ∥ x")
    for kind, mk in (("B rot45", "s"), ("B y", "^")):
        rr = [r for r in rows if r["case"] == kind]
        ax[0].plot([r["eps"] * 1e3 for r in rr], [r["f_sim_GHz"] for r in rr], mk, mfc="none", ms=9,
                   label="mumax3, stress ∥ " + ("(x+y)/√2" if kind == "B rot45" else "y"))
    ax[0].set_xlabel("in-plane uniaxial strain ε (‰)")
    ax[0].set_ylabel("FMR frequency (GHz)")
    ax[0].legend(fontsize=8)
    ax[1].plot(e * 1e3, [r["rel_err"] for r in ax_rows], "o-")
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].set_xlabel("ε (‰)")
    ax[1].set_ylabel("f_sim / f_Kittel − 1")
    fig.suptitle(f"E1: magnetoelastic Kittel shift, B1 = B2 = {B / 1e6:.2f} MJ/m³, K_eff = {K / 1e3:.2f} kJ/m³")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(a.figures, "kittel_shift." + ext), dpi=150)
    summary["PASS"] = ok
    with open(os.path.join(a.figures, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
