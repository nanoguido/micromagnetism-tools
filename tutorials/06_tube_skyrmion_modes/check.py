"""Tutorial 06: the modes of a skyrmion on a nanotube, in the local frame of the surface.

Reads the run of input.mx3 (table.txt, normal.ovf, mn_relaxed.ovf, modemap_f<f>GHz_re/_im.ovf) and makes
  spectra.png       Im chi of the normal (m.region1x) and axial (mz) responses
  localization.png  power of the mode maps on the skyrmion and on the far side of the tube
  n_spectrum.png    weight of each azimuthal number n of δm_n around the skyrmion, against frequency
  maps.png          unrolled amplitude and phase of δm_n for the main modes, with their dominant n
  skyrmion.png      the relaxed skyrmion, unrolled (m·n)
  modes.csv, summary.json

Local frame (tools/mmfmr/modes.py): n is the outward normal, e_phi the azimuthal and e_s the meridional
(axial, on a cylinder) direction; (e_phi, e_s, n) is right-handed. Around the skyrmion centre,
u = R·Δφ, s = z − z_c, r = √(u² + s²) and θ = atan2(s, u), counter-clockwise seen from outside the tube.

Convention, as in tutorial 03: ext_ModeMaps stores A = (2/T) ∫ δm e^{-iω(t - t0)} dt, so a pattern
δm_n ∝ cos(ωt − nθ), which turns counter-clockwise seen from outside for n > 0, gives A ∝ e^{-inθ}. We project on
e^{+inθ}: c_n = <A e^{inθ}>_θ. (mmfmr modes projects on e^{-inθ}, so its n has the opposite sign.)

Usage: python check.py input.out [-o results]
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("MM_TOOLS", os.path.join(HERE, "..", "..", "tools")))
from mmfmr.io import read_ovf, read_table, find_mode_pairs, Mesh  # noqa: E402
from mmfmr.modes import tube_frame, project_local, skyrmion_center, surface_coords, unroll_tube  # noqa: E402
from mmfmr.spectrum import susceptibility, find_spectrum_peaks  # noqa: E402

THK = 10e-9
NMAX = 4


def pulse(t):
    return 2e-3 * np.sinc(2 * 40e9 * (t - 75e-12))


def harmonics(A, r, th, sel, dr, nmax=NMAX):
    """|c_n|², c_n(r) = <A e^{+inθ}>_ring, summed over rings (weighted by r) inside sel; n = -nmax..nmax."""
    ns = np.arange(-nmax, nmax + 1)
    rv, tv, av = r[sel], th[sel], A[sel]
    E = np.exp(1j * np.outer(tv, ns))
    w = np.zeros(len(ns))
    for a in np.arange(rv.min(), rv.max(), dr):
        k = (rv >= a) & (rv < a + dr)
        if k.sum() < 2 * nmax + 1:
            continue
        c = (av[k][:, None] * E[k]).mean(axis=0)
        w += np.abs(c) ** 2 * rv[k].mean()
    return ns, w


def matrix_pencil(x, dt, order=24):
    """Damped-sinusoid decomposition x_k = sum_j a_j z_j^k (Hua & Sarkar 1990) -> [(f, tau, |a|)], f > 0."""
    N = len(x)
    L = N // 3
    Yh = np.array([x[i:i + L + 1] for i in range(N - L)])
    _, sv, Vh = np.linalg.svd(Yh, full_matrices=False)
    V = Vh[:min(order, len(sv))].conj().T
    z = np.linalg.eigvals(np.linalg.pinv(V[:-1]) @ V[1:])
    amp = np.linalg.lstsq(np.vander(z, N, increasing=True).T, x.astype(complex), rcond=None)[0]
    out = []
    for zk, ak in zip(z, amp):
        fk = np.angle(zk) / (2 * np.pi * dt)
        if fk > 0:
            out.append((float(fk), float(-dt / np.log(np.abs(zk))) if np.abs(zk) < 1 else np.inf, float(2 * abs(ak))))
    return sorted(out)


def nlabel(n):
    return "0" if n == 0 else f"{n:+d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("out_dir", help="the input.out folder written by mumax3")
    ap.add_argument("--profile", default=os.path.join(HERE, "cylinder_R100.txt"))
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # ---------------- geometry, skyrmion, local frame
    mn, n, step = read_ovf(os.path.join(a.out_dir, "mn_relaxed.ovf"))
    mn = mn[..., 0]
    normal = read_ovf(os.path.join(a.out_dir, "normal.ovf"))[0]
    X, Y, Z = Mesh(tuple(n), tuple(step)).grids()
    mask = mn != 0
    frame = tube_frame(X, Y, normal)
    c = skyrmion_center(mn, X, Y, Z, mask)
    vol = step[0] * step[1] * step[2]
    r_sk = np.sqrt((mask & (mn < 0)).sum() * vol / THK / np.pi)
    zp, Rp = np.loadtxt(a.profile, comments="#", unpack=True)
    s, u, r, th = surface_coords(X, Y, Z, c, mask, (zp, Rp))
    dphi = np.angle(np.exp(1j * (np.arctan2(Y, X) - c.phi)))
    near = mask & (r < 2 * r_sk)
    far = mask & (np.abs(dphi) > np.pi / 2)              # the far half of the tube
    ring = mask & (r > 0.5 * r_sk) & (r < 1.5 * r_sk)
    print(f"skyrmion: z = {c.z * 1e9:+.1f} nm, phi = {np.degrees(c.phi):+.1f} deg, r_eq = {r_sk * 1e9:.1f} nm, "
          f"sigma_z = {c.sigma_s * 1e9:.1f} nm, sigma_arc = {c.sigma_u * 1e9:.1f} nm "
          f"(ratio {c.sigma_s / c.sigma_u:.2f}); {int(mask.sum())} magnetic cells")

    # ---------------- spectra from the table
    tab = read_table(os.path.join(a.out_dir, "table.txt"))
    chi = {}
    for name, col in (("nn", "m.region1x"), ("ss", "mz")):
        sp = susceptibility(tab["t"], tab[col], pulse, pad=8, subtract="linear", dt=5e-12, rel_tol=1e-3)
        y = sp.quantity("imag")
        pk = find_spectrum_peaks(sp.f, y, fmin=0.5e9, fmax=12e9, rel_prominence=0.1)
        # matrix pencil of the free ringdown (t > 0.25 ns): frequencies with sub-bin precision
        t = tab["t"]
        tu = np.arange(0.25e-9, t[-1], 5e-12)
        xu = np.interp(tu, t, tab[col])
        xu = xu - np.polyval(np.polyfit(tu, xu, 1), tu)
        mp = [q for q in matrix_pencil(xu, 5e-12) if 0.5e9 < q[0] < 12e9]
        big = max(q[2] for q in mp)
        mp = [q for q in mp if q[2] > 0.01 * big]
        # for the figure: a half-Hann window removes the truncation ripple of the 4 ns record
        spw = susceptibility(tab["t"], tab[col], pulse, pad=8, subtract="linear", dt=5e-12, rel_tol=1e-3,
                             window="half-hann")
        chi[name] = (spw.f, spw.quantity("imag"), pk, mp)
        print(f"Im chi_{name}: Lorentzian peaks at " + ", ".join(f"{p.f0 * 1e-9:.2f}" for p in pk) + " GHz;  "
              + "matrix pencil: " + ", ".join(f"{q[0] * 1e-9:.2f} (amp {q[2] / big:.2f})" for q in mp) + " GHz")

    # ---------------- mode maps
    pairs = find_mode_pairs(a.out_dir)
    f = np.array([p[0] for p in pairs])
    p_near, p_far, W, keep = [], [], [], {}
    for fk, fre, fim in pairs:
        A = read_ovf(fre)[0] + 1j * read_ovf(fim)[0]
        Al = project_local(A, frame)                     # (s, phi, n) components
        pw = np.sum(np.abs(Al) ** 2, axis=-1)
        p_near.append(pw[near].mean())
        p_far.append(pw[far].mean())
        ns, w = harmonics(Al[..., 2], r, th, ring, dr=step[0])
        W.append(w)
        keep[fk] = Al[..., 2]
    p_near, p_far, W = map(np.array, (p_near, p_far, W))
    print(f"{len(pairs)} mode maps, {f[0] * 1e-9:.2f} to {f[-1] * 1e-9:.2f} GHz")

    peaks = find_spectrum_peaks(f, p_near, fmin=f[0], fmax=f[-1], rel_prominence=0.02, fit=False)
    rows = []
    for p in peaks:
        k = int(np.argmin(np.abs(f - p.f0)))
        frac = W[k] / W[k].sum()
        rows.append(dict(f_GHz=float(f[k] * 1e-9), n=int(ns[np.argmax(frac)]), purity=float(frac.max()),
                         weights=[float(x) for x in frac], near_over_far=float(p_near[k] / p_far[k]),
                         rel_height=float(p_near[k] / p_near.max())))
    rows = [q for q in rows if q["rel_height"] > 0.01]
    print("\n f (GHz)  dominant n  weight  near/far power  rel. height")
    for q in rows:
        print(f"  {q['f_GHz']:6.2f}     {q['n']:+d}       {q['purity']:.2f}   {q['near_over_far']:10.1f}     "
              f"{q['rel_height']:.3f}")
    with open(os.path.join(a.results, "modes.csv"), "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["f_GHz", "dominant_n", "weight", "near_over_far", "rel_height"] + [f"w_n{x:+d}" for x in ns])
        for q in rows:
            wr.writerow([f"{q['f_GHz']:.2f}", q["n"], f"{q['purity']:.3f}", f"{q['near_over_far']:.1f}",
                         f"{q['rel_height']:.3f}"] + [f"{x:.3f}" for x in q["weights"]])

    # ---------------- figures
    # spectra
    fig, axs = plt.subplots(2, 1, figsize=(5.2, 4.4), sharex=True)
    for ax, (name, lab) in zip(axs, (("nn", r"Im $\chi_{nn}$ (m.region1x)"), ("ss", r"Im $\chi_{ss}$ ($m_z$)"))):
        fr, y, _, mp = chi[name]
        sel = (fr > 0.2e9) & (fr < 12e9)
        ax.plot(fr[sel] * 1e-9, y[sel] / np.nanmax(np.abs(y[sel])), color="C0" if name == "nn" else "C2", lw=1.2)
        for q in mp:
            ax.axvline(q[0] * 1e-9, color="0.5", lw=0.6, ls=":")
            ax.annotate(f"{q[0] * 1e-9:.2f}", (q[0] * 1e-9, 1.05), ha="center", fontsize=7)
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_ylabel(lab + "\n(normalized)", fontsize=8)
        ax.set_ylim(-0.3, 1.25)
        ax.grid(alpha=0.3)
    axs[1].set_xlabel("frequency (GHz)")
    axs[1].set_xlim(0, 12)
    axs[0].set_title("half-Hann window; dotted lines: matrix-pencil frequencies", fontsize=7, color="0.3")
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "spectra.png"), dpi=150)

    # localization
    fig, ax = plt.subplots(figsize=(5.2, 2.6))
    ax.semilogy(f * 1e-9, p_near / p_near.max(), color="C3", lw=1.2, label=r"on the skyrmion ($r < 2r_\mathrm{sk}$)")
    ax.semilogy(f * 1e-9, p_far / p_near.max(), color="0.4", lw=1.2, ls="--", label="far half of the tube")
    for q in rows:
        ax.annotate(f"n = {nlabel(q['n'])}", (q["f_GHz"], 1.4), ha="center", fontsize=6.5, color="C3")
    ax.set_xlabel("frequency (GHz)")
    ax.set_ylabel(r"$\langle|\delta\mathbf{m}|^2\rangle$ (normalized)", fontsize=8)
    ax.set_ylim(1e-5, 5)
    ax.set_xlim(0, f[-1] * 1e-9)
    ax.legend(fontsize=7, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "localization.png"), dpi=150)

    # azimuthal spectrum
    fig, ax = plt.subplots(figsize=(5.2, 2.6))
    img = W.T / W.max()
    df = f[1] - f[0]
    im = ax.imshow(np.log10(img + 1e-6), origin="lower", aspect="auto", cmap="magma", vmin=-4, vmax=0,
                   extent=[(f[0] - df / 2) * 1e-9, (f[-1] + df / 2) * 1e-9, ns[0] - 0.5, ns[-1] + 0.5])
    ax.set_xlabel("frequency (GHz)"); ax.set_ylabel("azimuthal number n")
    ax.set_yticks(ns)
    fig.colorbar(im, ax=ax, label=r"$\log_{10}|c_n|^2$ (norm.)")
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "n_spectrum.png"), dpi=150)

    # unrolled maps of δm_n around the skyrmion
    zax, phax, mnu = unroll_tube(np.where(mask, mn, 0), X, Y, Z, mask)
    rbar = c.rho
    arc = rbar * np.angle(np.exp(1j * (phax - c.phi)))
    o = np.argsort(arc)
    arc = arc[o]
    win = 3 * r_sk
    ja = np.abs(arc) < win
    jz = np.abs(zax - c.z) < win
    # seen from outside the tube: arc length R·φ (along e_phi) to the right, z (along e_s) up
    ext = [arc[ja][0] * 1e9, arc[ja][-1] * 1e9, zax[jz][0] * 1e9, zax[jz][-1] * 1e9]
    sel_modes = sorted(sorted(rows, key=lambda q: -q["rel_height"])[:4], key=lambda q: q["f_GHz"])
    fig, axs = plt.subplots(2, len(sel_modes), figsize=(2.0 * len(sel_modes), 4.0), squeeze=False)
    mn_win = mnu[:, o][jz][:, ja].real
    for col, q in enumerate(sel_modes):
        fk = f[int(np.argmin(np.abs(f - q["f_GHz"] * 1e9)))]
        _, _, Au = unroll_tube(np.where(mask, keep[fk], 0), X, Y, Z, mask)
        Aw = Au[:, o][jz][:, ja]
        amp = np.abs(Aw)
        ph = np.angle(Aw * np.exp(-1j * np.angle(Aw.flat[np.nanargmax(amp)])))
        ph = np.where(amp > 0.05 * np.nanmax(amp), ph, np.nan)
        axs[0, col].imshow(amp / np.nanmax(amp), origin="lower", extent=ext, cmap="magma", vmin=0, vmax=1)
        axs[1, col].imshow(ph, origin="lower", extent=ext, cmap="twilight", vmin=-np.pi, vmax=np.pi)
        for rr in (0, 1):
            axs[rr, col].contour(arc[ja] * 1e9, zax[jz] * 1e9, mn_win, levels=[0], colors="w", linewidths=0.7)
            axs[rr, col].set_xticks([-40, 0, 40]); axs[rr, col].set_yticks([-40, 0, 40])
            axs[rr, col].tick_params(labelsize=6)
        axs[0, col].set_title(f"{q['f_GHz']:.2f} GHz, n = {nlabel(q['n'])}", fontsize=8)
        axs[1, col].set_xlabel(r"arc $R\varphi$ (nm)", fontsize=7)
    axs[0, 0].set_ylabel(r"$|A_n|$" + "\nz (nm)", fontsize=8)
    axs[1, 0].set_ylabel("phase of $A_n$\nz (nm)", fontsize=8)
    fig.text(0.5, 0.005, "seen from outside the tube; white line: m·n = 0 of the relaxed skyrmion", ha="center",
             fontsize=6.5, color="0.3")
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    fig.savefig(os.path.join(a.results, "maps.png"), dpi=150)

    # relaxed skyrmion: the whole tube unrolled, seen from outside
    fig, ax = plt.subplots(figsize=(7.0, 2.2))
    im = ax.imshow(mnu[:, o].real, origin="lower", cmap="RdBu_r", vmin=-1, vmax=1,
                   extent=[arc[0] * 1e9, arc[-1] * 1e9, zax[0] * 1e9, zax[-1] * 1e9])
    ax.set_xlabel(r"arc length $R\varphi$ around the tube (nm)"); ax.set_ylabel("z (nm)")
    fig.colorbar(im, ax=ax, label=r"$\mathbf{m}\cdot\mathbf{n}$", fraction=0.025)
    ax.set_title(f"relaxed skyrmion: r_eq = {r_sk * 1e9:.1f} nm, $\\sigma_z/\\sigma_{{arc}}$ = "
                 f"{c.sigma_s / c.sigma_u:.2f}", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(a.results, "skyrmion.png"), dpi=150)

    json.dump(dict(r_eq_nm=r_sk * 1e9, z_c_nm=c.z * 1e9, phi_c_deg=float(np.degrees(c.phi)),
                   sigma_z_nm=c.sigma_s * 1e9, sigma_arc_nm=c.sigma_u * 1e9,
                   chi_peaks_GHz={k: [p.f0 * 1e-9 for p in v[2]] for k, v in chi.items()},
                   pencil={k: [dict(f_GHz=q[0] * 1e-9, tau_ns=q[1] * 1e9, amp=q[2]) for q in v[3]]
                           for k, v in chi.items()}, modes=rows),
              open(os.path.join(a.results, "summary.json"), "w"), indent=1)
    print(f"\nresults in {a.results}/: spectra, localization, n_spectrum, maps, skyrmion (.png), modes.csv")


if __name__ == "__main__":
    main()
