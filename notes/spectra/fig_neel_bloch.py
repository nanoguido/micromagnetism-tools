"""Dynamic susceptibility on a flat 10 nm film: Pt/Co/Ta multilayer (Néel) against its Bloch twin (bulk D).

χ(f) = m̃(f)/B̃(f), with B(t) the analytic sinc pulse of the run (fc = 40 GHz, t0 = 75 ps, 2 mT), computed with
  python -m mmfmr spectrum RUN --m mz --pulse sinc:fc=40e9,t0=75e-12,b=2e-3 --dt 5 --subtract linear
The Bloch twin with the same |D| (1.3 mJ/m²) is left out: its skyrmion (r ≈ 48 nm) is not stable during the
ringdown, and its spectrum is a comb of drift artefacts.
"""
import glob, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
cases = [("ml_modes_T10_1a", "Néel (Pt/Co/Ta multilayer, interfacial D), r = 12.4 nm", "#0b8a5a"),
         ("blo_modes_T10_D11", "Bloch twin (bulk D = 1.1 mJ/m²), r = 12.6 nm", "#7a3fc4")]
fig, ax = plt.subplots(2, 1, figsize=(8, 7))
for k, (comp, title, fmax, ylab) in enumerate([
        ("mz", "Out-of-plane response (pulse along $z$): breathing mode", 6, r"$\chi''_{zz}$ (normalized)"),
        ("mx", "In-plane response (pulse along $x$)", 20, r"$\chi''_{xx}$ (normalized)")]):
    for i, (tag, lab, c) in enumerate(cases):
        d = glob.glob(f"data/*{tag}*/input.out/analysis/chi_{comp}_pulse.csv")[0]
        f, re, im = np.loadtxt(d, delimiter=",", skiprows=1, unpack=True)
        sel = (f > 0.2e9) & (f < fmax * 1e9) & np.isfinite(im)
        y = im[sel] / im[sel][np.argmax(np.abs(im[sel]))]      # peak normalized to +1
        ax[k].plot(f[sel] / 1e9, y, color=c, lw=1.8, label=lab)
        for row in csv.DictReader(open(d.replace("chi_", "peaks_chi_"))):
            f0, fw = float(row["f0_GHz"]), float(row["fwhm_GHz"])
            if f0 < fmax:
                ax[k].axvline(f0, color=c, lw=.7, alpha=.5)
                ax[k].text(f0 + (0.03 if i == 0 else -0.03) * fmax / 6, 0.55, f"{f0:.2f} GHz\nFWHM {fw:.2f}", color=c,
                            fontsize=7.5, ha="left" if i == 0 else "right")
    ax[k].axhline(0, color="0.5", lw=.6)
    ax[k].set_xlim(0, fmax); ax[k].set_ylim(-0.15, 1.12)
    ax[k].set_title(title, fontsize=11, loc="left"); ax[k].set_ylabel(ylab)
    ax[k].set_xlabel("frequency (GHz)"); ax[k].grid(alpha=.3)
ax[0].legend(fontsize=8.5, loc="upper left")
ax[0].text(0.99, 0.03, r"$\alpha$ = 0.02, 8 ns ringdown, $dt$ = 5 ps, $\Delta f$ = 0.125 GHz", transform=ax[0].transAxes,
           ha="right", fontsize=8, color="0.4")
fig.tight_layout(); fig.savefig("spectra_neel_bloch.pdf"); fig.savefig("spectra_neel_bloch.png", dpi=150)
print("ok")
