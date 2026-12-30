"""Ringdown spectra on a flat 10 nm film: Pt/Co/Ta multilayer (Néel) against its Bloch twins (bulk D)."""
import glob, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
cases = [("ml_modes_T10_1a", "Néel (Pt/Co/Ta multilayer), r = 12.4 nm", "#0b8a5a", "-"),
         ("blo_modes_T10_1a", "Bloch twin, same |D| (1.3 mJ/m²), r = 48.5 nm", "#7a3fc4", ":"),
         ("blo_modes_T10_D11", "Bloch twin, D = 1.1 mJ/m², r = 12.6 nm", "#c43f7a", "-")]
fig, ax = plt.subplots(2, 1, figsize=(8, 7))
for k, (comp, title, fmax) in enumerate([("mz", "Response in $m_z$ (pulse along $B_z$): breathing modes", 6),
                                         ("mx", "Response in $m_x$ (pulse along $B_x$): in-plane modes", 20)]):
    for tag, lab, c, ls in cases:
        d = glob.glob(f"data/*{tag}*/input.out/analysis/psd_{comp}.csv")[0]
        f, p = np.loadtxt(d, delimiter=",", skiprows=1, unpack=True)
        sel = (f > 0.2e9) & (f < fmax*1e9)
        ax[k].semilogy(f[sel]/1e9, p[sel]/p[sel].max(), color=c, lw=1.6, ls=ls, label=lab)
        for row in csv.DictReader(open(d.replace("psd_", "peaks_psd_"))):
            f0 = float(row["f0_GHz"])
            if f0 < fmax:
                ax[k].axvline(f0, color=c, lw=.7, alpha=.5)
                ax[k].text(f0 + 0.03, 1.3e-4, f"{f0:.2f}", color=c, rotation=90, fontsize=7, va="bottom")
    ax[k].set_ylim(5e-5, 2.5); ax[k].set_xlim(0, fmax)
    ax[k].set_title(title, fontsize=11, loc="left"); ax[k].set_ylabel("normalized PSD")
    ax[k].set_xlabel("frequency (GHz)"); ax[k].grid(alpha=.3)
ax[0].legend(fontsize=8.5, loc="upper right")
ax[0].text(0.99, 0.02, "resolution 0.125 GHz", transform=ax[0].transAxes, ha="right", fontsize=8, color="0.4")
fig.tight_layout(); fig.savefig("spectra_neel_bloch.pdf"); fig.savefig("spectra_neel_bloch.png", dpi=150)
print("ok")
