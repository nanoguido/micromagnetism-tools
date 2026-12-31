"""Compares the ringdown spectra on a flat film: Pt/Co/AlOx with/without dipolar and 10 nm Pt/Co/Ta multilayer."""
import glob, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
casos = [("dip_flat_b_t15_local", "Pt/Co/AlOx 1.5 nm, no dipolar", "#1240e0", "-"),
         ("dip_flat_c_t40_local", "Pt/Co/AlOx 4 nm, no dipolar", "#7d9bff", ":"),
         ("dip_flat_a_t15_demag", "Pt/Co/AlOx 1.5 nm, with dipolar", "#c2261b", "-"),
         ("ml_modes_T10", "Pt/Co/Ta multilayer 10 nm, with dipolar", "#0b8a5a", "-")]
fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
for k, (comp, titulo) in enumerate([("mz", "Response in $m_z$ (pulse in $B_z$): breathing mode"),
                                    ("mx", "Response in $m_x$ (pulse in $B_x$): in-plane modes")]):
    for tag, lab, c, ls in casos:
        d = glob.glob(f"data/*{tag}*/input.out/analysis/psd_{comp}.csv")[0]
        f, p = np.loadtxt(d, delimiter=",", skiprows=1, unpack=True)
        sel = (f > 0.5e9) & (f < 35e9)
        ax[k].semilogy(f[sel]/1e9, p[sel]/p[sel].max(), color=c, ls=ls, lw=1.8, label=lab)
        import csv
        for row in csv.DictReader(open(d.replace("psd_", "peaks_psd_"))):
            f0 = float(row[[c for c in row if c.startswith("f0")][0]])
            f0 = f0/1e9 if f0 > 1e6 else f0
            ax[k].axvline(f0, color=c, ls=ls, lw=.7, alpha=.5)
            ax[k].text(f0 - 0.15, 1.3e-4, f"{f0:.2f}", color=c, rotation=90, fontsize=8, ha="right", va="bottom")
    for ft in ([9.447] if k == 0 else [28.07]):
        ax[k].axvline(ft, color="k", ls="--", lw=1)
        ax[k].text(ft + 0.2, 0.3, "theory\n(no dipolar)", fontsize=8)
    ax[k].set_ylim(5e-5, 2.5)
    ax[k].set_title(titulo, fontsize=11, loc="left")
    ax[k].set_ylabel("normalized PSD")
    ax[k].grid(alpha=.3, which="major")
ax[0].legend(fontsize=9, loc="upper right")
ax[1].set_xlabel("frequency (GHz)")
fig.tight_layout()
fig.savefig("spectra_flat_film.pdf"); fig.savefig("spectra_flat_film.png", dpi=150)
print("ok")
