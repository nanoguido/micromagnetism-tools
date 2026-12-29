"""Compara los espectros de ringdown en film plano: Pt/Co/AlOx con/sin dipolar y multicapa Pt/Co/Ta 10 nm."""
import glob, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
casos = [("dip_flat_b_t15_local", "Pt/Co/AlOx 1.5 nm, sin dipolar", "#1240e0", "-"),
         ("dip_flat_c_t40_local", "Pt/Co/AlOx 4 nm, sin dipolar", "#7d9bff", ":"),
         ("dip_flat_a_t15_demag", "Pt/Co/AlOx 1.5 nm, con dipolar", "#c2261b", "-"),
         ("ml_modes_T10", "Multicapa Pt/Co/Ta 10 nm, con dipolar", "#0b8a5a", "-")]
fig, ax = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
for k, (comp, titulo) in enumerate([("mz", "Respuesta en $m_z$ (pulso en $B_z$): modo respiratorio"),
                                    ("mx", "Respuesta en $m_x$ (pulso en $B_x$): modos en el plano")]):
    for tag, lab, c, ls in casos:
        d = glob.glob(f"datos/*{tag}*/input.out/analysis/psd_{comp}.csv")[0]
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
        ax[k].text(ft + 0.2, 0.3, "teoría\n(sin dipolar)", fontsize=8)
    ax[k].set_ylim(5e-5, 2.5)
    ax[k].set_title(titulo, fontsize=11, loc="left")
    ax[k].set_ylabel("PSD normalizada")
    ax[k].grid(alpha=.3, which="major")
ax[0].legend(fontsize=9, loc="upper right")
ax[1].set_xlabel("frecuencia (GHz)")
fig.tight_layout()
fig.savefig("espectros_film_plano.pdf"); fig.savefig("espectros_film_plano.png", dpi=150)
print("ok")
