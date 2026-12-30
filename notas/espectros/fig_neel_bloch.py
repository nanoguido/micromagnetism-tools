"""Espectros de ringdown en film plano de 10 nm: multicapa Pt/Co/Ta (Néel) frente a su gemelo Bloch (D de volumen)."""
import glob, csv, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
casos = [("ml_modes_T10", "Néel (multicapa Pt/Co/Ta), r = 12.4 nm", "#0b8a5a"),
         ("blo_modes_T10", "Gemelo Bloch (mismo |D|), r = 48.5 nm", "#7a3fc4")]
fig, ax = plt.subplots(2, 1, figsize=(8, 7))
for k, (comp, titulo, fmax) in enumerate([("mz", "Respuesta en $m_z$ (pulso en $B_z$): modos respiratorios", 6),
                                          ("mx", "Respuesta en $m_x$ (pulso en $B_x$): modos en el plano", 20)]):
    for tag, lab, c in casos:
        d = glob.glob(f"datos/*{tag}*/input.out/analysis/psd_{comp}.csv")[0]
        f, p = np.loadtxt(d, delimiter=",", skiprows=1, unpack=True)
        sel = (f > 0.2e9) & (f < fmax*1e9)
        ax[k].semilogy(f[sel]/1e9, p[sel]/p[sel].max(), color=c, lw=1.8, label=lab)
        for row in csv.DictReader(open(d.replace("psd_", "peaks_psd_"))):
            f0 = float(row["f0_GHz"])
            if f0 < fmax:
                ax[k].axvline(f0, color=c, lw=.7, alpha=.5)
                ax[k].text(f0 + 0.03, 1.3e-4, f"{f0:.2f}", color=c, rotation=90, fontsize=7, va="bottom")
    ax[k].set_ylim(5e-5, 2.5); ax[k].set_xlim(0, fmax)
    ax[k].set_title(titulo, fontsize=11, loc="left"); ax[k].set_ylabel("PSD normalizada")
    ax[k].set_xlabel("frecuencia (GHz)"); ax[k].grid(alpha=.3)
ax[0].legend(fontsize=9, loc="upper right")
ax[0].text(0.99, 0.02, "resolución 0.125 GHz", transform=ax[0].transAxes, ha="right", fontsize=8, color="0.4")
fig.tight_layout(); fig.savefig("espectros_neel_bloch.pdf"); fig.savefig("espectros_neel_bloch.png", dpi=150)
print("ok")
