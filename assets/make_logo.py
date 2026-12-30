"""Logo de micromagnetism-tools: un pulso sinc (el que excita el FMR) que nace de un espín en precesión."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, FancyArrow

AZUL, CIAN, TINTA = "#2f6fdc", "#22b5d8", "#17202e"

def icono(ax, fondo=True):
    if fondo:
        ax.add_patch(FancyBboxPatch((0.03, 0.03), 0.94, 0.94, boxstyle="round,pad=0,rounding_size=0.2",
                                    fc=TINTA, ec="none"))
    # pulso sinc
    x = np.linspace(0.12, 0.88, 600)
    u = (x - 0.5) * 34
    y = 0.42 + 0.30 * np.sinc(u / np.pi)
    ax.plot(x, y, color=CIAN, lw=5, solid_capstyle="round")
    ax.plot([0.12, 0.88], [0.42, 0.42], color="white", lw=1.2, alpha=.25)
    # espín en precesión en el pico del pulso
    cx, cy = 0.5, 0.72
    ax.add_patch(Ellipse((cx, cy + 0.11), 0.22, 0.06, fc="none", ec="white", lw=2, alpha=.6, ls=(0, (3, 2))))
    tip = (cx + 0.085, cy + 0.125)
    ax.add_patch(FancyArrow(cx, cy, tip[0] - cx, tip[1] - cy, width=0.018, head_width=0.06,
                            head_length=0.05, length_includes_head=True, fc="white", ec="none"))
    ax.add_patch(plt.Circle((cx, cy), 0.022, fc=CIAN, ec="none"))

def guardar(fig, nombre):
    for ext in ("svg", "png"):
        fig.savefig(f"{nombre}.{ext}", dpi=200, transparent=True)

# icono cuadrado
fig = plt.figure(figsize=(2.5, 2.5)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_aspect("equal"); ax.axis("off"); icono(ax); guardar(fig, "logo_icon"); plt.close(fig)

# logo horizontal con texto
fig = plt.figure(figsize=(7.5, 2.0)); ax = fig.add_axes([0, 0, 0.267, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_aspect("equal"); ax.axis("off"); icono(ax)
tx = fig.add_axes([0.28, 0, 0.72, 1]); tx.axis("off")
tx.text(0.0, 0.58, "micromagnetism", fontsize=30, fontweight="bold", color=AZUL, va="center", family="DejaVu Sans")
tx.text(0.0, 0.27, "tools  ·  mumax3 · FMR · curvilinear", fontsize=15, color=CIAN, va="center", family="DejaVu Sans")
guardar(fig, "logo"); plt.close(fig)
print("ok")
