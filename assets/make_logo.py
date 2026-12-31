"""micromagnetism-tools logo: a sinc pulse (the one that excites FMR) that emerges from a skyrmion and ends in a precessing spin."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, FancyArrow

AZUL, CIAN, TINTA = "#2f6fdc", "#22b5d8", "#17202e"

def icono(ax, fondo=True):
    if fondo:
        ax.add_patch(FancyBboxPatch((0.03, 0.03), 0.94, 0.94, boxstyle="round,pad=0,rounding_size=0.2",
                                    fc=TINTA, ec="none"))
    # skyrmion (Néel) at the base of the pulse, in perspective: mz as colour and in-plane arrows
    bx, by, rx, ry = 0.5, 0.27, 0.40, 0.16
    n = 400
    X, Y = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n))
    r = np.hypot(X, Y)
    th = 2*np.arctan(np.exp((0.38 - r)/0.10))          # skyrmion profile: θ = π at the centre
    mz = np.cos(th)
    from matplotlib.colors import LinearSegmentedColormap
    cmap = LinearSegmentedColormap.from_list("sk", ["#ffffff", CIAN, "#2f6fdc", "#2a3a58"])
    rgba = cmap((mz + 1)/2)
    rgba[..., 3] = np.clip((1 - r)/0.10, 0, 1)          # soft edge
    ax.imshow(rgba, extent=(bx - rx, bx + rx, by - ry, by + ry), origin="lower", zorder=2, interpolation="bilinear")
    for k in range(16):                                  # radial arrows on the wall (Néel)
        ph = 2*np.pi*k/16
        x0, y0 = bx + 0.30*rx*np.cos(ph), by + 0.30*ry*np.sin(ph)
        ax.add_patch(FancyArrow(x0, y0, 0.22*rx*np.cos(ph), 0.22*ry*np.sin(ph), width=0.008, head_width=0.026,
                                head_length=0.022, length_includes_head=True, fc="white", ec="none", alpha=.9, zorder=3))
    # sinc pulse emerging from the skyrmion core
    x = np.linspace(0.12, 0.88, 600)
    u = (x - 0.5) * 34
    y = by + 0.40 * np.sinc(u / np.pi)
    ax.plot(x, y, color=CIAN, lw=5, solid_capstyle="round", zorder=4)
    # precessing spin at the pulse peak
    cx, cy = 0.5, by + 0.40
    ax.add_patch(Ellipse((cx, cy + 0.11), 0.22, 0.06, fc="none", ec="white", lw=2, alpha=.6, ls=(0, (3, 2)), zorder=5))
    tip = (cx + 0.085, cy + 0.125)
    ax.add_patch(FancyArrow(cx, cy, tip[0] - cx, tip[1] - cy, width=0.018, head_width=0.06,
                            head_length=0.05, length_includes_head=True, fc="white", ec="none", zorder=5))
    ax.add_patch(plt.Circle((cx, cy), 0.022, fc=CIAN, ec="none", zorder=6))

def guardar(fig, nombre):
    for ext in ("svg", "png"):
        fig.savefig(f"{nombre}.{ext}", dpi=200, transparent=True)

# square icon
fig = plt.figure(figsize=(2.5, 2.5)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_aspect("equal"); ax.axis("off"); icono(ax); guardar(fig, "logo_icon"); plt.close(fig)

# horizontal logo with text
fig = plt.figure(figsize=(7.5, 2.0)); ax = fig.add_axes([0, 0, 0.267, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ax.set_aspect("equal"); ax.axis("off"); icono(ax)
tx = fig.add_axes([0.28, 0, 0.72, 1]); tx.axis("off"); tx.set_xlim(0, 1); tx.set_ylim(0, 1)
from matplotlib.font_manager import FontProperties
F_LIGHT = FontProperties(fname="/System/Library/Fonts/Avenir.ttc")            # Avenir Book
F_BOLD = FontProperties(fname="/System/Library/Fonts/Avenir Next.ttc")        # Avenir Next Bold
F_MONO = FontProperties(fname="/System/Library/Fonts/Menlo.ttc")
fig.canvas.draw(); rend = fig.canvas.get_renderer()
def text_width(t):  # width of a text in axis coordinates
    bb = t.get_window_extent(rend).transformed(tx.transData.inverted()); return bb.x1 - bb.x0
t1 = tx.text(0.0, 0.60, "micro", fontproperties=F_LIGHT, fontsize=34, color=CIAN, va="center")
tx.text(text_width(t1) - 0.003, 0.60, "magnetism", fontproperties=F_BOLD, fontsize=34, color=AZUL, va="center")
# "tools" label in a pill and keywords in monospace
pill = tx.text(0.008, 0.25, " tools ", fontproperties=F_MONO, fontsize=15, color=TINTA, va="center", fontweight="bold",
               bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.6", fc=CIAN, ec="none"))
tx.text(text_width(pill) + 0.05, 0.25, "mumax3 · FMR · curvilinear", fontproperties=F_MONO, fontsize=14, color="#7f8ea3", va="center")
guardar(fig, "logo"); plt.close(fig)
print("ok")
