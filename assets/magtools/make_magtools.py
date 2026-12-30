"""Logo "mag-tools" (a partir de la variante v09): pulso sinc delgado que recorre un skyrmion de Néel curvo (un plato)
de borde a borde y termina en un espín en precesión con aureola grande. Tres paletas: magenta, verde y azul.

Genera mag-tools_<paleta>.png/.svg (logo con texto), mag-tools_<paleta>_icon.png/.svg y hoja_mag-tools.png.
Uso: python3 make_magtools.py
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, FancyArrow, Circle
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.font_manager import FontProperties

FONTS = "/System/Library/Fonts/"
F_LIGHT = FontProperties(fname=FONTS + "Avenir.ttc")            # Avenir Book
F_BOLD = FontProperties(fname=FONTS + "Avenir Next.ttc")        # Avenir Next Bold
F_MONO = FontProperties(fname=FONTS + "Menlo.ttc")

PAL = {
    "magenta": dict(bg="#1c1530", onda="#ff4fa3", sk=["#ffffff", "#ff4fa3", "#7b3fe4", "#2d2450"],
                    txt="#7b3fe4", acc="#ff4fa3", suave="#8a83a3"),
    "verde": dict(bg="#0f1f1b", onda="#3ddc97", sk=["#ffffff", "#3ddc97", "#118a7e", "#1d3a33"],
                  txt="#118a7e", acc="#3ddc97", suave="#7c958d"),
    "azul": dict(bg="#17202e", onda="#22b5d8", sk=["#ffffff", "#22b5d8", "#2f6fdc", "#2a3a58"],
                 txt="#2f6fdc", acc="#22b5d8", suave="#7f8ea3"),
}


def icono(ax, p, x0=0.0, y0=0.0, s=2.0):
    """Ícono en el cuadrado [x0, x0+s] × [y0, y0+s] (unidades del eje = pulgadas de la figura)."""
    X = lambda u: x0 + s*u
    Y = lambda v: y0 + s*v
    ax.add_patch(FancyBboxPatch((X(0.03), Y(0.03)), 0.94*s, 0.94*s, boxstyle=f"round,pad=0,rounding_size={0.2*s}",
                                fc=p["bg"], ec="none", zorder=1))
    # skyrmion curvo como un plato que abarca el pulso de extremo a extremo
    xc, yc, rx, ry, prof = 0.5, 0.30, 0.43, 0.115, 0.075
    u = np.linspace(-1, 1, 300)
    borde = yc - ry*np.sqrt(1 - u**2)                    # arco frontal del borde
    fondo = borde - prof*(1 - u**2)                      # panza del plato
    ax.fill(np.r_[X(xc + rx*u), X(xc + rx*u[::-1])], np.r_[Y(borde), Y(fondo[::-1])],
            fc=p["sk"][-1], ec="none", zorder=2)
    ax.plot(X(xc + rx*u), Y(fondo), color=p["onda"], lw=0.8*s, alpha=.35, zorder=2)
    # cara interior: textura del skyrmion; el núcleo cae en el fondo del plato (abajo en perspectiva)
    n = 400
    XX, YY = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n))
    dentro = XX**2 + YY**2 <= 1
    ny = -0.42                                           # centro del núcleo en coordenadas de la elipse
    rr = np.hypot(XX, (YY - ny)/np.where(YY > ny, 1 - ny, 1 + ny))   # distancia normalizada al núcleo
    mz = np.cos(2*np.arctan(np.exp((0.62 - rr)/0.13)))
    rgba = LinearSegmentedColormap.from_list("sk", p["sk"])((mz + 1)/2)
    rgba[..., 3] = dentro
    ax.imshow(rgba, extent=(X(xc - rx), X(xc + rx), Y(yc - ry), Y(yc + ry)), origin="lower", zorder=3,
              interpolation="bilinear")
    ax.add_patch(Ellipse((X(xc), Y(yc)), 2*rx*s, 2*ry*s, fc="none", ec=p["onda"], lw=0.9*s, alpha=.5, zorder=3))
    for k in range(16):                                  # flechas radiales sobre la pared (Néel)
        ph = 2*np.pi*k/16
        a0, a1 = 0.50, 0.74
        ex = lambda a: (np.cos(ph)*a, ny + np.sin(ph)*a*((1 - ny) if np.sin(ph) > 0 else (1 + ny)))
        (u0, v0), (u1, v1) = ex(a0), ex(a1)
        ax.add_patch(FancyArrow(X(xc + rx*u0), Y(yc + ry*v0), s*rx*(u1 - u0), s*ry*(v1 - v0), width=0.005*s,
                                head_width=0.018*s, head_length=0.016*s, length_includes_head=True, fc="white",
                                ec="none", alpha=.85, zorder=4))
    # pulso sinc que recorre la superficie curva del plato, de borde a borde
    x = np.linspace(xc - rx + 0.01, xc + rx - 0.01, 600)
    w = (x - xc)/rx
    base = (yc + ry*ny) + (yc - (yc + ry*ny))*w**2       # sube hacia el borde (superficie cóncava)
    by = yc + ry*ny
    y = base + 0.40*np.sinc((x - xc)*36/np.pi)
    ax.plot(X(x), Y(y), color=p["onda"], lw=2.0*s, solid_capstyle="round", solid_joinstyle="round", zorder=5)
    # espín en precesión con aureola grande
    cx, cy = 0.5, by + 0.40
    hy = cy + 0.20
    ax.add_patch(Ellipse((X(cx), Y(hy)), 0.44*s, 0.12*s, fc="none", ec="white", lw=1.4*s, alpha=.75,
                         ls=(0, (3, 2)), zorder=6))
    ax.add_patch(FancyArrow(X(cx), Y(cy), s*0.17, s*0.20, width=0.022*s, head_width=0.075*s, head_length=0.065*s,
                            length_includes_head=True, fc="white", ec="none", zorder=7))
    ax.add_patch(Circle((X(cx), Y(cy)), 0.026*s, fc=p["onda"], ec="white", lw=0.8*s, zorder=8))


def lienzo(w, h):
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_aspect("equal"); ax.axis("off")
    fig.canvas.draw()
    return fig, ax


def escribir(ax, x, y, partes, size):
    rend = ax.figure.canvas.get_renderer()
    for t, f, c in partes:
        h = ax.text(x, y, t, fontproperties=f, fontsize=size, color=c, va="baseline", zorder=9)
        bb = h.get_window_extent(rend).transformed(ax.transData.inverted())
        x = bb.x1
    return x


def guardar(fig, nombre):
    for ext in ("svg", "png"):
        fig.savefig(f"{nombre}.{ext}", dpi=200, transparent=True)
    plt.close(fig)


def logo(nombre, p):
    fig, ax = lienzo(6.4, 2.0)
    icono(ax, p, s=2.0)
    escribir(ax, 2.2, 0.98, [("mag", F_BOLD, p["txt"]), ("-tools", F_LIGHT, p["acc"])], 50)
    # etiquetas
    x = 2.24
    for i, et in enumerate(["tools", "mumax3", "FMR", "curvilinear"]):
        h = ax.text(x, 0.42, et, fontproperties=F_MONO, fontsize=12, va="center", zorder=9,
                    color="white" if i == 0 else p["suave"],
                    bbox=dict(boxstyle="round,pad=0.3,rounding_size=0.5", ec="none" if i == 0 else p["suave"],
                              fc=p["acc"] if i == 0 else "none", lw=0.8))
        bb = h.get_window_extent(ax.figure.canvas.get_renderer()).transformed(ax.transData.inverted())
        x = bb.x1 + 0.16
    guardar(fig, nombre)


def solo_icono(nombre, p):
    fig, ax = lienzo(2.0, 2.0); icono(ax, p, s=2.0); guardar(fig, nombre)


if __name__ == "__main__":
    for k, p in PAL.items():
        logo(f"mag-tools_{k}", p)
        solo_icono(f"mag-tools_{k}_icon", p)
    import matplotlib.image as mpimg
    fig, axs = plt.subplots(len(PAL), 2, figsize=(10, 2.0*len(PAL)), gridspec_kw=dict(width_ratios=[3.2, 1]))
    for (k, _), (a, b) in zip(PAL.items(), axs):
        a.imshow(mpimg.imread(f"mag-tools_{k}.png")); a.axis("off"); a.set_title(k, loc="left", fontsize=10, color="#555")
        b.imshow(mpimg.imread(f"mag-tools_{k}_icon.png")); b.axis("off")
    fig.tight_layout(); fig.savefig("hoja_mag-tools.png", dpi=110, facecolor="white"); plt.close(fig)
    print("ok")
