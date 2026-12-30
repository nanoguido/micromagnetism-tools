"""Variantes del logo de micromagnetism-tools (pulso sinc + skyrmion + espín en precesión).

Genera vNN_<nombre>.png/.svg en esta carpeta y una hoja de contactos todas_las_variantes.png.
Uso: python3 make_variantes.py
"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, FancyArrow, Circle
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.font_manager import FontProperties

FONTS = "/System/Library/Fonts/"
F = {
    "avenir": FontProperties(fname=FONTS + "Avenir.ttc"),               # Avenir Book
    "avenir_bold": FontProperties(fname=FONTS + "Avenir Next.ttc"),     # Avenir Next Bold
    "futura": FontProperties(fname=FONTS + "Supplemental/Futura.ttc"),  # Futura Medium
    "din": FontProperties(fname=FONTS + "Supplemental/DIN Alternate Bold.ttf"),
    "din_cond": FontProperties(fname=FONTS + "Supplemental/DIN Condensed Bold.ttf"),
    "rounded": FontProperties(fname=FONTS + "SFNSRounded.ttf"),
    "mono": FontProperties(fname=FONTS + "Menlo.ttc"),
    "optima": FontProperties(fname=FONTS + "Optima.ttc"),
}

PAL = {  # fondo del ícono, onda, piel del skyrmion (centro→afuera), espín, texto principal, acento, texto suave
    "oceano": dict(bg="#17202e", onda="#22b5d8", sk=["#ffffff", "#22b5d8", "#2f6fdc", "#2a3a58"], espin="white",
                   txt="#2f6fdc", acc="#22b5d8", suave="#7f8ea3"),
    "magenta": dict(bg="#1c1530", onda="#ff4fa3", sk=["#ffffff", "#ff4fa3", "#7b3fe4", "#2d2450"], espin="white",
                    txt="#7b3fe4", acc="#ff4fa3", suave="#8a83a3"),
    "fuego": dict(bg="#1d1a17", onda="#ff8a1f", sk=["#fff6d6", "#ffb703", "#e85d04", "#3a2b22"], espin="white",
                  txt="#e85d04", acc="#ffb703", suave="#9a8f85"),
    "bosque": dict(bg="#0f1f1b", onda="#3ddc97", sk=["#ffffff", "#3ddc97", "#118a7e", "#1d3a33"], espin="white",
                   txt="#118a7e", acc="#3ddc97", suave="#7c958d"),
    "claro": dict(bg="#f2f5fa", onda="#2f6fdc", sk=["#17202e", "#2f6fdc", "#22b5d8", "#dfe7f3"], espin="#17202e",
                  txt="#17202e", acc="#2f6fdc", suave="#6b7a90"),
    "mono": dict(bg="#111111", onda="#ffffff", sk=["#ffffff", "#bbbbbb", "#555555", "#2a2a2a"], espin="white",
                 txt="#111111", acc="#111111", suave="#777777"),
}


def icono(ax, p, fondo=True, x0=0, y0=0, s=1.0, redondo=False):
    """Dibuja el ícono en el cuadrado [x0, x0+s] × [y0, y0+s] del eje."""
    X_ = lambda u: x0 + s*u
    Y_ = lambda v: y0 + s*v
    if fondo:
        if redondo:
            ax.add_patch(Circle((X_(0.5), Y_(0.5)), 0.48*s, fc=p["bg"], ec="none", zorder=1))
        else:
            ax.add_patch(FancyBboxPatch((X_(0.03), Y_(0.03)), 0.94*s, 0.94*s,
                                        boxstyle=f"round,pad=0,rounding_size={0.2*s}", fc=p["bg"], ec="none", zorder=1))
    bx, by, rx, ry = 0.5, 0.27, 0.38, 0.15
    n = 300
    XX, YY = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n))
    r = np.hypot(XX, YY)
    mz = np.cos(2*np.arctan(np.exp((0.38 - r)/0.10)))
    rgba = LinearSegmentedColormap.from_list("sk", p["sk"])((mz + 1)/2)
    rgba[..., 3] = np.clip((1 - r)/0.10, 0, 1)
    ax.imshow(rgba, extent=(X_(bx - rx), X_(bx + rx), Y_(by - ry), Y_(by + ry)), origin="lower", zorder=2,
              interpolation="bilinear")
    for k in range(16):
        ph = 2*np.pi*k/16
        ax.add_patch(FancyArrow(X_(bx + 0.30*rx*np.cos(ph)), Y_(by + 0.30*ry*np.sin(ph)),
                                s*0.22*rx*np.cos(ph), s*0.22*ry*np.sin(ph), width=0.008*s, head_width=0.026*s,
                                head_length=0.022*s, length_includes_head=True, fc=p["espin"], ec="none", alpha=.85,
                                zorder=3))
    x = np.linspace(0.12, 0.88, 500)
    y = by + 0.40*np.sinc((x - 0.5)*34/np.pi)
    ax.plot(X_(x), Y_(y), color=p["onda"], lw=5*s*ax.figure.get_figheight()/2.0, solid_capstyle="round", zorder=4)
    cx, cy = 0.5, by + 0.40
    ax.add_patch(Ellipse((X_(cx), Y_(cy + 0.11)), 0.22*s, 0.06*s, fc="none", ec=p["espin"], lw=2*s, alpha=.6,
                         ls=(0, (3, 2)), zorder=5))
    ax.add_patch(FancyArrow(X_(cx), Y_(cy), s*0.085, s*0.125, width=0.018*s, head_width=0.06*s, head_length=0.05*s,
                            length_includes_head=True, fc=p["espin"], ec="none", zorder=5))
    ax.add_patch(Circle((X_(cx), Y_(cy)), 0.022*s, fc=p["onda"], ec="none", zorder=6))


def lienzo(w, h, bg=None):
    fig = plt.figure(figsize=(w, h))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_aspect("equal"); ax.axis("off")
    if bg:
        ax.add_patch(FancyBboxPatch((0.02, 0.02), w - 0.04, h - 0.04, boxstyle="round,pad=0,rounding_size=0.25",
                                    fc=bg, ec="none", zorder=0))
    fig.canvas.draw()
    return fig, ax


def escribir(ax, x, y, partes, size, gap=0.0):
    """Escribe una secuencia [(texto, fuente, color), ...] seguida; devuelve la x final."""
    rend = ax.figure.canvas.get_renderer()
    for t, f, c in partes:
        h = ax.text(x, y, t, fontproperties=F[f], fontsize=size, color=c, va="center", zorder=7)
        bb = h.get_window_extent(rend).transformed(ax.transData.inverted())
        x = bb.x1 + gap
    return x


def degradado(ax, x, y, texto, fuente, size, c1, c2):
    """Texto con degradado letra a letra de c1 a c2."""
    a, b = np.array(to_rgb(c1)), np.array(to_rgb(c2))
    n = max(len(texto) - 1, 1)
    return escribir(ax, x, y, [(ch, fuente, tuple(a + (b - a)*i/n)) for i, ch in enumerate(texto)], size)


def pildora(ax, x, y, texto, fuente, size, fc, color):
    ax.text(x, y, f" {texto} ", fontproperties=F[fuente], fontsize=size, color=color, va="center", zorder=7,
            bbox=dict(boxstyle="round,pad=0.35,rounding_size=0.6", fc=fc, ec="none"))


def guardar(fig, nombre):
    for ext in ("svg", "png"):
        fig.savefig(f"{nombre}.{ext}", dpi=200, transparent=True)
    plt.close(fig)


VARIANTES = []
def variante(f):
    VARIANTES.append(f.__name__); return f


@variante
def v01_avenir_dos_tonos():
    p = PAL["oceano"]; fig, ax = lienzo(7.5, 2.0); icono(ax, p, x0=0, y0=0, s=2.0)
    escribir(ax, 2.15, 1.2, [("micro", "avenir", p["acc"]), ("magnetism", "avenir_bold", p["txt"])], 34)
    pildora(ax, 2.2, 0.5, "tools", "mono", 15, p["acc"], p["bg"])
    ax.text(3.35, 0.5, "mumax3 · FMR · curvilinear", fontproperties=F["mono"], fontsize=14, color=p["suave"], va="center")
    guardar(fig, "v01_avenir_dos_tonos")


@variante
def v02_futura_mayusculas():
    p = PAL["oceano"]; fig, ax = lienzo(8.0, 2.0); icono(ax, p, s=2.0)
    escribir(ax, 2.15, 1.22, [("MICROMAGNETISM", "futura", p["txt"])], 32)
    escribir(ax, 2.18, 0.52, [("T O O L S", "futura", p["acc"])], 18)
    guardar(fig, "v02_futura_mayusculas")


@variante
def v03_din_tecnico():
    p = PAL["oceano"]; fig, ax = lienzo(8.0, 2.0); icono(ax, p, s=2.0)
    x = escribir(ax, 2.15, 1.0, [("micromagnetism", "din", p["txt"])], 36)
    escribir(ax, x + 0.03, 1.0, [("/tools", "din", p["acc"])], 36)
    guardar(fig, "v03_din_tecnico")


@variante
def v04_redondeada_amigable():
    p = PAL["bosque"]; fig, ax = lienzo(7.5, 2.0); icono(ax, p, s=2.0, redondo=True)
    escribir(ax, 2.15, 1.2, [("micromagnetism", "rounded", p["txt"])], 34)
    escribir(ax, 2.18, 0.5, [("tools for curved magnets", "rounded", p["acc"])], 16)
    guardar(fig, "v04_redondeada_amigable")


@variante
def v05_terminal():
    p = PAL["oceano"]; fig, ax = lienzo(8.6, 2.0, bg=p["bg"]); icono(ax, p, fondo=False, s=2.0)
    x = escribir(ax, 2.1, 1.15, [("$ ", "mono", p["acc"]), ("micromagnetism", "mono", "white"),
                                 ("-tools", "mono", p["acc"])], 28)
    ax.add_patch(plt.Rectangle((x + 0.05, 0.98), 0.18, 0.36, fc=p["acc"], ec="none", zorder=7))
    escribir(ax, 2.1, 0.55, [("# mumax3 · FMR · curvilinear", "mono", p["suave"])], 14)
    guardar(fig, "v05_terminal")


@variante
def v06_banner_oscuro():
    p = PAL["oceano"]; fig, ax = lienzo(8.0, 2.0, bg=p["bg"]); icono(ax, p, fondo=False, s=2.0)
    escribir(ax, 2.1, 1.2, [("micro", "avenir", p["acc"]), ("magnetism", "avenir_bold", "white")], 34)
    pildora(ax, 2.15, 0.5, "tools", "mono", 15, p["acc"], p["bg"])
    ax.text(3.3, 0.5, "mumax3 · FMR · curvilinear", fontproperties=F["mono"], fontsize=14, color=p["suave"], va="center")
    guardar(fig, "v06_banner_oscuro")


@variante
def v07_apilado():
    p = PAL["oceano"]; fig, ax = lienzo(4.0, 4.0); icono(ax, p, x0=1.0, y0=1.75, s=2.0)
    ax.text(2.0, 1.25, "micromagnetism", fontproperties=F["avenir_bold"], fontsize=28, color=p["txt"], ha="center",
            va="center")
    ax.text(2.0, 0.65, "t o o l s", fontproperties=F["mono"], fontsize=16, color=p["acc"], ha="center", va="center")
    guardar(fig, "v07_apilado")


@variante
def v08_degradado():
    p = PAL["oceano"]; fig, ax = lienzo(7.5, 2.0); icono(ax, p, s=2.0)
    degradado(ax, 2.15, 1.2, "micromagnetism", "avenir_bold", 34, p["acc"], "#7b3fe4")
    escribir(ax, 2.18, 0.5, [("tools · mumax3 · FMR · curvilinear", "avenir", p["suave"])], 15)
    guardar(fig, "v08_degradado")


@variante
def v09_mu_corto():
    p = PAL["magenta"]; fig, ax = lienzo(5.6, 2.0); icono(ax, p, s=2.0)
    escribir(ax, 2.15, 1.05, [("μ", "avenir", p["acc"]), ("mag", "avenir_bold", p["txt"])], 48)
    pildora(ax, 4.45, 1.05, "tools", "mono", 14, p["acc"], "white")
    guardar(fig, "v09_mu_corto")


@variante
def v10_claro():
    p = PAL["claro"]; fig, ax = lienzo(7.5, 2.0); icono(ax, p, s=2.0)
    escribir(ax, 2.15, 1.2, [("micro", "avenir", p["acc"]), ("magnetism", "avenir_bold", p["txt"])], 34)
    pildora(ax, 2.2, 0.5, "tools", "mono", 15, p["txt"], "white")
    ax.text(3.35, 0.5, "mumax3 · FMR · curvilinear", fontproperties=F["mono"], fontsize=14, color=p["suave"], va="center")
    guardar(fig, "v10_claro")


@variante
def v11_skyrmion_en_la_o():
    p = PAL["oceano"]; fig, ax = lienzo(8.0, 2.0); icono(ax, p, s=2.0)
    x = escribir(ax, 2.15, 1.15, [("micr", "futura", p["txt"])], 36)
    # la "o" es un skyrmion visto de frente
    r0, cx, cy = 0.2, x + 0.22, 1.1
    n = 200; XX, YY = np.meshgrid(np.linspace(-1, 1, n), np.linspace(-1, 1, n)); r = np.hypot(XX, YY)
    mz = np.cos(2*np.arctan(np.exp((0.55 - r)/0.12)))
    rgba = LinearSegmentedColormap.from_list("sk", ["#ffffff", p["acc"], p["txt"], p["bg"]])((mz + 1)/2)
    rgba[..., 3] = (r < 1).astype(float)
    ax.imshow(rgba, extent=(cx - r0, cx + r0, cy - r0, cy + r0), origin="lower", zorder=7, interpolation="bilinear")
    escribir(ax, cx + r0 + 0.03, 1.15, [("magnetism", "futura", p["txt"])], 36)
    escribir(ax, 2.18, 0.45, [("T O O L S", "futura", p["acc"])], 16)
    guardar(fig, "v11_skyrmion_en_la_o")


@variante
def v12_optima_elegante():
    p = PAL["fuego"]; fig, ax = lienzo(7.5, 2.0); icono(ax, p, s=2.0)
    escribir(ax, 2.15, 1.2, [("Micromagnetism", "optima", p["txt"])], 36)
    escribir(ax, 2.18, 0.5, [("tools", "optima", p["acc"]), ("  ·  pulses, skyrmions, curvature", "optima", p["suave"])], 16)
    guardar(fig, "v12_optima_elegante")


@variante
def v13_monocromo():
    p = PAL["mono"]; fig, ax = lienzo(7.5, 2.0); icono(ax, p, s=2.0)
    escribir(ax, 2.15, 1.2, [("micro", "avenir", p["txt"]), ("magnetism", "avenir_bold", p["txt"])], 34)
    escribir(ax, 2.18, 0.5, [("tools", "mono", p["suave"])], 15)
    guardar(fig, "v13_monocromo")


@variante
def v14_din_condensada():
    p = PAL["fuego"]; fig, ax = lienzo(6.5, 2.0, bg=p["bg"]); icono(ax, p, fondo=False, s=2.0)
    escribir(ax, 2.1, 1.25, [("MICROMAGNETISM", "din_cond", "white")], 42)
    escribir(ax, 2.12, 0.5, [("TOOLS", "din_cond", p["acc"]), ("  /  MUMAX3  /  FMR", "din_cond", p["suave"])], 20)
    guardar(fig, "v14_din_condensada")


def iconos_paletas():
    fig, ax = lienzo(12.0, 2.0)
    for i, k in enumerate(PAL):
        icono(ax, PAL[k], x0=i*2.0, s=2.0)
    guardar(fig, "v15_iconos_paletas")
VARIANTES.append("v15_iconos_paletas")


def hoja_de_contactos():
    import matplotlib.image as mpimg
    n = len(VARIANTES); fig, axs = plt.subplots(n, 1, figsize=(9, 1.55*n))
    for a, nom in zip(axs, VARIANTES):
        img = mpimg.imread(f"{nom}.png")
        a.imshow(img); a.axis("off")
        a.set_title(nom.replace("_", " "), loc="left", fontsize=10, color="#555")
    fig.tight_layout(); fig.savefig("todas_las_variantes.png", dpi=110, facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    for nom in VARIANTES[:-1]:
        globals()[nom]()
    iconos_paletas()
    hoja_de_contactos()
    print(len(VARIANTES), "variantes")
