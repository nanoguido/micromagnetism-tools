"""Seis combinaciones de mag-tools: pulso de un color (azul, verde o rosado) y skyrmion de otro.

El fondo del ícono y "mag" toman el color del skyrmion; el pulso, "-tools" y la etiqueta, el del pulso.
Genera combinaciones/mag-tools_pulso-<A>_sk-<B>(.png/.svg y _icon) y combinaciones/hoja_combinaciones.png.
"""
import os, itertools
import matplotlib.pyplot as plt, matplotlib.image as mpimg
from make_magtools import PAL, logo, solo_icono

NOMBRE = {"azul": "azul", "verde": "verde", "magenta": "rosado"}
os.makedirs("combinaciones", exist_ok=True); os.chdir("combinaciones")
combos = list(itertools.permutations(PAL, 2))
for a, b in combos:
    pa, pb = PAL[a], PAL[b]
    p = dict(bg=pb["bg"], sk=pb["sk"], txt=pb["txt"], onda=pa["onda"], acc=pa["acc"], suave=pb["suave"])
    tag = f"mag-tools_pulso-{NOMBRE[a]}_sk-{NOMBRE[b]}"
    logo(tag, p); solo_icono(tag + "_icon", p)

fig, axs = plt.subplots(len(combos), 2, figsize=(10, 2.0*len(combos)), gridspec_kw=dict(width_ratios=[3.2, 1]))
for (a, b), (x, y) in zip(combos, axs):
    tag = f"mag-tools_pulso-{NOMBRE[a]}_sk-{NOMBRE[b]}"
    x.imshow(mpimg.imread(tag + ".png")); x.axis("off")
    x.set_title(f"pulso {NOMBRE[a]}  ·  skyrmion {NOMBRE[b]}", loc="left", fontsize=10, color="#555")
    y.imshow(mpimg.imread(tag + "_icon.png")); y.axis("off")
fig.tight_layout(); fig.savefig("hoja_combinaciones.png", dpi=110, facecolor="white"); plt.close(fig)
print(len(combos), "combinaciones")
