"""Six mag-tools combinations: the pulse in one colour (blue, green or pink) and the skyrmion in another.

The icon background and "mag" take the skyrmion colour; the pulse, "-tools" and the first label take the pulse colour.
Writes combinations/mag-tools_pulse-<A>_sk-<B>(.png/.svg and _icon) and combinations/sheet_combinations.png.
"""
import os, itertools
import matplotlib.pyplot as plt, matplotlib.image as mpimg
from make_magtools import PAL, logo, icon_only

COLOUR_NAME = {"blue": "blue", "green": "green", "magenta": "pink"}
os.makedirs("combinations", exist_ok=True); os.chdir("combinations")
combos = list(itertools.permutations(PAL, 2))
for a, b in combos:
    pa, pb = PAL[a], PAL[b]
    p = dict(bg=pb["bg"], sk=pb["sk"], txt=pb["txt"], wave=pa["wave"], acc=pa["acc"], soft=pb["soft"])
    tag = f"mag-tools_pulse-{COLOUR_NAME[a]}_sk-{COLOUR_NAME[b]}"
    logo(tag, p); icon_only(tag + "_icon", p)

fig, axs = plt.subplots(len(combos), 2, figsize=(10, 2.0*len(combos)), gridspec_kw=dict(width_ratios=[3.2, 1]))
for (a, b), (x, y) in zip(combos, axs):
    tag = f"mag-tools_pulse-{COLOUR_NAME[a]}_sk-{COLOUR_NAME[b]}"
    x.imshow(mpimg.imread(tag + ".png")); x.axis("off")
    x.set_title(f"pulse {COLOUR_NAME[a]}  ·  skyrmion {COLOUR_NAME[b]}", loc="left", fontsize=10, color="#555")
    y.imshow(mpimg.imread(tag + "_icon.png")); y.axis("off")
fig.tight_layout(); fig.savefig("sheet_combinations.png", dpi=110, facecolor="white"); plt.close(fig)
print(len(combos), "combinations")
