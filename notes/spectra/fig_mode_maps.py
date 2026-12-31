#!/usr/bin/env python3
"""Spatial maps of the modes (ext_ModeMaps) on a flat film, around the skyrmion.

Usage (on the cluster, from ~/micromagnetism/run):
  python3 fig_mode_maps.py <output.png> <run_dir>:<f1,f2,...>:<label> [...]
Per mode: |δm_z|, Re(δm_z) with the global phase aligned, |δm_in-plane| and the azimuthal
harmonics |c_m| of δm_z on the ring r = r_sk (m = −3..3).
"""
import glob, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.environ.get("MM_TOOLS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")))
from skyrmion_info import read_ovf

def nearest(run, f):
    fs = {float(re.search(r"f([0-9.]+)GHz_re", p).group(1)): p for p in glob.glob(f"{run}/input.out/modemap_f*GHz_re.ovf")}
    k = min(fs, key=lambda x: abs(x - f))
    return k, fs[k]

rows = []
for arg in sys.argv[2:]:
    run, fl, lab = arg.split(":")
    run = glob.glob(run)[0]
    m0, n, c = read_ovf(f"{run}/input.out/m_relaxed.ovf")
    kz = n[2] // 2
    mz0 = m0[kz, :, :, 2]
    j, i = np.unravel_index(np.argmin(mz0), mz0.shape)
    rsk = np.sqrt((mz0 < 0).sum() * c[0] * c[1] / np.pi)
    for f in map(float, fl.split(",")):
        fk, pre = nearest(run, f)
        re_, _, _ = read_ovf(pre); im_, _, _ = read_ovf(pre.replace("_re.ovf", "_im.ovf"))
        dm = re_[kz] + 1j * im_[kz]                    # (y, x, 3) complex
        rows.append((lab, fk, dm, mz0, (i, j), rsk, c))

L = max(3.0 * r[5] for r in rows)  # half-width of the window (m)
fig, axs = plt.subplots(len(rows), 4, figsize=(13, 3.0 * len(rows)),
                        gridspec_kw={"width_ratios": [1, 1, 1, 0.9]})
axs = np.atleast_2d(axs)
for r, (lab, fk, dm, mz0, (i0, j0), rsk, c) in enumerate(rows):
    h = int(L / c[0])
    sl = (slice(max(j0 - h, 0), j0 + h), slice(max(i0 - h, 0), i0 + h))
    d = dm[sl]; mz = mz0[sl]
    ny, nx = mz.shape
    x = (np.arange(nx) - (i0 - sl[1].start)) * c[0] * 1e9
    y = (np.arange(ny) - (j0 - sl[0].start)) * c[1] * 1e9
    X, Y = np.meshgrid(x, y)
    dz = d[..., 2]
    ph = np.angle(dz.flat[np.argmax(np.abs(dz))])
    dzr = (dz * np.exp(-1j * ph)).real
    dip = np.sqrt(np.abs(d[..., 0])**2 + np.abs(d[..., 1])**2)
    ext = [x[0], x[-1], y[0], y[-1]]
    for k, (img, cm, tt) in enumerate([(np.abs(dz), "magma", "|δm_z|"),
                                       (dzr, "RdBu_r", "Re δm_z (phase aligned)"),
                                       (dip, "viridis", "|in-plane δm|")]):
        a = axs[r, k]
        v = np.abs(img).max() or 1
        a.imshow(img, origin="lower", extent=ext, cmap=cm, vmin=-v if k == 1 else 0, vmax=v)
        a.contour(X, Y, mz, levels=[0], colors="w" if k != 1 else "k", linewidths=0.8)
        a.set_title(tt if r == 0 else "", fontsize=10)
        a.set_xticks([]); a.set_yticks([])
        if k == 0:
            a.set_ylabel(f"{lab}\n{fk:.2f} GHz", fontsize=10)
    # azimuthal harmonics on the ring r = r_sk
    th = np.linspace(0, 2 * np.pi, 256, endpoint=False)
    xs = rsk * 1e9 * np.cos(th); ys = rsk * 1e9 * np.sin(th)
    ix = np.clip(np.round((xs - x[0]) / (c[0] * 1e9)).astype(int), 0, nx - 1)
    iy = np.clip(np.round((ys - y[0]) / (c[1] * 1e9)).astype(int), 0, ny - 1)
    ring = dz[iy, ix]
    ms = np.arange(-3, 4)
    cm_ = np.array([np.abs(np.mean(ring * np.exp(-1j * m * th))) for m in ms])
    a = axs[r, 3]
    a.bar(ms, cm_ / (cm_.max() or 1), color=["#1240e0" if m == ms[np.argmax(cm_)] else "#9aa1b5" for m in ms])
    a.set_xticks(ms); a.set_ylim(0, 1.1)
    a.set_title("harmonics |c_m| of δm_z at r = r_sk" if r == 0 else "", fontsize=10)
    a.text(0.02, 0.92, f"dominant m = {ms[np.argmax(cm_)]:+d}", transform=a.transAxes, fontsize=9)
fig.suptitle(f"Mode maps (central layer; window ±{L*1e9:.0f} nm; contour: m_z = 0 of the relaxed state)", fontsize=11)
fig.tight_layout()
fig.savefig(sys.argv[1], dpi=130)
fig.savefig(sys.argv[1].replace(".png", ".pdf"))
print("ok", sys.argv[1])
