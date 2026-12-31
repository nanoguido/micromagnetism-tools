"""Seed magnetizations for input.mx3 from the 1D solutions Θ(s) of kravchuk_reference.py.

m = sin Θ e_s + cos Θ n at the closest surface point of every magnetic cell (Θ interpolated in the lateral radius
ρ of the foot point). A seed can be centred off the bump axis (pinning test): then ρ is measured from (x0, 0) and
e_s is the direction away from that point, projected on the local tangent plane.

Usage: python make_seeds.py <outdir>     (writes seed_*.ovf, ~38 MB each: run it on the cluster)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
sys.path.insert(0, HERE)
from mmfmr.io import write_ovf  # noqa: E402
import bump  # noqa: E402

SEEDS = [  # (output name, profile, x0 offset in units of l)
    ("seed_d0_II", "A2_d+0.000_II.txt", 0.0),
    ("seed_d0_IIp", "A2_d+0.000_IIp.txt", 0.0),
    ("seed_d0_II_off", "A2_d+0.000_II.txt", 0.5),
    ("seed_d1_II", "A2_d-0.368_II.txt", 0.0),
    ("seed_d1_I", "A2_d-0.368_I.txt", 0.0),
    ("seed_d1_IIp", "A2_d-0.368_IIp.txt", 0.0),
    ("seed_d1_II_off", "A2_d-0.368_II.txt", 0.5),
    ("seed_d1_I_off", "A2_d-0.368_I.txt", 0.5),
]


def seed(profile, x0, geo):
    idx, u, v, rho, n, es = geo
    s, r, th = np.loadtxt(os.path.join(HERE, "profiles", profile), unpack=True)
    r = r * bump.ELL
    if x0 != 0:
        e = np.stack([u - x0 * bump.ELL, v, np.zeros_like(u)])
        e -= np.sum(e * n, axis=0) * n
        ln = np.linalg.norm(e, axis=0)
        e = np.where(ln > 0, e / np.where(ln > 0, ln, 1), es)
        rr = np.hypot(u - x0 * bump.ELL, v)
    else:
        e, rr = es, rho
    t = np.interp(rr, r, th)
    m = np.zeros(bump.N[::-1] + (3,), dtype=np.float32)
    mv = np.sin(t) * e + np.cos(t) * n
    for c in range(3):
        m[idx + (np.full(len(t), c),)] = mv[c]
    return m


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(out, exist_ok=True)
    geo = bump.film(margin=1.0e-9)  # more than the film: mumax masks it with its geometry (and resamples it to finer grids)
    print("seeded cells:", len(geo[2]))
    for name, prof, x0 in SEEDS:
        write_ovf(os.path.join(out, name + ".ovf"), seed(prof, x0, geo), [bump.CELL] * 3, title="m")
        print("wrote", name)


if __name__ == "__main__":
    main()
