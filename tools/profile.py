#!/usr/bin/env python3
"""Genera perfiles radiales R(z) para ext_ProfileTube / ext_NormalFromProfile.

Archivo de salida: dos columnas "z R" en metros, z creciente, con un encabezado
que registra el comando y los parámetros (procedencia).

Ejemplos (longitudes en nm):
  profile.py gaussian --R0 50 --A -25 --B 50 --zmin -300 --zmax 300 -o cn.txt
  profile.py tanh --R0 50 --P 10 --a -1 --h0 -0.6 --E 250 --zmin -300 --zmax 300 -o jarron.txt
  profile.py expr "50 + 10*np.cos(2*np.pi*z/200)" --zmin -300 --zmax 300 -o mod.txt

Perfiles:
  gaussian  R(z) = R0 + A exp(-(z/B)^2)                         (Costilla et al., arXiv 2612.27145)
  tanh      R(z) = R0 + amp [tanh(δz + a) - tanh(δz - a)]       (SIMU_P1.py / geometry.py)
            amp = sign(a) P / (2 tanh a),  δ = (2/E) acosh((2 sinh 2a - h0 cosh 2a)/h0)
  expr      R(z) libre, expresión numpy en z (nm) que devuelve R (nm)
"""
import argparse
import sys

import numpy as np

NM = 1e-9


def gaussian(z, R0, A, B):
    return R0 + A * np.exp(-(z / B) ** 2)


def tanh_profile(z, R0, P, a, h0, E):
    amp = np.sign(a) * P / (2 * np.tanh(a))
    delta = (2 / E) * np.arccosh((2 * np.sinh(2 * a) - h0 * np.cosh(2 * a)) / h0)
    return R0 + amp * (np.tanh(delta * z + a) - np.tanh(delta * z - a))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="kind", required=True)

    def common(sp):
        sp.add_argument("--zmin", type=float, required=True, help="nm")
        sp.add_argument("--zmax", type=float, required=True, help="nm")
        sp.add_argument("--dz", type=float, default=0.25, help="paso de muestreo en nm (default 0.25)")
        sp.add_argument("-o", "--out", required=True)

    g = sub.add_parser("gaussian"); common(g)
    g.add_argument("--R0", type=float, required=True); g.add_argument("--A", type=float, required=True)
    g.add_argument("--B", type=float, required=True)

    t = sub.add_parser("tanh"); common(t)
    for k in ("R0", "P", "a", "h0", "E"):
        t.add_argument("--" + k, type=float, required=True)

    e = sub.add_parser("expr"); common(e)
    e.add_argument("expr", help="R(z) en nm, z en nm, numpy disponible como np")

    args = p.parse_args()
    z = np.arange(args.zmin, args.zmax + 0.5 * args.dz, args.dz)
    if args.kind == "gaussian":
        R = gaussian(z, args.R0, args.A, args.B)
    elif args.kind == "tanh":
        R = tanh_profile(z, args.R0, args.P, args.a, args.h0, args.E)
    else:
        R = eval(args.expr, {"np": np, "z": z})
        R = np.broadcast_to(np.asarray(R, dtype=float), z.shape)
    if np.any(R <= 0) or not np.all(np.isfinite(R)):
        sys.exit("ERROR: R(z) debe ser finito y positivo")

    with open(args.out, "w") as f:
        f.write("# radius profile for mumax3 ext_ProfileTube / ext_NormalFromProfile\n")
        f.write("# command: " + " ".join(sys.argv) + "\n")
        f.write(f"# R range: {R.min():.4f} .. {R.max():.4f} nm\n")
        f.write("# columns: z (m)  R (m)\n")
        for zi, Ri in zip(z, R):
            f.write(f"{zi * NM:.9e} {Ri * NM:.9e}\n")
    print(f"{args.out}: {len(z)} puntos, z en [{z[0]}, {z[-1]}] nm, R en [{R.min():.3f}, {R.max():.3f}] nm")


if __name__ == "__main__":
    main()
