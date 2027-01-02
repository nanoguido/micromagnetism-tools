"""Tutorial 06: skyrmions on curved films with the anisotropy and DMI along the surface normal.

Reads the mn_relaxed.ovf (m·n) of the runs and
  * measures the skyrmion size as the radius of a disk with the same area as the core (m·n < 0);
  * compares the sizes on cylinders of radius 100, 70 and 50 nm with the prediction of the equivalent
    flat model of tutorial 05: D_eff = D + 2AH, K_c = K - 2DH - A(H² + Δ²), with H and Δ at the
    skyrmion centre (mid-surface of the film);
  * checks that a flat film tilted with respect to the mesh gives the same skyrmion (staircase test).
Writes skyrmions.png (unrolled m·n maps), size_vs_curvature.png and sizes.csv.

Usage:
  python check.py --flat flat.out --R100 tube_R100.out --R70 tube_R70.out --R50 tube_R50.out \
                  --tilt 0:tilt0.out --tilt 20:tilt20.out --tilt 45:tilt45.out [-o results]
Each argument is the .out folder written by mumax3; any subset can be given.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.io import read_ovf, mesh_from_ovf, read_profile  # noqa: E402
from mmfmr.modes import unroll_tube  # noqa: E402
from mmfmr.plot import _plt, style, save  # noqa: E402

# material and geometry of the tutorial (SI units)
A_EX, D_DMI, K_EFF, THK = 1.6e-11, 2.8e-3, 5.8e5, 4e-9
TUBES = {  # name: (profile file, colour)
    "R100": ("profiles/cylinder_R102.txt", "C0"),
    "R70": ("profiles/cylinder_R72.txt", "C2"),
    "R50": ("profiles/cylinder_R52.txt", "C3"),
}


# ------------------------------------------------------------------ simulation
def load_mn(out_dir):
    f = os.path.join(out_dir, "mn_relaxed.ovf")
    data, n, step = read_ovf(f)
    return data[..., 0], mesh_from_ovf(f), step


def core_radius(out_dir):
    """Radius of the disk with the same area as the core: N_core · cell volume / thickness = π r²."""
    mn, mesh, step = load_mn(out_dir)
    n_core = int((mn < 0).sum())
    area = n_core * step[0] * step[1] * step[2] / THK
    X, Y, Z = mesh.grids()
    zc = float(Z[mn < 0].mean()) if n_core else np.nan     # axial position of the core
    return np.sqrt(area / np.pi), mn, mesh, zc


# ------------------------------------------------------------------ geometry
def centre_curvatures(profile_file, z0=0.0):
    """H and Δ = (κ_s - κ_φ)/2 at z = z0 on the mid-surface (outer radius minus thk/2)."""
    z, R = read_profile(os.path.join(HERE, profile_file))
    i = int(np.argmin(np.abs(z - z0)))
    dz = z[1] - z[0]
    R1 = (R[i + 1] - R[i - 1]) / (2 * dz)
    R2 = (R[i + 1] - 2 * R[i] + R[i - 1]) / dz**2
    g = np.sqrt(1 + R1**2)
    ks = -R2 / g**3
    kp = 1 / ((R[i] - THK / 2) * g)
    return 0.5 * (ks + kp), 0.5 * (ks - kp)


# ------------------------------------------------------------------ flat model (radial skyrmion profile)
def skyrmion_radius(A, D, K, L=60e-9, n=600):
    """Radius where θ = π/2 of the round Néel skyrmion that minimizes
    E = 2π d ∫ [A(θ'² + sin²θ/r²) + D(θ' + sinθ cosθ / r) + K sin²θ] r dr,  θ(0) = π, θ(L) = 0."""
    from scipy.optimize import minimize
    nm = 1e-9
    a, dd, k = A / nm**2, D / nm, K           # lengths in nm
    r = np.linspace(0, L / nm, n + 1)
    h = r[1] - r[0]
    rm = 0.5 * (r[1:] + r[:-1])

    def energy(inner):
        th = np.concatenate(([np.pi], inner, [0.0]))
        t = np.diff(th) / h
        s = 0.5 * (th[1:] + th[:-1])
        f = h * rm * (a * t**2 + a * np.sin(s)**2 / rm**2 + dd * (t + np.sin(s) * np.cos(s) / rm) + k * np.sin(s)**2)
        dft = h * rm * (2 * a * t + dd)
        dfs = h * rm * (a * np.sin(2 * s) / rm**2 + dd * np.cos(2 * s) / rm + k * np.sin(2 * s))
        g = np.zeros_like(th)
        g[:-1] += -dft / h + 0.5 * dfs
        g[1:] += dft / h + 0.5 * dfs
        return f.sum(), g[1:-1]

    r0 = 6.0
    guess = 2 * np.arctan(np.exp(-(r[1:-1] - r0) / 1.5))   # π at the centre, 0 far away
    res = minimize(energy, guess, jac=True, method="L-BFGS-B", options={"maxiter": 20000, "gtol": 1e-12})
    th = np.concatenate(([np.pi], res.x, [0.0]))
    j = int(np.argmax(th < np.pi / 2))
    return nm * (r[j - 1] + (np.pi / 2 - th[j - 1]) * (r[j] - r[j - 1]) / (th[j] - th[j - 1]))


def model_radius(H, Delta):
    return skyrmion_radius(A_EX, D_DMI + 2 * A_EX * H, K_EFF - 2 * D_DMI * H - A_EX * (H**2 + Delta**2))


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--flat")
    for name in TUBES:
        ap.add_argument(f"--{name}")
    ap.add_argument("--tilt", action="append", default=[], help="angle:out_dir, repeatable")
    ap.add_argument("-o", "--results", default="results")
    a = ap.parse_args()
    os.makedirs(a.results, exist_ok=True)
    plt = _plt()
    rows = []

    r_flat_model = model_radius(0.0, 0.0)
    r_flat_sim = None
    if a.flat:
        r_flat_sim = core_radius(a.flat)[0]
        rows.append(("flat", 0.0, 0.0, r_flat_sim, r_flat_model))

    maps, centres = {}, {}
    for name, (prof, _) in TUBES.items():
        d = getattr(a, name)
        if not d:
            continue
        r_sim, mn, mesh, zc = core_radius(d)
        if not np.isfinite(zc):
            print(f"{name}: no skyrmion left")
            continue
        H, Dl = centre_curvatures(prof, zc)
        rows.append((name, H, Dl, r_sim, model_radius(H, Dl)))
        centres[name] = zc
        X, Y, Z = mesh.grids()
        maps[name] = unroll_tube(mn, X, Y, Z, mn != 0)

    for name, zc in centres.items():
        print(f"{name}: skyrmion centre at z = {zc * 1e9:+.1f} nm")
    print("geometry   H (1/um)  Delta (1/um)  r_sim (nm)  r_model (nm)  r/r_flat sim  r/r_flat model")
    with open(os.path.join(a.results, "sizes.csv"), "w") as fh:
        fh.write("geometry,H_per_um,Delta_per_um,r_sim_nm,r_model_nm\n")
        for name, H, Dl, rs, rm in rows:
            ratio_s = rs / r_flat_sim if r_flat_sim else np.nan
            print(f"{name:9s}  {H * 1e-6:8.2f}  {Dl * 1e-6:12.2f}  {rs * 1e9:10.2f}  {rm * 1e9:12.2f}"
                  f"  {ratio_s:12.3f}  {rm / r_flat_model:14.3f}")
            fh.write(f"{name},{H * 1e-6:.3f},{Dl * 1e-6:.3f},{rs * 1e9:.3f},{rm * 1e9:.3f}\n")

    tilts = []
    for item in a.tilt:
        ang, d = item.split(":", 1)
        tilts.append((float(ang), core_radius(d)[0]))
    tilts.sort()
    if tilts:
        print("\ntilt (deg)  r_sim (nm)")
        for ang, r in tilts:
            print(f"{ang:9.0f}  {r * 1e9:10.2f}")
        spread = (max(r for _, r in tilts) - min(r for _, r in tilts)) / np.mean([r for _, r in tilts])
        print(f"staircase spread: {100 * spread:.1f} %")

    with style():
        if maps:   # unrolled m·n maps around the skyrmion
            fig, axes = plt.subplots(1, len(maps), figsize=(1.9 * len(maps) + 0.6, 2.3), constrained_layout=True)
            axes = np.atleast_1d(axes)
            for ax, (name, (z, phi, U)) in zip(axes, maps.items()):
                zc = centres[name] * 1e9
                z_nm = z * 1e9
                zs, R = read_profile(os.path.join(HERE, TUBES[name][0]))
                arc = phi * 1e9 * (R[np.argmin(np.abs(zs - centres[name]))] - THK / 2)
                im = ax.pcolormesh(z_nm, arc, U.T, cmap="RdBu_r", vmin=-1, vmax=1, shading="auto")
                ax.set_xlim(zc - 30, zc + 30); ax.set_ylim(-30, 30); ax.set_aspect("equal")
                ax.set_title(name)
                ax.set_xlabel("z (nm)")
            axes[0].set_ylabel(r"arc length $R\varphi$ (nm)")
            fig.colorbar(im, ax=axes, shrink=0.8, label=r"$\mathbf{m}\cdot\mathbf{n}$")
            save(fig, os.path.join(a.results, "skyrmions"))

        fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.5), constrained_layout=True,
                                 gridspec_kw={"width_ratios": [1.6, 1]})
        Hs = np.linspace(0, 1.1e7, 23)
        rmodel = np.array([model_radius(H, -H) for H in Hs])    # cylinders: Δ = -H
        axes[0].plot(Hs * 1e-6, rmodel / r_flat_model, color="0.6", label=r"flat model (tutorial 05), cylinder $\Delta=-H$")
        for name, H, Dl, rs, rm in rows:
            col = TUBES.get(name, (None, "k"))[1]
            if r_flat_sim:
                axes[0].plot(H * 1e-6, rs / r_flat_sim, "o", color=col, ms=5, label=f"{name} (mumax3)")
            axes[0].plot(H * 1e-6, rm / r_flat_model, "x", color=col, ms=5)
        axes[0].set_xlabel(r"mean curvature $H$ at the skyrmion ($\mu$m$^{-1}$)")
        axes[0].set_ylabel(r"$r_{\rm sk}/r_{\rm sk}^{\rm flat}$")
        axes[0].legend(frameon=False, fontsize=6.5)
        if tilts:
            axes[1].plot([t for t, _ in tilts], [r * 1e9 for _, r in tilts], "o-", color="k", ms=4)
            if r_flat_sim:
                axes[1].axhline(r_flat_sim * 1e9, color="0.6", ls="--", lw=0.8, label="flat, not tilted")
                axes[1].legend(frameon=False, fontsize=6.5)
            axes[1].set_xlabel("tilt of the film (deg)")
            axes[1].set_ylabel(r"$r_{\rm sk}$ (nm)")
            axes[1].set_title("staircase test", fontsize=8)
        save(fig, os.path.join(a.results, "size_vs_curvature"))
    print(f"\nresults in {a.results}/: skyrmions.png, size_vs_curvature.png, sizes.csv")


if __name__ == "__main__":
    main()
