"""Benchmark C2: current-driven skyrmion on a nanotube (Wang et al., arXiv:1812.11767) and on a modulated tube.

cylinder  <cylinder.out>   (output of cylinder.mx3)
    * tracks the skyrmion (core = cells with m·n < 0 in the outermost layer) in every case: axial position z(t)
      (circular mean, the tube is periodic) and azimuth φ(t); fits v_par = dz/dt and v_perp = R dφ/dt (R = outer
      radius, as in Wang et al.);
    * Thiele prediction of Wang et al., Eqs. (6) and (8), with G and D computed from the relaxed skyrmion unrolled on
      the mid-radius layer of the tube (tools/mmfmr/current.py);
    * checks: v_par and v_perp ∝ j, agreement with Eqs. (6)/(8), uniform J == ext_TangentCurrent (same m·n maps),
      and the conserved tube current (|j| ∝ 1/ρ) gives nearly the same motion as the uniform density.
modulated <modulated.out>  (output of modulated.mx3)
    * tracks the skyrmion through the neck and compares v_par(z) with the local current density j(z) ∝ 1/R_mid(z).

Usage: python check.py cylinder input.out  |  python check.py modulated input.out   [-o figures]
"""
import argparse
import glob
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "tools"))
from mmfmr.io import read_ovf  # noqa: E402
from mmfmr.current import thiele_tensors, thiele_stt, stt_u, fit_velocity  # noqa: E402

# parameters of cylinder.mx3 / modulated.mx3
MS, ALPHA, XI, POL = 1.1e5, 0.1, 0.5, 0.5
R_OUT, THK = 50e-9, 20e-9
DT_SNAP = 20e-12
CASES_CYL = {0: ("J uniform", 1e12), 1: ("ext_TangentCurrent", 1e12), 2: ("J uniform", 0.5e12),
             3: ("J uniform", 2e12), 4: ("ext_TubeCurrent", 1e12)}

TOL_LIN = 0.10       # spread of v/j between 0.5, 1, 2 x 1e12 A/m² (2 nm cells: slight pinning at low j)
TOL_THIELE = 0.15    # |v - v_Thiele| / |v_Thiele|
TOL_SAME = 1e-5      # max |Δ(m·n)| between uniform J and ext_TangentCurrent
TOL_TUBE = 0.05      # conserved 1/ρ current vs uniform density, relative velocity difference


def grid(n, step):
    x = (np.arange(n[0]) - 0.5 * (n[0] - 1)) * step[0]
    y = (np.arange(n[1]) - 0.5 * (n[1] - 1)) * step[1]
    z = (np.arange(n[2]) - 0.5 * (n[2] - 1)) * step[2]
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    return X, Y, Z


def track(files, outer_band=2.5e-9, rout=None):
    """(z, φ) of the skyrmion core in every m·n snapshot: circular means over the outermost cells."""
    mn0, n, step = read_ovf(files[0])
    X, Y, Z = grid(n, step)
    rho, phi = np.hypot(X, Y), np.arctan2(Y, X)
    L = n[2] * step[2]
    zs, ps = [], []
    for f in files:
        mn = read_ovf(f)[0][..., 0]
        mag = mn != 0
        # outermost magnetic cells of every (z, φ) column: largest ρ in each z layer within a band
        rmax = np.array([rho[k][mag[k]].max() if mag[k].any() else np.nan for k in range(n[2])])
        outer = mag & (rho >= rmax[:, None, None] - outer_band)
        w = np.where(outer, np.clip(-mn, 0, None), 0.0)
        if w.sum() == 0:
            zs.append(np.nan); ps.append(np.nan); continue
        ps.append(np.angle(np.sum(w * np.exp(1j * phi))))
        zs.append(L / (2 * np.pi) * np.angle(np.sum(w * np.exp(2j * np.pi * Z / L))))
    zs = np.unwrap(np.array(zs) * 2 * np.pi / L) * L / (2 * np.pi)
    return zs, np.unwrap(np.array(ps))


def unrolled_layer(m, n, step, rho0, half=1.01e-9):
    """m in the local frame (m_φ, m_z, m_ρ) on the layer |ρ - ρ0| < half, binned on (z, φ)."""
    X, Y, Z = grid(n, step)
    rho, phi = np.hypot(X, Y), np.arctan2(Y, X)
    nphi = int(round(2 * np.pi * rho0 / step[0]))
    sel = (np.abs(rho - rho0) < half) & (np.linalg.norm(m, axis=-1) > 0)
    cp, sp = np.cos(phi), np.sin(phi)
    mr = m[..., 0] * cp + m[..., 1] * sp
    mp = -m[..., 0] * sp + m[..., 1] * cp
    mz = m[..., 2]
    out = np.zeros((n[2], nphi, 3))
    for k in range(n[2]):
        s = sel[k]
        b = np.clip(((phi[k][s] + np.pi) / (2 * np.pi) * nphi).astype(int), 0, nphi - 1)
        cnt = np.bincount(b, minlength=nphi)
        for c, comp in enumerate((mp, mz, mr)):
            out[k, :, c] = np.bincount(b, comp[k][s], nphi) / np.maximum(cnt, 1)
        if (cnt == 0).any():   # fill empty bins periodically
            good = cnt > 0
            idx = np.arange(nphi)
            for c in range(3):
                out[k, :, c] = np.interp(idx, idx[good], out[k, good, c], period=nphi)
    out /= np.linalg.norm(out, axis=-1, keepdims=True)
    # 2D array (ny, nx) = (z, s) with x = s = ρ0 φ (φ̂), y = z (ẑ), local "z" = ρ̂: right-handed (φ̂ × ẑ = ρ̂)
    return out, (2 * np.pi * rho0 / nphi, step[2])


def cylinder(out, figdir):
    ok = True
    m, n, step = read_ovf(os.path.join(out, "m_relaxed.ovf"))
    # Thiele tensors on the unrolled layers
    layers = []
    for rho0 in np.arange(R_OUT - THK + 1e-9, R_OUT, 2e-9):
        mu, st = unrolled_layer(m, n, step, rho0)
        layers.append((rho0, thiele_tensors(mu, st, periodic=True)))
    print("unrolled layers:  ρ (nm)   Q      D/4π   Dss/Dzz")
    for rho0, t in layers:
        print(f"                 {rho0 * 1e9:6.1f} {t['Q']:+.3f} {t['D'] / (4 * np.pi):6.3f} {t['Dxx'] / t['Dyy']:6.3f}")
    rmid = R_OUT - THK / 2
    tmid = min(layers, key=lambda lt: abs(lt[0] - rmid))[1]

    res = {}
    for c, (label, j) in CASES_CYL.items():
        files = sorted(glob.glob(os.path.join(out, f"mn_c{c}_*.ovf")))
        if len(files) < 5:
            print(f"case {c}: only {len(files)} snapshots, skipped")
            continue
        z, p = track(files)
        t = np.arange(len(z)) * DT_SNAP
        vpar, epar = fit_velocity(t, z, tmin=0.1e-9)
        vperp, eperp = fit_velocity(t, R_OUT * p, tmin=0.1e-9)
        # Thiele at mid radius (Wang Eqs. 5-8): u along +z, (α D - G) v = (G - ξ D) u in (s, z)
        u = stt_u(j, POL, MS, XI)
        vs_, vz_ = thiele_stt(tmid["Gxy"], tmid["D"], ALPHA, XI, (0.0, u))
        # layered Thiele: all layers move rigidly with one angular velocity ω and one v_z; the forces of the
        # layers add up (the interlayer exchange is internal). Tube current: u ∝ 1/ρ (case 4).
        Mt, rt = np.zeros((2, 2)), np.zeros(2)
        for rho0, tl in layers:
            g, Dss, Dzz, Dsz = tl["Gxy"], tl["Dxx"], tl["Dyy"], tl["Dxy"]
            Mk = np.array([[ALPHA * Dss, ALPHA * Dsz - g], [ALPHA * Dsz + g, ALPHA * Dzz]])
            Gk = np.array([[0.0, g], [-g, 0.0]])
            Dk = np.array([[Dss, Dsz], [Dsz, Dzz]])
            uk = u * (rmid / rho0 if c == 4 else 1.0)
            Mt += Mk @ np.diag([rho0, 1.0])
            rt += (Gk - XI * Dk) @ np.array([0.0, uk])
        om, vz_l = np.linalg.solve(Mt, rt)
        res[c] = dict(label=label, j=j, vpar_lay=vz_l, vperp_lay=om * R_OUT, vpar=vpar, vperp=vperp, epar=epar, eperp=eperp, t=t, z=z, phi=p,
                      vpar_th=vz_, vperp_th=vs_ * R_OUT / rmid, u=u, files=files)
        print(f"case {c} {label:>18} j={j:.1e}: v_par = {vpar:8.2f} ± {epar:.2f} m/s (Thiele {vz_:8.2f}), "
              f"v_perp(R) = {vperp:8.2f} ± {eperp:.2f} m/s (Eq. 8: {vs_ * R_OUT / rmid:8.2f}; flat layer {vs_:8.2f}); "
              f"u = {u:.1f} m/s; layered Thiele: v_par = {vz_l:8.2f}, v_perp(R) = {om * R_OUT:8.2f} m/s")

    # 1. linearity (cases 2, 0, 3)
    lin = [c for c in (2, 0, 3) if c in res]
    if len(lin) == 3:
        for key in ("vpar", "vperp"):
            mob = np.array([res[c][key] / res[c]["j"] for c in lin])
            spread = (mob.max() - mob.min()) / abs(mob.mean())
            good = spread < TOL_LIN
            ok &= good
            print(f"[{'PASS' if good else 'FAIL'}] {key} ∝ j: mobility {', '.join(f'{v:.3e}' for v in mob)} "
                  f"(spread {100 * spread:.1f} %)")
    # 2. Thiele (Wang Eqs. 6 and 8)
    for c in lin:
        for key in ("vpar", "vperp"):
            rel = res[c][key] / res[c][key + "_th"] - 1
            good = abs(rel) < TOL_THIELE
            ok &= good
            print(f"[{'PASS' if good else 'FAIL'}] case {c} {key}: {res[c][key]:.1f} vs Thiele {res[c][key + '_th']:.1f} "
                  f"m/s ({100 * rel:+.1f} %)")
    # 3. uniform J == ext_TangentCurrent
    if 0 in res and 1 in res:
        dev = max(np.max(np.abs(read_ovf(a)[0] - read_ovf(b)[0])) for a, b in zip(res[0]["files"], res[1]["files"]))
        good = dev < TOL_SAME
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] uniform J vs ext_TangentCurrent: max |Δ(m·n)| = {dev:.2e}")
    # 4. conserved current vs uniform density
    if 0 in res and 4 in res:
        for key in ("vpar", "vperp"):
            rel = res[4][key] / res[0][key] - 1
            good = abs(rel) < TOL_TUBE
            ok &= good
            print(f"[{'PASS' if good else 'FAIL'}] ext_TubeCurrent (same I, |j| ∝ 1/ρ) vs uniform: {key} "
                  f"{res[4][key]:.1f} vs {res[0][key]:.1f} m/s ({100 * rel:+.1f} %)")

    try:
        from mmfmr.plot import _plt, style, save
        plt = _plt()
        style()
        fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
        for c in sorted(res):
            r = res[c]
            ax[0].plot(r["t"] * 1e9, (r["z"] - r["z"][0]) * 1e9, label=f"{c}: {r['label']}, {r['j']:.1e}")
            ax[1].plot((r["z"] - r["z"][0]) * 1e9, np.degrees(r["phi"] - r["phi"][0]))
        ax[0].set_xlabel("t (ns)"); ax[0].set_ylabel("z (nm)"); ax[0].legend(fontsize=6)
        ax[1].set_xlabel("z (nm)"); ax[1].set_ylabel("φ (deg)"); ax[1].set_title("helical trajectory")
        jj = np.array([res[c]["j"] for c in lin])
        ax[2].plot(jj / 1e12, [res[c]["vpar"] for c in lin], "o", color="C0", label=r"$v_\parallel$")
        ax[2].plot(jj / 1e12, [res[c]["vperp"] for c in lin], "s", color="C1", label=r"$v_\perp(R)$")
        jl = np.linspace(0, jj.max() * 1.05, 20)
        ax[2].plot(jl / 1e12, jl * res[0]["vpar_th"] / res[0]["j"], "-", color="C0", lw=1, label="Thiele Eq. 6")
        ax[2].plot(jl / 1e12, jl * res[0]["vperp_th"] / res[0]["j"], "--", color="C1", lw=1, label="Thiele Eq. 8")
        ax[2].plot(jl / 1e12, jl * res[0]["vpar_lay"] / res[0]["j"], ":", color="C0", lw=1, label="layered Thiele")
        ax[2].plot(jl / 1e12, jl * res[0]["vperp_lay"] / res[0]["j"], ":", color="C1", lw=1)
        for c in (1, 4):
            if c in res:
                ax[2].plot(res[c]["j"] / 1e12, res[c]["vpar"], "x", color="k")
                ax[2].plot(res[c]["j"] / 1e12, res[c]["vperp"], "x", color="k")
        ax[2].set_xlabel(r"$j$ ($10^{12}$ A/m$^2$)"); ax[2].set_ylabel("velocity (m/s)"); ax[2].legend(fontsize=7)
        fig.tight_layout()
        save(fig, os.path.join(figdir, "cylinder_velocity"))
    except Exception as e:
        print("no figure:", e)
    return ok


def modulated(out, figdir):
    """Skyrmion crossing a neck with the conserved tube current: v_par(z) vs j(z) ∝ 1/R_mid(z)."""
    prof = []
    script = os.path.join(out, "..", "input.mx3")          # the profile used by the run (submit.sh layout)
    if os.path.exists(script):
        mm = re.search(r'profile\s*:=\s*"([^"]+)"', open(script).read())
        if mm and os.path.exists(os.path.join(out, "..", mm.group(1))):
            prof = [os.path.join(out, "..", mm.group(1))]
    if not prof:
        prof = glob.glob(os.path.join(HERE, "profiles", "neck_*.txt"))
    files = sorted(glob.glob(os.path.join(out, "mn_run_*.ovf")), key=lambda f: int(re.findall(r"(\d+)", f)[-1]))
    z, p = track(files)
    t = np.arange(len(z)) * DT_SNAP
    vz = np.gradient(z, t)
    print(f"snapshots: {len(files)}, z from {z[0] * 1e9:.1f} to {z[-1] * 1e9:.1f} nm")
    for k in range(0, len(z), max(1, len(z) // 15)):
        print(f"  t = {t[k] * 1e9:5.2f} ns  z = {z[k] * 1e9:7.1f} nm  φ = {np.degrees(p[k]):7.1f}°  v_par = {vz[k]:7.1f} m/s")
    try:
        from mmfmr.plot import _plt, style, save
        plt = _plt()
        style()
        fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
        L = 300e-9
        zw = (z + L / 2) % L - L / 2
        ax[0].plot(zw * 1e9, vz, ".", label=r"$v_\parallel$ (simulation)")
        if prof:
            zp, Rp = np.loadtxt(prof[0], unpack=True)
            rmid = Rp - THK / 2
            k0 = np.argmin(np.abs(zp - 140e-9))
            ref = np.median(vz[np.abs(zw) > 100e-9]) if np.any(np.abs(zw) > 100e-9) else vz[0]
            ax[0].plot(zp * 1e9, ref * rmid[k0] / rmid, "-", label=r"$\propto j(z) \propto 1/R_{mid}(z)$")
            ax2 = ax[1]
            ax2.plot(zp * 1e9, Rp * 1e9, "k-"); ax2.plot(zp * 1e9, (Rp - THK) * 1e9, "k-")
            ax2.set_xlabel("z (nm)"); ax2.set_ylabel("ρ (nm)"); ax2.set_title("tube profile")
        ax[0].set_xlabel("z (nm)"); ax[0].set_ylabel("v (m/s)"); ax[0].legend(fontsize=7)
        fig.tight_layout()
        save(fig, os.path.join(figdir, "modulated_velocity"))
    except Exception as e:
        print("no figure:", e)
    return None   # demonstration, no pass criterion


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("which", choices=("cylinder", "modulated"))
    ap.add_argument("out")
    ap.add_argument("-o", "--figures", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.figures, exist_ok=True)
    ok = cylinder(a.out, a.figures) if a.which == "cylinder" else modulated(a.out, a.figures)
    if ok is None:
        print("DEMO (no pass criterion)")
        return 0
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
