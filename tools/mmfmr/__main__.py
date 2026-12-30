"""CLI: python3 -m mmfmr {spectrum,modes,vtk} ...  (see README.md)."""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys

import numpy as np


def _outdir(run_dir, out):
    d = out or os.path.join(run_dir, "analysis")
    os.makedirs(d, exist_ok=True)
    return d


def _ghz_list(s):
    return [float(x) * 1e9 for x in s.split(",") if x.strip()]


# --------------------------------------------------------------------------- spectrum
def pulse_field(spec, t):
    """B(t) from an analytic pulse, for tables without a B_ext column.

    spec: "sinc:fc=40e9,t0=75e-12,b=2e-3"  ->  b sin(x)/x, x = 2π fc (t - t0)  (mumax3's sinc)
          "gauss:sigma=5e-12,t0=30e-12,b=2e-3"  ->  b exp(-(t - t0)²/(2 sigma²))
    """
    kind, _, args = spec.partition(":")
    p = {k: float(v) for k, v in (kv.split("=") for kv in args.split(",") if kv)}
    t = np.asarray(t, dtype=float)
    if kind == "sinc":
        return p.get("b", 1.0) * np.sinc(2 * p["fc"] * (t - p.get("t0", 0.0)))
    if kind == "gauss":
        return p.get("b", 1.0) * np.exp(-0.5 * ((t - p.get("t0", 0.0)) / p["sigma"]) ** 2)
    raise ValueError(f"unknown pulse '{kind}' (use sinc or gauss)")


def cmd_spectrum(a):
    import matplotlib
    matplotlib.use("Agg")
    from .io import find_file, read_table
    from .spectrum import susceptibility, psd, find_spectrum_peaks
    from .plot import plot_spectrum, save

    tpath = a.table if a.table else find_file(a.run_dir, "table.txt")
    tab = read_table(tpath)
    print(f"table: {tpath}  ({len(tab)} rows; columns: {', '.join(tab.names)})")
    t = tab["t"]
    m = tab[a.m]
    fmin = a.fmin * 1e9 if a.fmin is not None else None
    fmax = a.fmax * 1e9 if a.fmax is not None else None
    tmin = a.tmin * 1e-9 if a.tmin is not None else None
    dt = a.dt * 1e-12 if a.dt is not None else None
    bname = a.b
    if a.pulse:
        b_t = lambda tt: pulse_field(a.pulse, tt)   # evaluated on the final time grid
        bname = "pulse"
    elif a.b:
        b_t = tab[a.b]
    if a.b or a.pulse:
        sp = susceptibility(t, m, b_t, window=a.window, pad=a.pad, rel_tol=a.rel_tol,
                            subtract=a.subtract, t_min=tmin, dt=dt)
        y = sp.quantity(a.quantity)
        if a.quantity == "abs":   # the fit uses |χ|², which is Lorentzian
            y = sp.quantity("abs2")
        ylabel = {"imag": r"Im $\chi$", "real": r"Re $\chi$", "abs": r"$|\chi|^2$"}[a.quantity] \
            + f"  ({a.m} / {bname}, arb. u.)"
        tag = f"chi_{a.m}_{bname}"
        masked = np.isnan(np.real(sp.value))
        if masked.any():
            ok = sp.f[~masked]
            print(f"χ valid (|B̃| ≥ {a.rel_tol:g}·max) between {ok.min() * 1e-9:.2f} and {ok.max() * 1e-9:.2f} GHz")
            if fmax is None:
                fmax = ok.max()
    else:
        sp = psd(t, m, window=a.window, pad=a.pad, t_min=tmin, dt=dt)
        y = sp.quantity()
        ylabel = f"PSD of δ{a.m} (arb. u.)"
        tag = f"psd_{a.m}"
    print(f"dt = {sp.dt:.4e} s, N = {sp.n_samples}, resolution Δf = {1 / (sp.n_samples * sp.dt) * 1e-9:.4f} GHz, "
          f"Nyquist {0.5 / sp.dt * 1e-9:.2f} GHz{'  [resampled]' if sp.resampled else ''}")
    if fmin is None:
        fmin = 2.0 / (sp.n_samples * sp.dt)  # avoids the DC peak
    peaks = find_spectrum_peaks(sp.f, y, fmin=fmin, fmax=fmax, rel_prominence=a.prominence,
                                fit=not a.no_fit)
    out = _outdir(a.run_dir, a.out)
    # spectrum data
    with open(os.path.join(out, f"{tag}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        if sp.kind == "chi":
            w.writerow(["f_Hz", "re", "im"])
            for fi, v in zip(sp.f, sp.value):
                w.writerow([f"{fi:.6e}", f"{v.real:.6e}", f"{v.imag:.6e}"])
        else:
            w.writerow(["f_Hz", "psd"])
            for fi, v in zip(sp.f, sp.value):
                w.writerow([f"{fi:.6e}", f"{v:.6e}"])
    # peaks
    rows = [p.to_dict() for p in peaks]
    with open(os.path.join(out, f"peaks_{tag}.json"), "w") as fh:
        json.dump({"table": os.path.abspath(tpath), "m": a.m, "b": a.b, "pulse": a.pulse, "quantity": a.quantity,
                   "window": a.window, "pad": a.pad, "subtract": a.subtract, "dt": sp.dt, "n_samples": sp.n_samples,
                   "peaks": rows}, fh, indent=2)
    with open(os.path.join(out, f"peaks_{tag}.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["f0_GHz", "fwhm_GHz", "Q", "height", "prominence", "fit_ok"])
        for p in peaks:
            w.writerow([f"{p.f0 * 1e-9:.5f}", f"{p.fwhm * 1e-9:.5f}", f"{p.q_factor:.2f}",
                        f"{p.height:.4e}", f"{p.prominence:.4e}", int(p.fit_ok)])
    fig, ax = plot_spectrum(sp.f, y, peaks, ylabel=ylabel, fmax=fmax)
    save(fig, os.path.join(out, tag))
    print(f"{len(peaks)} peaks:")
    for p in peaks:
        print(f"  f0 = {p.f0 * 1e-9:8.4f} GHz   FWHM = {p.fwhm * 1e-9:7.4f} GHz   Q = {p.q_factor:6.1f}"
              f"{'' if p.fit_ok else '   (no fit)'}")
    print(f"results in {out}/{tag}.*, peaks_{tag}.json/csv")


# --------------------------------------------------------------------------- modes
def _load_geometry(a, mesh, X, Y, Z, ground_m):
    """Per-cell normal: --normal OVF > --profile > normal*.ovf in the run > cylinder."""
    from .io import find_file, read_ovf, read_profile
    from .modes import normal_from_profile, cylinder_normal
    profile = None
    if a.profile:
        profile = read_profile(a.profile)
    if a.normal:
        nrm = read_ovf(find_file(a.run_dir, a.normal))[0]
        src = a.normal
    elif profile is not None:
        nrm = normal_from_profile(X, Y, Z, *profile)
        src = f"profile {a.profile}"
    else:
        p = find_file(a.run_dir, "normal*.ovf", required=False)
        if p:
            nrm = read_ovf(p)[0]
            src = p
        else:
            nrm = cylinder_normal(X, Y)
            src = "cylinder (no normal.ovf nor profile)"
            print("WARNING: using the cylinder normal; pass --normal or --profile for curved tubes")
    return nrm, profile, src


def _collect_maps(a, out):
    """Complex maps [(f, A (nz,ny,nx,3))] from re/im pairs or from a DFT of snapshots.

    Returns (maps, step, snapshot_files).
    """
    from .io import find_mode_pairs, read_ovf, list_snapshots, write_ovf, DEFAULT_FREQ_REGEX
    from .spectrum import dft_snapshots
    maps = []
    step = None
    files = []
    if a.snapshots:
        for d in [a.run_dir] + sorted(glob.glob(os.path.join(a.run_dir, "*.out"))):
            files = list_snapshots(d, a.snapshots)
            if files:
                break
        if not files:
            sys.exit(f"ERROR: no snapshots '{a.snapshots}' in {a.run_dir}")
        freqs = _ghz_list(a.freqs) if a.freqs else []
        if a.from_peaks:
            with open(a.from_peaks) as fh:
                freqs += [p["f0"] for p in json.load(fh)["peaks"]]
        if not freqs:
            sys.exit("ERROR: give --freqs (GHz) or --from-peaks peaks_*.json")
        dt = a.dt * 1e-12 if a.dt else None
        print(f"DFT of {len(files)} snapshots at {len(freqs)} frequencies...")
        fr, acc = dft_snapshots(files, freqs, dt=dt, window=a.window, progress=True)
        if files[0].endswith(".ovf"):
            step = read_ovf(files[0])[2]
        for f, A in zip(fr, acc):
            maps.append((f, A))
            if getattr(a, "save_ovf", False) and step is not None:
                write_ovf(os.path.join(out, f"modemap_f{f * 1e-9:.4f}GHz_re.ovf"), A.real, step, "modemap_re")
                write_ovf(os.path.join(out, f"modemap_f{f * 1e-9:.4f}GHz_im.ovf"), A.imag, step, "modemap_im")
        return maps, step, files
    dirs = [a.run_dir] + sorted(glob.glob(os.path.join(a.run_dir, "*.out")))
    pairs = []
    for d in dirs:
        pairs = find_mode_pairs(d, a.pairs, regex=a.freq_regex or DEFAULT_FREQ_REGEX,
                                default_unit=a.freq_unit)
        if pairs:
            break
    if not pairs:
        sys.exit(f"ERROR: no pairs '{a.pairs}' (+ _im) in {a.run_dir}")
    want = _ghz_list(a.freqs) if getattr(a, "select", False) and a.freqs else []
    if getattr(a, "select", False) and a.from_peaks:
        with open(a.from_peaks) as fh:
            want += [p["f0"] for p in json.load(fh)["peaks"]]
    if want:  # keep the map nearest to each requested frequency
        fa = np.array([p[0] for p in pairs])
        keep = sorted({int(np.argmin(np.abs(fa - f))) for f in want})
        pairs = [pairs[i] for i in keep]
    print(f"{len(pairs)} re/im pairs: " + ", ".join(f"{p[0] * 1e-9:.3f}" for p in pairs) + " GHz")
    for f, fre, fim in pairs:
        re_, _, step = read_ovf(fre)
        im_ = read_ovf(fim)[0]
        maps.append((f, re_ + 1j * im_))
    return maps, step, files


def cmd_modes(a):
    import matplotlib
    matplotlib.use("Agg")
    from .io import (find_file, find_mode_pairs, read_ovf, mesh_from_ovf, Mesh, list_snapshots,
                     write_ovf, DEFAULT_FREQ_REGEX)
    from .modes import (tube_frame, project_local, magnetic_mask, skyrmion_center, surface_coords,
                        harmonic_decomposition, amplitude_phase, unroll_tube)
    from .spectrum import dft_snapshots
    from .plot import plot_mode_summary, save

    out = _outdir(a.run_dir, a.out)
    maps, step, files = _collect_maps(a, out)
    # ---- mesh and geometry
    nz, ny, nx = maps[0][1].shape[:3]
    if step is None:
        if a.cell:
            step = [float(x) * 1e-9 for x in a.cell.split(",")]
        else:
            sys.exit("ERROR: with .npy snapshots give --cell dx,dy,dz (nm)")
    mesh = Mesh((nx, ny, nz), tuple(step))
    X, Y, Z = mesh.grids()
    ground = mn = None
    if a.ground:
        ground = read_ovf(find_file(a.run_dir, a.ground))[0]
    elif a.snapshots and not a.mn and files[0].endswith(".ovf"):
        ground = read_ovf(files[0])[0]  # first snapshot as ground state
    normal, profile, nsrc = _load_geometry(a, mesh, X, Y, Z, ground)
    if a.mn:
        mn = read_ovf(find_file(a.run_dir, a.mn))[0][..., 0]
    elif ground is not None:
        mn = np.sum(ground * normal, axis=-1)
    else:
        p = find_file(a.run_dir, "mn_relaxed*.ovf", required=False)
        if p:
            mn = read_ovf(p)[0][..., 0]
            print(f"ground-state m·n: {p}")
    mask = magnetic_mask(ground, mn) if (ground is not None or mn is not None) else None
    if mask is None:
        mask = magnetic_mask(*[A for _, A in maps[:1]], normal)
    frame = tube_frame(X, Y, normal)
    print(f"normal: {nsrc};  magnetic cells: {int(mask.sum())}")
    # ---- skyrmion centre
    center = None
    if a.center:
        from .modes import SkyrmionCenter
        zc, phc = [float(v) for v in a.center.split(",")]
        center = SkyrmionCenter(zc * 1e-9, np.radians(phc), np.nan, 0, np.nan, np.nan, 0)
    elif mn is not None:
        center = skyrmion_center(mn, X, Y, Z, mask)
    if center is None:
        print("WARNING: no skyrmion centre (no m·n or no core): maps only, no harmonics")
    else:
        print(f"skyrmion: z = {center.z * 1e9:+.2f} nm, φ = {np.degrees(center.phi):+.1f}°, "
              f"R_est = {center.radius_estimate * 1e9:.1f} nm")
        s, u, r, th = surface_coords(X, Y, Z, center, mask, profile)
        if a.rmax:
            rmax = a.rmax * 1e-9
        elif np.isfinite(center.radius_estimate) and center.radius_estimate > 0:
            rmax = max(2.0 * center.radius_estimate, 4 * max(step))
        else:
            rmax = 10 * max(step)
    rbar = float(np.mean(np.hypot(X, Y)[mask]))  # mean radius for the arc axis
    comp_idx = {"s": [0], "phi": [1], "n": [2], "all": [0, 1, 2], "inplane": [0, 1]}[a.component]
    results = []
    for f, A in maps:
        if a.conj:
            A = np.conj(A)
        Aloc = project_local(A, frame)
        Ac = Aloc[..., comp_idx]
        Ashow = Aloc[..., 2] if a.component in ("n", "all") else Aloc[..., comp_idx[0]]
        # unrolled map on the middle layer; phase relative to the bin of largest amplitude
        zax, phax, uc = unroll_tube(np.where(mask, Ashow, 0), X, Y, Z, mask)
        ua, uph = amplitude_phase(uc, np.isfinite(uc))
        res = None
        rec = {"f_Hz": float(f), "f_GHz": float(f * 1e-9), "component": a.component}
        if center is not None:
            res = harmonic_decomposition(Ac, r, th, mask, rmax, nmax=a.nmax, dr=max(step[0], step[2]))
            rec.update(res.to_dict())
        results.append(rec)
        fig = plot_mode_summary(f, zax, phax, ua, uph, res, center, radius=rbar)
        save(fig, os.path.join(out, f"mode_f{f * 1e-9:.3f}GHz"))
        lab = f"  {res.label:<24s} purity {res.purity:.2f}" if res is not None else ""
        print(f"  f = {f * 1e-9:8.4f} GHz{lab}")
    meta = {"run_dir": os.path.abspath(a.run_dir), "normal_source": nsrc, "component": a.component,
            "center": center.to_dict() if center is not None else None, "modes": results}
    with open(os.path.join(out, "modes.json"), "w") as fh:
        json.dump(meta, fh, indent=2)
    with open(os.path.join(out, "modes.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        ns = list(range(-a.nmax, a.nmax + 1))
        w.writerow(["f_GHz", "label", "dominant_n", "purity"] + [f"w_n{n:+d}" for n in ns])
        for rec in results:
            if "weights" in rec:
                w.writerow([f"{rec['f_GHz']:.5f}", rec["label"], rec["dominant"], f"{rec['purity']:.3f}"]
                           + [f"{x:.4f}" for x in rec["weights"]])
            else:
                w.writerow([f"{rec['f_GHz']:.5f}", "", "", ""] + [""] * len(ns))
    print(f"results in {out}/modes.json, modes.csv, mode_f*.png/pdf")


# --------------------------------------------------------------------------- vtk
def cmd_vtk(a):
    """Mode maps -> ParaView: amplitude and phase per component (Cartesian and local frame)."""
    from .io import find_file, read_ovf, Mesh
    from .modes import tube_frame, magnetic_mask
    from . import vtk as V

    out = a.out or os.path.join(a.run_dir, "analysis", "vtk")
    os.makedirs(out, exist_ok=True)
    a.select = True
    maps, step, files = _collect_maps(a, out)
    nz, ny, nx = maps[0][1].shape[:3]
    if step is None:
        if not a.cell:
            sys.exit("ERROR: with .npy snapshots give --cell dx,dy,dz (nm)")
        step = [float(x) * 1e-9 for x in a.cell.split(",")]
    mesh = Mesh((nx, ny, nz), tuple(step))
    X, Y, Z = mesh.grids()
    # ground state: --ground > m_relaxed*.ovf > first snapshot
    m0 = None
    p = find_file(a.run_dir, a.ground, required=True) if a.ground else \
        find_file(a.run_dir, "m_relaxed*.ovf", required=False)
    if p:
        m0 = read_ovf(p)[0]
        print(f"ground state: {p}")
    elif files and files[0].endswith(".ovf"):
        m0 = read_ovf(files[0])[0]
    mask = magnetic_mask(m0) if m0 is not None else magnetic_mask(maps[0][1])
    frame = normal = None
    if not a.no_local:
        normal, _, nsrc = _load_geometry(a, mesh, X, Y, Z, m0)
        frame = tube_frame(X, Y, normal)
        print(f"local frame from: {nsrc}")
    # crop (nm, cell centres)
    sl = (slice(None),) * 3
    if a.box:
        box = [float(v) for v in a.box.split(",")]
        if len(box) != 6:
            sys.exit("ERROR: --box needs x0,x1,y0,y1,z0,z1 in nm")
        sl = V.crop_slices(mesh.axes(), box)
    x, y, z = mesh.axes()
    origin = [(ax[s.start or 0] - 0.5 * d) * 1e9 for ax, s, d in zip((x, y, z), sl[::-1], step)]
    spacing = [d * 1e9 for d in step]
    cut = lambda v: None if v is None else v[sl]
    mask_c = mask[sl]
    frame_c = None if frame is None else tuple(e[sl] for e in frame)
    fmt = "vtu" if a.vtu else "vti"
    print(f"writing {fmt}: {mask_c.shape[2]}x{mask_c.shape[1]}x{mask_c.shape[0]} cells"
          + (f", {int(mask_c.sum())} magnetic" if a.vtu else ""))

    def write(path, cd, fd):
        if a.vtu:
            V.write_vtu(path, cd, mask_c, origin, spacing, fd)
        else:
            V.write_vti(path, cd, origin, spacing, fd)

    entries = []
    for f, A in maps:
        if a.conj:
            A = np.conj(A)
        cd, fd = V.mode_fields(A[sl], mask_c, frame_c, phase_ref=None if a.absolute_phase else "max",
                               phase_cut=a.phase_cut, m0=cut(m0), normal=None if frame_c is None else frame_c[2])
        fd["f_GHz"] = f * 1e-9
        name = f"mode_{V.safe_name(f)}.{fmt}"
        write(os.path.join(out, name), cd, fd)
        entries.append((f * 1e-9, name))
        print(f"  f = {f * 1e-9:8.4f} GHz -> {name}")
        if a.animate:
            An = (cd["A_re"] + 1j * cd["A_im"]).astype(np.complex64)
            sub = f"anim_{V.safe_name(f)}"
            os.makedirs(os.path.join(out, sub), exist_ok=True)
            fr = []
            for k in range(a.animate):
                frac = k / a.animate
                cdk = V.animation_frame(An, cd.get("m0"), frac, a.anim_scale)
                cdk["amp"] = cd["amp"]
                cdk["mask"] = cd["mask"]
                fn = f"{sub}/frame_{k:03d}.{fmt}"
                write(os.path.join(out, fn), cdk, {"f_GHz": f * 1e-9, "fraction": frac})
                fr.append((frac, fn))
            V.write_pvd(os.path.join(out, f"{sub}.pvd"), fr)
    V.write_pvd(os.path.join(out, "modes.pvd"), entries)
    print(f"open {out}/modes.pvd in ParaView (time = frequency in GHz)"
          + (f"; anim_*.pvd hold one period ({a.animate} frames)" if a.animate else ""))


# --------------------------------------------------------------------------- main
def main(argv=None):
    p = argparse.ArgumentParser(prog="python3 -m mmfmr",
                                description="FMR / spin-wave mode analysis for mumax3 output")
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("spectrum", help="χ(f) or PSD from table.txt")
    s.add_argument("run_dir")
    s.add_argument("--table", help="path to table.txt (default: searched in run_dir and *.out)")
    s.add_argument("--m", default="mz", help="response column (default mz)")
    s.add_argument("--b", default=None, help="excitation-field column (e.g. B_extz); without it: PSD")
    s.add_argument("--pulse", default=None,
                   help="analytic pulse instead of a B column, e.g. 'sinc:fc=40e9,t0=75e-12,b=2e-3' "
                        "or 'gauss:sigma=5e-12,t0=30e-12,b=2e-3'")
    s.add_argument("--window", default="none", choices=["none", "hann", "half-hann"])
    s.add_argument("--pad", type=float, default=2, help="zero-padding factor (default 2)")
    s.add_argument("--rel-tol", type=float, default=1e-3, help="mask |B̃| < rel_tol·max (default 1e-3)")
    s.add_argument("--subtract", default="first", choices=["first", "mean", "linear", "none"])
    s.add_argument("--quantity", default="imag", choices=["imag", "real", "abs"],
                   help="quantity for peaks (abs → |χ|² is used)")
    s.add_argument("--fmin", type=float, help="GHz"); s.add_argument("--fmax", type=float, help="GHz")
    s.add_argument("--tmin", type=float, help="discard t < tmin (ns)")
    s.add_argument("--dt", type=float, help="uniform time step for the FFT in ps, e.g. the TableAutoSave "
                                            "interval (default: median step of the table)")
    s.add_argument("--prominence", type=float, default=0.05, help="prominence relative to the maximum")
    s.add_argument("--no-fit", action="store_true", help="do not fit Lorentzians")
    s.add_argument("-o", "--out", help="output folder (default run_dir/analysis)")
    s.set_defaults(func=cmd_spectrum)

    m = sub.add_parser("modes", help="mode maps and azimuthal decomposition around the skyrmion")
    m.add_argument("run_dir")
    src = m.add_mutually_exclusive_group()
    src.add_argument("--pairs", default="*_re.ovf", help="glob of *_re.ovf maps (default)")
    src.add_argument("--snapshots", help="glob of snapshots (e.g. 'm*.ovf' or '*.npy') for the DFT")
    m.add_argument("--freq-regex", help="regex with groups (?P<f>) and optional (?P<unit>) for the frequency")
    m.add_argument("--freq-unit", default="Hz", help="unit if the name has none (Hz, GHz...)")
    m.add_argument("--freqs", help="comma-separated frequencies in GHz (snapshot mode)")
    m.add_argument("--from-peaks", help="peaks_*.json from 'spectrum' (snapshot mode)")
    m.add_argument("--dt", type=float, help="step between snapshots in ps (only if the OVF has no time)")
    m.add_argument("--window", default="none", choices=["none", "hann", "half-hann"])
    m.add_argument("--cell", help="dx,dy,dz in nm (required with .npy)")
    m.add_argument("--save-ovf", action="store_true", help="save the DFT maps as re/im OVF")
    m.add_argument("--ground", help="OVF of m in the ground state (for m·n and the mask)")
    m.add_argument("--mn", help="scalar OVF of ground-state m·n (default: looks for mn_relaxed*.ovf)")
    m.add_argument("--normal", help="OVF of the normal (default: looks for normal*.ovf)")
    m.add_argument("--profile", help="'z R' profile (m) for the normal and arc length")
    m.add_argument("--center", help="manual centre 'z_nm,phi_deg'")
    m.add_argument("--component", default="n", choices=["n", "s", "phi", "inplane", "all"],
                   help="local component for the harmonics (default n)")
    m.add_argument("--nmax", type=int, default=4)
    m.add_argument("--rmax", type=float, help="integration radius in nm (default 2·R_est)")
    m.add_argument("--conj", action="store_true", help="conjugate the maps (DFT with e^{+iωt})")
    m.add_argument("-o", "--out", help="output folder (default run_dir/analysis)")
    m.set_defaults(func=cmd_modes)

    v = sub.add_parser("vtk", help="export mode maps (amplitude and phase) to ParaView")
    v.add_argument("run_dir")
    src = v.add_mutually_exclusive_group()
    src.add_argument("--pairs", default="*_re.ovf", help="glob of *_re.ovf maps (default)")
    src.add_argument("--snapshots", help="glob of snapshots for a DFT (then --freqs/--from-peaks are required)")
    v.add_argument("--freqs", help="GHz, comma-separated: export only the maps nearest to these frequencies")
    v.add_argument("--from-peaks", help="peaks_*.json from 'spectrum': export the maps nearest to its peaks")
    v.add_argument("--freq-regex", help="regex with groups (?P<f>) and optional (?P<unit>) for the frequency")
    v.add_argument("--freq-unit", default="Hz")
    v.add_argument("--dt", type=float, help="step between snapshots in ps (only if the OVF has no time)")
    v.add_argument("--window", default="none", choices=["none", "hann", "half-hann"])
    v.add_argument("--cell", help="dx,dy,dz in nm (required with .npy)")
    v.add_argument("--ground", help="OVF of the ground state (default m_relaxed*.ovf)")
    v.add_argument("--normal", help="OVF of the normal (default normal*.ovf, else --profile, else cylinder)")
    v.add_argument("--profile", help="'z R' profile (m) for the normal")
    v.add_argument("--no-local", action="store_true", help="skip the local (n, s, φ) components")
    v.add_argument("--box", help="crop x0,x1,y0,y1,z0,z1 in nm (cell centres); write --box=-50,50,... for negative values")
    v.add_argument("--vtu", action="store_true", help="write only the magnetic cells (.vtu voxels)")
    v.add_argument("--phase-cut", type=float, default=1e-2,
                   help="phase = NaN where the component amplitude < cut·max (default 0.01)")
    v.add_argument("--absolute-phase", action="store_true",
                   help="do not shift the phases to the reference cell")
    v.add_argument("--animate", type=int, default=0, metavar="N",
                   help="also write N frames of one period: dm = Re[A e^{iωt}] and m = m0 + scale·dm")
    v.add_argument("--anim-scale", type=float, default=0.3, help="scale of dm in the animated m (default 0.3)")
    v.add_argument("--conj", action="store_true", help="conjugate the maps (DFT with e^{+iωt})")
    v.add_argument("-o", "--out", help="output folder (default run_dir/analysis/vtk)")
    v.set_defaults(func=cmd_vtk)

    a = p.parse_args(argv)
    if a.cmd == "spectrum" and a.subtract == "none":
        a.subtract = None
    a.func(a)


if __name__ == "__main__":
    main()
