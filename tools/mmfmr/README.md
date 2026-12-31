# mmfmr — FMR and mode analysis for mumax3

Lightweight package (numpy, scipy, matplotlib) for:

* **Spectra**: χ(f) = FFT(δm)/FFT(B) from `table.txt`, using the real time column (resampled when the
  sampling is not uniform), optional window, zero padding, regularized division (NaN where
  |B̃| < rel_tol·max), peak search and Lorentzian fit (f0, FWHM, Q). PSD of δm when there is no
  reference field.
* **Mode maps**: reads `*_re.ovf` / `*_im.ovf` pairs (GPU DFT) or runs a streaming DFT over a stack of
  snapshots (`m*.ovf` with the time from their header, or `.npy` + `--dt`).
* **Tubes**: local frame (e_s, e_φ, n) from `normal.ovf` or a `z R` profile, projection of δm,
  unrolled (z, R̄φ) amplitude and phase maps, and decomposition into harmonics e^{inθ} around the
  skyrmion → label: breathing (n=0), gyrotropic (±1), elliptical (±2), ...
* **Dispersion**: |A(k, f)|² from mode maps (1D FFT along an axis) or from snapshots (2D FFT), ridge f(k), and
  analytic thin-film references (Kalinikos–Slavin, DMI shift of Moon et al.).
* **ParaView**: `mmfmr vtk` writes amplitude and phase of every component (Cartesian and local frame) as
  VTK files (no vtk dependency), a frequency series and one-period animations.

Use it from `tools/` (or with that folder on `PYTHONPATH`).

## Spectrum

```bash
# χ_zz with the pulse in B_extz; peaks + Lorentzian fit
python3 -m mmfmr spectrum runs/sk_R50 --m mz --b B_extz --fmax 20
# no reference field: PSD of δmz (e.g. thermal noise or free relaxation)
python3 -m mmfmr spectrum runs/sk_R50 --m mz --window hann
```

Useful options: `--window none|hann|half-hann` (half-hann does not damp a pulse at t≈0),
`--pad 4`, `--rel-tol 1e-3`, `--tmin 0.5` (ns), `--quantity imag|real|abs`, `--prominence 0.05`.
For linewidths use `--window none` and a long record (a window broadens or narrows peaks).

Output in `runs/sk_R50/analysis/`: `chi_mz_B_extz.{pdf,png,csv}`, `peaks_chi_mz_B_extz.{json,csv}`.

Convention: by default Im χ > 0 for absorption (`convention="physics"`, the complex conjugate of numpy's
FFT ratio).

## Modes

```bash
# re/im pairs (searches *_re.ovf in run_dir and run_dir/*.out); normal.ovf and mn_relaxed.ovf are found automatically
python3 -m mmfmr modes runs/sk_R50
python3 -m mmfmr modes runs/sk_R50 --pairs 'modemap_f*_re.ovf' --freq-regex 'f(?P<f>[0-9.]+)(?P<unit>GHz)'

# from snapshots: frequencies by hand or from the peaks found by 'spectrum'
python3 -m mmfmr modes runs/sk_R50 --snapshots 'm*.ovf' --freqs 4.2,7.9 --save-ovf
python3 -m mmfmr modes runs/sk_R50 --snapshots 'm*.ovf' --from-peaks runs/sk_R50/analysis/peaks_chi_mz_B_extz.json
# old .npy snapshots (no time stamp): dt in ps and cell size in nm
python3 -m mmfmr modes old/ --snapshots '*.npy' --dt 10 --cell 2,2,2 --profile cn.txt --center 0,90
```

Geometry: `--normal normal.ovf` > `--profile profile.txt` (from `profile.py`) > `normal*.ovf` in the run >
cylinder (with a warning). With `--profile`, s is also the arc length along the meridian.
Ground state: `--mn mn_relaxed.ovf` or `--ground m_relaxed.ovf` (m·n is computed with the normal).

Options: `--component n|s|phi|inplane|all` (default n = δm·n), `--nmax 4`, `--rmax 30` (nm; default
2·R_est of the skyrmion), `--conj` if the source DFT uses e^{+iωt}.

Output: `mode_f<f>GHz.{png,pdf}` (unrolled amplitude and phase + |c_n|² bars), `modes.json`, `modes.csv`.

**Sign of n**: with numpy's convention, a map ∝ e^{inθ} at f > 0 is δm ∝ cos(nθ + ωt), which rotates
clockwise seen from outside the tube for n > 0 (θ goes from e_φ towards e_s, counter-clockwise seen
from outside). Check the convention of the GPU DFT before interpreting the sense of rotation.

## ParaView export

```bash
python3 -m mmfmr vtk runs/sk_R50 --freqs 3.2,12.0                 # maps nearest to these frequencies
python3 -m mmfmr vtk runs/sk_R50 --from-peaks runs/sk_R50/analysis/peaks_chi_mz_pulse.json --vtu
python3 -m mmfmr vtk runs/film --box=-60,60,-60,60,-20,20 --no-local --animate 16
```

Writes, in `run_dir/analysis/vtk/` (or `-o`), one `mode_f<f>GHz.vti` per frequency (`.vtu` with only the
magnetic cells with `--vtu`) and `modes.pvd` (ParaView's time slider = frequency in GHz). Cell arrays, with
coordinates in nm and amplitudes normalized to max(amp) = 1:
`amp`, `amp_x|y|z`, `phase_x|y|z`, `amp_n|s|phi`, `phase_n|s|phi` (local frame; skip with `--no-local`),
`A_re`, `A_im`, `m0`, `normal`, `mask`. Phases are in degrees, relative to one common reference (the largest
component in the cell of largest amplitude; `--absolute-phase` to keep the raw ones) and NaN where the component is
below `--phase-cut` (default 0.01) of the maximum. Convention: δm_i(t) = |A_i| cos(ωt + phase_i).
`--animate N` adds `anim_f<f>GHz.pvd` with N frames of one period (`dm`, and `m = m0 + scale·dm` for glyphs).
Same map sources as `modes` (`--pairs`, or `--snapshots` with `--freqs`). See tutorial 08.

## Dispersion ω(k)

```bash
# mode maps (ext_ModeMaps) -> FFT along x -> |A(k,f)|², ridge f(k), Kalinikos–Slavin overlay
python3 -m mmfmr dispersion runs/film_de --comp x,z --reduce coherent --ridge --kmax 0.25 \
        --analytic de:Ms=8e5,A=13e-12,B=0.1,d=10e-9,dx=2.5e-9
# centre row of a waveguide only, Hann window along x
python3 -m mmfmr dispersion runs/stripe --cells :,12:13,: --comp y,z --window hann
# the classic recipe: snapshots of a line every dt -> 2D FFT in (t, x) (resampled to an exact uniform dt)
python3 -m mmfmr dispersion runs/stripe --snapshots 'm_*range*.ovf' --comp y,z --dt 1
```

Output in `run_dir/analysis/`: `dispersion_maps.{png,pdf,npz}` (or `dispersion_snapshots.*`) and `*_ridge.csv`.
Sign convention: a wave cos(kx − ωt) appears at (+k, +f) in both routes (FFT kernel e^{+ikx} on maps stored as
(2/T)∫δm e^{−iωt}dt), so non-reciprocity f(k) ≠ f(−k) keeps its sign. `--reduce coherent` averages the transverse cells
before the FFT (uniform transverse mode only); `incoherent` (default) sums |A(k)|² over them (all transverse modes).

From Python (`mmfmr.dispersion`): `read_mode_map_stack`, `dispersion_from_maps(f, A, step, axis, components, window,
pad, select, reduce)`, `dispersion_from_timeseries(t, m, d, dt, ...)`, `ridge` (f of maximum power for each k, optionally
around a guess curve), `ridge_k` (k for each f, one sign), `compare_curves`, `plot_dispersion`, and analytic references
`kalinikos_slavin` (n = 0 film mode, any in-plane angle), `kalinikos_slavin_fv`, `kittel_film`, `moon_dmi_shift`
(DMI non-reciprocity), `fd_k2`/`fd_k1` (finite-difference exchange and DMI). The axis may be any direction of the grid;
for curved geometries, unroll the maps first (e.g. `modes.unroll_tube`) and pass the unrolled lines as (nf, n) arrays
with `d=` the arc-length step. Benchmarks A1–A3 (`benchmarks/`) use it.

## Antennas and tube dispersion

`mmfmr.antenna` computes the exact 2D Oersted field of a microstrip or a coplanar waveguide (uniform or edge-crowded
current), samples it on the mumax3 mesh and writes an OVF for `B_ext.Add(LoadFile("antenna.ovf"), sin(...))`, and gives
its excitation spectrum in k (`python -m mmfmr.antenna --help`). `mmfmr.tube_dispersion` averages mode maps over the
shell of a tube and returns ω(k, n) by FFT along z and φ, with ridge extraction and the asymmetry Δf(k) = f(k) − f(−k)
(`python -m mmfmr.tube_dispersion --help`); k > 0 means propagation towards +z, as in `mmfmr.dispersion`. Benchmarks A4
and B1 use them.

## Strain on tubes (magnetoelastic coupling)

`mmfmr.strain` turns a mechanical load into the inputs of mumax3's magnetoelastic module: an axial force F (or end
stress, or the strain of the reference cylinder) on a thin shell of revolution R(z) gives the membrane stresses
N_s = F/(2πR cosθ) and N_φ, Hooke's law (plane stress, E, ν) gives the strain in the local (s, φ, n) frame, which is
rotated to Cartesian and written as six OVF files (`exx.ovf` … `eyz.ovf`, tensor shear strain, masked to the shell) for
`exx.Add(LoadFile("exx.ovf"), 1)`; also the displacements and the deformed profile R(z) + u_ρ, a bending mode and the
classical buckling stress (`python -m mmfmr.strain axial | bending | profile | film`). Note: before the fix on fork
branch `fix-mel-energy`, mumax3 reported twice the shear part of `E_mel` (field and dynamics were correct). Benchmark E1
uses it.

## Current-driven skyrmions (Thiele)

`mmfmr.current` computes the Thiele tensors (gyrovector G and dissipation tensor 𝒟) from a relaxed magnetization,
the spin–orbit-torque force, and the steady-state velocity for SOT (`thiele_sot`) and Zhang–Li STT (`thiele_stt`,
with `stt_u` for the drift velocity u = P g μB j / (2 e Ms)); `fit_velocity` fits a trajectory. Benchmarks C1, C2 and
C4 (`benchmarks/`) use it, with the tangential-current functions of the fork branch `tangent-current`.

## From Python

```python
from mmfmr import read_table, susceptibility, find_spectrum_peaks
tab = read_table("run/input.out/table.txt")
sp = susceptibility(tab["t"], tab["mz"], tab["B_extz"], pad=4)
peaks = find_spectrum_peaks(sp.f, sp.quantity("imag"), fmin=1e9, fmax=20e9)

from mmfmr.io import read_ovf, Mesh
from mmfmr.modes import tube_frame, project_local, skyrmion_center, surface_coords, harmonic_decomposition
from mmfmr.vtk import mode_fields, write_vti, write_vtu, write_pvd
```

## Tests

```bash
python3 -m pytest -q mmfmr/tests            # or: python3 mmfmr/tests/test_spectrum.py (etc.)
```
(`MMFMR_TMP=<dir>` sets the temporary folder used by the tests.)
