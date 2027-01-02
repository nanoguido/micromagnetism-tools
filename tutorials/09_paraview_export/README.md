# 09 · Exporting mode maps to ParaView

> **Physics you need:** [2.6 · Mode maps](../theory/2_fmr_fourier_susceptibility.md#26-susceptibility-power-spectrum-and-mode-maps).
>
> **You will learn:** to look at the amplitude and the phase of every mode in 3D, on a film or on a curved tube, and to animate one period.
>
> **Reference:** —.
>
> **Cost:** no GPU: seconds (uses the run of tutorial 04).

**Goal:** look at the amplitude **and the phase** of every mode in 3D, cell by cell, in ParaView: on a film or on the
whole surface of a curved nanotube, with the components in the local frame of the surface (normal n, meridional s,
azimuthal φ), and as an animation of one period.

**What it adds to tutorial 04.** Tutorial 04 reduced every mode map to a few numbers (localization, azimuthal number
n). Here the same maps are written as VTK files with one command. There is no snapshot series, no `.npy` and no
hand-written VTK converter: `ext_ModeMaps` already holds the complex amplitude A(r, f) of every cell, and
`mmfmr vtk` turns it into amplitude and phase fields.

## What is exported

`ext_ModeMaps` stores $`A = (2/T)\int \delta\mathbf{m}\, e^{-i\omega t}\, dt`$ (chapter 2.6), so every component of the
magnetization moves as

```math
\delta m_i(\mathbf{r}, t) = {\rm Re}\big[A_i\, e^{i\omega t}\big] = |A_i| \cos(\omega t + \phi_i) .
```

For every frequency, `mmfmr vtk` writes these cell arrays:

| array | meaning |
|---|---|
| `amp` | total amplitude √(Σ_i \|A_i\|²), normalized to 1 at its maximum |
| `amp_x`, `amp_y`, `amp_z` | \|A_i\| of the Cartesian components (same normalization) |
| `phase_x`, `phase_y`, `phase_z` | φ_i in degrees, in (−180°, 180°] |
| `amp_n`, `amp_s`, `amp_phi`, `phase_n`, `phase_s`, `phase_phi` | the same in the local frame of the tube (n outward normal, s along the meridian, φ azimuthal) |
| `A_re`, `A_im` | vectors Re A and Im A, for your own Calculator expressions |
| `m0`, `normal`, `mask` | ground state, normal and magnetic cells |

**Phases are relative to one common reference**: by default, the phase of the largest component in the cell with
the largest amplitude is set to 0. The phase differences between components and between cells are kept, so they
carry the physics:

* a rotating pattern cos(ωt − nθ) shows a phase that winds n times around the skyrmion (it decreases when going
  counter-clockwise for n > 0);
* a counter-clockwise precession about n has φ_φ = φ_s − 90°.

Use `--absolute-phase` to keep the raw phases. Where a component has less than 1 % of the maximum amplitude, its
phase is set to NaN (grey in ParaView), because it would only be noise; change this with `--phase-cut`.

## Run

Start from the run of tutorial 04 (`input.out` holds `modemap_f*_re/_im.ovf` and `m_relaxed.ovf`):

```bash
python -m mmfmr vtk input.out --freqs 3.2,12.0 --box=-60,60,-60,60,-20,20 --no-local --animate 16 -o vtk
```

* `--freqs` exports only the maps nearest to these frequencies (GHz). `--from-peaks peaks_*.json` takes the peaks
  found by `mmfmr spectrum`. Without either option every map is exported.
* `--box=x0,x1,y0,y1,z0,z1` (nm) keeps only a region. Write it with `=` when the first value is negative. Here it
  turns a 42 MB file per mode into 2.3 MB.
* `--no-local` because this is a flat film: the local tube frame only makes sense on a tube. On a tube, the normal is
  read from `normal*.ovf` in the run (add `SaveAs(ext_normal, "normal")` to the input, see tutorial 06), or computed
  from `--profile` (a `z R` file).
* `--vtu` writes only the magnetic cells. Use it for a tube inside a box: there the magnet is a small fraction of the
  cells, so the files are much smaller.
* `--animate 16` also writes 16 frames of one period, with δm = Re[A e^{iωt}] and m = m₀ + 0.3·δm (normalized) for
  glyphs; change the factor with `--anim-scale`.

This takes a few seconds. Run it on the cluster where the OVF files are and copy only the `vtk/` folder: the
mode maps of the whole run are 1.8 GB, while the exported region is 2.3 MB per mode plus 1 MB per animation
frame.

```
vtk/
├── modes.pvd                 # all modes: ParaView's time slider = frequency in GHz
├── mode_f3.2000GHz.vti
├── mode_f12.0000GHz.vti
├── anim_f3.2000GHz.pvd       # one period: time = fraction of the period
└── anim_f3.2000GHz/frame_000.vti ...
```

## In ParaView

1. *File → Open* `vtk/modes.pvd` → *Apply*. The time slider steps through the frequencies.
2. *Filters → Threshold* on `mask` between 0.5 and 1 hides the non-magnetic cells (on a `.vtu` there are none).
3. On a film, *Filters → Slice* with normal z cuts through the middle of the thickness.
4. Colour by `amp`, then by `phase_z` (or `phase_n` on a tube). For the phase, choose the `hsv` preset with range
   −180 to 180: it is cyclic, so −180° and +180° get the same colour. NaN cells are grey.
5. For the motion: open `anim_f*.pvd`, add *Filters → Glyph* with orientation `m` (or colour by `dm`) and press play.

The same rendering without the GUI (this produced the figure below):

```bash
pvpython render.py vtk figures            # writes <mode>_amp.png and <mode>_phase_z.png
pvpython render.py vtk figures --component n
```

## Result

![Amplitude and phase of the two skyrmion modes, rendered by ParaView](figures/modes_paraview.png)

* **Breathing mode, 3.2 GHz:** the amplitude is a ring on the skyrmion wall, and the phase of $`m_z`$ is the same all
  around (one colour). The whole wall moves in and out together: n = 0.
* **Gyration, 12.0 GHz:** the same ring of amplitude, but the phase winds once around the core. It decreases by 360°
  going counter-clockwise, so A ∝ e^{−iθ}: n = +1, a deformation that turns counter-clockwise. This is the
  high-frequency gyration mode of tutorial 04, now seen cell by cell.

## Check

`tools/mmfmr/tests/test_vtk.py` checks the export on a synthetic precessing mode on a tube:

* the phase convention (φ_φ − φ_s = −90° for counter-clockwise precession, phase winding −nθ);
* that the `.vti` and `.vtu` files read back exactly;
* that the voxel centres coincide with the mumax cells;
* the command line, including `--freqs`, `--box`, `--vtu` and `--animate`.

The files were also opened with ParaView 5.11 (`OpenDataFile`): all arrays, the frequency series and the animation
load.

## Files

* `render.py`: ParaView (pvpython) script for the amplitude and phase images.
* `figures/modes_paraview.png`: the result above, from the run of tutorial 04.
