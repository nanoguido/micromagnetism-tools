# 07 · Skyrmion modes on a nanotube

> **Physics you need:** [3 · Skyrmions and their modes](../theory/3_skyrmions_and_modes.md) and [4 · Magnetism on curved surfaces](../theory/4_curved_surfaces.md).
>
> **You will learn:** to measure and identify the modes of a skyrmion on a nanotube, in the local frame of the surface.
>
> **Reference:** tutorials 03, 04 and 06 of this series.
>
> **Cost:** one run of ~20 min on a GPU (2 nm cells).

**Goal:** do tutorials 03 and 04 on a curved film. Relax a Néel skyrmion on a nanotube, excite it with a sinc
pulse, read its resonances from $`\chi''(f)`$, and identify each mode from its map in the **local frame of the surface**
(normal n, azimuthal φ, axial s), unrolled around the skyrmion.

**What it adds.** Tutorial 06 put a skyrmion on a cylinder with the anisotropy and the DMI along the local normal.
Tutorials 03 and 04 gave the recipe for the modes: sinc pulse, χ = m̃/B̃, `ext_ModeMaps`, azimuthal number n. Here
the recipe is applied to the tube. Three things change:
* the "z" of the flat film becomes the local normal n, which turns around the tube;
* the maps have to be projected on (e_s, e_φ, n) cell by cell and unrolled;
* the skyrmion is no longer round: the tube is curved along φ only.

The whole run takes **about 20 minutes** on an RTX 2080 Ti.

## Physics

The Pt/Co/Ta multilayer of tutorials 03–04 (Woo *et al.*, Nat. Mater. **15**, 501 (2016), effective medium,
10 nm, full dipolar interaction) is wrapped into a tube. The outer radius is 100 nm and the mid-surface radius
95 nm. In the flat film the skyrmion has r = 12.4 nm and a breathing mode at 3.20 GHz (tutorial 03). On the tube
the curvature adds an effective DMI and anisotropy (tutorial 05). The skyrmion swells and the spectrum moves.

As in tutorial 04 (chapter 3.4), a pattern $`\delta m_n \propto \cos(\omega t - n\theta)`$ around the core has azimuthal
number $`n`$:
* $`n = 0`$ is breathing;
* $`n = +1`$ turns counter-clockwise, **seen from outside the tube**, which plays the role of +z in the flat film
  because the background magnetization points along +n.

The angle $`\theta`$ is measured from $`\mathbf{e}_\varphi`$ towards $`\mathbf{e}_s`$:
$`(\mathbf{e}_\varphi, \mathbf{e}_s, \mathbf{n})`$ is right-handed, like $`(x, y, z)`$ in the flat film (chapter 4.2).
`ext_ModeMaps` stores $`A = (2/T)\int \delta\mathbf{m}\, e^{-i\omega(t-t_0)}\,dt`$, so a mode with number $`n`$ gives
$`A \propto e^{-in\theta}`$, and `check.py` projects on $`e^{+in\theta}`$. `python -m mmfmr modes` uses the opposite sign
(it projects on $`e^{-in\theta}`$), so its $`n`$ is our $`-n`$.

The tube is translation-invariant along z and rotation-invariant about its axis, so moving the skyrmion as a
whole costs no energy. These zero-frequency translation modes take the place of the gyrotropic mode of the
periodic flat film.

## Input (`input.mx3`)

* **Geometry.** `cylinder_R100.txt` is the outer radius profile R(z) = 100 nm for z ∈ [−70, 70] nm. It was written
  with `python tools/profile.py gaussian --R0 100 --A 0 --B 400 --zmin -70 --zmax 70`.
  `SetGeom(ext_ProfileTube(profile, 10e-9))` builds the shell. The window is 216 × 216 × 128 nm, with 2 nm cells and
  open ends. `EdgeSmooth = 2` smooths the staircase for the demag field.
* **Curvilinear terms.** `ext_NormalFromProfile(profile)`, `ext_AnisUAlongNormal = true` and
  `ext_DindAlongNormal = true`, as in tutorial 06. `SaveAs(ext_normal, "normal")` stores the normal for the
  analysis.
* **Relaxation.** The seed is a reversed disk of radius 20 nm at φ = 0, z = 0. It is relaxed by dynamics with
  α = 0.5 until MaxTorque < 2 × 10⁻⁴, checked every 0.5 ns (`RunWhile`, no `Relax()`). Here it converges after
  1.17 ns, in under 2 minutes. The relaxation is logged to `relax.txt`, so that `table.txt` holds only the
  ringdown and has a single time axis.
* **Ringdown.** α = 0.01. The sinc pulse ($`f_c`$ = 40 GHz, t₀ = 75 ps, 2 mT) is applied along x, y and z, the run lasts
  4 ns (Δf = 0.25 GHz) and the table is written every 5 ps. At φ = 0 the local frame (n, φ, s) is (x, y, z), so
  the field excites the normal, azimuthal and axial responses at once. `DefRegion(1, …)` is a box around the
  skyrmion (x > 0, |y|, |z| < 40 nm). Its average `m.region1` is in the table: `m.region1x` ≈ $`m_n`$ and
  `m.region1z` ≈ $`m_s`$.
* **Mode maps.** `ext_ModeMaps(m, 0.5e9, 11e9, 0.25e9)` keeps 43 frequencies (86 OVF files, 0.75 GB).

## Run

```bash
cd tutorials/07_tube_skyrmion_modes
mumax3 input.mx3                                       # ~20 min (RTX 2080 Ti)
export PYTHONPATH=../../tools

# 1. spectra (as in tutorial 03): normal response at the skyrmion and global axial response
python -m mmfmr spectrum input.out --m m.region1x --pulse sinc:fc=40e9,t0=75e-12,b=2e-3 --dt 5 --subtract linear
python -m mmfmr spectrum input.out --m mz         --pulse sinc:fc=40e9,t0=75e-12,b=2e-3 --dt 5 --subtract linear

# 2. size and shape of the skyrmion
python ../../tools/skyrmion_info.py input.out/mn_relaxed.ovf

# 3. every mode map in the local frame: unrolled amplitude/phase and azimuthal decomposition (one PNG per map)
python -m mmfmr modes input.out --profile cylinder_R100.txt

# 4. the figures of this tutorial (localization, n-spectrum, unrolled maps), ~1.5 min
python check.py input.out -o results

# 5. ParaView: the two main modes, only the magnetic cells of the half tube around the skyrmion (13 MB)
python -m mmfmr vtk input.out --freqs 2.0,9.75 --normal normal.ovf --box=0,110,-80,80,-64,64 --vtu -o vtk
pvpython render_tube.py vtk results                    # modes_paraview.png
```

What `check.py` does:
* It reads `normal.ovf` and builds the local frame with `mmfmr.modes.tube_frame`, then projects every map on
  (e_s, e_φ, n) with `project_local`.
* It finds the skyrmion centre in `mn_relaxed.ovf` and computes the surface coordinates (u = Rφ, s = z − z_c, r, θ)
  with `surface_coords`.
* For every frequency it computes:
  * the power on the skyrmion (r < 2 r_sk) and on the far half of the tube (|Δφ| > 90°);
  * the weights |c_n|² of $`\delta m_n`$ on rings between 0.5 and 1.5 r_sk.
* The maps are unrolled on the mid-surface of the shell with `unroll_tube`.
* The ringdown frequencies are also obtained with the matrix-pencil method, a fit of damped sinusoids to the
  free ringdown, which gives better than the Δf = 0.25 GHz of a 4 ns record.

## What to look at

* **`skyrmion.png`.** The whole tube, unrolled. The relaxed skyrmion has r_eq = 19.6 nm, where r_eq is the radius of
  a disk with the area of the core m·n < 0. It is slightly longer along the axis than around the tube:
  σ_z/σ_arc = 8.2/7.8 nm = 1.06. In the flat film it has 12.4 nm, so the curvature makes it 1.6 times larger.
* **`spectra.png`.**
  * The normal response at the skyrmion, Im $`\chi_{nn}`$, has a single strong line at **2.12 GHz**: the breathing mode,
    at 3.20 GHz in the flat film. A second line at 5.43 GHz is 100 times weaker.
  * The axial response Im $`\chi_{ss}`$ (global $`m_z`$) has one line at **9.74 GHz** (matrix pencil; the Lorentzian fit of the
    4 ns spectrum gives 9.66 GHz).
  * The figure uses a half-Hann window to remove the truncation ripple. The peak frequencies come from the
    unwindowed spectrum and the matrix pencil.
* **`localization.png`.** Both lines are skyrmion modes:
  * the power at 2.0 GHz is 2.9 × 10⁴ times larger on the skyrmion than on the far half of the tube, and at 9.75 GHz
    1.1 × 10³ times;
  * the far half of the tube has no resonance below 11 GHz: its power only rises towards the band of the
    background, above the range of the maps.
  * So the 9.7 GHz line is not the uniform mode of the tube but the analogue of the 12.0 GHz n = +1 gyration
    mode of the flat film (tutorial 04).
  * The large power below 2 GHz is the zero-frequency translation: the pulse gives the skyrmion a kick, and it
    drifts by −1.6 nm along z during the 4 ns (`skyrmion_info.py input.out/mn_end.ovf`).
* **`n_spectrum.png` and `modes.csv`.**
  * 2.0 GHz is n = 0, with weight 0.58. The rest is n = ±1 in equal parts, 0.21 each: a standing dipole, which is
    the tail of the translation mode (see below).
  * 9.75 GHz is n = +1, with weight 0.94: counter-clockwise seen from outside, as in the flat film.
  * Away from the peaks, n = +1 and n = −1 have equal weights. A shift of the skyrmion adds the same amount of
    e^{iθ} and e^{−iθ}.
  * The weak 5.4 GHz line carries a small |n| = 2 weight (0.075 at 5.5 GHz). It is too weak in this run to name,
    and tutorial 08 comes back to it.
* **`maps.png`.** The unrolled maps, seen from outside: arc length to the right, z up.
  * At 2.0 GHz the amplitude of $`\delta m_n`$ is a ring on the wall and the phase is the same all around: breathing. The
    ring is brighter on the −z side, where the drift adds to the breathing.
  * At 9.75 GHz the phase winds once and decreases counter-clockwise, so A ∝ e^{−iθ} and n = +1.
* **`modes_paraview.png`.** The same two modes in ParaView, rendered on the shell and seen from the +x axis with z
  up. Top row: amplitude of $`\delta m_n`$. Bottom row: phase of $`\delta m_n`$, on the cyclic `hsv` map, from −180° to 180°. Cells with
  less than 1 % of the maximum amplitude are grey. The 9.75 GHz phase runs through all colours once around the
  core, and it decreases counter-clockwise.

## Comparison

| quantity | flat film (02/03) | this tube, 2 nm cells | production tube, 1 × 1 × 2 nm cells |
|---|---|---|---|
| r_eq (nm) | 12.4 | 19.6 | 20.8 |
| σ_z/σ_arc | 1 | 1.06 | 1.17 |
| breathing, n = 0 (GHz) | 3.20 | 2.12 | 2.15 |
| second normal line (GHz) | — | 5.43 (weak) | 4.77 (weak) |
| n = +1 gyration (GHz) | 12.0 | 9.74 | 9.33 |

The production column is `run/20261230-211733_S1tube_neel_A+0_e+0_1a974587`, the cylinder of tutorial 08:
* the same material, profile and window;
* 1 nm cells across the shell and 2 nm along z;
* started from a relaxed state, with a 3 ns ringdown, frequencies from the matrix pencil.

The breathing mode agrees within 1.5 %. The n = +1 mode is 4 % higher, the weak second line 14 % higher, and the
skyrmion slightly smaller and rounder with 2 nm cells. A 10 nm shell has only five 2 nm cells across it. Use this
input to learn the workflow, and refine the mesh (1 nm in x and y) for numbers.

## Try next

* Halve the cells in x and y (`SetGridSize(216, 216, 64)`, `SetCellSize(1e-9, 1e-9, 2e-9)`) and compare with the
  production column. Expect a few hours: the production ringdown (3 ns, 3 M cells) took 2 h.
* Apply the pulse only along x (normal at the skyrmion) to excite the breathing mode, or only along z to excite
  the in-plane modes. Check whether the skyrmion still drifts.
* Replace `Dind` and `ext_DindAlongNormal` by `Dbulk = f * 1.1e-3` (the Bloch twin of tutorial 08) and compare
  the n-spectrum. Use 1 nm cells: with 2 nm cells the smaller Bloch skyrmion collapses (tutorial 08, "Cheaper
  meshes").
* Use a bulge or a neck profile instead of the cylinder (tutorial 08).
* Open `vtk/modes.pvd` in ParaView and play `--animate 16` frames to see the wall breathe.

## Files

* `input.mx3`, `cylinder_R100.txt`: the run.
* `check.py`: the analysis and the figures (run it where the OVF files are, e.g. on the cluster).
* `render_tube.py`: the ParaView rendering, for pvpython 5.11.
* `figures/`: the results of `run/20261231-135026_tut06_tube_modes_1d52d27f` (build curvilinear-fmr 1d52d27f),
  i.e. `spectra.png`, `skyrmion.png`, `localization.png`, `n_spectrum.png`, `maps.png`, `modes_paraview.png`,
  `modes.csv` and `summary.json`.

## Expected figures

**`skyrmion.png`**: the relaxed skyrmion on the unrolled tube (m·n).

![skyrmion](figures/skyrmion.png)

**`spectra.png`**: Im χ of the normal response at the skyrmion and of the axial response.

![spectra](figures/spectra.png)

**`localization.png`**: power of the mode maps on the skyrmion and on the far half of the tube.

![localization](figures/localization.png)

**`n_spectrum.png`**: weight of each azimuthal number n of $`\delta m_n`$ around the skyrmion (log scale).

![n spectrum](figures/n_spectrum.png)

**`maps.png`**: amplitude and phase of $`\delta m_n`$ for the two skyrmion modes, unrolled and seen from outside.

![maps](figures/maps.png)

**`modes_paraview.png`**: the same modes rendered by ParaView on the shell (`render_tube.py`).

![paraview](figures/modes_paraview.png)
