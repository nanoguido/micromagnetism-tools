<p align="center">
  <a href="https://github.com/nanoguido/micromagnetism-tools"><img src="assets/magtools/mag-tools_blue.svg" alt="mag-tools" width="520"></a>
</p>

<p align="center"><b>Curved magnets, resonances and spin waves — simulated, analysed, checked.</b></p>

<p align="center">
  <img src="https://img.shields.io/badge/CURVATURE-2F6FDC?style=for-the-badge" alt="curvature">
  <img src="https://img.shields.io/badge/FMR-22B5D8?style=for-the-badge" alt="FMR">
  <img src="https://img.shields.io/badge/SPIN%20WAVES-2A3A58?style=for-the-badge" alt="spin waves">
  <img src="https://img.shields.io/badge/CURRENTS-7F8EA3?style=for-the-badge" alt="currents">
</p>

<p align="center">
  <a href="tutorials/README.md"><img src="https://img.shields.io/badge/tutorials-10-2F6FDC" alt="tutorials"></a>
  <a href="benchmarks/README.md"><img src="https://img.shields.io/badge/benchmarks-10%20PASS-2CA25F" alt="benchmarks"></a>
  <a href="https://github.com/nanoguido/3"><img src="https://img.shields.io/badge/mumax3-fork-22B5D8" alt="mumax3 fork"></a>
  <img src="https://img.shields.io/badge/python-%E2%89%A53.9-2A3A58" alt="Python 3.9+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-7F8EA3" alt="MIT license"></a>
</p>

**mag-tools** is everything around the mumax3 fork [nanoguido/3](https://github.com/nanoguido/3): curvilinear
magnetism (anisotropy, DMI and currents that follow a curved surface), FMR spectra and mode maps computed on the GPU
during the run, spin-wave dispersion, and reproducible runs on a SLURM cluster. 🧲

## 🔬 What you can simulate

<table>
  <tr>
    <td align="center" width="33%"><a href="tutorials/06_curvilinear_anisotropy_dmi"><img src="tutorials/06_curvilinear_anisotropy_dmi/figures/skyrmions.png"></a><br><b>Skyrmions on curved shells</b></td>
    <td align="center" width="33%"><a href="tutorials/04_mode_maps"><img src="tutorials/04_mode_maps/figures/maps.png"></a><br><b>Mode maps: amplitude and phase</b></td>
    <td align="center" width="33%"><a href="benchmarks/A2_thin_film_dispersion"><img src="benchmarks/A2_thin_film_dispersion/figures/dispersion_A2.png"></a><br><b>Spin-wave dispersion ω(k)</b></td>
  </tr>
  <tr>
    <td align="center"><a href="benchmarks/A3_dmi_nonreciprocity"><img src="benchmarks/A3_dmi_nonreciprocity/figures/nonreciprocity_A3.png"></a><br><b>DMI nonreciprocity</b></td>
    <td align="center"><a href="benchmarks/C2_skyrmion_nanotube_current"><img src="benchmarks/C2_skyrmion_nanotube_current/figures/cylinder_velocity.png"></a><br><b>Current-driven skyrmions on tubes</b></td>
    <td align="center"><a href="tutorials/09_paraview_export"><img src="tutorials/09_paraview_export/figures/modes_paraview.png"></a><br><b>Modes in ParaView</b></td>
  </tr>
  <tr>
    <td align="center"><a href="benchmarks/B1_nanotube_asymmetric_dispersion"><img src="benchmarks/B1_nanotube_asymmetric_dispersion/figures/dispersion_fkn.png"></a><br><b>Nonreciprocal waves in nanotubes</b></td>
    <td align="center"><a href="benchmarks/A4_yig_antenna_spin_waves"><img src="benchmarks/A4_yig_antenna_spin_waves/figures/qin_iso.png"></a><br><b>Antennas on YIG: ω(k), v<sub>g</sub></b></td>
    <td align="center"><a href="benchmarks/A4_yig_antenna_spin_waves"><img src="benchmarks/A4_yig_antenna_spin_waves/figures/antenna_spectra.png"></a><br><b>Antenna fields and k-spectra</b></td>
  </tr>
</table>

## ⚡ Try it

```bash
curl -O https://raw.githubusercontent.com/nanoguido/micromagnetism-tools/main/tutorials/00_install/install.sh
bash install.sh                     # clones, builds and tests the fork (~30 s plus the tests)
# then, after a run:
PYTHONPATH=tools python3 -m mmfmr spectrum   <run>/input.out --m mz     # χ(f), peaks, Lorentzian fits
PYTHONPATH=tools python3 -m mmfmr modes      <run>/input.out            # mode maps, azimuthal decomposition
PYTHONPATH=tools python3 -m mmfmr dispersion <run>/input.out --ridge    # ω(k) from the mode maps
PYTHONPATH=tools python3 -m mmfmr vtk        <run>/input.out            # ParaView export
```

> [!TIP]
> New here? Read the [physics notes](tutorials/theory/README.md), then start with [tutorial 01](tutorials/01_fmr_standard_problem): the FMR standard problem, spectrum and mode
> profiles from a single run, no snapshots.

## 🧭 What it does

| | |
|---|---|
| 🌀 **Curvature** | anisotropy and interfacial DMI along the local surface normal; tubes with any radius profile R(z) |
| 📡 **Resonance** | dynamic susceptibility χ(f), peak fits, per-cell mode maps accumulated on the GPU |
| 🌊 **Spin waves** | ω(k) from mode maps or snapshots, antennas (stripline, CPW), tube modes ω(k, n) |
| ⚡ **Currents** | tangential and conserved currents on curved films, curvilinear spin–orbit torque, Thiele analysis |
| 🧱 **Strain** | applied force → membrane stress → strain OVFs and deformed profile for tubes; magnetoelastic coupling |
| 🎨 **Visualisation** | ParaView export of amplitude and phase, animations of each mode |
| 🧾 **Provenance** | immutable builds, every run traced to its binary, commit and node |

## ✅ Benchmarks

Each benchmark reproduces a published curve and states its tolerance in `check.py`. See [`benchmarks/`](benchmarks).

| | id | benchmark | status |
| --- | --- | --- | --- |
| 🌊 | [A1](benchmarks/A1_venkat_waveguide) | Spin-wave dispersion standard problem (Venkat et al. 2013): mode maps vs 2D FFT, k → 0 Kittel limit | ✅ PASS |
| 🌊 | [A2](benchmarks/A2_thin_film_dispersion) | Thin-film Damon–Eshbach and backward-volume dispersion vs Kalinikos–Slavin | ✅ PASS |
| 🌊 | [A3](benchmarks/A3_dmi_nonreciprocity) | Interfacial-DMI nonreciprocity Δf ∝ D k (Moon et al. 2013) | ✅ PASS |
| 🌊 | [A4](benchmarks/A4_yig_antenna_spin_waves) | Antenna-excited spin waves in thin YIG: CPW k-spectrum, group velocity (Qin et al. 2018), decay length (Talalaevskij et al. 2017) | ✅ PASS |
| 🌀 | [B1](benchmarks/B1_nanotube_asymmetric_dispersion) | Curvature-induced asymmetric spin-wave dispersion in a vortex nanotube (Otálora et al. 2016), cross-checked with TetraX | ✅ PASS |
| ⚡ | [C1](benchmarks/C1_sot_skyrmion_thiele) | SOT-driven skyrmion in a flat film vs Thiele (velocity, Hall angle) | ✅ PASS |
| ⚡ | [C2](benchmarks/C2_skyrmion_nanotube_current) | Current-driven skyrmion on a nanotube (Wang et al. 2019); tangential, conserved current on a neck | ✅ PASS |
| ⚡ | [C4](benchmarks/C4_spinwave_doppler_shift) | Current-induced spin-wave Doppler shift (Vlaminck & Bailleul 2008) | ✅ PASS |
| 🧱 | [E1](benchmarks/E1_magnetoelastic_kittel) | Magnetoelastic coupling: Kittel shift under strain, shear convention, per-cell strain from applied force (`mmfmr.strain`) | ✅ PASS |
| 🫧 | [G1](benchmarks/G1_flat_limit) | Height-field curved films: flat limit, tilted planes, staircase DMI boundary artefact | 🟡 PARTIAL |
| 🫧 | [G2](benchmarks/G2_gaussian_bump_kravchuk) | Curvature-stabilized skyrmions on a Gaussian bump, no DMI and DMI doublet (Kravchuk et al. 2018) | ✅ PASS |
| 🫧 | [G3](benchmarks/G3_spherical_shell) | Spherical shell: hedgehog, onion, critical radius (Kravchuk et al. 2016); skyrmion pending | 🟡 PARTIAL |

## 🎓 Tutorials

An incremental path, from the FMR standard problem to skyrmion modes on curved nanotubes.

| # | tutorial |
|---|---|
| 🛠️ [00](tutorials/00_install) | Install the fork in one command (`install.sh`) and the tools |
| 📡 [01](tutorials/01_fmr_standard_problem) | FMR standard problem: spectrum and mode profiles from one run, no snapshots |
| 📶 [02](tutorials/02_nanopillar_susceptibility) | Dynamic susceptibility of nanopillars (Dao et al. 2004): absolute χ″, end and central modes, Kittel's formula |
| 🌀 [03](tutorials/03_flat_skyrmion_modes) | Skyrmion modes in a flat film: sinc pulse, susceptibility, breathing and background modes |
| 🗺️ [04](tutorials/04_mode_maps) | Mode maps around a skyrmion: amplitude, phase and azimuthal decomposition |
| 📐 [05](tutorials/05_curved_to_flat) | From a curved shell to an equivalent flat film: full derivation (LaTeX/PDF) checked with sympy |
| 🧲 [06](tutorials/06_curvilinear_anisotropy_dmi) | Anisotropy and DMI along the surface normal: a 5-second first example, skyrmions on cylinders, and the staircase test |
| 🧪 [07](tutorials/07_tube_skyrmion_modes) | Skyrmion modes on a nanotube: local frame, unrolled mode maps, azimuthal number on the tube |
| ⚖️ [08](tutorials/08_cylinder_bulge_neck) | Comparing spectra: cylinder, bulge and neck; Néel and Bloch; parity of the shifts |
| 🎨 [09](tutorials/09_paraview_export) | Exporting mode maps to ParaView: amplitude and phase per component, frequency series and animations |

## 🧩 Fork extensions

Branch `curvilinear-fmr` of [nanoguido/3](https://github.com/nanoguido/3), which also includes the currents on curved
films (`ext_TangentCurrent`, `ext_TubeCurrent`, `ext_Jhm`) and a fix of the magnetoelastic shear energy.

```go
SetGeom(ext_ProfileTube("profile.txt", 10e-9))   // tube with outer radius R(z) read from a file
ext_NormalFromProfile("profile.txt")            // analytic normal (cos φ, sin φ, -R'(z))/√(1+R'²)
ext_NormalFromGeom(3e-9)                        // or: normal estimated from any geometry
ext_AnisUAlongNormal = true                     // uniaxial anisotropy axis = local normal
ext_DindAlongNormal  = true                     // interfacial DMI with respect to the local normal
m = ext_NormalConfig()                          // m along the normal
ext_ModeMaps(m, 0.5e9, 20e9, 0.05e9)            // per-cell Fourier transform on the GPU during run()
ext_SaveModeMaps()                              // modemap_f<GHz>_re/_im.ovf
ext_TubeCurrent(I)                              // conserved current along a tube, tangent to the surface
ext_Jhm = vector(0, 0, j); ext_ThetaSH = 0.1    // curvilinear spin–orbit torque, σ = n × ĵ
```

## 🗺️ Where things are

| folder | what is inside |
| --- | --- |
| [`tutorials/`](tutorials) | step-by-step tutorials, each with its input, analysis and figures |
| [`benchmarks/`](benchmarks) | published results reproduced, one folder per reference, with a PASS/FAIL `check.py` |
| [`tools/mmfmr`](tools/mmfmr) | the analysis package: spectra, mode maps, dispersion, antennas, Thiele, ParaView |
| `tools/` | also `profile.py` (R(z) profiles), `skyrmion_info.py`, `skyrmion_plot.py` |
| `env.sh`, `build.sh`, `submit.sh` | environment, builds with provenance, and job submission on a SLURM cluster |
| `inputs/` | `.mx3` scripts of the research project (skyrmions on modulated nanotubes) |
| `notes/` | project notes, analytic model, theory report |
| `assets/` | logos |

<details>
<summary>📈 <b>Spectrum options</b></summary>

Dynamic susceptibility from a ringdown whose table has no `B_ext` column (the pulse is rebuilt from its parameters):

```bash
PYTHONPATH=tools python3 -m mmfmr spectrum <run> --m mz \
    --pulse sinc:fc=40e9,t0=75e-12,b=2e-3 --dt 5 --subtract linear
```

* `--pulse` takes `sinc:fc=...,t0=...,b=...` (mumax3's `sinc`, i.e. sin x / x with x = 2π fc (t − t0)) or
  `gauss:sigma=...,t0=...,b=...`. It is evaluated on the final time grid, not interpolated.
* `--dt 5` resamples the table onto exactly 5 ps (the `TableAutoSave` interval). mumax3 writes each row at the first
  solver step after the nominal time, so the raw steps jitter by about ±1 %.
* `--subtract linear` removes the small step between the initial and the final state of m, which otherwise shows up as
  a comb of spurious low-frequency peaks.
* With `--b <column>` the field is read from the table instead; with neither option the PSD is computed.

</details>

<details>
<summary>🖥️ <b>Running on a SLURM cluster</b></summary>

#### Cluster layout (`~/micromagnetism`)

Everything needed to build and run lives in one folder, and every result can be traced back to the exact binary and
commit that produced it.

```
micromagnetism/
├── env.sh                 single environment (Go, CUDA 12.9, CUDA_CC=75, CC=gcc)
├── tools/                 this repository's tools/
├── toolchain/go           Go 1.22
├── mumax3/
│   ├── src/               clone of github.com/nanoguido/3 (upstream = mumax/3)
│   ├── build.sh           builds src -> builds/<tag>/ (immutable) and moves "current"
│   ├── builds/<date>_<branch>_<commit>[-dirty]_cuda12.9_cc75/
│   │   ├── bin/mumax3     (read-only)
│   │   ├── BUILDINFO      commit, branch, versions, sha256 of the binary
│   │   └── logs/
│   └── current -> builds/...
└── run/
    ├── submit.sh          prepares the run folder and calls sbatch
    ├── inputs/            this repository's inputs/
    └── <date>_<label>_<commit>/
        ├── input.mx3      frozen copy of the script
        ├── job.slurm
        ├── PROVENANCE     build + sha256, job id, node, GPU, times, exit status
        └── input.out/     mumax3 output
```

#### Workflow

```bash
source ~/micromagnetism/env.sh
cd ~/micromagnetism/mumax3/src && git pull              # or work on a branch
~/micromagnetism/mumax3/build.sh                         # requires a clean tree
~/micromagnetism/run/submit.sh run/inputs/test.mx3 test --time 00:30:00 [--extra profile.txt]
```

#### Rules

- Builds are never overwritten; each one carries the date and commit in its name.
- `submit.sh` resolves `current` to the concrete build when the job is submitted.
- The CUDA kernels ship precompiled (PTX) in the `*_wrapper.go` files. After adding or changing a `.cu` file,
  regenerate them with `cd src/cuda && make` and commit the wrappers.

#### Cluster usage

- At most 6 of our jobs at a time. `submit.sh` puts each job in a lane `mx3_lane1..6` with
  `--dependency=singleton` (change with `MM_LANES=n`). The run label is stored in the Comment field:
  `squeue -u $USER -o "%i %j %T %k %r"`.
- 12 CPUs per job (48 CPUs / 4 GPUs per node) and `--mem=16G`; each job takes a free GPU through a lock in the
  node's /tmp.
- The home quota is 200 GB. Mode maps and snapshot series are large: delete them once they have been analysed.

</details>

## 📜 License

MIT, see [LICENSE](LICENSE).
