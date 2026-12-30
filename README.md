<p align="center"><img src="assets/magtools/mag-tools_blue.svg" alt="mag-tools" width="520"></p>

# mag-tools (micromagnetism-tools)

Tools, tutorials, inputs and notes around the mumax3 fork [nanoguido/3](https://github.com/nanoguido/3), which adds
curvilinear magnetism and on-the-fly FMR mode maps to mumax3. The mumax3 code itself lives in the fork; this repository
holds everything around it.

| folder | content |
| --- | --- |
| [`tutorials/`](tutorials) | step-by-step tutorials, from the FMR standard problem to skyrmion modes on curved nanotubes |
| [`benchmarks/`](benchmarks) | reproducibility benchmarks against published theory, simulations and experiments, each with a PASS/FAIL `check.py` |
| `tools/` | `mmfmr` (FMR spectra and mode maps), `profile.py` (R(z) profiles), `skyrmion_info.py`, `skyrmion_plot.py` |
| `env.sh`, `build.sh`, `submit.sh` | environment, builds with provenance, and job submission on a SLURM cluster |
| `inputs/` | `.mx3` scripts, templates and launchers of the research project (skyrmions on modulated nanotubes) |
| `notes/` | project notes, analytic model, theory report and spectra |
| `assets/` | logos |

## Tutorials

| # | tutorial |
|---|---|
| [00](tutorials/00_install) | Install the fork in one command (`install.sh`) and the tools |
| [01](tutorials/01_fmr_standard_problem) | FMR standard problem: spectrum and mode profiles from one run, no snapshots |
| [02](tutorials/02_flat_skyrmion_modes) | Skyrmion modes in a flat film: sinc pulse, susceptibility, breathing and background modes |
| [03](tutorials/03_mode_maps) | Mode maps around a skyrmion: amplitude, phase and azimuthal decomposition |
| [04](tutorials/04_curved_to_flat) | From a curved shell to an equivalent flat film: full derivation (LaTeX/PDF) checked with sympy |
| [05](tutorials/05_curvilinear_anisotropy_dmi) | Anisotropy and DMI along the surface normal: a 5-second first example, skyrmions on cylinders, and the staircase test |
| 06 | Skyrmion modes on a nanotube *(in preparation)* |
| 07 | Comparing spectra: cylinder, bulge and neck; Néel and Bloch *(in preparation)* |
| [08](tutorials/08_paraview_export) | Exporting mode maps to ParaView: amplitude and phase per component, frequency series and animations |

## Benchmarks

Each benchmark reproduces a published curve and states its tolerance in `check.py`. See [`benchmarks/`](benchmarks).

| id | benchmark | status |
| --- | --- | --- |
| [A1](benchmarks/A1_venkat_waveguide) | Spin-wave dispersion standard problem (Venkat et al. 2013): mode maps vs 2D FFT, k → 0 Kittel limit | PASS |
| [A2](benchmarks/A2_thin_film_dispersion) | Thin-film Damon–Eshbach and backward-volume dispersion vs Kalinikos–Slavin | PASS |
| [A3](benchmarks/A3_dmi_nonreciprocity) | Interfacial-DMI nonreciprocity Δf ∝ D k (Moon et al. 2013) | PASS |
| [C1](benchmarks/C1_sot_skyrmion_thiele) | SOT-driven skyrmion in a flat film vs Thiele (velocity, Hall angle) | PASS |
| [C2](benchmarks/C2_skyrmion_nanotube_current) | Current-driven skyrmion on a nanotube (Wang et al. 2019); tangential, conserved current on a neck | PASS |
| [C4](benchmarks/C4_spinwave_doppler_shift) | Current-induced spin-wave Doppler shift (Vlaminck & Bailleul 2008) | PASS |

## Fork extensions (branch `curvilinear-fmr`)

```go
SetGeom(ext_ProfileTube("profile.txt", 10e-9))   // tube with outer radius R(z) read from a file
ext_NormalFromProfile("profile.txt")            // analytic normal (cos φ, sin φ, -R'(z))/√(1+R'²)
ext_NormalFromGeom(3e-9)                        // or: normal estimated from any geometry
ext_AnisUAlongNormal = true                     // uniaxial anisotropy axis = local normal
ext_DindAlongNormal  = true                     // interfacial DMI with respect to the local normal
m = ext_NormalConfig()                          // m along the normal
ext_ModeMaps(m, 0.5e9, 20e9, 0.05e9)            // per-cell Fourier transform on the GPU during run()
ext_SaveModeMaps()                              // modemap_f<GHz>_re/_im.ovf
```

## Analysis

```bash
PYTHONPATH=tools python3 -m mmfmr spectrum <run>/input.out --m mz     # χ(f) or PSD, peaks, Lorentzian fits
PYTHONPATH=tools python3 -m mmfmr modes <run>/input.out               # mode maps, azimuthal decomposition
python3 tools/skyrmion_info.py <run>/input.out/mn_relaxed.ovf        # skyrmion position, size, ellipticity
```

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

## Cluster layout (`~/micromagnetism`)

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

## Workflow

```bash
source ~/micromagnetism/env.sh
cd ~/micromagnetism/mumax3/src && git pull              # or work on a branch
~/micromagnetism/mumax3/build.sh                         # requires a clean tree
~/micromagnetism/run/submit.sh run/inputs/test.mx3 test --time 00:30:00 [--extra profile.txt]
```

## Rules

- Builds are never overwritten; each one carries the date and commit in its name.
- `submit.sh` resolves `current` to the concrete build when the job is submitted.
- The CUDA kernels ship precompiled (PTX) in the `*_wrapper.go` files. After adding or changing a `.cu` file,
  regenerate them with `cd src/cuda && make` and commit the wrappers.

## Cluster usage

- At most 6 of our jobs at a time. `submit.sh` puts each job in a lane `mx3_lane1..6` with
  `--dependency=singleton` (change with `MM_LANES=n`). The run label is stored in the Comment field:
  `squeue -u $USER -o "%i %j %T %k %r"`.
- 12 CPUs per job (48 CPUs / 4 GPUs per node) and `--mem=16G`; each job takes a free GPU through a lock in the
  node's /tmp.
- The home quota is 200 GB. Mode maps and snapshot series are large: delete them once they have been analysed.

## License

MIT, see [LICENSE](LICENSE).
