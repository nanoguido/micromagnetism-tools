# 00 · Install the mumax3 fork and mag-tools

**Goal:** compile the mumax3 fork with the curvilinear and FMR extensions, check that the extensions work on your GPU,
and set up the Python tools used in the other tutorials.

## What the fork adds

The fork [github.com/nanoguido/3](https://github.com/nanoguido/3) (branch `curvilinear-fmr`) adds the following functions to
mumax3. All of them live in `engine/ext_*.go` and follow the style of the original code.

| function | what it does |
|---|---|
| `ext_ProfileTube("R.txt", d)` | shape: a tube along z with outer radius R(z) read from a file, radial thickness d |
| `ext_NormalFromProfile("R.txt")` | per-cell surface normal n = (cos φ, sin φ, −R′)/√(1 + R′²) |
| `ext_NormalFromGeom(σ)` | per-cell normal of *any* shape set with `SetGeom`, estimated from the geometry |
| `ext_NormalFromFile("n.ovf")` | per-cell normal read from an OVF file |
| `ext_normal` | the normal, as a quantity: `SaveAs(ext_normal, "normal")`, `Dot(m, ext_normal)` |
| `ext_NormalConfig()` | initial magnetization along the normal |
| `ext_AnisUAlongNormal = true` | the uniaxial anisotropy axis (Ku1, Ku2) follows n in every cell |
| `ext_DindAlongNormal = true` | the interfacial DMI is taken with respect to n (curvilinear DMI) |
| `ext_ModeMaps(q, fmin, fmax, df)` | on-the-fly Fourier transform of q per cell on the GPU (FMR mode maps) |
| `ext_SaveModeMaps()` | writes the mode maps as `modemap_f<GHz>_re/_im.ovf` |

In plain mumax3 the anisotropy axis is defined per region, and there are at most 256 regions. A curved film can then
only be approximated by steps. The fork gives every cell its own axis instead.

## Requirements

You need an NVIDIA GPU with its driver, the CUDA toolkit (≤ 12.9), Go 1.22 and gcc. The CUDA kernels are shipped
precompiled (PTX) in the repository, so `nvcc` is only needed if you change a `.cu` file. For the analysis you need
Python ≥ 3.9 with numpy, scipy and matplotlib; tutorial 04 also needs sympy.

## Install in one command

```bash
curl -O https://raw.githubusercontent.com/nanoguido/micromagnetism-tools/main/tutorials/00_install/install.sh
bash install.sh                      # clones, builds and tests; about 30 s plus the tests
export PATH="$PWD/mumax3-curvilinear/bin:$PATH"
mumax3 hello_normal.mx3              # tutorials/05_curvilinear_anisotropy_dmi: runs in a few seconds
```

`install.sh` finds CUDA by itself (or takes `CUDA_HOME=...`), clones the branch `curvilinear-fmr`, builds `mumax3`
and runs the four tests of the extensions, printing `PASS` or `FAIL` for each. On a login node without GPU use
`NO_TEST=1 bash install.sh`. On our cluster it builds in 28 s and all four tests pass.

Running a simulation is then the same as with plain mumax3: `mumax3 file.mx3` writes `file.out/`.

## Build by hand

The script does the following:

```bash
git clone https://github.com/nanoguido/3.git mumax3
cd mumax3
git checkout curvilinear-fmr

# environment (example for CUDA 12.9; adapt the paths to your machine)
export CUDA_HOME=/usr/local/cuda-12.9
export CC=gcc CXX=g++                      # cgo must use gcc, not icx or clang
export CGO_CFLAGS="-I$CUDA_HOME/include"
export CGO_LDFLAGS="-L$CUDA_HOME/lib64 -L$CUDA_HOME/lib64/stubs"
export LD_LIBRARY_PATH=$CUDA_HOME/lib64:$LD_LIBRARY_PATH
export GOTOOLCHAIN=local

GOBIN=$PWD/bin go install ./cmd/mumax3
./bin/mumax3 -h 2>&1 | head -3   # prints the usage if the build worked
```

## Check the extensions

These tests take a few seconds each on a GPU:

```bash
cd test
../bin/mumax3 ext_curvilinear_anis.mx3    # anisotropy along the normal: energies of known states
../bin/mumax3 ext_curvilinear_tube.mx3    # tube from a profile, analytic and geometric normal
../bin/mumax3 ext_curvilinear_dmi.mx3     # curvilinear interfacial DMI
../bin/mumax3 ext_modemaps.mx3            # mode maps: a macrospin precessing at the Larmor frequency
```

Every `expect` line must pass; if one fails, mumax3 stops with an error. The anisotropy tests compare with exact
values. For example, on a cylinder with m = x̂ the anisotropy energy is −K V ⟨cos²φ⟩ = −K V/2: the code gives 0.50000003
with the analytic normal and 0.49999997 with the geometric one.

## Python tools

```bash
git clone https://github.com/nanoguido/micromagnetism-tools.git
cd micromagnetism-tools
python -m pip install numpy scipy matplotlib sympy
PYTHONPATH=tools python -m mmfmr --help
PYTHONPATH=tools python -m pytest -q tools/mmfmr/tests    # 14 tests
```

The tools are:
* `tools/mmfmr`: FMR analysis. `spectrum` computes χ(f) or the PSD from `table.txt`, with peaks and Lorentzian fits.
  `modes` reads the mode maps and gives amplitude and phase maps and the azimuthal decomposition around a skyrmion.
* `tools/profile.py`: writes R(z) profiles (Gaussian, tanh or any numpy expression) for `ext_ProfileTube`.
* `tools/skyrmion_info.py`: position, size and ellipticity of a skyrmion from `m·n`.
* `tools/skyrmion_plot.py`: unrolled maps and profiles of skyrmions on tubes.

## On a SLURM cluster

`env.sh`, `build.sh` and `submit.sh` at the top of the repository are the scripts we use on our cluster:
* `build.sh` compiles each commit into an immutable build folder.
* `submit.sh` freezes the script, copies the extra files, records the provenance (hashes of the script and the binary,
  node, GPU and times) and submits the job.

See the main README for details. Adapt the partition and paths to your cluster.

## Next

* Tutorial 01: FMR spectrum and mode profiles in one run (the Baker standard problem).
* Tutorials 02 and 03: the modes of a skyrmion in a flat film, and their maps.
* Tutorial 04: the theory, from a curved film to an equivalent flat one.
* Tutorial 05: anisotropy and DMI along the normal on tubes and tilted films.
* Tutorials 06–07: skyrmion modes on nanotubes and comparing spectra (in preparation).
* Tutorial 08: exporting the mode maps (amplitude and phase) to ParaView.
