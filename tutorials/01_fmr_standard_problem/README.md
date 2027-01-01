# 01 · The FMR standard problem

**Goal:** get a ferromagnetic resonance spectrum and the spatial profile of every resonance in one run, with no
snapshot series, no `.npy` files and no VTK conversion.

**Physics.** A thin permalloy square sits in a static field. When the field direction changes suddenly, the
magnetization rings down around its new equilibrium. The ringdown has the frequencies of the eigenmodes of the
square. In this geometry there are two strong modes:
* the **bulk mode** at 8.25 GHz, which fills the square along a diagonal;
* the **edge mode** at 11.25 GHz, which lives in the two corners and oscillates in antiphase with the centre.

**Publication:** A. Baker *et al.*, *Proposal of a micromagnetic standard problem for
ferromagnetic resonance simulations*, J. Magn. Magn. Mater. **421**, 428 (2017), [arXiv:1603.05419](https://arxiv.org/abs/1603.05419).
The geometry is 120 × 120 × 10 nm³ with Ms = 800 kA/m and A = 13 pJ/m. The field is 80 kA/m along (1, 0.715, 0),
then along (1, 0.7, 0). The damping is α = 0.008 and the ringdown lasts 20 ns.

## The old way and the new way

The usual workflow saves m(r, t) thousands of times, converts the OVF files to arrays and Fourier-transforms every
cell, which takes gigabytes of disk and hours of post-processing. It then exports VTK files to look at the result.

Here the fork does the Fourier transform **on the GPU while the simulation runs**. One line in the script turns it on:

```go
ext_ModeMaps(m, 0.5e9, 20e9, 0.05e9)   // fmin, fmax, df (Hz)
...
run(20e-9)
ext_SaveModeMaps()
```

After every solver step, each cell adds δm(r, t) e^{−i2πf(t−t₀)} dt to a running sum, for every requested
frequency. At the end the sums are saved as `modemap_f8.2500GHz_re.ovf` / `_im.ovf`. These are the complex amplitudes
A(r, f), normalized so that δm = a cos(2πft + φ) gives A = a e^{iφ}. The 391 frequencies of this tutorial take 11 MB,
whereas a series of snapshots would take a few GB.

## Run

You need the fork's `mumax3` (github.com/nanoguido/3, branch `curvilinear-fmr`) and a GPU. The run takes about
6 minutes on an RTX 2080 Ti.

```bash
mumax3 tutorials/01_fmr_standard_problem/input.mx3
python tutorials/01_fmr_standard_problem/check.py tutorials/01_fmr_standard_problem/input.out -o results/tutorial_01
```

On the cluster, use `run/submit.sh tutorials/01_fmr_standard_problem/input.mx3 baker` and pass the run's
`input.out` folder to `check.py`.

`check.py` prints the peak table, writes `spectrum.png`, `profiles.png` and `peaks.csv`, and ends with `PASS` if both
peaks are within 0.1 GHz (two frequency bins) of the paper.

The same analysis is also available from the command line, with automatic peak search and Lorentzian fits:

```bash
python -m mmfmr spectrum tutorials/01_fmr_standard_problem/input.out --m my
```

## What to look at

* **`input.mx3`**: there are two stages. Relaxation uses α = 1; the ringdown uses α = 0.008, with the table every 5 ps and `ext_ModeMaps`
  running. `GammaLL` is set to OOMMF's γ so that the frequencies can be compared with the paper to the last digit.
* **Spectrum, two methods (the two methods of the paper).**
  1. Method 1 is the FFT of the spatially averaged ⟨m_y⟩(t) from `table.txt`. It is cheap, but modes with little net
     moment are weak, and neighbouring modes can interfere. This is the dip just below 11 GHz: the edge mode and the
     tail of the bulk mode cancel in the average.
  2. Method 2 is the average over cells of |A_y(r, f)|², taken from the mode maps. It is the power per cell, so no
     cancellation can happen, and the edge mode is a clean peak.
* **Profiles.** The figures show |A_y| and the phase of A_y at the two peaks, with the phase measured relative to the cell of
  largest amplitude. The bulk mode has a uniform phase. The edge mode has a jump of π between the corners and the
  centre: the corners and the centre oscillate in antiphase. These are the mode profiles shown in the paper.
* **Resolution.** A 20 ns ringdown gives Δf = 1/T = 0.05 GHz, so the frequency grid of `ext_ModeMaps` matches the
  FFT bins.

## Comparison with the publication (`check.py`)

| mode | this run (mumax3 fork) | Baker et al. (2017) |
|---|---|---|
| bulk | 8.263 GHz, FWHM 0.205 GHz, Q = 40 | 8.25 GHz |
| edge | 11.268 GHz, FWHM 0.228 GHz, Q = 49 | 11.25 GHz |
| bulk-mode profile | diagonal, uniform phase | same |
| edge-mode profile | corners, π phase jump | same |

The peak frequencies come from Lorentzian fits; the paper quotes the FFT bin (Δf = 0.05 GHz).

## Part 2: dynamic susceptibility of nanopillars

[`dao_nanopillars/`](dao_nanopillars) reproduces Dao *et al.*, Nanotechnology **15**, S634 (2004). It computes χ″ = Im[M(ω)/H(ω)]
in absolute units for Co and Py pillars and Co spheroids and compares the resonances with Kittel's formula. Every point
agrees with the paper within 0.3 GHz. It also shows why a pulse along a single axis gives a positive χ″, and how
to Fourier-transform a pulse that starts with a jump.

## Try next

* Plot `m_x` or `m_z` instead of `m_y` (`comp` in `mode_map`). Different components weight the modes differently.
* Halve the ringdown (`run(10e-9)`). The lines broaden, because Δf = 0.1 GHz.
* Change `ext_ModeMaps(m, 0.5e9, 20e9, 0.05e9)` to `ext_ModeMaps(m, 8e9, 12e9, 0.01e9)` for a fine grid around
  the two modes.
* Replace the field step by a sinc pulse. Tutorial 02 does this for a skyrmion.

## Expected figures

**`spectrum.png`**: power spectrum of m_y with the two methods of the paper; the grey lines are the reference
frequencies.

![spectrum](figures/spectrum.png)

**`profiles.png`**: amplitude (top) and phase (bottom) of m_y at the bulk and edge resonances.

![profiles](figures/profiles.png)
