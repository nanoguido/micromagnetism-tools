# 03 · Skyrmion modes in a flat film

> **Physics you need:** [2 · FMR, Fourier transforms and the susceptibility](../theory/2_fmr_fourier_susceptibility.md) and [3 · Skyrmions and their modes](../theory/3_skyrmions_and_modes.md).
>
> **You will learn:** what a skyrmion is, how a sinc pulse excites all its modes at once, and how to tell the modes of the skyrmion from the mode of the film around it.
>
> **Reference:** M. Mochizuki, Phys. Rev. Lett. **108**, 017601 (2012); J.-V. Kim *et al.*, Phys. Rev. B **90**, 064410 (2014).
>
> **Cost:** two runs on a GPU, ~3 min (uniform film) and ~35 min (skyrmion).

**Goal:** relax a Néel skyrmion in a flat film, excite it with a short field pulse, and read its resonances from the
dynamic susceptibility $`\chi''(f)`$. Tell apart the modes of the skyrmion from the mode of the uniform background.

**What it adds to tutorial 01.** Tutorial 01 had a uniform state and a field step. Here there is a skyrmion, and the
excitation is a sinc pulse, which excites every mode below its cut-off with the same strength. Instead of a power
spectrum we compute the susceptibility (chapter 2.2)

```math
\chi(f) = \mu_0 M_s\,\frac{\tilde m(f)}{\tilde b(f)} ,
```

whose imaginary part $`\chi''`$ is the absorption that an FMR or broadband experiment measures.

## Physics

A skyrmion in a perpendicular film has a few modes localized on it, below the frequency of the uniform background
(Mochizuki 2012; Kim *et al.* 2014; Lin *et al.* 2014):

* the **breathing mode** (azimuthal number $`n = 0`$): the radius oscillates. A field along $`z`$ (along the background
  magnetization) excites it, so it shows up in $`\chi_{zz}`$.
* the **gyration modes** ($`n = \pm 1`$, clockwise and counter-clockwise): the skyrmion moves around its centre. A field in
  the plane excites them, in $`\chi_{xx}`$.
* the **uniform mode of the film** (Kittel): the whole film precesses at

  ```math
  f_K = \frac{\gamma}{2\pi}\,\mu_0 H_{k,\rm eff}, \qquad \mu_0 H_{k,\rm eff} = \frac{2K_u}{M_s} - \mu_0 M_s .
  ```

  With this material $`\mu_0 H_{k,\rm eff}`$ = 0.5 T, so $`f_K`$ = 14.0 GHz. An in-plane field excites it,
  and since it involves the whole film it dominates $`\chi_{xx}`$.

To know which peak belongs to the skyrmion, we run the same film twice: with a skyrmion (`skyrmion.mx3`) and uniform
(`uniform.mx3`). Peaks that appear only with the skyrmion are skyrmion modes.

**Material:** the Pt/Co/Ta multilayer of Woo *et al.*, Nat. Mater. **15**, 501 (2016), as an effective medium (every
parameter scaled by the magnetic fraction 0.9/7.9), 10 nm thick, with the full dipolar interaction, zero field.

## Run

```bash
cd tutorials/03_flat_skyrmion_modes
mumax3 uniform.mx3          # about 3 minutes
mumax3 skyrmion.mx3         # about 35 minutes on an RTX 2080 Ti
python check.py --skyrmion skyrmion.out --uniform uniform.out -o results
```

The tables only contain $`\langle\mathbf{m}\rangle(t)`$. `check.py` rebuilds the sinc pulse from its parameters
(chapter 2.5), resamples the table onto exactly 5 ps and divides the Fourier transforms. The same is available
from the command line:

```bash
PYTHONPATH=../../tools python -m mmfmr spectrum skyrmion.out --m mz \
    --pulse sinc:fc=40e9,t0=75e-12,b=2e-3 --dt 5 --subtract linear
```

## What to look at

* **$`\chi''_{zz}`$ (top of `spectra.png`):** a single peak, the breathing mode, at 3.20 GHz, far below the Kittel gap. The uniform
  film gives nothing here: a field parallel to m exerts no torque.
* **$`\chi''_{xx}`$ (bottom):** the large peak at 14.05 GHz is the same with and without the skyrmion: it is the Kittel mode of the
  background, not a skyrmion mode. The skyrmion only adds a small shoulder at ~12.1 GHz (its n = +1 gyration mode);
  tutorial 04 identifies it with the mode maps.
* **The pulse:** a sinc with $`f_c`$ = 40 GHz has a flat spectrum up to 40 GHz, so every mode below it is excited equally
  and χ is defined everywhere in that band. A Gaussian pulse would be just as good; a field step (tutorial 01) excites
  low frequencies much more than high ones.
* **The baseline:** `--subtract linear` (in `check.py`, `subtract="linear"`) removes the tiny difference between m at
  t = 0 and at the end of the run. With `first`, that step adds a comb of false peaks below 2 GHz.
* **The time step:** mumax3 writes each table row at the first solver step after every 5 ps, so the raw times jitter by
  about ±1 %. They are interpolated onto exactly 5 ps before the FFT (`dt=5e-12`); the peaks do not move.

## Comparison (`check.py`)

| quantity | this tutorial | reference |
|---|---|---|
| uniform film, in-plane mode | 14.07 GHz | Kittel, (γ/2π)·0.5 T = 14.00 GHz |
| skyrmion radius (m_z < 0) | 12.4 nm | — |
| breathing mode ($`\chi''_{zz}`$) | 3.20 GHz, FWHM 0.26 GHz | below the Kittel gap |
| in-plane, with skyrmion ($`\chi''_{xx}`$) | 14.05 GHz + shoulder at ~12.1 GHz | 14.05 GHz is the background |

`check.py` passes when the uniform film is within 0.15 GHz (about one frequency bin) of the Kittel value and the
skyrmion's main out-of-plane mode lies below the gap. The frequency resolution is 1/(8 ns) = 0.125 GHz.

Checks we did on this setup (inputs in `inputs/multilayer/verification/`): with a 1 mT pulse instead of 2 mT the peaks
are at 3.199 and 14.050 GHz, against 3.198 and 14.050 GHz, so the response is linear.

## Try next

* Halve the pulse (`b := 1e-3`): the frequencies must not change. If they do, the pulse is too strong.
* Replace `Dind` by `Dbulk` (a Bloch skyrmion). Careful: the bulk DMI also acts across the thickness and twists the
  magnetization near the top and bottom surfaces, which lowers the Kittel mode itself (to 11.4 GHz for D = 1.1 mJ/m²).
  Run `uniform.mx3` with `Dbulk` to see it.
* Halve the in-plane cell (`SetGridSize(512, 512, 10)`, `SetCellSize(1e-9, 1e-9, 1e-9)`) to check that the breathing
  frequency is converged.
* Apply a field along +z: the skyrmion shrinks and the breathing frequency rises.

## Expected figures

**`skyrmion.png`**: the relaxed skyrmion, $`m_z`$ in the middle layer, and its profile through the centre.

![skyrmion](figures/skyrmion.png)

**`spectra.png`**: $`\chi''_{zz}`$ and $`\chi''_{xx}`$ with the skyrmion (red) and for the uniform film (grey, dashed). The dotted line is
the Kittel frequency.

![spectra](figures/spectra.png)
