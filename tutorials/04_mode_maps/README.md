# 04 · Mode maps around a skyrmion

> **Physics you need:** [2.6 · Mode maps](../theory/2_fmr_fourier_susceptibility.md#26-susceptibility-power-spectrum-and-mode-maps) and [3.4 · The modes of a skyrmion](../theory/3_skyrmions_and_modes.md#34-the-modes-of-a-skyrmion).
>
> **You will learn:** to see *where* each mode lives and *how* it moves: amplitude and phase in every cell, the azimuthal number n, and whether a mode is localized on the skyrmion.
>
> **Reference:** M. Mochizuki, Phys. Rev. Lett. **108**, 017601 (2012).
>
> **Cost:** one run of ~40 min on a GPU.

**Goal:** see *where* each mode of tutorial 03 lives and *how* it moves: its amplitude and phase in every cell, its
azimuthal number n, and whether it is localized on the skyrmion or spread over the film.

**What it adds to tutorial 03.** Tutorial 03 gave the spectrum of the spatial average ⟨m⟩(t). Here the same run also
writes, with `ext_ModeMaps`, the complex Fourier amplitude of δm in every cell at every frequency. This replaces the
usual workflow (save thousands of snapshots, convert OVF to numpy, FFT per cell, write VTK) with one line in the input
and a few seconds of analysis.

## Physics

The modes of a skyrmion are classified by how the deviation $`\delta m_z`$ turns around its centre
(chapter 3.4):

```math
\delta m_z(r, \theta, t) \propto \cos(\omega t - n\theta) .
```


* $`n = 0`$, **breathing**: the whole wall moves in and out together; the phase is the same all around.
* $`n = \pm 1`$, **gyration**: the deformation turns around the skyrmion; the phase winds once around the centre. For an
  isolated skyrmion in an infinite film one of the two (the gyrotropic or translational mode) is at zero frequency: it
  is just a shift of the skyrmion, which costs no energy. The other one is at high frequency, below the Kittel gap.
* $`|n| \ge 2`$, **elliptical, triangular... deformations**: they appear for larger skyrmions, close to their elliptic
  instability.

**Convention.** `ext_ModeMaps` stores

```math
A(\mathbf{r}, f) = \frac{2}{T}\int \delta\mathbf{m}(\mathbf{r}, t)\, e^{-i\omega(t - t_0)}\, dt ,
```

so a signal $`a\cos(\omega t + \phi)`$ gives $`A = a\,e^{i\phi}`$. A pattern $`\cos(\omega t - n\theta)`$ turns
counter-clockwise (seen from $`+z`$) for $`n > 0`$ and gives $`A \propto e^{-in\theta}`$, so we project on $`e^{+in\theta}`$:

```math
c_n = \big\langle A(\theta)\, e^{in\theta} \big\rangle_\theta ,
```

averaged on rings between 0.5 and 1.5 skyrmion radii.

## Run

```bash
cd tutorials/04_mode_maps
mumax3 input.mx3                        # about 40 minutes; writes 240 OVF files (1.8 GB)
python check.py input.out -o results     # about 40 s
```

`input.mx3` is `skyrmion.mx3` of tutorial 03 with two extra lines:

```go
ext_ModeMaps(m, 0.2e9, 24e9, 0.2e9)     // before run(): accumulate A(r, f) at 0.2, 0.4, ..., 24 GHz
ext_SaveModeMaps()                      // after run(): modemap_f<f>GHz_re.ovf and _im.ovf
```

The cost is one complex multiply-add per cell and frequency at every solver step (on the GPU), and 2 × 120 OVF files
at the end. To save disk, ask only for the band you need, e.g. `ext_ModeMaps(m, 2e9, 16e9, 0.2e9)`.

## What to look at

* **`localization.png`.** The power of A on the skyrmion (r < 2 r_sk, red) and far from it (r > 5 r_sk, grey). The
  breathing mode at 3.2 GHz is 16 000 times stronger on the skyrmion than in the background, and the 12.0 GHz mode
  180 times: both are skyrmion modes. The Kittel mode at 14 GHz (dotted line) is the only peak of the background.
* **`n_spectrum.png`.** Each mode is a pure azimuthal number: n = 0 at 3.2 GHz and n = +1 at 12.0 GHz, each with more
  than 99.9 % of the weight. Nothing appears at negative n: the n = −1 mode is the gyrotropic one, at zero frequency here.
* **`maps.png`.** Top: the amplitude |A_z| is a ring on the skyrmion wall (white circle) for both modes. Bottom: the
  phase. For the breathing mode it is the same everywhere; for the 12.0 GHz mode it winds once, counter-clockwise, which
  is what n = +1 means.
* **Why the 12 GHz mode is weak in $`\chi_{xx}`$ (tutorial 03).** A field in the plane couples to the n = ±1 modes only through
  the skyrmion, which occupies a tiny part of the 512 nm film, while the Kittel mode involves every cell. The mode maps
  see it clearly because they look at each cell separately.

## Comparison (`check.py`)

| mode | f (GHz) | dominant n | weight of n | power on the skyrmion / background |
|---|---|---|---|---|
| breathing | 3.2 | 0 | 1.00 | 16 125 |
| gyration (CCW) | 12.0 | +1 | 1.00 | 179 |
| Kittel (background) | 14.0 | — | — | < 1 |

The frequency grid of the maps is 0.2 GHz (the step of `ext_ModeMaps`); the peaks agree with the $`\chi''`$ peaks of tutorial
03 (3.20 and ~12.1 GHz).

## Try next

* Increase the DMI (e.g. `D0 := 1.5e-3`): the skyrmion grows; look in `n_spectrum.png` for |n| = 2 modes coming down
  below the gap as it approaches its elliptic instability.
* Look at the in-plane components (`A[..., 0]`, `A[..., 1]`) of each mode, projected on the radial and azimuthal
  directions: which one carries the breathing mode of a Néel skyrmion?
* Compare with the mode maps of tutorial 01: there the modes are standing waves of the square, here rotating patterns
  around a point.
* Export a map to ParaView (tutorial 09) to see it on the whole film.

## Expected figures

**`localization.png`**: power of the mode maps on and away from the skyrmion.

![localization](figures/localization.png)

**`n_spectrum.png`**: weight of each azimuthal number n against frequency (log scale).

![n spectrum](figures/n_spectrum.png)

**`maps.png`**: amplitude and phase of $`\delta m_z`$ for the two skyrmion modes.

![maps](figures/maps.png)
