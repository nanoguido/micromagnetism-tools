# 02 · The dynamic susceptibility of magnetic nanopillars

> **Physics you need:** [1 · Magnetization, energy and the LLG equation](../theory/1_magnetization_energy_llg.md)
> (eigenmodes, Kittel's formula) and [2 · FMR, Fourier transforms and the susceptibility](../theory/2_fmr_fourier_susceptibility.md)
> (χ′ and χ″, pulses, the discrete Fourier transform).
>
> **You will learn:** to compute the susceptibility χ″(f) that an FMR experiment measures, in absolute units; to
> recognise two kinds of modes (at the ends and in the middle of a pillar); to compare a simulation with an analytic
> formula; and why χ″ must be positive.
>
> **Reference:** N. Dao, I. Dumitru, L. Spinu, S. L. Whittenburg, M. J. Donahue, J. C. Lodder, *Dynamic
> susceptibility of nanopillars*, Nanotechnology **15**, S634 (2004).
>
> **Cost:** 19 runs of ~30 s on one GPU.

## The physical system

Arrays of magnetic nanowires and nanopillars are grown in porous templates and studied by FMR. Here we take one
pillar: a cylinder 50 nm wide and 100 to 1000 nm high. Its **aspect ratio** is height / diameter, from 2 to 20.

Two materials:

| | $`M_s`$ (kA/m) | $`A`$ (pJ/m) | anisotropy $`K_u`$ along the axis | character |
|---|---|---|---|---|
| cobalt (Co) | 1400 | 30 | +450 kJ/m³ (easy axis) | hard magnet, strong anisotropy |
| permalloy (Py, Ni₈₀Fe₂₀) | 860 | 13 | −0.5 kJ/m³ (negligible) | soft magnet, shape decides |

Both pillars are magnetized along their long axis $`z`$. For permalloy only the shape keeps it there: a long object
prefers to be magnetized along its length, because the magnetic "charges" on its ends are then small (chapter 1.2,
demagnetizing energy).

## What we expect: Kittel's formula

If the pillar were an ellipsoid, the whole magnetization would precess in phase. Chapter 1.5 gives its frequency. For
a body of revolution ($`N_x = N_y`$) magnetized along $`z`$ with no applied field, it reduces to

```math
f_{\rm Kittel} = \frac{\gamma\mu_0}{2\pi}\Big[ H_K + (N_x - N_z)\, M_s \Big],
\qquad H_K = \frac{2K_u}{\mu_0 M_s},
\qquad N_x = \frac{1 - N_z}{2} .
```

The demagnetizing factor along the axis of a prolate spheroid with aspect ratio $`q`$ is

```math
N_z = \frac{1}{q^2 - 1}\left[\frac{q}{\sqrt{q^2-1}}\ \ln\!\big(q + \sqrt{q^2-1}\big) - 1\right] .
```

A sphere has $`N_z = 1/3`$ and the shape term vanishes. An infinitely long cylinder has $`N_z = 0`$ and the shape adds
$`M_s/2`$ to the field. So **the longer the pillar, the higher the frequency**, up to 42.1 GHz for Co and 14.8 GHz for
Py.

A cylinder is not an ellipsoid. Near its flat ends the magnetization fans out (a "flower" state), and there the
internal field is weaker. We therefore expect a second kind of mode, localized at the ends, at lower frequency.

## The numerical experiment

Each run ([`make_inputs.py`](make_inputs.py) writes them):
1. **Relaxation.** Start from the magnetization along $`z`$ and let it settle with a large damping ($`\alpha = 0.5`$)
   until the torque is below $`10^{-5}`$ T.
2. **Kick.** Apply the pulse of the paper, $`h(t) = 1000\,e^{-t/\tau}`$ A/m with $`\tau = 1`$ ns, along $`x`$,
   perpendicular to the axis.
3. **Ringdown.** Record $`\langle m_x\rangle(t)`$ every 5 ps for 10 ns, with the damping of the paper
   ($`\alpha = 0.015`$).
4. **Susceptibility.** [`check.py`](check.py) computes

   ```math
   \chi_{xx}(f) = \frac{M_s\,\tilde{m}_x(f)}{\tilde{h}(f)}
   ```

   and finds the peaks of $`\chi''_{xx}`$.

The cells are cubes of 5 nm, as in the paper. We also simulate cobalt **spheroids**, for which Kittel's formula is
exact in the continuum. They test the method itself.

```bash
python make_inputs.py -o inputs                  # 19 inputs: 12 pillars, 7 spheroids
for f in inputs/*.mx3; do mumax3 $f; done         # or run/submit.sh on the cluster
python check.py inputs/*.out -o figures          # figures, results.csv and PASS/FAIL
```

## Results

### Two modes per pillar

![χ″ of Co and Py pillars](figures/chi_pillars.png)

*Imaginary part of the susceptibility of Co (left) and Py (right) pillars with aspect ratio 3 (blue) and 6 (red),
as in Figs. 2 and 3 of the paper.*

* **The end mode** is the low-frequency peak: ~17.5 GHz for Co, ~2.3 GHz for Py. It lives in the two end regions
  where the magnetization fans out. Its frequency hardly depends on the length, because the ends look the same in
  a short and in a long pillar. Its weight decreases as the pillar grows, because the ends become a smaller fraction
  of the volume.
* **The central mode** is the high-frequency peak. It lives in the uniform middle part and behaves like Kittel's
  uniform precession. It grows with the length.
* The small peaks just below the central mode are standing spin waves along the pillar, discussed in the paper.
* **χ″ is positive everywhere.** The field acts along $`x`$ only and we measure $`m_x`$: this is a diagonal
  component, which can only absorb (chapter 2.3).

### The central mode follows Kittel for long pillars

![Central mode vs aspect ratio](figures/peak_vs_AS.png)

*Frequency of the central mode vs aspect ratio. Squares and circles: this simulation; crosses: Dao et al.; line:
Kittel's formula for a spheroid with the same aspect ratio.*

Short pillars lie *above* the spheroid curve. The middle of a cylinder has a smaller demagnetizing factor $`N_z`$ than
a spheroid of the same aspect ratio, so its internal field is stronger. The two curves meet for aspect ratios above
~10, where the middle of the pillar is effectively infinitely long.

### Spheroids: a test of the method

![Co spheroids vs Kittel](figures/spheroids.png)

The simulated spheroids lie 1–2 % below Kittel's formula. The paper finds the same offset (29.1 vs 29.8 GHz at
aspect ratio 2). Its origin is numerical: cubic cells turn the smooth surface into a staircase, and the
staircase changes the demagnetizing field near the surface. Smaller cells reduce the offset (29.5 GHz at 2.5 nm in the
paper).

### Comparison with the paper

Central mode in GHz. The Dao values are from the text (aspect ratio 20 and spheroid 2) or read from their Figs. 4
and 6 by eye (±0.3 GHz).

| aspect ratio | Co pillar | Dao | Py pillar | Dao | Co spheroid | Dao | Kittel (Co) |
|---|---|---|---|---|---|---|---|
| 1 | – | – | – | – | 18.02 | 18.0 | 17.99 |
| 2 | 34.14 | 34.1 | 9.82 | 9.8 | 29.14 | 29.1 | 29.79 |
| 3 | 37.21 | 37.1 | 11.76 | 11.8 | 33.87 | 34.0 | 34.59 |
| 4 | 38.88 | 38.9 | 12.77 | 12.8 | 36.30 | 36.2 | 37.04 |
| 6 | 40.48 | 40.4 | 13.75 | 13.8 | 38.77 | 38.9 | 39.42 |
| 10 | 41.59 | 41.5 | 14.44 | 14.5 | 40.61 | 40.5 | 41.12 |
| 20 | 42.18 | 42.2 | 14.82 | 14.8 | 41.76 | 41.5 | 42.12 |

`check.py` ends with **PASS** if the spheroids are within 3 % of Kittel and the three values quoted in the text
of the paper are within 3 %. Every point agrees with Dao *et al.* within 0.3 GHz.

## A numerical detail worth knowing

The pulse of the paper jumps from 0 to 1000 A/m at $`t = 0`$. The discrete Fourier transform of a jump is only right
if the first sample gets half weight (trapezoidal rule). Without this, the computed $`\tilde{h}(f)`$ has a phase error
of about $`\omega\Delta t/2`$, 0.6 rad at 40 GHz. It mixes $`\chi'`$ into $`\chi''`$, shifts the peaks by ~1 % and
creates a negative dip above each peak. `check.py` applies the correction. The sinc pulse of the other tutorials
starts smoothly at zero and does not have this problem (chapter 2.5).

## Try next

* Repeat the spheroid with aspect ratio 2 using 2.5 nm cells and check that the offset from Kittel shrinks.
* Add `ext_ModeMaps(m, 15e9, 45e9, 0.25e9)` before the ringdown (see [tutorial 01](../01_fmr_standard_problem)) and
  look at where the end mode and the central mode live.
* Apply a static field along $`z`$: both modes should shift by $`\gamma\mu_0 H/2\pi`$ (35 MHz per kA/m).
