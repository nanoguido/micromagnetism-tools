# 01 · Part 2: dynamic susceptibility of nanopillars (Dao et al. 2004)

**Goal:** compute the dynamic susceptibility χ″(f) = Im[M(ω)/H(ω)] in absolute units, with a pulse along a single
axis, identify the resonances, and compare them with Kittel's formula. This is the definition that the curved
tubes of tutorials 06–07 use.

**Publication:** N. Dao, I. Dumitru, L. Spinu, S. L. Whittenburg, M. J. Donahue, J. C. Lodder,
*Dynamic susceptibility of nanopillars*, Nanotechnology **15**, S634 (2004).

## Physics

Cylinders of cobalt and permalloy are 50 nm wide and 100–1000 nm high, so the aspect ratio AS = height/diameter
goes from 2 to 20. They are magnetized along their long axis z. A small field pulse H(t) = 1000 e^{−10⁹ t} A/m
along x tilts the magnetization, which then rings down. Two kinds of modes appear:
* **the end mode** (low frequency: ~17.5 GHz for Co, ~2.3 GHz for Py). It lives in the "flower" regions at the
  two ends, where the demagnetizing field opposes the alignment. Its weight decreases as the pillar gets longer;
* **the central mode** (high frequency). It belongs to the quasi-uniform middle part and follows Kittel's
  formula for a prolate spheroid, with the anisotropy field 2K₁/(μ₀Mₛ) as H₀:

  f = γ₀/(2π) [H₀ + (N_x − N_z) Mₛ],  N_x = (1 − N_z)/2,

  N_z = [q/√(q²−1) · ln(q + √(q²−1)) − 1]/(q² − 1),  q = c/a.

  It reaches γ₀(H₀ + Mₛ/2)/(2π) for an infinite cylinder: 42.1 GHz for Co and 14.8 GHz for Py.

Parameters (as in the paper):

| | Mₛ (A/m) | A (pJ/m) | K₁ (J/m³) along z | cells | α |
|---|---|---|---|---|---|
| Co | 1.4×10⁶ | 30 | +4.5×10⁵ (easy axis) | 5 nm cubes | 0.015 |
| Py | 8.6×10⁵ | 13 | −500 (hard axis) | 5 nm cubes | 0.015 |

The paper also simulates cobalt **spheroids** (AS = 1–20), for which Kittel's formula is exact in the continuum.

## Run

```bash
python make_inputs.py -o inputs            # 19 inputs: 12 pillars, 7 spheroids
for f in inputs/*.mx3; do submit.sh $f dao_$(basename $f .mx3); done   # ~30 s each on an RTX 2080 Ti
python check.py <run dirs> -o figures      # figures, results.csv, PASS/FAIL
```

Each input relaxes with α = 0.5 until MaxTorque < 10⁻⁵ T. It then applies the pulse with α = 0.015 for 10 ns and
writes ⟨m_x⟩ every 5 ps. `check.py` computes χ = Mₛ m̃_x(ω)/H̃(ω) from the table.

## What to look at

* **χ″ is positive and in absolute units.** The pulse acts along x only and the response is m_x, so χ_xx is a
  diagonal component of the susceptibility tensor and absorbs energy: Im χ ≥ 0. A pulse along several axes would
  mix in the off-diagonal (gyrotropic) components, whose imaginary part is dispersive and becomes negative above
  each resonance.
* **A pulse that jumps at t = 0 needs care.** The discrete Fourier transform of a step is only correct with the
  trapezoidal rule, i.e. half of the first sample. Without it, the step adds a phase error of about ω·dt/2
  (0.6 rad at 40 GHz with dt = 5 ps). That error mixes Re χ into Im χ: it shifts the peaks by ~1 % and creates a
  negative dip above them. `check.py` does this correctly. The sinc pulses of the other tutorials start smoothly
  and do not have this problem.
* **Two modes and their weights.** In Figs. 2–3 the high-frequency peak grows relative to the low-frequency one
  as AS increases: the ends keep their size, the middle grows. The small peaks just below the central mode are
  the fine structure that the paper discusses.
* **Kittel works for the middle of long pillars.** The pillars lie *above* the spheroid curve at small AS, because
  the middle of a cylinder has a smaller axial demagnetizing factor than a spheroid of the same AS. The two meet for AS ≳ 10.
* **Spheroids and the staircase.** The simulated spheroids lie 1–2 % below Kittel. The paper finds the same
  constant offset (29.1 vs 29.8 GHz at AS = 2) and attributes it to the staircase surface of cubic cells.

## Comparison with the publication (`check.py`)

High-frequency peak in GHz. The Dao values come from the text (AS = 20, spheroid AS = 2) or are read from their
Figs. 4 and 6 by eye (about ±0.3 GHz).

| AS | Co pillar | Dao | Py pillar | Dao | Co spheroid | Dao | Kittel (Co) |
|---|---|---|---|---|---|---|---|
| 1 | – | – | – | – | 18.02 | 18.0 | 17.99 |
| 2 | 34.14 | 34.1 | 9.82 | 9.8 | 29.14 | 29.1 | 29.79 |
| 3 | 37.21 | 37.1 | 11.76 | 11.8 | 33.87 | 34.0 | 34.59 |
| 4 | 38.88 | 38.9 | 12.77 | 12.8 | 36.30 | 36.2 | 37.04 |
| 6 | 40.48 | 40.4 | 13.75 | 13.8 | 38.77 | 38.9 | 39.42 |
| 10 | 41.59 | 41.5 | 14.44 | 14.5 | 40.61 | 40.5 | 41.12 |
| 20 | 42.18 | 42.2 | 14.82 | 14.8 | 41.76 | 41.5 | 42.12 |

PASS criteria (fixed before the runs): spheroids within 3 % of Kittel for AS ≥ 2, and the three values quoted in the
text of the paper within 3 %. Result: **PASS**. Every point agrees with Dao et al. within 0.3 GHz, and the spheroids
are 0.8–2.2 % below Kittel.

## Figures

| | |
|---|---|
| ![](figures/chi_pillars.png) | Im χ of Co and Py pillars, AS = 3 and 6 (the paper's Figs. 2 and 3) |
| ![](figures/peak_vs_AS.png) | high-frequency peak vs AS, pillars, with Kittel's spheroid (Fig. 4) |
| ![](figures/spheroids.png) | Co spheroids vs Kittel (Fig. 6) |

## Try next

* Repeat the AS = 2 spheroid with 2.5 nm cells and check that the offset from Kittel shrinks: the paper finds
  29.5 GHz.
* Use `ext_ModeMaps` (part 1 of this tutorial) to map the end mode and the central mode.
* Add a static field along z and check that both modes shift by γ₀H/(2π).
