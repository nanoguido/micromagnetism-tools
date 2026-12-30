# A3 · Non-reciprocal spin waves from interfacial DMI

**Goal:** check that the interfacial Dzyaloshinskii–Moriya interaction (DMI) of mumax3 gives the linear frequency
shift between counter-propagating Damon–Eshbach waves predicted by Moon et al. (2013), Δf = f(k) − f(−k) ∝ D k, for
several values of D. This is how D is measured with Brillouin light scattering in Pt/Co-type films.

## Physics and reference

J.-H. Moon, S.-M. Seo, K.-J. Lee, K.-W. Kim, J. Ryu, H.-W. Lee, R. D. McMichael and M. D. Stiles, Phys. Rev. B **88**,
184404 (2013), arXiv:1308.3341. For M in the film plane and k ⟂ M, the DMI adds a term linear in k to the dispersion
(their Eq. (12)): ω/(γμ₀) = √(…) + p D* k with D* = 2D/(μ₀M_s), p = ±1 the direction of M. The square root (the
D = 0 dispersion) is even in k, so

Δf = f(k) − f(−k) = γμ₀D*|k|/π = 2γD|k|/(πM_s)     (their Eq. (21)).

Their example (M_s = 800 kA/m, γ = 1.76×10¹¹ rad/(s T), 2π/k = 1 µm, D = 1 mJ/m²) gives Δf ≈ 880 MHz. This value is
reproduced in `tests/test_dispersion.py`.

* **Discretization.** mumax3 evaluates ∂m/∂x of the DMI with central differences, so the shift on the grid is
  2γD sin(k dx)/(dx πM_s): 1.0 % below the continuum value at k = 0.12 rad/nm for dx = 2 nm.
  `moon_dmi_shift(k, D, Ms, dx=dx)` in `mmfmr.dispersion` includes this correction.
* **Dipolar part.** For a film with a uniform profile through the thickness (here one 1 nm cell), the dipolar field is
  reciprocal, so the DMI term is the only source of Δf. For thicker films, surface-mode non-reciprocity would add to it.
  The reciprocal part f̄ = [f(k) + f(−k)]/2 is compared with the D = 0 film dispersion of benchmark A2
  (`kalinikos_slavin`, φ = 90°, d = 1 nm, finite-difference exchange).
* **Sign.** Moon et al. write E_DM = −D ŷ·(m × ∂ₓm) with ŷ their film normal and M ∥ ẑ. Rewritten in mumax3's axes
  (normal ẑ, M ∥ ŷ) this is −D (m_z∂ₓm_x − m_x∂ₓm_z), i.e. minus mumax3's interfacial energy
  D_ind (m_z∂ₓm_x − m_x∂ₓm_z). So D_ind = −D_Moon, and for M ∥ +ŷ (p = +1) Eq. (12) predicts that Δf has the
  sign of −D_ind. With our sign convention (a wave cos(kx − ωt) at +k), that is what the runs give.

## Simulation (`input.mx3`)

The parameters of Moon et al.'s "large k" simulations: M_s = 800 kA/m, A = 13 pJ/m, d = 1 nm, μ₀H = 0.1 T in plane,
2 nm cells, and D = 0, 0.5, 1.0, 1.5 and −1.0 mJ/m² (they used 0 and 1.5). These are Pt/Co-like values of D for a
1 nm film. Changes from their setup:

* α = 0.001 instead of 0.01. This narrows the lines; the dispersion does not depend on α.
* Full dipolar interaction. Their large-k runs kept only the local demagnetizing field.
* Instead of a continuous-wave antenna at one frequency, a broadband sinc pulse along z (f_c = 60 GHz) on one column of
  cells, in an infinite film. The film is periodic along x (1024 × 2 nm) and along y (one 20 nm cell, 128 images).
  `ext_ModeMaps` with a spatial FFT then gives the whole f(k), for k > 0 and k < 0, from one run.

Each run takes 5–10 minutes on one GPU (5 ns of dynamics). `run_all.sh` writes one input per D (`generated/`) and
submits it.

## Run

```bash
MM_LANE=7 ./run_all.sh --build <build> --time 00:40:00         # on the cluster
python3 check.py <run D0p0>/input.out <run D0p5>/input.out ... -o results
```

## Result

`check.py` takes the ridge f(k) for 2Δk ≤ |k| ≤ 0.12 rad/nm and computes Δf(k) = f(k) − f(−k). It fits the least-squares
scale factor R = Σ Δf_sim Δf_th / Σ Δf_th², with Δf_th from Eq. (21) with the finite-difference k.
Criteria: ||R| − 1| ≤ 2 % for D ≠ 0; max |Δf| ≤ 50 MHz for D = 0; reciprocal part within 2 % of KS; the sign of R flips
with the sign of D.

Runs `20261230-1623xx_A3_dmi_D{0p0,0p5,1p0,1p5,m1p0}_1a974587` (build
`20261228-173701_curvilinear-fmr_1a974587_cuda12.9_cc75`), 38 k points each:

| D_ind (mJ/m²) | Δf at k = 0.1197 rad/nm, mumax3 | Eq. (21), FD k | Eq. (21), continuum | R (FD k) | R (continuum) | max \|Δf_sim\| − \|Δf_th\| | reciprocal part vs KS | result |
|---|---|---|---|---|---|---|---|---|
| −1.0 | +16.597 GHz | −16.594 GHz | −16.753 GHz | −1.0000 | −0.9942 | 57 MHz | 0.22 % | PASS |
| 0 | 0.000 GHz (max \|Δf\| < 1 kHz) | 0 | 0 | — | — | — | 0.31 % | PASS |
| +0.5 | −8.291 GHz | +8.297 GHz | +8.377 GHz | −0.9994 | −0.9935 | 56 MHz | 0.22 % | PASS |
| +1.0 | −16.597 GHz | +16.594 GHz | +16.753 GHz | −1.0000 | −0.9942 | 57 MHz | 0.22 % | PASS |
| +1.5 | −24.887 GHz | +24.890 GHz | +25.130 GHz | −0.9998 | −0.9940 | 58 MHz | 0.24 % | PASS |

**PASS.** The slope of Δf(k) agrees with Eq. (21) to better than 0.1 % once the central-difference wavevector is used.
It is 0.6 % below the continuum formula, as expected for dx = 2 nm. The fitted slopes are 69.0, 138.9 and
208.1 MHz per rad/µm for D = 0.5, 1.0 and 1.5 mJ/m², against 70.0, 140.0 and 210.0 for the continuum. R ≈ −1 for
every D, i.e. Δf = −2γD_ind k/(πM_s). This is Moon's sign once their D is converted to mumax3's (D_ind = −D_Moon, see
above). The largest pointwise deviations (≈ 57 MHz) are at the largest k, where the lines are broadest. They are well
below the 0.2 GHz frequency grid of the maps.

![non-reciprocity](figures/nonreciprocity_A3.png)

Left/centre: |A(k, f)|² for D = 0 and D = 1.5 mJ/m² with the analytic curve (KS + Eq. (21)). Right: Δf(k) for all
runs (symbols) and Eq. (21) (lines).

## What it validates

* The sign and magnitude of mumax3's interfacial DMI in the dynamics, against an analytic result, to 0.1 %. This
  needs the central-difference correction; the continuum formula differs from the simulation by about 0.6 %.
* That `mmfmr.dispersion` keeps the sign of k, which is needed for any non-reciprocity study (DMI, Damon–Eshbach
  surface modes, and curvature-induced non-reciprocity in tubes).
