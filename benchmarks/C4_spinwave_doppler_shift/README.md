# C4 · Current-induced spin-wave Doppler shift

**Goal:** reproduce the linear, current-induced Doppler shift of propagating spin waves in a permalloy film driven by
the Zhang–Li (adiabatic) spin-transfer torque: δf = −u k/2π with u = μ_B P J/(|e| M_s).

## Physics and reference

A spin-polarized current flowing along a ferromagnetic metal carries angular momentum along the propagation direction
of a spin wave; to first order the adiabatic spin-transfer torque adds (**u**·∇)**m** to the Landau–Lifshitz equation,
i.e. it translates the precession pattern, and ω(k) → ω(k) − **u**·**k**. In mumax3 J is the electrical current, so
the drift velocity of the magnetization points along the electron flow (−J): waves travelling with the electrons
(k ∥ −J) shift up.

* V. Vlaminck and M. Bailleul, "Current-induced spin-wave Doppler shift", Science **322**, 410 (2008) (paywalled, not
  downloaded): first measurement, permalloy strips, propagating spin-wave spectroscopy.
* M. Haidar, M. Bailleul, M. Kostylev and Y. Lao, "Non-reciprocal Oersted field contribution to the current-induced frequency shift of magnetostatic surface waves", arXiv:1311.0676,
  `Referencias/descargadas_claude/Haidar_2013_Oersted_current_induced_shift_MSSW_arXiv1311.0676.pdf`. Their Eq. (1)
  gives the Doppler shift used here, Δf_Dop = −(μ_B/(2π|e|))(P/M_s) J k, and they measure P = 0.52 ± 0.02 in a 10 nm
  permalloy film (wave vectors 1.4–7.8 µm⁻¹), where δf_odd is linear in k as expected. For 40 nm films they find that
  the Oersted field of the current adds a non-reciprocal shift of opposite sign; mumax3 does not include the Oersted
  field, so the comparison is with the pure Doppler term (the right physics for the 10 nm film).

mumax3 writes the drift velocity as u = μ_B P J/(|e| M_s (1 + ξ²)) (cuda/zhangli2.cu). With ξ = α the current-induced
change of damping, ∝ (ξ − α), vanishes and the shift is exactly −u k/2π, also for large J.

## Simulation (`doppler_j{+1e12,-1e12,+2e12,-2e12}.mx3`)

The Damon–Eshbach geometry of benchmark A2 (`benchmarks/A2_thin_film_dispersion/de.mx3`), which is also the geometry
of the experiments (J ∥ k ⟂ M, all in plane): permalloy M_s = 800 kA/m, A = 13 pJ/m, d = 10 nm (4 cells of 2.5 nm),
μ₀H = 100 mT along y, periodic along x (2.56 µm, Δk = 2.45 rad/µm) and y, P = 0.52, α = ξ = 0.001. A sinc pulse on one
column of cells excites all k; `ext_ModeMaps` accumulates A(x, f) for 8 ns (0.125 GHz bins up to 40 GHz) with the
current on, J = ±1 and ±2 × 10¹² A/m² along x. The four files differ only in `Jx`.

The current densities are large compared with the experiment (≈ 10¹¹ A/m², for which Eq. (1) gives shifts of a few MHz at k ≈ 8 µm⁻¹),
because a micromagnetic run of 8 ns resolves ~10 MHz only with the help of the peak interpolation; the shift is linear
in J and k, so the slope is the same.

## Analysis (`check.py`)

For every run, the mode maps are Fourier transformed along x (`mmfmr.dispersion.dispersion_from_maps`, kernel e^{+ikx},
coherent average of the two middle layers, |A_x|² + |A_z|²), and `ridge` gives f(k) of the n = 0 branch for
|k| ≤ 0.15 rad/nm. The current-odd part δf(k) = [f_{+J}(k) − f_{−J}(k)]/2 removes any current-independent asymmetry
and the bias of the peak finder; a least-squares line through the origin gives u_sim = −2π dδf/dk. The current-even
part is compared with the Kalinikos–Slavin n = 0 mode (finite-difference exchange) as a sanity check of the branch.

```bash
for J in +1e12 -1e12 +2e12 -2e12; do ~/micromagnetism/run/submit.sh doppler_j$J.mx3 C4_doppler_j$J --build <build> --time 01:00:00; done
python check.py --p1 <+1e12>/input.out --m1 <-1e12>/input.out --p2 <+2e12>/input.out --m2 <-2e12>/input.out
```

PASS if |u_sim/u_ref − 1| ≤ 3 % for both current densities (straight fit in k; which also checks δf ∝ J). The fit
against the finite-difference wave vector sin(k dx)/dx is printed as well.

## Result

![Doppler shift](figures/doppler_shift.png)

`check.py` prints **PASS**.

| J (A/m²) | u_ref = μ_B P J/(e M_s) | u_sim (fit to k) | u_sim (fit to sin(k dx)/dx) | rms residual |
|---|---|---|---|---|
| 1 × 10¹² | 37.62 m/s | 37.20 m/s (−1.1 %) | 37.74 m/s (+0.3 %) | 9.9 MHz |
| 2 × 10¹² | 75.25 m/s | 74.02 m/s (−1.6 %) | 75.08 m/s (−0.2 %) | 11.1 MHz |

* δf(k) is linear in k over |k| ≤ 0.15 rad/nm (120 wave vectors, shifts up to ±1.75 GHz) and linear in J
  (u(2J)/u(J) = 1.990). The sign is that of Eq. (1) of Haidar *et al.*: δf < 0 for k ∥ +J (waves against the
  electron flow).
* The 1–2 % deficit of the straight fit is the central-difference gradient of the Zhang–Li kernel, (u·∇) → i u
  sin(k dx)/dx on the 2.5 nm grid (2.3 % at the largest k): fitted against sin(k dx)/dx the drift velocity agrees to
  0.3 %. Analysed like a measurement, the simulated shift gives P = 0.514 and 0.512 for the input P = 0.52.
* The current-even part of f(k) follows the Kalinikos–Slavin Damon–Eshbach mode to 0.84 %, as in benchmark A2.
* For the experiment's numbers (J ≈ 10¹¹ A/m², k = 7.8 µm⁻¹) the same coefficient gives |δf| = 4.7 MHz (we do not have
  the measured values of Vlaminck & Bailleul to compare with).

Fork: branch `tangent-current` of github.com/nanoguido/3, commit af2b3a51 (this benchmark uses only standard
mumax3 features plus `ext_ModeMaps`); build `20261230-164814_tangent-current_af2b3a51_cuda12.9_cc75`; runs (iffslurm)
`run/20261230-171944_C4_doppler_j+1e12_af2b3a51`, `run/20261230-164851_C4_doppler_j-1e12_af2b3a51`,
`run/20261230-171945_C4_doppler_j+2e12_af2b3a51`, `run/20261230-164852_C4_doppler_j-2e12_af2b3a51`.
