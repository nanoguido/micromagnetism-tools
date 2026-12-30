# A2 · Thin-film dipole-exchange dispersion (Damon–Eshbach and backward volume)

**Goal:** check that mumax3 + `ext_ModeMaps` + a spatial FFT reproduce the textbook dispersion ω(k) of spin waves in an
in-plane magnetized film, for k ⟂ M (Damon–Eshbach, DE) and k ∥ M (backward volume, BV).

## Physics and reference

For a film of thickness d magnetized in plane by a field B, the lowest (n = 0) thickness mode in the diagonal
approximation of Kalinikos & Slavin is

ω² = (ω_H + ω_M λ k²)(ω_H + ω_M λ k² + ω_M F₀₀),
F₀₀ = 1 − P cos²φ + ω_M P(1 − P) sin²φ / (ω_H + ω_M λ k²),  P = 1 − (1 − e^{−kd})/(kd),

with ω_H = γB, ω_M = γμ₀M_s, λ = 2A/(μ₀M_s²) and φ the angle between k and M.

* B. A. Kalinikos and A. N. Slavin, J. Phys. C **19**, 7013 (1986) (paywalled, not downloaded). We do not quote an
  equation number we could not check. The φ = 90° form is written out in Eqs. (46)–(47) of Harms & Duine (below), and the
  φ = 0 form is Eq. (5) "BV" of Venkat et al., IEEE Trans. Magn. **49**, 524 (2013).
* J. S. Harms and R. A. Duine, arXiv:2109.10597 (2022): the diagonal approximation fails for thick films
  (L ≳ 10 exchange lengths, DE geometry), but agrees with the exact boundary problem for films of a few exchange
  lengths (their Fig. 6, L = 4 l_ex). Here d = 10 nm ≈ 1.8 l_ex (l_ex = √(2A/μ₀M_s²) = 5.7 nm), so it applies.

Implemented in `tools/mmfmr/dispersion.py` as `kalinikos_slavin(k, Ms, A, B, d, phi, dx=None)`. With `dx` the exchange
k² is replaced by the finite-difference value 4 sin²(k dx/2)/dx², which is what a 6-neighbour Laplacian gives
(0.5 % at k = 0.2 rad/nm for dx = 2.5 nm). We compare with that curve; the continuum value is also printed.

## Simulation

Permalloy-like film: M_s = 800 kA/m, A = 13 pJ/m, d = 10 nm (4 cells of 2.5 nm), μ₀H = 100 mT in plane, α = 0.001,
γ = 1.7595×10¹¹ rad/(s T) (mumax3 default).

* **Infinite film.** Periodic along x (1024 × 2.5 nm = 2.56 µm, so k = 2πn/L with Δk = 2.45×10⁻³ rad/nm) and along y
  (a single 20 nm cell with 128 images on each side, ±2.5 µm). Nothing varies along y, so only k ∥ x exists.
  `de.mx3`: M ∥ y (k ⟂ M); `bv.mx3`: M ∥ x (k ∥ M).
* **Excitation.** A sinc pulse along z (1 mT, f_c = 60 GHz) on one column of cells. Its spectrum is flat in f below f_c
  and flat in k up to the Nyquist wavevector π/dx.
* **Analysis.** `ext_ModeMaps(Crop(m, 0, Nx, 0, 1, 1, 3), 0.25e9, 50e9, 0.25e9)` accumulates A(x, f) on the two middle
  layers (this also checks that `ext_ModeMaps` works on a cropped quantity: 2 × 200 OVF files of 1024 × 2 cells).
  `check.py` averages the two layers (coherent, n = 0), takes the FFT along x with the kernel e^{+ikx} (a wave
  cos(kx − ωt) then appears at +k), sums |A_x|² + |A_z|² (DE) or |A_y|² + |A_z|² (BV), and for every k takes the
  frequency of maximum power (parabolic interpolation on the 0.25 GHz grid).

Each run takes about 2 minutes on one GPU (4 ns of dynamics).

## Run

```bash
# on the cluster (provenance wrapper; add MM_LANE=<n> if you have a dedicated lane)
~/micromagnetism/run/submit.sh de.mx3 A2_de --build <build> --time 00:30:00
~/micromagnetism/run/submit.sh bv.mx3 A2_bv --build <build> --time 00:30:00
python3 check.py <de run>/input.out <bv run>/input.out -o results
# diagnostic (uniform thickness profile): de_1layer.mx3, analysed with the CLI line below
# or with the generic CLI:
python3 -m mmfmr dispersion <de run> --comp x,z --reduce coherent --ridge --kmax 0.25 \
        --analytic de:Ms=8e5,A=13e-12,B=0.1,d=10e-9,dx=2.5e-9
```

## Result

`check.py` criterion: for 2Δk ≤ |k| ≤ 0.2 rad/nm (both signs), max |f_sim − f_KS|/f_KS ≤ 2 % in both geometries.

| geometry | k points | max \|Δf\|/f | rms | mean | vs continuum KS (max) | max \|f(k) − f(−k)\| |
|---|---|---|---|---|---|---|
| DE (k ⟂ M) | 152 | 0.92 % | 0.69 % | −0.69 % | 1.74 % | < 1 kHz |
| BV (k ∥ M) | 160 | 0.66 % | 0.31 % | −0.30 % | 2.02 % | < 1 kHz |

**PASS** (runs `20261230-162041_A2_de_1a974587` and `20261230-162301_A2_bv_1a974587`, build
`20261228-173701_curvilinear-fmr_1a974587_cuda12.9_cc75`).

![dispersion](figures/dispersion_A2.png)

Remarks.

* The frequencies from mumax3 lie slightly *below* the diagonal approximation: by 0.7 % in DE and 0.3 % in BV,
  roughly constant in k. To see where this comes from, `de_1layer.mx3` runs the same film with one 10 nm cell
  through the thickness, so the profile is uniform by construction (run `20261230-162944_A2_de_1layer_1a974587`).
  There the deviation from KS is mean −0.13 %, rms 0.21 %, max 0.81 % (scatter of the ridge). The −0.7 % of the
  4-layer film therefore comes from the thickness profile: the lowest mode is not exactly uniform through the
  thickness (it mixes with the first exchange mode), and the n = 0 diagonal approximation leaves that out. This is the
  effect discussed by Harms & Duine; it is small at d = 1.8 l_ex and grows with thickness.
* The BV branch has a shallow minimum at k ≠ 0 (backward volume: group velocity opposite to the phase velocity at
  small k). KS puts it at k ≈ 0.0064 rad/nm, 67 MHz below f(k → 0) = 9.310 GHz. The simulated ridge has its minimum at the same
  k point, 0.0074 rad/nm (9.232 GHz vs 9.245 GHz from KS), but the dip is smaller than the 0.25 GHz frequency grid, so this is only
  a consistency check.
* Without the finite-difference correction of exchange the deviation at large k reaches 1.7–2.0 %. At these
  wavevectors the discretization error is as large as any physical effect, so it has to be included in the reference.

## What it validates

* The fork's `ext_ModeMaps` on a `Crop`ped quantity, and the conventions of `mmfmr.dispersion` (sign of k,
  normalization, ridge extraction).
* mumax3's dipolar kernel with PBC (thin-film limit, P(kd) factors) and exchange, against the analytic theory, in the
  two in-plane geometries, to better than 1 %.
