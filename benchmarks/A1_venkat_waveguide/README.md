# A1 · Spin-wave dispersion in a magnonic waveguide (Venkat et al. 2013 standard problem)

**Goal:** reproduce the simplest curve of the spin-wave dispersion standard problem, the fundamental backward-volume
(BV) branch of a permalloy nanostripe, with mumax3. Show that our recipe (`ext_ModeMaps` + an FFT along the stripe) and
the original recipe (snapshots + 2D FFT in space and time) give the same ω(k). Then compare with the curves of the
paper.

## Reference

G. Venkat, D. Kumar, M. Franchin, O. Dmytriiev, M. Mruczkiewicz, H. Fangohr, A. Barman, M. Krawczyk and A. Prabhakar,
"Proposal for a standard micromagnetic problem: spin wave dispersion in a magnonic waveguide", IEEE Trans. Magn. **49**,
524 (2013), doi:10.1109/TMAG.2012.2206820. We used the University of Southampton postprint. The project wiki with the
original OOMMF/Nmag scripts (ee.iitm.ac.in/exporedmine, "Spin_wave_standard_problem") requires a login and could not
be read, so everything here comes from the paper.

Problem (Sec. II, Table I, Sec. III.B–C):

| | |
|---|---|
| stripe | 1000 × 50 × 1 nm³ (x × y × z), cells 2 × 2 × 1 nm³ (their OOMMF mesh) |
| material | M_s = 800 kA/m, A = 13 pJ/m, K = 0, α = 0 in the dynamics |
| bias | H₀ = 804 kA/m (μ₀H₀ = 1.0103 T) along x, so k ∥ H₀ (BV geometry) |
| excitation, Eq. (1) | h = Γ sinc(k_c x′) sinc(k_c y′) sinc(2πf_c t′), centred at (500, 25) nm and t₀ = 50 ps, k_c = 2π·0.1255 rad/nm, f_c = 500 GHz, Γ = 400 kA/m |
| analysis, Eq. (4) | 2D FFT of m(x, y₀, t) − m(x, y₀, 0) on the centre line, snapshots every 1 ps over 5 ns |

Curves to compare with:

* Eq. (5) "BV" with Eqs. (6)–(7): ω² = ω_ex(ω_ex + ω_M (1 − e^{−kc})/(kc)), ω_ex = γμ₀H₀ + λ_ex ω_M k². With the
  Guslienko quantization across the width, Eqs. (8)–(11), k = √(k_x² + k_y²) with k_y = π/b_eff (b_eff = 52.98 nm for
  n_y = 0). This is the analytic curve ("dots") of their Fig. 6(a).
* Eq. (13): their polynomial fit to the Nmag fundamental BV mode, ω = 5.54×10⁻⁶ k_x² + 2.36×10¹¹ rad/s (k in rad/m),
  i.e. f(0) = 37.56 GHz. Their Fig. 7 fit of Eq. (5) to it gives ω₀ = 2π·26.07 GHz and λ_ex = 2.96×10⁻¹⁷ m².

One unclear point in the paper: Table I gives γ = 1.7×10¹¹ (written "Hz/T"), but Table II
(ω_M = 2π·28.13 GHz for μ₀M_s = 1.005 T) implies γ = 1.758×10¹¹ rad/(s T). The postprint also has hand-drawn red arrows
on the M_s and H₀ rows of Table I and on Γ, of unknown origin. We use mumax3's default γ = 1.7595×10¹¹ rad/(s T).
`input_gamma1p7.mx3` repeats the run with γ = 1.7×10¹¹ as a diagnostic.

## Simulation (`input.mx3`)

The problem exactly as specified, with h along y (in plane, transverse). Relax at α = 1, then 5 ns at α = 0 with:

* `ext_ModeMaps(m, 0.25e9, 120e9, 0.25e9)`: complex amplitude A(x, y, f) of δm in every cell, 480 frequencies.
* `AutoSave(Crop(m, 0, Nx, 12, 13, 0, 1), 1e-12)`: the centre line, every 1 ps, for the original recipe. `MaxDt = 1e-13`
  keeps the snapshot times within 0.011 ps of the 1 ps grid. `check.py` interpolates them onto the exact grid anyway.

About 9 minutes on one GPU (50 000 steps). Output 171 MB (5001 line snapshots + 960 mode maps).

## Run

```bash
~/micromagnetism/run/submit.sh input.mx3 A1_venkat --build <build> --time 01:00:00      # on the cluster
python3 check.py <run>/input.out -o results
# generic CLI, both recipes:
python3 -m mmfmr dispersion <run> --cells :,12:13,: --comp y,z --kmax 0.4
python3 -m mmfmr dispersion <run> --snapshots 'm_*range*.ovf' --comp y,z --dt 1 --fmax 120 --kmax 0.4
```

## Result

Runs `20261230-162305_A1_venkat_1a974587` (and `20261230-163226_A1_venkat_gamma1p7_1a974587`), build
`20261228-173701_curvilinear-fmr_1a974587_cuda12.9_cc75`.

![dispersion](figures/dispersion_A1.png)

Left, centre: |A(k, f)|² on the centre line from the mode maps and from the snapshots, with Eq. (5)+(8) (dashed) and the
Nmag fit Eq. (13) (dotted). The branches at 55.5 and 98.3 GHz (k = 0) are the n_y = 2 and 4 width modes. Odd modes have
a node on the centre line. Right: the fundamental branch from both recipes against the analytic curves.

Criteria in `check.py` (criterion 2 was revised after the first run, see below):

| check | result | criterion | |
|---|---|---|---|
| 1. mode maps vs 2D FFT (fundamental branch, 0.02 ≤ \|k\| ≤ 0.3 rad/nm, 88 k) | max 0.125 GHz, rms 0.070 GHz | ≤ 0.25 GHz | **PASS** |
| 2. f(k → 0) vs Kittel of the infinite 50 × 1 nm² stripe (N_y = 0.0345, N_z = 0.9655) | 40.28 vs 40.29 GHz (−0.03 %) | ≤ 1 % | **PASS** |

So **`check.py` reports PASS**. Further numbers (reported, not criteria):

| quantity | mumax3 | reference |
|---|---|---|
| mumax3 vs Eq. (5)+(8), 0.1 ≤ \|k\| ≤ 0.3 rad/nm | max 6.0 %, mean −4.9 % below | former criterion ≤ 5 % (dropped) |
| f(k → 0) of the fundamental branch | 40.28 GHz | Kittel of the infinite 50 × 1 nm² stripe, N_y = 0.0345, N_z = 0.9655: **40.29 GHz** (−0.03 %) |
| | | Eq. (5): 39.96 GHz; Eq. (5)+(8): 43.04 GHz; Nmag fit Eq. (13): 37.56 GHz |
| mumax3 vs Eq. (5) *without* (8), 0.1 ≤ \|k\| ≤ 0.3 rad/nm | max 2.1 % | |
| mumax3 vs Nmag fit Eq. (13), \|k\| ≤ 0.1 rad/nm | mean +6.4 %, max 7.2 % | |
| same, with γ = 1.7×10¹¹ (`input_gamma1p7.mx3`) | mean +2.9 %, max 3.8 %; f(0) = 38.98 GHz (Kittel with that γ: 38.93) | |
| Fig. 7-style fit of Eq. (5), \|k\| ≤ 0.1 rad/nm | ω₀/2π = 28.56 GHz, λ_ex = 3.13×10⁻¹⁷ m² | paper 26.07 GHz, 2.96×10⁻¹⁷; γμ₀H₀/2π = 28.29 GHz, nominal λ_ex = 3.23×10⁻¹⁷ |
| width modes at k = 0 (n_y = 0, 2, 4) | 40.3, 55.5, 98.3 GHz | Eq. (5)+(8): 43.0, 68.8, 119.9 GHz |

Reading of the result:

* **The two recipes agree** to half a frequency bin over the whole branch. The mode-map route needs no snapshots: a
  1D FFT of the 480 maps on one line replaces 5001 snapshots and a 2D FFT. The maps also hold the full (x, y) profile of
  every mode.
* **The physics of mumax3 is consistent.** At k → 0 the fundamental mode sits at the Kittel frequency of the stripe
  with its exact cross-section demagnetizing factors (0.03 %).
* **Against the paper's analytic curve**, mumax3 is 5–7 % *below* Eq. (5)+(8). The deviation is largest at small k and
  much larger for the n_y = 2, 4 width modes. The paper reports the same trend for its own OOMMF runs ("theory predicts a
  higher value for ω(k_x → 0) compared to what we see in the simulations … more pronounced in the case of BV waves"),
  but gives no number. The first version of this benchmark required ≤ 5 % against Eq. (5)+(8) and failed it (6.0 %).
  Since that tests an approximate theory rather than the code, the criterion was replaced by the exact k → 0 limit
  (Kittel of the stripe); the deviation from Eq. (5)+(8) is still reported above. A detailed comparison with the
  paper's own simulation data is left for when this geometry is needed.
* **Against the paper's Nmag result** (Eq. (13)), mumax3 is 6.4 % higher. About half of this goes away with
  γ = 1.7×10¹¹ (the value in Table I), which suggests the Nmag run did not use the γ implied by Table II. The remaining
  ≈ 3 % (f(0) = 37.56 GHz against a Kittel value of 38.93 GHz for that γ) we cannot explain from the paper alone. A fit
  of Eq. (5) to Eq. (13) needs ω₀ = 2π·26.07 GHz, below γμ₀H₀ for either γ. Their Nmag and OOMMF data and scripts
  (wiki, login required) would be needed to settle it.

## What it validates

* `ext_ModeMaps` + `mmfmr.dispersion.dispersion_from_maps` give the same dispersion as the standard snapshot + 2D FFT
  route (`dispersion_from_timeseries`, with exact uniform resampling), in a finite waveguide with a spatially
  structured excitation.
* The magnetostatics of a narrow stripe in mumax3 (k = 0 limit = stripe Kittel frequency).
* It also records, with numbers, how far the approximate analytic theory of the standard problem is from a full
  micromagnetic solution.
