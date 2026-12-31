# G3 · Thin spherical shell: hedgehog, onion and curvature-stabilized skyrmion (Kravchuk *et al.* 2016)

**Goal:** validate curved films on a closed surface: easy-normal anisotropy along the local normal
(`ext_AnisUAlongNormal`, `ext_NormalFromSphere`, branch `curved-surfaces`) and the curvature terms that the exchange
produces on a sphere, against the analytic and 1D results of Kravchuk *et al.*, without DMI.

## Physics and reference

V. P. Kravchuk, U. K. Rößler, O. M. Volkov, D. D. Sheka, J. van den Brink, D. Makarov, H. Fuchs, H. Fangohr and
Y. Gaididei, *Topologically stable magnetization states on a spherical shell: curvature-stabilized skyrmions*,
PRB **94**, 144402 (2016), arXiv:1606.02598 (`Referencias/descargadas_claude/Kravchuk_2016_skyrmions_spherical_shell_arXiv1606.02598.pdf`).

Thin shell of radius R and thickness t, E = t∫[A Σ(∂_i**m**)² − K (**m**·**n**)²] dS, no DMI, no magnetostatics,
ℓ = √(A/K). For **m** in the meridian plane at angle α(ϑ) from the z axis (ϑ: polar angle), in units of
E_BP = 8πAt:

E = ¼ ∫₀^π [α′² + sin²α / sin²ϑ + (R/ℓ)² sin²(α − ϑ)] sin ϑ dϑ.

* **Hedgehog** **m** = **n** (α = ϑ, |Q| = 1): E = E_BP exactly, for every R — and for every thickness, since
  A∫2/r² dV = 8πA t for the shell between R − t/2 and R + t/2. An exact test of the curved-film exchange.
* **3D onion** (**m** ≈ **z**, Q = 0): E_onion(R) grows with R; it equals E_BP at R₀ = 1.842 ℓ (paper, Sec. IV):
  the onion is the ground state below R₀, the hedgehog above.
* **Skyrmion**: for R > R₁ = 2.458 ℓ the symmetric onion becomes unstable and turns into a skyrmion at a pole, with
  no DMI (stabilized by the curvature-induced effective DMI). On the sphere it is in the onion's sector (Q = 0).

`sphere_reference.py` minimizes the functional above (L-BFGS, 2000 points): R₀ = 1.8425 ℓ (paper 1.842); the onion
started with an up/down-asymmetric tilt stays symmetric up to R = 2.4 and becomes a skyrmion from R = 2.5 on
(paper: R₁ = 2.458). Values in `reference.csv` (onion and skyrmion energies, lateral radius of the m·n = 0 line:
1.666 / 1.092 / 0.787 ℓ at R = 2.6 / 2.8 / 3.0 ℓ).

## Simulation

ℓ = 10 nm (A = 10 pJ/m, K = 100 kJ/m³), t = 2 nm, `EnableDemag = false`. Shell
`Ellipsoid(2R+t).Sub(Ellipsoid(2R−t))`, `ext_NormalFromSphere(0, 0, 0)`, `ext_AnisUAlongNormal = true`, 66 nm box.
Relaxation with `Minimize()` (`MinimizerStop = 1e-7`).

* `input.mx3` (0.5 nm cells, 4 cells through the shell) and `input_fine.mx3` (1/3 nm, 6 cells): R/ℓ = 1.6 … 3.0,
  hedgehog (**m** = **n**), onion (**m** = **z**). Their third state, a reversed polar cap, turned out to be in the
  hedgehog sector (both poles with **m** = +**n**) and is not used.
* `input_skyrmion.mx3`: the skyrmion, seeded with the asymmetric onion **m** = **z** + 0.5 **n**, R/ℓ = 2.4–3.0, on
  the 0.5 nm grid; the relaxed states are resampled to the 1/3 nm grid and relaxed again (plus the onion and
  hedgehog at R = 3.0, which `input_fine.mx3` did not reach within its 4 h limit).
* The same R = 2 ℓ sphere built with `ext_ProfileTube` from R(z) = √(R_s² − z²) (`sphere_R20nm.txt`) for the
  hedgehog energy.

Staircase error ∝ cell size (see G2): `check.py` extrapolates X₀ = 3 X(1/3 nm) − 2 X(1/2 nm).

```bash
~/micromagnetism/run/submit.sh input.mx3 G3_sphere --build <build> --time 02:00:00 --extra sphere_R20nm.txt
~/micromagnetism/run/submit.sh input_fine.mx3 G3_sphere_fine --build <build> --time 04:00:00 --extra sphere_R20nm.txt
~/micromagnetism/run/submit.sh input_skyrmion.mx3 G3_sky --build <build> --time 08:00:00 --extra sphere_R20nm.txt
python check.py <run>/input.out <run fine>/input.out <run skyrmion>/input.out   # PASS/FAIL, figures/, results.csv
```

PASS criteria (fixed before the runs): hedgehog E within 2 % of E_BP; onion and skyrmion energies within 3 %;
R₀ within 3 %; for R > R₁ the skyrmion must have lower energy than the symmetric onion; skyrmion radius within 8 %.

## Result

![G3](figures/g3_sphere.png)

`check.py` prints **FAIL**: the hedgehog, onion and R₀ parts pass with large margins; the skyrmion part fails
(see below). Status: **hedgehog / onion / R₀ PASS, skyrmion INCOMPLETE.**

| R/ℓ | hedgehog 0.5 nm / 1/3 nm / extrapolated (exact 1) | onion extrapolated / 1D | skyrmion 0.5 nm / 1/3 nm / 1D | radius 0.5 nm / 1/3 nm / 1D (ℓ) |
|---|---|---|---|---|
| 1.6 | 0.885 / 0.923 / **0.998** | **0.7785** / 0.7783 | | |
| 1.8 | 0.884 / 0.924 / **1.003** | **0.9607** / 0.9600 | | |
| 2.0 | 0.885 / 0.924 / **1.002** | **1.1522** / 1.1517 | | |
| 2.2 | 0.886 / 0.924 / **1.000** | **1.3516** / 1.3507 | | |
| 2.4 | 0.886 / 0.925 / **1.002** | **1.5556** / 1.5545 | 1.489 / 1.598 / (onion) | 1.80 / 1.89 / — |
| 2.6 | 0.886 / 0.924 / **1.001** | **1.7639** / 1.7616 | 1.597 / 1.725 / 1.726 | 1.39 / 0.94* / 1.67 |
| 2.8 | 0.886 / 0.924 / **1.001** | **1.9717** / 1.9704 | 1.670 / 1.798 / 1.814 | 1.09 / 0.66* / 1.09 |
| 3.0 | 0.887 / 0.925 / **1.000** | **2.1849** / 2.1801 | 1.714 / 1.868 / 1.865 | 0.83 / 0.55* / 0.79 |

(* skyrmion no longer at the pole, see below.)

* **Hedgehog: exact result reproduced.** The exchange energy of **m** = **n** on the voxelized shell is 11.5 %
  (4 cells) and 7.6 % (6 cells) low — the same −0.32/N_t·(…) staircase deficit as in G2 (here ≈ −0.46/N_t) — and
  extrapolates to E_BP within 0.03–0.25 % for every radius.
* **Onion: within 0.05–0.2 %** of the 1D solution after extrapolation (−2.3 … −0.9 % on the 0.5 nm grid).
* **R₀ = 1.8434 ℓ** from the crossing of the simulated (extrapolated) onion and hedgehog energies, vs 1.8425 ℓ (1D)
  and 1.842 ℓ (paper): 0.05 %.
* **Skyrmion (no DMI): it forms, but the benchmark is not conclusive.** On the 0.5 nm grid the asymmetric onion
  relaxes into a skyrmion at the south pole for R ≥ 2.4 ℓ (below the 1D R₁ = 2.46 ℓ, as expected from the weaker
  effective exchange of the staircase, ℓ_eff < ℓ). Its radius agrees with the 1D solution at R = 2.8 ℓ (1.09 vs 1.09)
  and 3.0 ℓ (0.83 vs 0.79, +5 %), not at 2.6 ℓ (1.39 vs 1.67, near R₁ where the radius changes fast); its energy is
  7–8 % low (staircase). When this state is resampled to the 1/3 nm grid and relaxed again, the whole texture rotates
  on the sphere (a zero mode of the continuum problem) and the skyrmion ends on a ⟨111⟩ diagonal, for all three
  radii: the voxelized sphere has a weak cubic anisotropy of position. There it is smaller (0.55–0.94 ℓ) and its
  energy matches the 1D value within 1 % without extrapolation (1.725 / 1.798 / 1.868 vs 1.726 / 1.814 / 1.865),
  but since the two grids hold different states, the linear extrapolation in the cell size is meaningless for the
  skyrmion (the "extrapolated" points in the figure). A clean test needs the skyrmion pinned at the same place on
  both grids (e.g. a weak local anisotropy at the pole or a field along z, as in the paper's Fig. 4), or a finer
  grid.
* `ext_ProfileTube` sphere (R(z) profile, radial thickness, R = 2 ℓ): E_exch(**m** = **n**) = 1.018 / 1.110 E_BP
  (0.5 / 1/3 nm), i.e. *above* the exact value and growing with resolution, while the Ellipsoid shell gives
  0.905 / 0.936 and converges to 1. Near the poles the radial thickness goes to zero (normal thickness t·sin ϑ, then
  a solid plug for R(z) < t) and the normal from R′(z) (finite only through the spline) is inaccurate. **Use
  `Ellipsoid` shells with `ext_NormalFromSphere` (or `ext_ProfileHeight` for caps) for spheres**; `ext_ProfileTube`
  is fine for surfaces with |R′(z)| ≲ 1.

## What this validates

* On a closed surface, the exchange with a per-cell radial normal gives the exact hedgehog energy and the
  curvature-induced terms that set the onion energy and the onion/hedgehog transition at R₀, within 0.25 % after
  extrapolation (cell sizes ℓ/20 and ℓ/30, 4 and 6 cells through the shell).
* A DMI-free, curvature-stabilized skyrmion appears in the simulation for R ≳ R₁, with radius and energy close to the
  1D theory on each grid, but the grid-converged comparison is open (texture rotation between grids).

Fork: `nanoguido/3`, branch `curved-surfaces`, commit `0e995571`; build
`~/micromagnetism/mumax3/builds/20261230-210802_curved-surfaces_0e995571_cuda12.9_cc75`.
Runs: `run/20261230-221005_G3_sphere_input_0e995571`, `run/20261230-221007_G3_sphere_input_fine_0e995571`
(stopped by its time limit at R = 2.8), `run/20261231-123433_G3_sphere_skyrmion_0e995571`.
