# B1 · Curvature-induced asymmetric spin-wave dispersion in a nanotube

**Goal:** reproduce with mumax3 the simplest prediction of curvilinear magnonics: in a magnetic nanotube whose
magnetization circulates around the axis (vortex state), spin waves travelling along the axis in opposite
directions have different frequencies at the same |k|, f(k) ≠ f(−k), although the material has no DMI. Compare with
the analytic theory of Otálora *et al.* and with an independent finite-element code (TetraX).

## Physics

In the vortex state m = e_φ and a wave along z (k ⊥ m) is of Damon-Eshbach type. In a flat film the dipolar field
of such a wave is reciprocal in frequency; in a tube the inner and outer surfaces have different areas, so the
dynamic volume charges ∇·m contain a term m_ρ/ρ (curvature) that adds to or subtracts from the k m_z term depending
on the sign of k. Otálora *et al.* (PRL 117, 227203 (2016), Eqs. 1–3, `analytic.py`) obtain for the n = 0 mode

    ω0(k) / (γ μ0 Ms) = K0(k) + sqrt(A0(k) B0(k)),   Δf(k) = f(k) − f(−k) = (γ μ0 Ms / π) K0(k)   (Eq. 5)

where J0, L0 (the radial and axial dynamic demagnetizing factors) and the odd term K0 are Hankel-type integrals over
the shell cross-section. K0 has the same form as the DMI term of a thin film ("dipole-induced DMI-like" effect)
and does not depend on the field. The exchange term contains −lex²/b² (b⁻² = 2π ln(R/r)/S): the curvature-induced
easy-axis anisotropy along z that makes the vortex state metastable below μ0 H_crit = 53 mT; a circular Oersted
field of 80 mT stabilizes it.

Implementation notes for `analytic.py`: Λ0(k) = ∫ρ J0(kρ) dρ and Λ1(k) = ∫ρ J1(kρ) dρ in closed form (Bessel and
Struve functions), integrals by the trapezoidal rule up to k = 600/d. Sanity checks printed by `python analytic.py`:
J0(k=0) = 0.9989 (exact 1: the radial demagnetizing factor of a long tube) and J0 + L0 → 1 for kd ≫ 1.

## Setup (`tube_vortex.mx3`)

| | |
|---|---|
| tube | R = 30 nm, r = 20 nm, 3.2 µm long (PRL: 4 µm), staircase on a 1.25 × 1.25 × 3.125 nm³ grid |
| material | permalloy: μ0 Ms = 1 T, A = 13 pJ/m, Ku = 0, α = 0.01 (graded to 1 over the last 0.6 µm at both ends) |
| state | vortex, m ∥ +e_φ, circular field of constant magnitude 80 mT (as h0 in Eq. 2) |
| excitation | sinc pulse (fc = 35 GHz, 10 mT) in a 6.25-nm-wide ring at the centre: radial field (n = 0) + uniform x field (n = ±1) |
| recording | `ext_ModeMaps(Crop(m.Comp(2), ...), 1e9, 32e9, 0.2e9)`: Fourier amplitude of m_z in the central 1.6 µm, 6 ns |

`tools/mmfmr/tube_dispersion.py` averages A(r, f) over the shell in 64 azimuthal bins and Fourier-transforms along
z (Hann window) and φ, giving P(f, n, k); the n = 0 ridge f(k) is located by parabolic interpolation in f.
Convention: k > 0 means propagation towards +z, n > 0 a pattern turning towards +φ (tested with synthetic waves in
`tests/test_tube_dispersion.py`).

TetraX (`tetrax_tube.py`, Körber & Kákay's finite-element dynamic-matrix code, tetrax.readthedocs.io) solves the
same tube on its axially symmetric radial line mesh (0.5 nm) with the same circulation and field: an independent
third reference. It runs in seconds on one CPU core; TetraX 2.0.0 needed numpy < 2.2, scipy < 1.15,
bibtexparser < 2 and the "nox" build of gmsh on our cluster (no libGLU).

## Run

```bash
cd benchmarks/B1_nanotube_asymmetric_dispersion
python analytic.py                       # Eq. (1)-(5) numbers, sanity checks (seconds)
mumax3 tube_vortex.mx3                   # ~3 h on one GPU; 2 x 156 mode maps of m_z (1.7 GB)
python tetrax_tube.py -o figures         # optional, writes figures/tetrax_dispersion.csv
python check.py tube_vortex.out -o figures
```

## Result (run `20261230-162409_B1_tube_vortex_1a974587`, 6 ns, ~4 h on one GPU)

![f(k, n)](figures/dispersion_fkn.png)
![asymmetry](figures/asymmetry.png)

| check (`check.py`) | mumax3 | reference | tolerance | |
|---|---|---|---|---|
| vortex state ⟨m·e_φ⟩ | 1.0000 | > 0.99 | | PASS |
| n = 0 branch, 10 ≤ \|k\| ≤ 120 rad/µm, rms deviation | 4.2 % | Eq. (1) | 5 % | PASS |
| same vs TetraX | 3.8 % | TetraX m = 0 | 5 % | PASS |
| max \|Δf\| | 5.24 GHz at k = 47 rad/µm | Eq. (5): 5.28 GHz at 51 rad/µm (TetraX: same) | 20 % / 25 % | PASS |
| sign of Δf | f(+k) > f(−k) | TetraX: f(+k) > f(−k) | same | PASS |

* **Asymmetry.** mumax3 reproduces the curvature-induced non-reciprocity quantitatively: Δf(k) follows Eq. (5) and
  TetraX within 1 % at the maximum (λ ≈ 130 nm, about the tube diameter, as stated in the PRL) and within ~5 % up to
  120 rad/µm. Δf does not depend on the field (Eq. 5), and mumax3's small systematic offset (below) cancels in it.
* **Sign convention.** For m ∥ +e_φ (counter-clockwise seen from +z) and k > 0 = propagation towards +z, both mumax3
  and TetraX give f(+k) > f(−k). Eq. (1) as printed (with K0 evaluated literally) has the opposite sign, i.e. it
  corresponds to the other circulation or the other k convention; check.py reports this as "analytic curve
  mirrored". With that mapping TetraX and Eq. (1) agree to 0.56 % rms.
* **Systematic offset.** The mumax3 branch lies ~3 % (0.6 GHz) below Eq. (1)/TetraX for |k| ≥ 25 rad/µm and much
  lower near k = 0 (f(0) = 3.5 GHz vs 4.78 GHz). The k = 0 frequency, f = (γ/2π) sqrt((B0 − Bu)(B0 + μ0Ms)), is very
  sensitive to the curvature-induced exchange anisotropy Bu = μ0Ms lex²/b² = 53 mT because 80 mT is close to it: the
  simulated f(0) corresponds to Bu ≈ 66 mT. A staircase shell (1.25 nm cells, 8 cells through the 10-nm wall) has
  extra exchange energy at the steps, which acts like a larger Bu. Finer cells or a field well above Hcrit would
  shrink this offset; the PRL's 1 T case (Fig. 2b) would be a cleaner frequency test. Near k = 0 the 1.6-µm
  analysis window (Hann) also limits the k resolution to ~8 rad/µm.
* **n = ±1.** Visible in the same run (uniform x pulse): a gap at ≈ 7 GHz (TetraX: 7.75 GHz) and degenerate,
  mirror-image branches n = ±1 at ±k, as in TetraX; not part of the PASS criteria.

### Comparison with experiment (qualitative)

* Körber *et al.*, arXiv:2009.02238 and PRB 104, 184429 (2021) (arXiv:2108.07103): hexagonal permalloy nanotubes
  (250 nm outer diameter, 30 nm shell, easy-plane anisotropy that stabilizes the vortex state), TR-STXM at 1–10 GHz:
  counter-propagating waves at the same frequency have different wavelengths, and the dispersion computed with
  TetraX is asymmetric for all branches. Eq. (5) for a *round* tube of the same size (R = 125 nm, d = 30 nm) gives
  max |Δf| ≈ 3.8 GHz at k ≈ 12 rad/µm, so the effect is in the measurable GHz range for experimental sizes. The
  hexagonal cross-section splits the spectrum into facet and corner modes, so a quantitative comparison would need
  a hexagonal mumax3 geometry (possible future benchmark).
* The PRL's own simulations used finite elements (TetraMag); its Fig. 2a (80 mT) and Fig. 3a (58–100 mT,
  2–7 GHz for |k| ≤ 5 rad/µm) are consistent with `analytic.py`.

### Files

`analytic.py` (Eqs. 1–5), `tube_vortex.mx3`, `check.py`, `tetrax_tube.py`, `figures/` (dispersion_fkn, asymmetry,
dispersion_n0.csv, asymmetry.csv, results.json, tetrax_dispersion.csv).

Reference not obtained: the analytic follow-up "PRB 95, 184415 (2017)" cited in the task could not be located
(Publ-24431 in the HZDR repository is the PRL itself); the PRL's Eqs. (1)–(5) were used.
