# E1 · Magnetoelastic coupling: Kittel shift under uniaxial stress, field/energy conventions, per-cell strain

**Goal:** validate the magnetoelastic coupling that the fork inherits from upstream mumax3 (`B1`, `B2`, strain
excitations `exx … eyz`, outputs `B_mel`, `Edens_mel`, `E_mel`) before using it on nanotubes, and fix the conventions
that `tools/mmfmr/strain.py` must follow. Three checks:

1. FMR (Kittel) frequency of a perpendicular film vs a uniaxial in-plane strain, against the analytic biaxial
   Kittel formula; the same stress rotated by 45° (shear component `exy`) and along y must give the same frequency;
2. `B_mel`, `Edens_mel`, `E_mel` for an oblique **m** against the analytic expressions, B1 ≠ B2;
3. the per-cell route used for tubes: six strain OVFs from `strain.py` (axial force on a modulated tube, all six
   Cartesian components nonzero) loaded with `exx.Add(LoadFile("exx.ovf"), 1)`; `B_mel` of a random **m** compared
   cell by cell with the analytic field.

## Physics and reference

mumax3's kernel (`cuda/magnetoelasticfield.cu`) adds

B_mel,x = −(2/M_s) [B1 m_x ε_xx + B2 (m_y ε_xy + m_z ε_xz)]  (and cyclic),

which is −(1/M_s) ∂ε_mel/∂**m** of the energy density

ε_mel = B1 Σ_i m_i² ε_ii + B2 Σ_{i≠j} m_i m_j ε_ij,

Eqs. (3) and (35) of F. Vanderveken *et al.*, "Finite difference magnetoelastic simulator", Open Res. Europe **1**, 35
(2021), DOI 10.12688/openreseurope.13302.1 (read via PMC10445870; the PDF could not be downloaded). The strain is
the **tensor** strain ε_ij = (∂_i u_j + ∂_j u_i)/2, not the engineering shear γ_ij = 2ε_ij ("the strain corresponds
to the real strain and not the engineering strain"). For an isotropic material B1 = B2 = B = −3λ_s G =
−(3/2) λ_s E/(1+ν), and ε_mel = B **m**·ε·**m** is frame invariant (MAELAS, Nieves *et al.*, Comput. Phys. Commun.
**264**, 107964 (2021), Eq. (18), in the isotropic limit).

A film along z with uniaxial in-plane stress σ along x (σ_zz = 0) has ε_xx = ε, ε_yy = ε_zz = −νε. With m ≈ z and
K = K_eff (shape anisotropy included), the energy to second order in m_x, m_y is (K + B(ε_xx − ε_zz)) m_x² +
(K + B(ε_yy − ε_zz)) m_y², so

f = (γ/2π)(2/M_s) √(K_x K_y),  K_x = K + B(1+ν)ε,  K_y = K,

and to first order df/dε = f_0 B(1+ν)/(2K). B(1+ν)ε = −(3/2)λ_s σ is the familiar stress anisotropy
K_σ = (3/2)λ_s σ (Shepley *et al.*, Sci. Rep. **5**, 7921 (2015), Eq. (4): ΔK = (3/2) Y λ ε).

## Simulation

* `input.mx3`: one cell (4 × 4 × 10 nm), no exchange, no demag (the film shape anisotropy is folded into
  K_eff = K_u − μ0M_s²/2), effective Pt/Co/Ta multilayer of the project (M_s = 68.4 kA/m, K_eff = 17.09 kJ/m³),
  B1 = B2 = f·B_Co = 1.686 MJ/m³ (f = 0.9/7.9, B_Co = 14.8 MJ/m³; any value would do for a validation), ν = 0.31,
  α = 10⁻³. Ringdowns of 3 ns from a 1° tilt for ε = −2 … +2 ‰ along x, +1, +2 ‰ rotated by 45° and +1 ‰ along y;
  then static checks with B1 = 2, B2 = 3 MJ/m³ and **m** ∥ (1, 2, 3). Run time: 1 minute.
* `pipeline.mx3`: tube 64 × 64 × 24 cells of 2 nm, outer radius R(z) = 50 nm − 10 nm exp(−(z/20 nm)²), shell 10 nm,
  `EdgeSmooth = 0`, random **m**, strain of an axial force (ε0 = 10⁻³ in the R0 = 50 nm cylinder):

```bash
python tools/profile.py gaussian --R0 50 --A -10 --B 20 --zmin -30 --zmax 30 -o tube_profile.txt
python -m mmfmr.strain axial --profile tube_profile.txt --R0 50 --thk 10 --grid 64 64 24 --cell 2 2 2 --eps0 1e-3 -o .
```

## Run

```bash
submit.sh input.mx3 E1_mel_kittel --time 00:30:00
submit.sh pipeline.mx3 E1_mel_pipeline --time 00:15:00 --extra tube_profile.txt --extra exx.ovf ... --extra eyz.ovf
python check.py <kittel run>/input.out <pipeline run>/input.out      # PASS/FAIL, figures/, results.csv
```

PASS criteria: |f_sim/f_Kittel − 1| < 10⁻³ for every case; strain shift Δf(ε) = f(ε) − f(0) within 1 % of the
Kittel shift; rotated and along-y stress reproduce the x case to 2 × 10⁻⁴; `B_mel` to 10⁻⁵ (float32) in the static
and per-cell checks; B1 energy to 10⁻⁵.

## Result

![Kittel shift](figures/kittel_shift.png)

`check.py` prints **PASS**.

| case | ε (‰) | f mumax3 (GHz) | f Kittel (GHz) | rel. error | Δf mumax3 | Δf Kittel |
|---|---|---|---|---|---|---|
| stress ∥ x | −2 | 12.0555 | 12.0568 | −1.1 × 10⁻⁴ | −1.9444 | −1.9448 |
| stress ∥ x | −1 | 13.0640 | 13.0655 | −1.1 × 10⁻⁴ | −0.9360 | −0.9362 |
| stress ∥ x | 0 | 14.0000 | 14.0017 | −1.2 × 10⁻⁴ | 0 | 0 |
| stress ∥ x | +1 | 14.8773 | 14.8791 | −1.2 × 10⁻⁴ | +0.8773 | +0.8774 |
| stress ∥ x | +2 | 15.7054 | 15.7075 | −1.3 × 10⁻⁴ | +1.7055 | +1.7058 |
| stress ∥ (x+y)/√2 | +1, +2 | 14.8774, 15.7057 | 14.8791, 15.7075 | −1.1 × 10⁻⁴ | | |
| stress ∥ y | +1 | 14.8775 | 14.8791 | −1.1 × 10⁻⁴ | | |

* The magnetoelastic Kittel shift is reproduced to 0.05 % of Δf; df/dε = 0.911 GHz/‰ (fit over ±2 ‰; the
  linearized formula gives 0.905 GHz/‰, the difference is the curvature of √(K_x K_y)). The common −1.2 × 10⁻⁴ offset
  is the amplitude (1° tilt) and time-step error, the same with and without strain.
* The 45°-rotated stress, which acts only through ε_xy, gives the frequency of the x stress to 1 × 10⁻⁵: the kernel
  uses tensor shear strain (with engineering strain the rotated case would be off by B(1+ν)ε/2 in K, i.e. ~0.4 GHz).
* Static checks: `B_mel` agrees to 1 × 10⁻⁷ for diagonal and shear strain. `Edens_mel`/`E_mel` agree for the B1
  (diagonal) part, but **for the B2 (shear) part mumax3 reports exactly twice the energy whose gradient is its field**
  (1971.43 vs 985.71 J/m³). Cause: `AddMagnetoelasticEnergyDensity` (engine/ext_magnetoelastic.go, identical
  upstream) evaluates the B2 part as −**B**·**M** instead of −**B**·**M**/2. The field, torque and dynamics are
  correct; `E_mel`, `Edens_mel` and therefore `E_total` overcount any shear strain energy, which matters for energy
  comparisons and for the energy stage of `relax()` (the S1 study uses `RunWhile(MaxTorque > …)`). On a tube the
  Cartesian strain has shear components even for a pure axial load, so `E_mel` printed in S1 tables is affected.
  **Fixed** in the fork on branch `fix-mel-energy` (nanoguido/3, commits 47791291 and 2c0b1647): the B2 part now uses
  `-1./2.`. The new test `test/mel-energy.mx3` compares `Edens_mel` with Eq. (35) of Vanderveken et al. (2021) for random
  m and strain: 1.0000000065 on the fixed build, 1.159 on build 1a974587. This benchmark ran on build 1a974587; its
  checks use `B_mel` and frequencies, which the fix does not change.
* Per-cell strain on a modulated tube: the loaded `exz` equals the generated one to 3 × 10⁻¹¹ and `B_mel` agrees cell
  by cell with the analytic field to 1.1 × 10⁻⁷ (14 448 magnetic cells, all six strain components nonzero), so the
  OVF layout, the masking and the tensor convention of `strain.py` match mumax3.

What it validates: the magnetoelastic field of mumax3 (B1 and B2 parts), its shear convention, the per-cell strain
route used in the S1 nanotube study, and `tools/mmfmr/strain.py`.

Fork: branch `curvilinear-fmr` of github.com/nanoguido/3, commit 1a974587 (magnetoelastic code is upstream, unchanged);
build `20261228-173701_curvilinear-fmr_1a974587_cuda12.9_cc75`; runs `run/20261230-211230_E1_mel_kittel_1a974587`
and `run/20261230-210445_E1_mel_pipeline_1a974587` on iffslurm.
