# 08 · Comparing spectra: cylinder, bulge and neck, Néel and Bloch

> **Physics you need:** [4.4 · The equivalent flat film](../theory/4_curved_surfaces.md#44-the-equivalent-flat-film) and [3.4 · The modes of a skyrmion](../theory/3_skyrmions_and_modes.md#34-the-modes-of-a-skyrmion).
>
> **You will learn:** how a bulge or a neck moves the modes of a skyrmion, and why Néel and Bloch skyrmions respond so differently (linear vs quadratic in the curvature).
>
> **Reference:** the equivalent flat model of tutorial 05.
>
> **Cost:** production mesh, hours per case; the figures come from production runs.

**Goal:** see how a smooth change of the tube radius moves the modes of a skyrmion sitting on it. We compare a
cylinder, a bulge and a neck, with a Néel skyrmion (interfacial DMI along the normal) and with a Bloch skyrmion
(bulk DMI). For each case we look at:
* which modes shift;
* how much the skyrmion changes size and shape;
* whether the shift is odd or even in the sign of the modulation, which tells the two DMI types apart.

**What it adds to tutorial 07.** Tutorial 07 gave the modes on a cylinder and identified them in the local frame.
Here the same measurement is repeated on six geometries and materials, and the comparison is the result. The
figures come from production runs (1 × 1 × 2 nm cells, started from relaxed states). `input.mx3` starts the same
runs from a seed; the section "Cheaper meshes" below explains why it cannot be made as cheap as tutorial 07.

## Physics

The outer radius of the tube is (chapter 4.2)

```math
R(z) = R_0 + A\,e^{-z^2/B^2}, \qquad R_0 = 100\ {\rm nm},\quad B = 400\ {\rm nm},
```

with $`A`$ = −20 nm (neck), 0 (cylinder) and +20 nm (bulge).

The skyrmion sits at z = 0, the centre of the modulation. There the mid-surface radius is 75, 95 or 115 nm, and the
meridional curvature $`\kappa_s = 2A/B^2`$ is small: the window (±64 nm) is much shorter than B. To a first approximation,
the skyrmion therefore sees a cylinder of a different radius. On a surface of mean curvature $`H`$, tutorial 05 gives:
* **Néel.** The curvature adds an effective DMI and anisotropy at first order: $`D_{\rm eff} = D + 2AH`$, $`K_c = K_{\rm eff} - 2DH - \dots`$
  A neck (larger H) has a larger D_eff and a lower K_c, so the skyrmion swells and softens. A bulge does the
  opposite. The change is **odd** in the sign of A.
* **Bloch.** The bulk DMI has no first-order curvature term. What remains is the exchange term $`A(H^2 + \Delta^2)`$, and the
  shift should be weak and closer to **even** in A. This is the parity test of the project's theory notes
  (`notes/theory_modes`).

The material is the effective Pt/Co/Ta multilayer of tutorials 03, 04 and 07 (Woo *et al.*, Nat. Mater. **15**,
501 (2016)): M_s = 68.4 kA/m, A_ex = 1.33 pJ/m, K_u = 20.0 kJ/m³ along the normal, 10 nm shell, full dipolar
interaction. The DMI is either:
* Néel: D = f·1.3 mJ/m², interfacial along the normal (`ext_DindAlongNormal`);
* Bloch twin: bulk D = f·1.1 mJ/m², with f = 0.9/7.9 the magnetic fraction. The Bloch D was chosen so that the flat
  film has the same skyrmion radius (12.6 nm against 12.4 nm Néel).

## Where the figures come from

The relaxed states are the project's production relaxations (1 nm cells, z ∈ [−100, 100] nm, dynamics with
α = 0.5 and `RunWhile(MaxTorque > 2e-4)`):
* `ml_R100_cyl`, `ml_R100_Am20_B400_v3cont` and `ml_R100_Ap20_B400_v3` for Néel;
* `blo_D11_R100_A0`, `blo_D11_R100_Am20_B400` and `blo_D11_R100_Ap20_B400` for Bloch.

Each state was then:
1. cropped to z ∈ [−64, 64] nm and averaged to 2 nm along z;
2. re-relaxed (α = 0.5, MaxTorque < 10⁻⁴);
3. rung down with α = 0.01 and a sinc pulse along x, y and z ($`f_c`$ = 40 GHz, t₀ = 75 ps, 2 mT) for 3 ns, with the
   table every 5 ps.

The template is `studies/S1_strain_sensor/tube.mx3.tmpl` at zero strain. The runs are in `~/micromagnetism/run/`
on the cluster:

| material | A (nm) | run |
|---|---|---|
| Néel | −20 | `20261230-211723_S1tube_neel_A-20_e+0_1a974587` |
| Néel | 0 | `20261230-211733_S1tube_neel_A+0_e+0_1a974587` |
| Néel | +20 | `20261230-221902_S1tube_neel_A+20_e+0_1a974587` |
| Bloch | −20 | `20261230-211729_S1tube_bloch_A-20_e+0_1a974587` |
| Bloch | 0 | `20261230-211741_S1tube_bloch_A+0_e+0_1a974587` |
| Bloch | +20 | `20261231-143328_S1tube_bloch_A+20_e+0_1d52d27f` (made for this tutorial) |

The Bloch bulge was missing from the S1 study. It was generated with the same script
(`gen_s1.py tube --mat bloch --A 20 --eps 0`) and run with build 1d52d27f instead of 1a974587. The only change
between the two builds that could matter here is the fix of the magnetoelastic energy, and the strain is zero.

## Run

**Your own run (`input.mx3`).** It uses the same material, profiles and window as the production runs, but starts
from a seed instead of a relaxed state. The cells are 1 × 1 × 2 nm for Néel, as in production, and 1 × 1 × 1 nm for
Bloch (see "Cheaper meshes"). The run has two stages:
* relaxation: 1 ns of dynamics with α = 0.5, then on until MaxTorque < 2 × 10⁻⁴;
* ringdown: 4 ns, as in tutorial 07.

It needs no production state. Each case takes a few hours on an RTX 2080 Ti. Choose
the case with the two lines at the top:

```go
profile := "profiles/R100_A0_B400.txt"   // R100_A-20_B400.txt (neck), R100_A20_B400.txt (bulge)
bloch   := false                         // true: Bloch twin
```

The profiles were made with `python tools/profile.py gaussian --R0 100 --A <A> --B 400 --zmin -70 --zmax 70`.
Copy `input.mx3` once per case (e.g. `neel_Am20.mx3`) so the outputs do not overwrite each other, then:

```bash
mumax3 neel_Am20.mx3 neel_A0.mx3 neel_Ap20.mx3 bloch_Am20.mx3 bloch_A0.mx3 bloch_Ap20.mx3   # hours each
python ../../tools/skyrmion_info.py neel_A0.out/mn_relaxed.ovf                              # size and shape
PYTHONPATH=../../tools python -m mmfmr spectrum neel_A0.out --m m.region1x \
    --pulse sinc:fc=40e9,t0=75e-12,b=2e-3 --dt 5 --subtract linear                           # one spectrum
python check.py --run neel:-20:neel_Am20.out --run neel:0:neel_A0.out --run neel:20:neel_Ap20.out \
                --run bloch:-20:bloch_Am20.out --run bloch:0:bloch_A0.out --run bloch:20:bloch_Ap20.out -o results
```

`check.py` does the following for every run:
* It measures the skyrmion in `mn_relaxed.ovf`: r_eq from the core area (m·n < 0) divided by the shell thickness,
  and σ_z and σ_arc as in `tools/skyrmion_info.py`.
* It computes Im χ of the normal (`m.region1x`) and axial (`m.region1z`) responses around the skyrmion.
* It extracts the frequencies with the matrix pencil.
* It follows three modes from case to case:
  * the breathing mode, the strongest normal line;
  * the second normal line, the strongest one above 1.4× the breathing frequency;
  * the in-plane mode, the strongest axial line.
* It splits each shift into an odd part, [f(+20) − f(−20)]/2, and an even part, [f(+20) + f(−20)]/2 − f(0).

The figures of this README come from the production runs:

```bash
R=~/micromagnetism/run
python check.py --run neel:-20:$R/20261230-211723_S1tube_neel_A-20_e+0_1a974587 \
  --run neel:0:$R/20261230-211733_S1tube_neel_A+0_e+0_1a974587 --run neel:20:$R/20261230-221902_S1tube_neel_A+20_e+0_1a974587 \
  --run bloch:-20:$R/20261230-211729_S1tube_bloch_A-20_e+0_1a974587 --run bloch:0:$R/20261230-211741_S1tube_bloch_A+0_e+0_1a974587 \
  --run bloch:20:$R/20261231-143328_S1tube_bloch_A+20_e+0_1d52d27f -o results
```

## Results (production runs, 1 × 1 × 2 nm cells)

**Skyrmion size and shape** (`sizes.csv`, `skyrmions.png`):

| | neck A = −20 | cylinder | bulge A = +20 |
|---|---|---|---|
| Néel r_eq (nm) | 25.3 | 20.8 | 18.6 |
| Néel σ_z/σ_arc | 1.30 | 1.17 | 1.09 |
| Bloch r_eq (nm) | 11.0 | 10.9 | 9.9 |
| Bloch σ_z/σ_arc | 0.99 | 0.99 | 1.02 |

**Mode frequencies** (matrix pencil, GHz; `parity.csv`):

| material | mode | neck | cylinder | bulge | odd part | even part |
|---|---|---|---|---|---|---|
| Néel | breathing | 1.663 | 2.151 | 2.453 | +0.395 | −0.093 |
| Néel | second normal line | 3.250 | 4.768 | 6.213 | +1.482 | −0.036 |
| Néel | in-plane (n = +1 gyration) | 8.133 | 9.326 | 10.039 | +0.953 | −0.240 |
| Bloch | breathing | 3.201 | 3.057 | 3.127 | −0.037 | +0.107 |
| Bloch | in-plane | 10.843 | 10.870 | 11.094 | +0.126 | +0.098 |

The identification of the Néel cylinder modes (breathing n = 0, in-plane n = +1) is from tutorial 07. The 3 ns
ringdowns give a bin of 0.33 GHz, and the matrix pencil resolves well below it: the S1 study finds the same
frequencies from Lorentzian fits within the bin.

## What to look at

* **Néel: everything shifts, and the shift is odd** (`spectra.png`, `shifts.png`).
  * From neck to bulge, all three modes go up monotonically: the breathing mode by 0.8 GHz, the second line by
    3.0 GHz and the in-plane mode by 1.9 GHz.
  * The odd part dominates in every mode: +0.40 against −0.09 GHz for breathing, +1.48 against −0.04 for the second
    line, +0.95 against −0.24 for the in-plane mode.
  * This is the first-order curvature DMI. The neck has a larger D_eff, so the skyrmion is larger (25.3 nm) and
    softer, and every mode is lower. The bulge does the opposite.
  * The response is not symmetric, though. For the breathing and in-plane modes the neck shift is 1.6–1.7 times
    the bulge shift (−0.49 against +0.30 GHz, and −1.19 against +0.71 GHz): that is the negative even part. The
    second line is nearly symmetric (−1.52 against +1.45 GHz).
* **Néel: the second normal line grows with the elongation.**
  * Its pencil amplitude, relative to the breathing mode, is 0.015 on the bulge, 0.063 on the cylinder and about
    0.4 on the neck. On the neck it shows as two unresolved components at 3.25 and 3.28 GHz.
  * Over the same three cases σ_z/σ_arc goes 1.09 → 1.17 → 1.30: the skyrmion is stretched along the axis. A field
    that is uniform over the skyrmion only couples to a deformation mode through the ellipticity.
  * Mode maps identify it, though on a coarser mesh. The 2 nm neck run (`t07v2_neel_A-20`, see "Cheaper meshes";
    its skyrmion is smaller than in production, r = 21.5 nm) has `ext_ModeMaps` from 1 to 4.5 GHz. Its second
    normal line is at 4.60 GHz, and the map at 4.25 GHz is 95 % n = −2. (`python -m mmfmr modes` prints n = +2,
    in its own sign convention; see tutorial 07.)
  * So the second line is the **elliptical mode**: a two-lobed deformation that turns clockwise seen from outside.
    The elongated skyrmion makes it visible to a uniform field. The weak 5.4 GHz line of the cylinder in tutorial
    07, which carries some |n| = 2 weight, is most likely the same mode.
* **Bloch: almost no shift, and no clear parity.**
  * The breathing mode moves by at most 0.14 GHz (+0.14 at the neck, +0.07 at the bulge). Its even part (+0.107)
    is larger than its odd part (−0.037): the frequency is higher on both sides of the cylinder.
  * The in-plane mode is the same at the neck and on the cylinder (10.84 and 10.87 GHz) and rises at the bulge
    (11.09).
  * The size is the same at the neck and on the cylinder (11.0 and 10.9 nm) but drops to 9.9 nm at the bulge.
  * The Néel shifts are larger: 3.5–4 times for the breathing mode, and up to 40 times for the in-plane mode at the
    neck. As expected, a bulk DMI does not feel the curvature at first order.
* **Caveat for the Bloch parity.** The drop of the Bloch skyrmion between A = 0 and the bulge is an open point of
  the project. In the 1 nm production relaxations the core area falls by 15 % from A = 0 to A = +10 nm, and then
  only a little up to +20. On the neck side it is flat. Seed and energy-landscape tests are running
  (`studies/S2_energy_landscape`). Until they are done, read the Bloch even part as "small", not as a measured
  even response: it rests on the A = 0 point.

## Cheaper meshes, and why `input.mx3` is not cheaper

Tutorial 07 runs in 20 minutes with 2 nm cells. Here we tried the same shortcut, and it fails. The runs below are
in `~/micromagnetism/run/` and all start from a seed.

**2 × 2 × 2 nm cells** (`20261231-2148xx_t07v2_{neel,bloch}_A{-20,0,20}_1d52d27f`; same protocol as `input.mx3`,
with a 20 nm Néel seed and a 14 nm Bloch seed):

| | neck | cylinder | bulge |
|---|---|---|---|
| Néel r_eq, 2 nm (production) | 21.5 (25.3) nm | 19.6 (20.8) nm | **12.4** (18.6) nm |
| Néel breathing, 2 nm (production) | 2.07 (1.66) GHz | 2.12 (2.15) GHz | **3.13** (2.45) GHz |
| Néel second line, 2 nm (production) | 4.60 (3.25) GHz | 5.43 (4.77) GHz | — (6.21) GHz |
| Néel in-plane, 2 nm (production) | 9.18 (8.13) GHz | 9.74 (9.33) GHz | **11.80** (10.04) GHz |
| Bloch | collapsed | collapsed | collapsed |

* The cylinder is fine, as in tutorial 07.
* The neck skyrmion is too small, because the elongated neck skyrmion grows slowly and the coarse mesh stops it
  early.
* The bulge skyrmion relaxes to two thirds of its size, so its spectrum is wrong.
* The Bloch skyrmion (r ≈ 10 nm) disappears in all three geometries. Only the in-plane line of the background is
  left, at 11.90–12.00 GHz.
* With 2 nm cells the Néel shifts even change parity: the even part becomes +0.48 GHz for the breathing mode.

**Production mesh from a seed** (relaxation only):
* `20270101-172259_t07v3relax_neel_A20_1d52d27f`, Néel bulge, 1 × 1 × 2 nm cells: 5404 core cells and
  σ_z/σ_arc = 1.086. The production state has 5412 and 1.086, and the total energies agree to seven digits
  (−1.538947 × 10⁻¹⁷ J). So `input.mx3` reproduces the production relaxation.
* `20270101-172258_t07v3relax_bloch_A20_1d52d27f`, Bloch bulge, 1 × 1 × 2 nm cells, 12 nm seed: collapses. The
  uniform state reached has a lower energy (−1.65861 × 10⁻¹⁷ J) than the production state with a skyrmion
  (−1.63362 × 10⁻¹⁷ J): the Bloch tube skyrmion is metastable, and on this mesh the seed does not find it.
* `20270101-175408_t07v3relax_bloch_A20_c1_1d52d27f`, Bloch bulge, 1 × 1 × 1 nm cells, 12 nm seed: survives, with
  r_eq = 10.1 nm and σ_z/σ_arc = 1.02. The production value is 9.9 nm and 1.02. This is why `input.mx3` uses 1 nm
  cells along z for Bloch.

The ringdowns of `input.mx3` on the production mesh were not rerun here (hours per case). The figures above come
from the production ringdowns.

## Try next

* Add the intermediate amplitudes A = ±10 nm (`tools/profile.py gaussian --A ±10 …`) and check that the Néel shift
  is linear in A, as an odd first-order effect should be.
* Change B: the theory notes predict that the sign of the Néel shift changes near B ≈ √2 R. B = 400 nm is far
  above it.
* Add `ext_ModeMaps(m, 1e9, 7e9, 0.25e9)` to the Néel cylinder and bulge runs and follow the n = 0 and n = −2 maps
  with the `check.py` of tutorial 07 (`--profile profiles/R100_A20_B400.txt` for the bulge).
* Strain the tubes (`studies/S1_strain_sensor`): the same geometries under an axial force.

## Files

* `input.mx3`, `profiles/`: the run from a seed (choose `profile` and `bloch`).
* `check.py`: the comparison (sizes, spectra, mode tracking, parity), run where the data are.
* `figures/`: `spectra.png`, `shifts.png`, `skyrmions.png`, `sizes.csv`, `modes.csv` (all Lorentzian and pencil
  lines), `parity.csv` and `summary.json`, from the production runs above.

## Expected figures

**`spectra.png`**: Im χ of the normal and axial responses for the neck, cylinder and bulge (half-Hann window, each
panel normalized to its largest peak).

![spectra](figures/spectra.png)

**`shifts.png`**: shift of the tracked modes from the cylinder, skyrmion radius and elongation against A.

![shifts](figures/shifts.png)

**`skyrmions.png`**: m·n unrolled around the skyrmion (z horizontal, arc length vertical) for the six cases.

![skyrmions](figures/skyrmions.png)
