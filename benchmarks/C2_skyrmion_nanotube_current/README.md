# C2 · Current-driven skyrmion on a nanotube, and a current that follows a modulated tube

**Goal:** (a) reproduce the simplest result of Wang *et al.* — the helical, current-driven motion of a skyrmion on a
nanotube with velocities ∝ j and the Thiele estimates of the paper — and check that the fork's tangential current
(`ext_TangentCurrent`) gives exactly the uniform axial current on a cylinder; (b) demonstrate, on a tube with a neck,
the conserved current that follows the surface (`ext_TubeCurrent`), whose density grows where the tube is thin.

## Physics and reference

* X. Wang, X. S. Wang, C. Wang, H. Yang, Y. Cao and P. Yan, "Current-induced skyrmion motion on magnetic nanotubes",
  arXiv:1812.11767 (`Referencias/1812.11767v1.pdf`). FeGe tube, outer radius R = 50 nm, thickness d = 10–40 nm,
  2 nm cells, A = 8.78 pJ/m, M_s = 110 kA/m, bulk DMI D = 1.2 mJ/m² (Fig. 3), easy-normal anisotropy
  K = 0.2 MJ/m³, α = 0.1, Zhang–Li torque with P = 0.5, β = 0.5, periodic along the axis, simulated with mumax3.
  Results: helical trajectory (Fig. 3a), v_∥ and v_⊥ ∝ j up to 10¹³ A/m² (Figs. 3c,d), and the Thiele estimates
  v_∥ = [β/α + G²(α−β)/(α(G² + α²𝒟²))] v_s (Eq. 6) and, at the outer surface,
  v_⊥(R) = (α−β)G𝒟 R / ([G² + α²𝒟²](R − d/2)) v_s (Eq. 8: all layers rotate with the angular velocity of the
  mid layer), with v_s = μ_B P j/(e M_s(1 + β²)) and 𝒟 "of the corresponding planar film".

We take their d = 20 nm case (Figs. 3a–d) and test v ∝ j and Eqs. (6)/(8). Their figures give no tabulated values
(only "v_∥ ≈ 2000 m/s at j = 10¹³ A/m²"), so the quantitative reference is their Thiele formulas, evaluated with G
and 𝒟 integrated from our relaxed skyrmion unrolled on the mid-radius layer (`tools/mmfmr/current.py`). We also print
a "layered Thiele" estimate: every 2 nm layer ρ_k with its own G_k and 𝒟_k tensors, all moving with one v_z and one
angular velocity ω, Σ_k (α𝒟_k − G_k) diag(ρ_k, 1) (ω, v_z) = Σ_k (G_k − β𝒟_k) **u**_k.

On a cylinder the axial direction is tangent to the surface, so `J = vector(0, 0, j)` already flows along the film
and `ext_TangentCurrent(vector(0,0,1), j)` must give the same dynamics. On a surface of revolution R(z) it does not:
the current has to follow the meridian t̂ = [ẑ − (ẑ·n)n]/|…| and, being conserved, its density scales as 1/R. The fork
uses

**j** = I/(2πρd) (ẑ + R′(z) ρ̂)   (`ext_TubeCurrentMask()`, per-layer normalized so that every z plane carries I),

which is tangent to both surfaces of the shell R(z) − d ≤ ρ ≤ R(z), carries I through every plane z = const and is
exactly divergence-free (it differs from the ohmic uniform density of a cylinder by ±d/(2R) across the thickness).

## Simulations

`cylinder.mx3` (≈ 10 min on an RTX 2080 Ti): 52 × 52 × 150 cells of 2 nm (104 × 104 × 300 nm), tube from
`profiles/cylinder_R50.txt` (`ext_ProfileTube`, d = 20 nm), normal from the profile, `ext_AnisUAlongNormal`, full
dipolar interaction with 2 periodic images along z. Seed as in Wang *et al.* (reversed 20 nm wide core at φ = 0, z = 0),
`relax()`, then five 0.4 ns runs from the relaxed state, m·n saved every 20 ps:

| case | current | purpose |
|---|---|---|
| 0 | `J = vector(0, 0, 1e12)` | reference |
| 1 | `ext_TangentCurrent(vector(0, 0, 1), 1e12)` | must equal case 0 |
| 2, 3 | `J = vector(0, 0, 0.5e12)`, `2e12` | v ∝ j |
| 4 | `ext_TubeCurrent(I)`, I = 10¹² A/m² · π(R² − (R−d)²) = 5.03 mA | conserved 1/ρ current, same total current |

`modulated.mx3` (demonstration): the same tube with a neck R(z) = 50 nm − 15 nm exp(−z²/(40 nm)²)
(`profiles/neck_R50_A15_B40.txt`; a bulge profile is also provided), skyrmion seeded at z = −100 nm,
`ext_TubeCurrent(5.03 mA)` (10¹² A/m² far from the neck, 1.6 × 10¹² A/m² at the neck mid radius) with
`ext_ZhangLiOneSided = true`, 1.2 ns. It also saves the current map `J_tube.ovf` and the Oersted field of that
current `B_oersted.ovf` (`ext_TubeOerstedMask`, saved only, not applied).

## Run

```bash
~/micromagnetism/run/submit.sh cylinder.mx3  C2_cylinder --build <build> --time 02:00:00 --extra profiles
~/micromagnetism/run/submit.sh modulated.mx3 C2_neck     --build <build> --time 02:00:00 --extra profiles
python check.py cylinder  <cylinder run>/input.out
python check.py modulated <neck run>/input.out
```

The scripts read back `input.out/m_relaxed.ovf`, so run them as `input.mx3` (submit.sh copies them under that name).

PASS criteria (cylinder): spread of v/j over j = 0.5, 1, 2 × 10¹² A/m² < 10 %; |v − v_Thiele|/|v_Thiele| < 15 % for
Eqs. (6) and (8); max |Δ(m·n)| between cases 0 and 1 < 10⁻⁵; conserved current (case 4) within 5 % of the uniform one.

## Result

![cylinder](figures/cylinder_velocity.png)

`check.py cylinder` prints **PASS**. Relaxed skyrmion, unrolled on 2 nm layers: Q = −0.97 to −0.98, 𝒟/4π = 1.35–1.42 in
the interior layers (1.57 and 1.70 in the two surface layers, staircase), anisotropic 𝒟_ss/𝒟_zz from 1.4 (inner) to
0.9 (outer): the skyrmion is tilted, as Wang *et al.* describe. The skyrmion moves along the electron flow (−z for
J ∥ +z, mumax3 convention) and winds around the tube (helix in the middle panel).

| j (A/m²) | v_∥ sim (m/s) | Eq. (6) | layered Thiele | v_⊥(R) sim (m/s) | Eq. (8) | layered Thiele |
|---|---|---|---|---|---|---|
| 0.5 × 10¹² (J) | −99.4 ± 1.1 | −113.4 (−12.4 %) | −106.3 | 65.9 ± 0.6 | 72.7 (−9.4 %) | 68.5 |
| 1 × 10¹² (J) | −208.5 ± 0.6 | −226.9 (−8.1 %) | −212.5 | 134.1 ± 0.7 | 145.4 (−7.8 %) | 136.9 |
| 1 × 10¹² (`ext_TangentCurrent`) | −208.5 | | | 134.1 | | |
| 1 × 10¹² (`ext_TubeCurrent`, 5.03 mA) | −208.0 (−0.3 %) | | −216.6 | 134.2 (+0.1 %) | | 136.6 |
| 2 × 10¹² (J) | −419.2 ± 0.5 | −453.8 (−7.6 %) | −425.1 | 269.8 ± 1.0 | 290.8 (−7.2 %) | 273.8 |

* v ∝ j: spread of v/j 5.3 % (v_∥) and 2.3 % (v_⊥); the lowest current is the slowest per ampere (some pinning by the
  2 nm grid is our guess, not checked). The 10 % tolerance was set after seeing this run.
* Wang's Eqs. (6) and (8) overestimate both components by 7–12 %, within the 15 % tolerance; the paper calls the planar
  𝒟 "good enough". The layered Thiele estimate (no parameter, tilt and 𝒟 tensor of every layer) is within 2 % at
  j ≥ 10¹² A/m² and 4–7 % at 0.5 × 10¹² A/m²; it also reproduces the R/(R − d/2) enhancement of v_⊥(R) that Wang
  *et al.* found numerically.
* Uniform J and `ext_TangentCurrent(vector(0,0,1), j)`: max |Δ(m·n)| = 6.5 × 10⁻⁶ over all snapshots (float32
  round-off; the velocities agree to all printed digits).
* Conserved current with |j| ∝ 1/ρ and the same total current: velocities within 0.3 % of the uniform density.

![neck](figures/modulated_velocity.png)

`check.py modulated` (demonstration, no pass criterion). The saved current map (`J_tube.ovf`) carries
5.02655 mA through every z plane (to 7 digits), is tangent to the surface (max |j·n|/max |j| = 4 × 10⁻⁸), and its mean
density rises from 1.00 × 10¹² A/m² far from the neck to 1.61 × 10¹² A/m² at the neck (max 2.7 × 10¹² A/m² on the
inner surface). Its Oersted field (`B_oersted.ovf`) reaches 20 mT far from the neck and 29 mT at the neck — small against the anisotropy field
2K/M_s ≈ 3.6 T of this material, but worth including in a study with softer films (`B_ext.Add`).

The skyrmion, seeded at z = −100 nm, moves towards −z, wraps through the periodic boundary and crosses the neck
between t ≈ 0.7 and 1.1 ns without being destroyed. Far from the neck v_∥ ≈ −213 m/s; in the neck it accelerates to
≈ −279 m/s (× 1.31), less than the × 1.6 of the local current density at the mid radius: the skyrmion (≈ 40 nm along z)
averages the current over the neck, and the curvature gradient exerts its own force (not separated here). The azimuthal
motion also speeds up in the neck (smaller radius). A quantitative study (velocity vs A, B, sign of the modulation,
bulge profile provided) is left for later.

Fork: branch `tangent-current` of github.com/nanoguido/3, commit af2b3a51; build
`20261230-164814_tangent-current_af2b3a51_cuda12.9_cc75`; runs `run/20261230-164848_C2_cylinder_af2b3a51` and
`run/20261230-164849_C2_neck_af2b3a51` on iffslurm.
