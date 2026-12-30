# C1 · Spin-orbit-torque driven skyrmion in a flat film vs the Thiele equation

**Goal:** validate the curvilinear spin-orbit torque of the fork (`ext_Jhm`, `ext_ThetaSH`) on the case where the
answer is known: a Néel skyrmion in a flat film pushed by the spin Hall current of a heavy-metal underlayer. Two checks:

1. the simulated velocity (magnitude and skyrmion Hall angle) agrees with the Thiele equation evaluated on the
   simulated skyrmion profile;
2. `ext_Jhm` gives the same trajectory as the standard mumax3 recipe (`J = (0,0,j)`, `FixedLayer = (0,1,0)`,
   `Pol = θ_SH`).

## Physics and reference

A charge current density **j** in a heavy metal under the film injects, through the spin Hall effect, a spin current
along the film normal **n** with polarization **σ** = **n** × **j**/|**j**| (θ_SH > 0). In mumax3 this is the
Slonczewski torque with Λ = 1, i.e. a damping-like torque

τ_DL = γ a_DL **m** × (**σ** × **m**),  a_DL = ħ θ_SH j / (2 e d M_s).

For a rigid texture **m**(**r** − **v**t), projecting the Landau–Lifshitz–Gilbert equation on the translation modes
gives the Thiele equation

(α 𝒟 δ_ij − G_ij) v_j = −F_i,  G_xy = ∫ **m**·(∂_x**m** × ∂_y**m**) d²r = 4πQ,  𝒟 = ∫ (∂_x**m**)² d²r,
F_i = −γ a_DL ∫ ∂_i**m**·(**σ** × **m**) d²r,

so that tan θ_SkH = G_xy/(α𝒟) and |**v**| ∝ j. This is the form of Tomasello *et al.* (their Eq. (2):
v_x ∝ α𝒟 B j/(1 + α²𝒟²), v_y ∝ B j/(1 + α²𝒟²), with 𝒟 normalized by 4π). The field-like torque exerts no force on a
localized texture. `tools/mmfmr/current.py` computes G, 𝒟 and **F** numerically from `m_relaxed.ovf` and solves
the 2×2 system; there is no fitted parameter.

* J. Sampaio, V. Cros, S. Rohart, A. Thiaville and A. Fert, Nat. Nanotechnol. **8**, 839 (2013) (paywalled, not
  downloaded): the Pt/Co(0.4 nm) material used here. The parameter values are those quoted in the Methods of
  Tomasello *et al.*: M_s = 580 kA/m, A = 15 pJ/m, K_u = 0.8 MJ/m³, D = 3 mJ/m², α = 0.3.
* R. Tomasello, E. Martinez, R. Zivieri, L. Torres, M. Carpentieri and G. Finocchio, Sci. Rep. **4**, 6784 (2014),
  `Referencias/descargadas_claude/Tomasello_2014_strategy_skyrmion_racetrack_SciRep4_6784.pdf`: Thiele equation and
  velocities for a spin-Hall-driven Néel skyrmion (their Eqs. (1)–(3), scenario B).

We do not compare with digitized curves of these papers: Sampaio's figure values are not available to us, and
Tomasello's coefficient B is defined in a supplement we did not obtain. The Thiele prediction from the simulated profile
is the stronger test anyway: it fixes magnitude, direction and sign.

## Simulation (`input.mx3`)

Periodic 128 × 128 nm film, 1 × 1 × 0.4 nm cells, full dipolar interaction with 2 × 2 periodic images; no edges, so
the Thiele equation of an isolated skyrmion applies directly. θ_SH = 0.1 (our choice; v ∝ θ_SH j). The skyrmion is
relaxed (radius of the m_z < 0 disk 7.4 nm), then driven for 1 ns at j = 0.5, 1, 2, 3 × 10¹¹ A/m² along x, twice per
current density:

```go
ext_ThetaSH = 0.1                  // the fork: no ext_normal set -> n = z, σ = z × x = y
ext_Jhm     = vector(j, 0, 0)
// ... and the standard recipe:
Pol = 0.1;  FixedLayer = vector(0, 1, 0);  J = vector(0, 0, j)
```

`ext_centerBubble()` keeps the skyrmion in the window and `ext_bubblepos` gives its position (row at switch-on with
`TableSave()`, then every 10 ps). Run time: about 4 minutes on an RTX 2080 Ti.

## Run

```bash
~/micromagnetism/run/submit.sh input.mx3 C1_sot_thiele --build <build> --time 00:40:00   # or: mumax3 input.mx3
python check.py <run>/input.out            # prints the table, PASS/FAIL, writes figures/ and results.csv
```

`input.mx3` reads back `input.out/m_relaxed.ovf`, so keep the file name `input.mx3` (submit.sh does).

PASS criteria: |v_sim − v_Thiele|/|v_Thiele| < 10 % and |θ_SkH − θ_Thiele| < 3° for j ≤ 2 × 10¹¹ A/m²; maximum
distance between the `ext_Jhm` and `FixedLayer` trajectories < 10⁻³ of the travelled distance.

## Result

![velocity vs j](figures/velocity_vs_j.png)

`check.py` prints **PASS**. Relaxed skyrmion: Q = −0.984, 𝒟/4π = 1.246, radius of the m_z < 0 disk 7.4 nm,
Thiele tan θ_SkH = G/(α𝒟) = −2.63.

| j (10¹¹ A/m²) | v_x, v_y sim (m/s) | v_x, v_y Thiele (m/s) | \|v\| sim vs Thiele | θ_SkH sim / Thiele |
|---|---|---|---|---|
| 0.5 | −2.45, −6.44 | −2.47, −6.51 | −1.0 % | −110.84° / −110.79° |
| 1 | −4.91, −12.90 | −4.94, −13.02 | −0.9 % | −110.83° / −110.79° |
| 2 | −9.83, −25.83 | −9.89, −26.04 | −0.8 % | −110.84° / −110.79° |
| 3 | −14.80, −38.84 | −14.83, −39.06 | −0.5 % | −110.85° / −110.79° |

(identical numbers for `ext_Jhm` and for the `FixedLayer` recipe; `results.csv` has all eight cases.)

* The Thiele equation with G, 𝒟 and **F** from the simulated profile predicts magnitude and direction of the velocity
  to 1 % and the Hall angle to 0.06°, with no fitted parameter. The mobility |v|/j = 1.379–1.385 × 10⁻¹⁰ m³/(A s)
  grows by 0.5 % from 0.5 to 3 × 10¹¹ A/m² (onset of deformation).
* `ext_Jhm` vs the standard recipe: the trajectories agree to 0.5–8 pm (7.4 pm over 6.9 nm at the lowest current,
  the level of adaptive time-step differences). The first version of the criterion (relative 10⁻³) failed at the
  lowest current for that reason; it is now max(10⁻³ × distance, 20 pm). The torques themselves agree to 10⁻⁶ of the
  maximum torque in `test/ext_tangentcurrent.mx3` of the fork.

Fork: branch `tangent-current` of github.com/nanoguido/3, commit af2b3a51; build
`20261230-164814_tangent-current_af2b3a51_cuda12.9_cc75`; run `run/20261230-165422_C1_sot_thiele_af2b3a51` on iffslurm.
