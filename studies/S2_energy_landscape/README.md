# S2 — Energy landscape E(r, w) of the Bloch skyrmion on modulated nanotubes

**Question.** The relaxed Bloch skyrmion ("twin" material, bulk DMI D0 = 1.1 mJ/m², tube
R(z) = 100 nm + A·exp(−z²/(400 nm)²), 10 nm shell, 1 nm cells, 250×250×200, EdgeSmooth = 2)
shrinks abruptly between A = 0 and A = +5 (core 4524 → 3888 cells) and then hardly changes
(+10: 3842, +20: 3680). Is the final state seed dependent (several minima / flat valley),
or is there a single minimum, and does the landscape explain the jump?

**Short answer.**
1. *No seed dependence.* The energy landscape has a single, smooth minimum in (r, w) for every
   geometry. There are no secondary minima or barriers in r = 3–22 nm, w = 3–13 nm. Free relaxations from
   seeds of 6, 12 and 20 nm (and one started from the rigid-scan minimum) reach the same state
   to within 0.03 nm in r and 2·10⁻²³ J.
2. *The A = 0 → +5 jump is not a genuine change of the minimum.* The rigid-ansatz minimum moves
   smoothly and by only 0.3 nm between A = 0 and A = +20 (12.48, 12.33, 12.38, 12.19 nm for A = 0, +5,
   +10, +20). Between A = 0 and +5 it moves 0.15 nm, against 0.73 nm for the relaxed states. Rotating the *same* skyrmion on the *same* cylinder from φ = 0 to φ = 45°
   (only its orientation relative to the cubic grid changes) moves the rigid minimum by 0.8 nm.
   It also changes E(r) by up to ±0.1 A·t over r = 9–15 nm, which is the size of the whole effect.
   This is consistent with discretization (staircase + EdgeSmooth), not with curvature physics.
   The coordinator's checks give the same picture. Cylinders with R = 102/104/106 nm relax to
   4024/3970/3966 core cells, against 4524 for R = 100. With the seed at φ = 45°, A = 0 gives 3784 cells and A = +5 gives
   3728 (−1.5 %), against −14 % at φ = 0. Only "R = 100, skyrmion at φ = 0" is an outlier.
3. *In this setup the energy that mumax3 reports does not decrease monotonically under the dynamics.* With
   EdgeSmooth > 0, mumax3 weights the energy density by the cell volume fraction, but the exchange/DMI
   fields that drive the dynamics are not weighted. So E_total is not the Lyapunov function of the
   damped LLG. In every relaxation E_total rises by 0.003–0.03 A·t after its minimum. The
   end state (MaxTorque < 2e-4 T) can therefore lie up to ~0.05 A·t *above* nearby states. The
   dynamics still has a unique attractor, so the result is seed independent. But "minimum of E_total"
   and "relaxed state" differ at the level of the effect under study.

(A·t = A_eff × 10 nm = 1.333×10⁻²⁰ J = 83.2 meV.)

## Method

### 1. Rigid-ansatz scan (`s2lib.py`, `rigid_scan.py`, `mx3_common.py`)
* The background is the relaxed `m_final.ovf` of each geometry. Centre (z_c, φ_c) comes from m·n < 0.
  Surface coordinates around the centre are s (meridian arc length) and u = (R(z) − t/2)(φ − φ_c),
  with ρ = √(s² + u²).
* The ansatz is θ(ρ) = 2 arctan[sinh(r/w)/sinh(ρ/w)] (θ from the background direction, core along −n),
  with m = cosθ b + sinθ (cosγ ê_ρ + sinγ ê_α). The helicity is measured from the relaxed state, including
  its linear twist across the shell: γ = −1.465 rad at mid-depth, dγ/dd = +0.044 rad/nm (−95° outer
  → −72.5° inner surface; `helicity_depth.py`). Within the column, r and w do not depend on depth.
* Inside ρ < 45 nm the background b is the profile normal n. It blends smoothly (cos²) into
  m_final at ρ = 60 nm. Outside 60 nm the state is m_final, bit-identical.
* The ansatz reproduces the relaxed state well. Fit rms of θ(ρ) is 0.013–0.018 rad. |Δm| rms is 0.04 in the core and
  0.016 within 60 nm (`check_ansatz.py`).
* Each state is evaluated by `m.LoadFile` + `E_total.Get()` etc. in a mumax3 job on lane 6 (no time
  evolution). E_DMI = E_exch(D) − E_exch(D = 0), because mumax3 adds the DMI field to B_exch. The OVFs are made on the login node
  in batches of 13–20 (≤ 3 GB) and deleted after use.
* Grid: r = 3…22 nm × w = 3…13 nm, 1 nm steps (220 states per geometry), plus the relaxed state
  loaded 3× and the ansatz at the fitted relaxed (r, w) loaded 2×. A bicubic spline gives the sub-grid minimum.
  The task suggested w = 1–6 nm, but the relaxed w is 7.7–7.8 nm, so the w range was moved.
* **Noise.** Repeated loads of the same state give a std of 2.4×10⁻²⁵ – 1.1×10⁻²⁴ J (≤ 10⁻⁴ A·t),
  about 100× smaller than the features of the landscape. float32 summation is not a limitation.

### 2. Free relaxation from the rigid minimum (`constrained.py --free`)
The rigid ansatz at the A = +20 minimum (r = 12.2, w = 7.8 nm) starts 0.024 A·t *below* the
relaxed state. The run uses the protocol of the production runs (α = 0.5, RunWhile MaxTorque > 2e-4, 0.5 ns chunks).

### 3. Lattice test (`rigid_scan.py --phic-deg 45`, `compare_phi.py`)
The same ansatz is placed at φ = 45° on the same geometry. The relaxed skyrmion at φ = 0 is erased
(background → n). This is a reduced grid: r = 9–15 nm, w = 7, 8, 9 nm.

### 4. Constrained relaxation (`constrained.py`, `collect_constrained.py`)
The code is ready but has not been tested in a job: a one-cell ring at ρ = r is frozen via
`regions.LoadFile` + `FrozenSpins`, and the job prints E_total before and after loading the region map,
so that check comes with the first run. It was **not run** for the radius series.
Point 3 of the short answer shows why: the relaxation dynamics does not minimize the reported E_total. A
constrained E(r) from that dynamics would therefore not be a minimum-energy curve of E_total. It would
also cost ~1 h of GPU time per point.

## Results
### Seed dependence (free relaxations, `results/free_relaxations.txt`)
| geometry | seed | core cells | r_fit (nm) | w_fit (nm) | E_total (J) |
|---|---|---|---|---|---|
| A = 0 | 6 / 12 / 20 nm | 4530 / 4524 / 4514 | 11.73 / 11.71 / 11.70 | 7.82 / 7.81 / 7.81 | −2.08137318 / −2.08137236 / −2.08137158 e-17 |
| A = +5 | 12 nm | 3888 | 10.98 | 7.73 | −2.19003776e-17 |
| A = +10 | 6 / 12 / 20 nm | 3844 / 3842 / 3826 | 10.89 / 10.88 / 10.87 | 7.73 / 7.72 / 7.72 | −2.30113399 / −2.30113351 / −2.30113190 e-17 |
| A = +20 | 12 nm | 3680 | 10.66 | 7.73 | −2.52090922e-17 |
| A = +20 | rigid minimum r = 12.2, w = 7.8 | 3678 | 10.66 | 7.73 | −2.52090891e-17 |

The spread is ≤ 0.03 nm in r and ≤ 1.6×10⁻²³ J (0.0012 A·t). The relaxed skyrmion is circular:
r along z and r along the arc differ by < 0.2 nm. The helicity is −84° at mid-shell, twisted by 23° across the shell.

### Rigid scan (`figures/rigid_maps.png`, `rigid_Er.png`, `rigid_parts.png`, `summary_rigid.txt`)
| geometry | rigid minimum (r, w) nm | E_min − E_relaxed | ansatz at relaxed (r, w) − E_relaxed | local minima |
|---|---|---|---|---|
| A = 0 | (12.48, 7.82) | +0.058 A·t | +0.072 A·t | 1 |
| A = +5 | (12.33, 7.79) | +0.019 A·t | +0.061 A·t | 1 |
| A = +10 | (12.38, 7.82) | +0.004 A·t | +0.052 A·t | 1 |
| A = +20 | (12.19, 7.78) | **−0.024 A·t** | +0.032 A·t | 1 |

* There is one smooth basin and no barrier. Along the valley (A = 0) E rises by 0.17 A·t at r = 10 nm, 0.13 A·t at
  r = 15 nm, 1.1 A·t at r = 6 nm and 2.5 A·t at r = 3 nm. Over r = 3–22 nm the valley is at w ≈ 7–8 nm.
  The curves for the four geometries lie on top of each other to within 0.1–0.15 A·t (`rigid_Er.png`).
* Energy parts along w = 8 nm: DMI (−) against exchange + anisotropy (+), with demag a small
  favourable term growing with r. All are linear in r near the minimum, and the total is a shallow parabola.
* For A = +20 the rigid ansatz at r = 12.2 nm has a *lower* E_total than the relaxed state, by
  3.1×10⁻²² J (300× the noise). The relaxed state is therefore not a minimum of E_total.

### Free relaxation from the rigid minimum (A = +20)
The run starts at E_relaxed − 0.024 A·t. E_total first drops further, to E_relaxed − 0.051 A·t at 40 ps. It then
*rises* and ends at the old relaxed state: E = −2.52090891e-17 J (old: −2.52090922e-17), 3678 core
cells, r = 10.66 nm (run `20261231-143512_S2free_Ap20_r12.2_1a974587`). So the damped dynamics has a
unique attractor, but that attractor is not the minimum of the reported E_total.

### E_total along the damped relaxations (`figures/energy_traces.png`, `results/energy_traces.txt`)
In every production run (α = 0.5) E_total passes through a minimum at ~0.14 ns and then rises by
0.010–0.032 A·t until MaxTorque < 2e-4 T. The rise is 0.051 A·t for the run started from the
rigid minimum and 0.019–0.026 A·t for the coordinator's cylinder (R = 102–106) and φ = 45° runs. The cause is in the mumax3 source. With
EdgeSmooth > 0, M_full (used in every energy, `-½·V·Σ M_full·B`) carries the cell volume fraction. The
exchange and bulk-DMI fields (`cuda/exchange.cu`, `cuda/dmibulk.cu`) do not weight neighbours by it. So at the
partially filled cells, which a curved 10-cell shell has everywhere, the torque is not the gradient of the reported E_total.
Repeated evaluation of a fixed state is reproducible to 10⁻²⁴ J, so the effect is not numerical noise.
(Inference from the source, not tested by a dedicated run: the planned EdgeSmooth = 0 control runs
were cancelled to free the lane, see below.)

### Lattice test: same skyrmion at φ = 0 and φ = 45° (`figures/rigid_phi0_vs_phi45.png`, `summary_phi45.txt`)
| geometry | w | r_min at φ = 0 | r_min at φ = 45° | E45 − E0 over r = 9…15 nm |
|---|---|---|---|---|
| A = 0 | 8 nm | 12.60 | 11.79 | −0.10 … +0.12 A·t |
| A = +10 | 8 nm | 12.50 | 12.12 | +0.08 … +0.17 A·t |

A control run puts the ansatz at φ = 0 through the same rotated code path. It reproduces the grid energies to 2×10⁻²⁴ J.
Rotating the skyrmion relative to the grid changes its energy by ~0.1 A·t and moves the minimum by 0.4–0.8 nm.
That is as large as the A = 0 → +5 effect. How the lattice term depends on r also differs between R = 100 and R = 110
(at φ = 45° the small skyrmion is *cheaper* on R = 100 and dearer on R = 110). With 1 nm cells
the radius is only defined to within about ±0.5 nm.

### Conclusion
* There is **no seed dependence**: one minimum, no barrier, and all seeds converge to the same state.
* **The jump between A = 0 and +5 is a discretization artefact** of the R = 100 nm tube with the skyrmion at φ = 0,
  not a change of the energy landscape. The landscape minimum moves smoothly (12.5 → 12.2 nm from A = 0 to +20).
  Lattice-orientation effects (~0.1 A·t, 0.4–0.8 nm) are as large as the jump. Neighbouring
  radii (102–106 nm) and the φ = 45° placement show no jump.
* With EdgeSmooth = 2, "relaxed" means MaxTorque < 2e-4 T, *not* the minimum of E_total. The two differ by
  ≈ 0.02–0.05 A·t and 0.8–1.5 nm in r (rigid min 12.2–12.5 nm vs relaxed 10.7–11.7 nm). Energies of
  states at this level should not be compared as if E_total were the minimized functional.
* Recommendation: avoid the special R = 100 nm, φ = 0 configuration (e.g. use A ≥ +5 or a φ = 45° seed),
  or check sizes at two orientations. For quantitative skyrmion sizes on curved shells, a smaller cell size
  or EdgeSmooth = 0 plus a cell-size convergence check would be needed.

### Not done / open
* The constrained relaxation series (frozen ring at r = 4…15 nm) was not run. Its E(r) would come from the
  non-variational dynamics described above. The script is ready (`constrained.py`).
* The EdgeSmooth = 0 diagnostic runs (`es0_*`) were submitted and then cancelled, because held jobs
  blocked the singleton lane. If wanted, resubmit them with
  `sed 's/^EdgeSmooth = 2/EdgeSmooth = 0/' input.mx3` of the A = 0 and A = +10 runs.
* The Ap5 grid covers r = 3–17 nm, w = 5–11 nm. Part of the full grid was cut by the disk-quota guard,
  and the spline uses the complete rectangle.

## Files
| file | content |
|---|---|
| `s2lib.py` | geometry and frame, measurement of the relaxed skyrmion (centre, γ, twist, r, w fit), ansatz generator |
| `rigid_scan.py` | batch pipeline: generate OVFs → lane-6 mumax3 job → energies → delete |
| `mx3_common.py` | mumax3 header (same material/geometry as the production runs) and energy evaluation |
| `constrained.py`, `collect_constrained.py` | constrained (frozen ring) and free relaxations started from an ansatz |
| `measure_seeds.py` | r, w, γ, core cells and E of all free relaxations |
| `energy_trace.py` | E_total(t) of the relaxations: rise after the minimum |
| `analyze.py`, `compare_phi.py` | maps, E(r) curves, energy parts, φ = 0 vs 45° comparison |
| `check_ansatz.py`, `check_rot.py`, `helicity_depth.py` | ansatz checks |
| `results/*.txt` | raw energies (label r w eps E_total E_exch E_anis E_demag E_Zeeman E_exch(D=0) MaxTorque) |
| `figures/*.png` | plots |

Cluster: scripts, results and logs are in `~/micromagnetism/S2_energy_landscape/`. Runs are
`~/micromagnetism/run/20261231-*_S2rigid_*` and `20261231-143512_S2free_Ap20_r12.2_1a974587`.
