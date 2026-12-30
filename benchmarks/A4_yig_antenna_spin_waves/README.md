# A4 · Antenna excitation of propagating spin waves in thin YIG

**Goal:** model a realistic microwave antenna in mumax3 and reproduce, from the simulated magnetization alone, what
propagating-spin-wave spectroscopy measures in thin YIG: the wave vectors an antenna excites, the dispersion, the
group velocity and the decay length.

## Physics

A current I in an antenna line along y creates an Oersted field h(x, z) in the film below it. Its spatial Fourier
transform ρ(k) is the antenna's *excitation spectrum*: a coplanar waveguide (CPW) excites a band around a finite
k₁ ≈ π/(signal-ground pitch) plus weaker higher orders, a microstrip excites k ≈ 0 with sinc-like side lobes. With
the bias field along the lines the waves travel along x in the Damon-Eshbach geometry. For a film of thickness d
(Kalinikos-Slavin, lowest mode, `analytic.py`):

    ω² = γ² B₁ B₂,  B₁ = B + 2A k²/Ms + μ0 Ms (1 − P),  B₂ = B + 2A k²/Ms + μ0 (Meff − Ms) + μ0 Ms P,
    P = (1 − e^{−kd})/(kd)

with Meff = Ms − H_ani the effective magnetization from FMR. A wave of frequency f has group velocity
v_g = dω/dk and amplitude decay length l_d = v_g/Γ, Γ = αγ(B₁ + B₂)/2 (Talalaevskij Eq. 7 is the same thing
without exchange; Qin use τ = 1/(2παf)). Two antennas at distance s give a transmitted signal whose phase turns by
2π every δf = v_g/s (Qin Eq. 5).

## What is new in the toolbox

`tools/mmfmr/antenna.py` (`python -m mmfmr.antenna ...`): exact 2D Oersted field of rectangular conductors
(uniform current, or current crowded at the strip edges, `--edge`) for a microstrip or a CPW, sampled at the cell
centres of a mumax3 mesh and written as OVF, plus its k-spectrum. Use it with

```go
B_ext.Add(LoadFile("antenna.ovf"), sin(2*pi*f*t))          // CW
B_ext.Add(LoadFile("antenna.ovf"), sinc(2*pi*fc*(t-t0)))   // broadband
```

Tested against Biot-Savart quadrature, the line-current and wide-strip limits, Ampère's law and current
conservation (`tools/mmfmr/tests/test_antenna.py`).

## References

* H. Qin, S. J. Hämäläinen, K. Arjas, J. Witteveen, S. van Dijken, *Propagating spin waves in nanometer-thick YIG
  films: dependence on wave vector, magnetic field strength and angle*, arXiv:1810.04973.
  40-nm PLD YIG, Ms = 115 kA/m, Meff = 184 kA/m, α = 3.5×10⁻⁴; CPW 2/1.6/2 µm, antennas 45 µm apart.
* A. Talalaevskij *et al.*, *Magnetic properties of spin waves in thin yttrium iron garnet films*, PRB 95, 064409
  (2017). 38/49-nm sputtered YIG; decay lengths 2.7 ± 0.2 and 3.6 ± 0.2 µm at 6 GHz (Table II).
* M. Collet *et al.*, *Spin-wave propagation in ultra-thin YIG based waveguides*, arXiv:1610.08756:
  20-nm YIG waveguides, PSWS and µ-BLS, attenuation length 25 µm at 45 mT (background, not reproduced).
* B. A. Kalinikos and A. N. Slavin, J. Phys. C 19, 7013 (1986).

## Run

```bash
cd benchmarks/A4_yig_antenna_spin_waves
python check.py antenna -o figures                      # antenna spectra only, no simulation (seconds)

# antenna fields (already in the folder; regenerate with)
python -m mmfmr.antenna cpw --ws 2e-6 --wg 1.6e-6 --wgnd 2e-6 --thick 120e-9 --gap 0 --x0=-22.5e-6 \
    --peak 2e-4 --nx 16384 --dx 25e-9 --dy 5e-6 --nz 1 --dz 40e-9 -o cpw_qin.ovf
python -m mmfmr.antenna cpw --ws 2e-6 --wg 1.5e-6 --wgnd 2e-6 --thick 150e-9 --gap 31e-9 --x0=-25e-6 \
    --peak 2e-4 --nx 4096 --dx 20e-9 --dy 5e-6 --nz 1 --dz 38e-9 -o cpw_tala.ovf

mumax3 qin40_iso.mx3; mumax3 qin40_aniso.mx3; mumax3 qin40_iso_30mT.mx3   # ~1 h each (1D strip, 400 ns; the first run also computes the demag kernel, ~25 min)
mumax3 tala38_cw.mx3                                                          # a few minutes
python check.py qin --iso qin40_iso.out --aniso qin40_aniso.out --iso30 qin40_iso_30mT.out -o figures
python check.py decay tala38_cw.out -o figures
```

The film is uniform along the antenna (y): one cell in y with periodic images (±100 µm), 20–25 nm cells along x
and one cell through the thickness; both ends have a graded damping. Each Qin run writes 2 × 801 mode maps
(315 MB).

## Results

Runs: `20261230-162746_A4_tala38_cw`, `20261230-162747_A4_qin40_iso`, `20261230-162748_A4_qin40_aniso`,
`20261230-162844_A4_qin40_iso_30mT` (commit 1a974587). All checks PASS.

### 1. Antenna excitation spectra (`check.py antenna`, no simulation)

![antenna spectra](figures/antenna_spectra.png)

| antenna | mmfmr.antenna (uniform / edge current) | Qin et al. | tol | |
|---|---|---|---|---|
| CPW 2/1.6/2 µm, k₁ | 0.82 / 0.79 rad/µm | 0.76 (CST), 0.72 (fit of S12) | 10 % vs CST | PASS |
| CPW, next orders | 2.39, 4.37 / 2.15, 2.87, 4.28 | k₂ = 1.87 (fit) | — | reported |
| microstrip 4 µm, side lobes | 2.23, 3.84 / 1.90, 3.50 rad/µm | ≈ 2.0, ≈ 3.8 (CST) | 15 % | PASS |

The main lobe is fixed by the geometry and agrees with the full-wave CST result to 7 %. The higher orders depend on
how the current is distributed across the lines (uniform vs crowded at the edges) and, for a CPW, strongly on the
ground width: with uniform current, 10-µm grounds already move k₁ to 0.35 rad/µm. A real CPW crowds its current
near the gaps, so it behaves more like narrow grounds. Treat the higher orders as ±20 % estimates.

### 2. Broadband CPW excitation, 40-nm YIG (`check.py qin`)

![qin iso](figures/qin_iso.png)
![qin aniso](figures/qin_aniso.png)

Each panel shows: k(f) from the phase of the mode maps (left), the pickup V₁₂ of a second CPW 45 µm away with its
envelope and phase oscillations, like the measured Im S₁₂ of Qin Fig. 4(a) (centre), and v_g from the phase of
V₁₂ (right).

| run | f_KS(k_sim) vs f (rms) | v_g in the k₁ band: pickup / δf·s / analytic | f at k₁ |
|---|---|---|---|
| iso, 15.5 mT (Ms = Meff = 184 kA/m) | 0.22 % (5 MHz) | 1316 / 1305 / 1329 m/s | 1.910 GHz |
| aniso, 15.5 mT (Ms = 115 kA/m + easy-plane K) | 0.16 % (4 MHz) | 886 / 878 / 889 m/s | 1.848 GHz |
| iso, 30 mT | 0.14 % (4 MHz) | 971 / 968 / 976 m/s | 2.605 GHz |

* **Code check.** The dispersion matches Kalinikos–Slavin to 0.2 % in frequency (tol 0.5 %), and the group velocity
  extracted the experimental way (from the period δf of the transmitted signal, v_g = δf·s, Qin Eq. 5) matches
  dω/dk to 1–2 % (tol 10 %). The k error (2–3 % rms) mostly comes from the low-k end, where k is ill-conditioned:
  a few MHz is a large relative change of k near the FMR.
* **Comparison with the experiment: which Ms?** Qin measured v_g(k₁) ≈ 3.0 km/s near 0 mT and 1.0 km/s at 30 mT
  (40 nm), and 1.67 km/s at 10 mT (35 nm, k = 0.34). The 30 mT iso simulation gives **971 m/s vs 1000 m/s
  measured (−3 %)**. The analytic formula, validated above, gives 3073 / 982 / 1629 m/s with Ms = Meff, against
  2394 / 646 / 1057 m/s with the VSM value Ms = 115 kA/m plus an easy-plane anisotropy. The dipolar group velocity
  scales with Ms², not Meff², so the measured velocities point to Ms ≈ Meff ≈ 184 kA/m. Either the VSM Ms is
  underestimated (film volume, dead layer) or the "anisotropy" is not a real anisotropy. This is the parameter set
  implied by Qin's own analysis, which uses Meff in Eq. 4.
* **Excited wave vector.** The transmitted signal peaks at k = 0.82 rad/µm, the main lobe of the analytic antenna
  spectrum. Qin's fit gives 0.72 and their CST simulation 0.76 (see section 1).
* Decay lengths in Qin's film (α = 3.5×10⁻⁴: 0.1–1.2 mm) are far longer than the simulated strip; they follow from
  l_d = v_g/Γ with the validated v_g and are not checked here.

### 3. Decay length at 6 GHz, 38-nm YIG (`check.py decay`)

![decay](figures/decay_tala38.png)

| quantity | mumax3 | analytic (KS, v_g/Γ) | Talalaevskij Eq. (7) | measured | |
|---|---|---|---|---|---|
| wave vector | 0.86 rad/µm (f_KS(k) = 6.0015 GHz) | 0.83 rad/µm | — | — | PASS (0.5 % in f) |
| decay length | **2.35 µm** | 2.45 µm (−4 %, tol 10 %) | 3.36 µm at k_sim (paper: 3.0) | 2.7 ± 0.2 µm | PASS; −13 % vs experiment |

* The CPW also drives a local, non-propagating response that follows its field, which has power-law tails. 20 µm
  from the antenna this response is larger than the exponentially decaying wave (right panel). A plain fit of
  log|A| over a long window therefore depends on the window (k from 0.64 to 0.88 rad/µm). check.py fits the wave
  plus a·h_x + b·h_z instead, which is stable to ±5 %. The same caveat applies to experimental line-scan fits far
  from the antenna.
* Eq. (7) (v_g and τ without exchange, with Meff in place of Ms in the dipolar term) overestimates the decay length
  by 40 % for this film (Ms = 150 mT, Meff = 227 mT). The full LLG result, 2.35 µm, is closer to the measured
  2.7 µm.
* Assumptions (not given in the paper): ground width 2 µm, bias 121.33 mT (chosen so that 6 GHz is at the CPW's k₁),
  α = 2.8×10⁻³ (their simulation value), and a continuous film (their stripes are 12–14 µm wide).

### Files

`analytic.py`, `check.py`, `qin40_iso.mx3`, `qin40_aniso.mx3`, `qin40_iso_30mT.mx3`, `tala38_cw.mx3`,
`cpw_qin.ovf`, `cpw_tala.ovf`, `figures/`.
