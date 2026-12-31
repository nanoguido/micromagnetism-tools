# Benchmarks

Reproducibility benchmarks for the mumax3 fork (`curvilinear-fmr`) and the `mmfmr` analysis package. Each folder
reproduces the simplest curve of a published theory, simulation or experiment and contains:

* the mumax3 input(s), with the reference cited in the header;
* `check.py`, which compares the run with the reference and prints PASS or FAIL against a stated tolerance;
* `README.md` with the physics, the run commands, the result and what it validates;
* `figures/` with the result figure and a `summary.json` of the numbers.

| id | benchmark | reference | status |
| --- | --- | --- | --- |
| [A1](A1_venkat_waveguide) | Spin-wave dispersion in a permalloy waveguide (standard problem): mode maps + 1D FFT vs snapshots + 2D FFT; k → 0 vs Kittel of the stripe | Venkat et al., IEEE Trans. Magn. 49, 524 (2013) | PASS |
| [A2](A2_thin_film_dispersion) | Thin-film dipole-exchange dispersion, Damon–Eshbach and backward volume | Kalinikos & Slavin, J. Phys. C 19, 7013 (1986); Harms & Duine (2022) | PASS |
| [A3](A3_dmi_nonreciprocity) | Linear frequency nonreciprocity from interfacial DMI | Moon et al., PRB 88, 184404 (2013) | PASS |
| [A4](A4_yig_antenna_spin_waves) | Antenna excitation of Damon–Eshbach waves in thin YIG: CPW/microstrip field and k-spectrum (`mmfmr.antenna`), broadband two-antenna transmission, group velocity, CW decay length | Qin et al., arXiv:1810.04973; Talalaevskij et al., PRB 95, 064409 (2017) | PASS |
| [B1](B1_nanotube_asymmetric_dispersion) | Curvature-induced nonreciprocal dispersion ω(k, n) in a permalloy nanotube in the vortex state (`mmfmr.tube_dispersion`), cross-checked with TetraX | Otálora et al., PRL 117, 227203 (2016) | PASS |
| [C1](C1_sot_skyrmion_thiele) | SOT-driven skyrmion in a flat film: velocity and skyrmion Hall angle vs Thiele; `ext_Jhm` vs the standard FixedLayer recipe | Sampaio et al., Nat. Nanotechnol. 8, 839 (2013); Tomasello et al., Sci. Rep. 4, 6784 (2014) | PASS |
| [C2](C2_skyrmion_nanotube_current) | Current-driven skyrmion on a nanotube: helical motion, v ∝ j; `ext_TangentCurrent` and `ext_TubeCurrent`; demo on a neck | Wang et al., arXiv:1812.11767 (2019) | PASS |
| [C4](C4_spinwave_doppler_shift) | Current-induced spin-wave Doppler shift δω = u k | Vlaminck & Bailleul, Science 322, 410 (2008); Haidar et al., arXiv:1311.0676 | PASS |
| [E1](E1_magnetoelastic_kittel) | Magnetoelastic coupling: Kittel shift under strain, tensor shear convention, per-cell strain OVFs from `mmfmr.strain` on a modulated tube | Vanderveken et al., Open Res. Europe 1, 35 (2021) | PASS |
| [G1](G1_flat_limit) | Height-field films `ext_ProfileHeight` / `ext_NormalFromHeight`: h = const equals plain mumax3; Néel skyrmion on tilted planes 10–40° (energy); staircase DMI boundary artefact and `OpenBC` | flat-film limit (internal) | PARTIAL: energies PASS, radius on tilted films FAIL (open) |
| [G2](G2_gaussian_bump_kravchuk) | Skyrmions on a Gaussian bump: curvature-stabilized skyrmion without DMI (d = 0), degenerate doublet at d = −0.368, pinning at the bump | Kravchuk et al., PRB 97, 064403 (2018) | PASS |
| [G3](G3_spherical_shell) | Spherical shell without DMI: hedgehog energy = E_BP, onion state, critical radius R₀; curvature-stabilized skyrmion | Kravchuk et al., PRB 94, 144402 (2016) | PARTIAL: hedgehog, onion, R₀ PASS; skyrmion not grid-converged |

G benchmarks need the fork branch `curved-surfaces` (commit 0e995571, height-field films), not yet merged into
`curvilinear-fmr`. Two lessons for curved films: on voxelized oblique films gradient energies are low by about
0.32/N_t (N_t cells through the thickness; use ≥ 6 or extrapolate in cell size), and with DMI the default boundary
condition adds a spurious DMI on every staircase step (`OpenBC = true` removes it).

C benchmarks need the current functions of the fork (branch `tangent-current`, merged into `curvilinear-fmr` at 1d52d27f) (tangential currents, conserved tube current, Oersted field,
curvilinear spin–orbit torque `ext_Jhm`); the build and commit used are recorded in each README.

Run a benchmark on a SLURM cluster with `submit.sh <input.mx3> <label>`, then `python check.py <run>/input.out`.
The dispersion analysis is also available from the command line: `python -m mmfmr dispersion --help`.
