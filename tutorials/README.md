# Tutorials

Short, self-contained tutorials for the mumax3 fork and the mag-tools analysis package. Each folder has:
* a `README.md` with the goal, the physics, the reference publication, how to run it, what to look at, a comparison
  with the publication and ideas to try next;
* the mumax3 input (`.mx3`);
* a `check.py` that analyses the output and compares it with the reference;
* the expected figures.

| # | tutorial | what you learn | needs a GPU |
|---|---|---|---|
| [00](00_install) | Install | build the fork, run its tests, set up the Python tools | yes |
| [01](01_fmr_standard_problem) | FMR standard problem (Baker *et al.* 2017) | a spectrum and the spatial profile of every mode from one run, with no snapshots | yes, ~6 min |
| [02](02_curved_to_flat) | From a curved shell to a flat film | the full derivation (LaTeX + PDF) of the curvature-induced DMI and anisotropy for any surface, checked with sympy | no |
| [03](03_curvilinear_anisotropy_dmi) | Anisotropy and DMI along the surface normal | how to give mumax3 a normal (profile, geometry, file), skyrmions on tubes, and the staircase test | yes, ~30 min |

In preparation:

| # | tutorial |
|---|---|
| 04 | Skyrmion modes in a flat film: sinc pulse, breathing and gyration modes |
| 05 | Reading mode maps: amplitude, phase and azimuthal decomposition around a skyrmion |
| 06 | Skyrmion modes on a nanotube: local frame, unrolled maps |
| 07 | Comparing spectra: Néel vs Bloch, cylinder vs bulge vs neck |
| 08 | Exporting mode maps to ParaView |

All commands are given from the repository root; the analysis needs `PYTHONPATH=tools` (the `check.py` scripts add it
themselves).
