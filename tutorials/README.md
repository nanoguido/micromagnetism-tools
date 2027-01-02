# Tutorials

Short, self-contained tutorials for the mumax3 fork and the mag-tools analysis package. Each folder has:
* a `README.md` with the goal, the physics, the reference publication, how to run it, what to look at, a comparison
  with the publication and ideas to try next;
* the mumax3 input (`.mx3`);
* a `check.py` that analyses the output and compares it with the reference;
* the expected figures.

**New to micromagnetism?** Start with the [physics notes](theory/README.md): short chapters on the magnetization, the
energy, the LLG equation, ferromagnetic resonance, Fourier transforms and the susceptibility. Every tutorial begins
with a box that says which chapters it needs.

The tutorials build on each other: each one adds one ingredient to the previous ones, from the uniform modes of a
square film to the modes of a skyrmion on a deformed nanotube.

| # | tutorial | what it adds | figures | needs a GPU |
|---|---|---|---|---|
| [00](00_install) | Install | one command (`bash install.sh`) clones, builds and tests the fork | — | yes, ~1 min |
| [01](01_fmr_standard_problem) | FMR standard problem (Baker *et al.* 2017) | what an FMR spectrum is; a spectrum and the spatial profile of every mode from one run, with no snapshots | spectrum, mode profiles | yes, ~6 min |
| [02](02_nanopillar_susceptibility) | Dynamic susceptibility of nanopillars (Dao *et al.* 2004) | χ″ in absolute units from a single-axis pulse; end and central modes; comparison with Kittel's formula | χ″ spectra, frequency vs aspect ratio, Kittel | yes, 19 × 30 s |
| [03](03_flat_skyrmion_modes) | Skyrmion modes in a flat film | a skyrmion, a sinc pulse and the dynamic susceptibility χ″(f); which peak is the skyrmion and which the background | skyrmion profile, χ″ spectra | yes, ~40 min |
| [04](04_mode_maps) | Mode maps around a skyrmion | amplitude and phase of each mode in every cell, localization, azimuthal number n (breathing n = 0, gyration n = ±1) | localization spectrum, n-spectrum, mode maps | yes, ~40 min |
| [05](05_curved_to_flat) | From a curved shell to a flat film | the theory: curvature-induced DMI and anisotropy for any surface (LaTeX + PDF), checked with sympy | curvatures of a bulge and a neck | no |
| [06](06_curvilinear_anisotropy_dmi) | Anisotropy and DMI along the surface normal | curvature in mumax3: `hello_normal.mx3` (seconds), the three ways to give a normal, skyrmions on cylinders vs the flat model of 05, the staircase test | unrolled skyrmions, size vs curvature | yes, seconds to ~40 min |
| [07](07_tube_skyrmion_modes) | Skyrmion modes on a nanotube | 03 + 04 on a curved film: local frame, unrolled mode maps, azimuthal number on the tube, ParaView rendering | spectra, localization, n-spectrum, unrolled mode maps | yes, ~20 min (2 nm cells) |
| [08](08_cylinder_bulge_neck) | Comparing spectra | cylinder, bulge and neck; Néel and Bloch: which modes shift and with which parity; why cheap meshes fail | spectra, shifts, odd/even parts | production mesh, hours per case (figures from production runs) |
| [09](09_paraview_export) | Exporting mode maps to ParaView | `mmfmr vtk`: amplitude and phase of every component (Cartesian and local n, s, φ) as VTK files, frequency series and one-period animations; `render.py` for pvpython | amplitude and phase of the breathing and gyration modes in ParaView | no (uses the run of 04), seconds |

All commands are given from the repository root; the analysis needs `PYTHONPATH=tools` (the `check.py` scripts add it
themselves).
