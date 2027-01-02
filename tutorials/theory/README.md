# Physics notes

Short chapters with the physics behind the tutorials, written for someone who has taken electromagnetism but not
micromagnetism. Each tutorial starts with a box "Physics you need" that points to these chapters, and each chapter
points to the tutorials where you see it at work.

| chapter | content | used in tutorials |
|---|---|---|
| [1 · Magnetization, energy and the LLG equation](1_magnetization_energy_llg.md) | the magnetization field, the energy terms (exchange, anisotropy, Zeeman, demagnetizing, DMI), the effective field, precession and damping, eigenmodes, Kittel's formula | all |
| [2 · Ferromagnetic resonance, Fourier transforms and the susceptibility](2_fmr_fourier_susceptibility.md) | what FMR measures, linear response, χ′ and χ″, why χ″ > 0, the discrete Fourier transform (Nyquist, resolution, padding, windows), sinc and exponential pulses, mode maps | 01–04, 07–08 |
| [3 · Skyrmions and their modes](3_skyrmions_and_modes.md) | Néel and Bloch skyrmions, topological charge, what keeps a skyrmion alive, breathing, gyration and elliptical modes, azimuthal number | 03, 04, 07, 08 |
| [4 · Magnetism on curved surfaces](4_curved_surfaces.md) | normal, curvatures, local frame, curvature-induced DMI and anisotropy, the equivalent flat film, curved films in mumax3 | 05–08 |
| [5 · Currents and torques](5_currents_and_torques.md) | spin-transfer and spin–orbit torques, the Thiele equation and the skyrmion Hall effect, currents on curved films | study S4 |
| [6 · Magnetoelasticity](6_magnetoelasticity.md) | strain and stress, the magnetoelastic energy, a tube under an axial force, from strain to frequency | 05 (section 7), study S1 |

Equations use GitHub's math rendering (`$...$` inline and ```` ```math ```` blocks). The figures are schematic and are
made by `figures/make_figures.py`.
