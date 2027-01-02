# Physics notes

Short chapters with the physics behind the tutorials, written for someone who has taken electromagnetism but not
micromagnetism. Each tutorial starts with a box "Physics you need" that points to these chapters, and each chapter
points to the tutorials where you see it at work.

| chapter | content | used in tutorials |
|---|---|---|
| [1 · Magnetization, energy and the LLG equation](1_magnetization_energy_llg.md) | the magnetization field, the energy terms (exchange, anisotropy, Zeeman, demagnetizing, DMI), the effective field, precession and damping, eigenmodes, Kittel's formula | all |
| [2 · Ferromagnetic resonance, Fourier transforms and the susceptibility](2_fmr_fourier_susceptibility.md) | what FMR measures, linear response, χ′ and χ″, why χ″ > 0, the discrete Fourier transform (Nyquist, resolution, padding, windows), sinc and exponential pulses, mode maps | 01–04, 07–08 |
| 3 · Skyrmions and their modes *(in preparation)* | topological charge, Néel and Bloch skyrmions, breathing and gyration modes, azimuthal number | 03, 04, 07, 08 |
| 4 · Curved surfaces *(in preparation)* | normal, curvatures, local frame, curvature-induced DMI and anisotropy, the equivalent flat film | 05–08 |
| 5 · Currents and torques *(in preparation)* | spin-transfer and spin-orbit torques, currents on curved films, the Thiele equation | — |
| 6 · Magnetoelasticity *(in preparation)* | strain and stress, the magnetoelastic energy, a stressed tube as a sensor | — |

Equations use GitHub's math rendering (`$...$` inline and ```` ```math ```` blocks). The figures are schematic and are
made by `figures/make_figures.py`.
