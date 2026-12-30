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

Run a benchmark on a SLURM cluster with `submit.sh <input.mx3> <label>`, then `python check.py <run>/input.out`.
The dispersion analysis is also available from the command line: `python -m mmfmr dispersion --help`.
