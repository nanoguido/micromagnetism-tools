"""Independent reference with TetraX (Körber & Kákay, finite-element dynamic-matrix method; tetrax.readthedocs.io).

The same permalloy tube as tube_vortex.mx3 (r = 20 nm, R = 30 nm, mu0 Ms = 1 T, A = 13 pJ/m, vortex state in a
circular field of 80 mT) on TetraX's axially symmetric "line trace" geometry: a 1D radial mesh, the azimuthal
index m and the axial wave vector k are good quantum numbers, so the n = m = 0 branch is computed directly.
Light (seconds on one CPU core). Install: pip install git+https://codebase.helmholtz.cloud/micromagnetic-modeling/tetrax.git

Usage: python tetrax_tube.py [-o results]   -> results/tetrax_dispersion.csv (k, m, f for the lowest branches)
"""
import argparse
import os

import numpy as np
import tetrax as tx

MU0 = 4e-7 * np.pi

ap = argparse.ArgumentParser()
ap.add_argument("-o", "--results", default="results")
ap.add_argument("--cell", type=float, default=0.5, help="radial cell size (nm)")
a = ap.parse_args()
os.makedirs(a.results, exist_ok=True)

mesh = tx.geometries.waveguide_axial.tube(20, 30, a.cell)
s = tx.Sample(mesh, name=os.path.join(a.results, "tetrax_tube"), mesh_scale=1e-9)
s.material["Msat"] = 1.0 / MU0
s.material["Aex"] = 13e-12
s.material["gamma"] = 1.7595e11          # mumax3's GammaLL
s.mag = tx.vectorfields.helical(s.xyz, 90, 1)                    # +e_phi (counter-clockwise seen from +z)
s.external_field = 0.080 * tx.vectorfields.helical(s.xyz, 90, 1)
res = tx.experiments.eigenmodes(s, kmin=-150e6, kmax=150e6, num_k=121, m=[-1, 0, 1], num_modes=3,
                                save_mode_profiles=False, num_cpus=1, verbose=False)
df = res.spectrum_dataframe                 # columns: k (rad/m), m, f0 (Hz), f1 (Hz), ...
df.to_csv(os.path.join(a.results, "tetrax_dispersion.csv"), index=False)
m0 = df[df["m"] == 0]
print(m0.iloc[[0, len(m0) // 2, -1]])
