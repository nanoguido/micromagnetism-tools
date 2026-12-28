"""mmfmr: análisis FMR / modos de onda de espín para salidas de mumax3.

Módulos: io (tablas, OVF, mallas), spectrum (χ(f), PSD, picos, DFT de snapshots),
modes (marco local del tubo, descomposición azimutal), plot (figuras).
"""
from . import io, spectrum, modes  # noqa: F401
from .io import read_table, read_ovf, write_ovf, Mesh, find_mode_pairs  # noqa: F401
from .spectrum import susceptibility, psd, find_spectrum_peaks, dft_snapshots  # noqa: F401
from .modes import (tube_frame, project_local, skyrmion_center, surface_coords,  # noqa: F401
                    harmonic_decomposition, unroll_tube)

__version__ = "0.1.0"
