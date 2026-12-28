"""Entrada/salida para salidas de mumax3: table.txt, OVF2, perfiles z R y mallas.

Convenciones
------------
* Los arreglos de campo tienen forma (nz, ny, nx, ncomp), igual que ``read_ovf``
  de ``skyrmion_info.py``.
* Las coordenadas de celda son centradas como en mumax3:
  x_i = (i - (Nx-1)/2) dx  (idem y, z).
"""
from __future__ import annotations

import glob
import os
import re
from dataclasses import dataclass, field

import numpy as np

__all__ = [
    "Table", "read_table", "read_ovf", "read_ovf_header", "write_ovf",
    "Mesh", "mesh_from_ovf", "read_profile", "load_field",
    "find_file", "find_mode_pairs", "list_snapshots",
]


# --------------------------------------------------------------------------- tabla
@dataclass
class Table:
    """Columnas de un table.txt de mumax3. ``tab["mz"]`` devuelve el arreglo."""
    columns: dict = field(default_factory=dict)
    units: dict = field(default_factory=dict)
    path: str = ""

    def __getitem__(self, key):
        try:
            return self.columns[key]
        except KeyError:
            raise KeyError(f"columna '{key}' no existe; disponibles: {', '.join(self.columns)}") from None

    def __contains__(self, key):
        return key in self.columns

    def __len__(self):
        return len(next(iter(self.columns.values()))) if self.columns else 0

    @property
    def names(self):
        return list(self.columns)


_HDR_RE = re.compile(r"^\s*(.*?)\s*\(([^()]*)\)\s*$")


def _parse_header(line):
    names, units = [], []
    for tok in line.lstrip("#").strip("\n").split("\t"):
        tok = tok.strip()
        if not tok:
            continue
        m = _HDR_RE.match(tok)
        if m:
            names.append(m.group(1)); units.append(m.group(2))
        else:
            names.append(tok); units.append("")
    return names, units


def read_table(path):
    """Lee un table.txt de mumax3.

    El encabezado ``# t (s)\\tmx ()\\tmy ()...`` define nombres y unidades.
    Las filas con un número de columnas distinto (p. ej. la última línea
    truncada de una simulación en curso) se descartan.
    """
    names = units = None
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                if names is None and "(" in line:
                    names, units = _parse_header(line)
                continue
            parts = line.split()
            if not parts:
                continue
            if names is not None and len(parts) != len(names):
                continue
            try:
                rows.append([float(p) for p in parts])
            except ValueError:
                continue
    if names is None:
        raise ValueError(f"{path}: no se encontró encabezado '# t (s) ...'")
    data = np.array(rows, dtype=float).reshape(-1, len(names))
    cols = {n: data[:, i] for i, n in enumerate(names)}
    return Table(cols, dict(zip(names, units)), str(path))


# --------------------------------------------------------------------------- OVF
_TIME_RE = re.compile(r"total simulation time:\s*([-+0-9.eE]+)", re.I)


def _read_header(f):
    hdr, desc = {}, []
    while True:
        raw = f.readline()
        if not raw:
            raise ValueError("OVF sin sección '# Begin: Data'")
        line = raw.decode("latin-1").strip()
        if line.lower().startswith("# begin: data"):
            hdr["_format"] = line.split(":", 1)[1].strip()[len("Data"):].strip()
            break
        if line.startswith("#") and ":" in line:
            k, v = line[1:].split(":", 1)
            k = k.strip().lower()
            if k == "desc":
                desc.append(v.strip())
            else:
                hdr[k] = v.strip()
    hdr["desc"] = desc
    t = None
    for d in desc:
        m = _TIME_RE.search(d)
        if m:
            t = float(m.group(1))
    hdr["time"] = t
    return hdr


def read_ovf_header(fname):
    """Solo el encabezado (dict en minúsculas). ``hdr['time']`` = tiempo total o None."""
    with open(fname, "rb") as f:
        return _read_header(f)


def read_ovf(fname, return_header=False):
    """Lee un OVF2 (Binary 4, Binary 8 o Text).

    Devuelve ``data, n, step`` con data de forma (nz, ny, nx, ncomp),
    n = [nx, ny, nz] y step = [dx, dy, dz] (m). Con ``return_header=True``
    devuelve además el dict del encabezado.
    """
    with open(fname, "rb") as f:
        hdr = _read_header(f)
        fmt = hdr["_format"]
        n = [int(hdr[k]) for k in ("xnodes", "ynodes", "znodes")]
        dim = int(hdr.get("valuedim", 1))
        cnt = n[0] * n[1] * n[2] * dim
        if fmt.startswith("Binary 4"):
            check = np.frombuffer(f.read(4), "<f4")[0]
            if abs(check - 1234567.0) > 1e-3:
                raise ValueError(f"{fname}: valor de control OVF binary4 incorrecto")
            data = np.frombuffer(f.read(4 * cnt), "<f4")
        elif fmt.startswith("Binary 8"):
            check = np.frombuffer(f.read(8), "<f8")[0]
            if abs(check - 123456789012345.0) > 1e-3:
                raise ValueError(f"{fname}: valor de control OVF binary8 incorrecto")
            data = np.frombuffer(f.read(8 * cnt), "<f8")
        else:
            data = np.loadtxt(f, max_rows=n[0] * n[1] * n[2]).ravel()
    if data.size != cnt:
        raise ValueError(f"{fname}: archivo truncado ({data.size} de {cnt} valores)")
    data = data.reshape(n[2], n[1], n[0], dim)
    step = [float(hdr[k]) for k in ("xstepsize", "ystepsize", "zstepsize")]
    if return_header:
        return data, n, step, hdr
    return data, n, step


def write_ovf(fname, data, step, title="field", time=None, labels=None, units=None):
    """Escribe un OVF2 Binary 4 legible por mumax3/muview. data: (nz, ny, nx[, ncomp])."""
    data = np.asarray(data, dtype="<f4")
    if data.ndim == 3:
        data = data[..., None]
    nz, ny, nx, dim = data.shape
    if labels is None:
        labels = [f"{title}_{c}" for c in "xyz"[:dim]] if dim <= 3 else [f"c{i}" for i in range(dim)]
    units = units or ["1"] * dim
    dx, dy, dz = step
    lines = ["# OOMMF OVF 2.0", "# Segment count: 1", "# Begin: Segment", "# Begin: Header",
             f"# Title: {title}"]
    if time is not None:
        lines.append(f"# Desc: Total simulation time:  {time:.10e}  s")
    lines += ["# meshunit: m", "# meshtype: rectangular",
              "# xbase: 0", "# ybase: 0", "# zbase: 0",
              f"# xnodes: {nx}", f"# ynodes: {ny}", f"# znodes: {nz}",
              f"# xstepsize: {dx:.10e}", f"# ystepsize: {dy:.10e}", f"# zstepsize: {dz:.10e}",
              "# xmin: 0", "# ymin: 0", "# zmin: 0",
              f"# xmax: {nx * dx:.10e}", f"# ymax: {ny * dy:.10e}", f"# zmax: {nz * dz:.10e}",
              f"# valuedim: {dim}", "# valuelabels: " + " ".join(labels),
              "# valueunits: " + " ".join(units), "# End: Header", "# Begin: Data Binary 4"]
    with open(fname, "wb") as f:
        f.write(("\n".join(lines) + "\n").encode())
        f.write(np.array([1234567.0], "<f4").tobytes())
        f.write(data.tobytes())
        f.write(b"\n# End: Data Binary 4\n# End: Segment\n")


def load_field(path):
    """Carga un campo desde .ovf o .npy -> (data (nz,ny,nx,c), step o None, time o None)."""
    if str(path).endswith(".npy"):
        d = np.load(path)
        if d.ndim == 3:
            d = d[..., None]
        return d, None, None
    d, _, step, hdr = read_ovf(path, return_header=True)
    return d, step, hdr["time"]


# --------------------------------------------------------------------------- malla
@dataclass
class Mesh:
    """Malla de mumax3: coordenadas centradas de cada celda (forma (nz, ny, nx))."""
    n: tuple   # (nx, ny, nz)
    step: tuple  # (dx, dy, dz)

    def axes(self):
        return tuple((np.arange(N) - 0.5 * (N - 1)) * d for N, d in zip(self.n, self.step))

    def grids(self):
        """X, Y, Z de forma (nz, ny, nx)."""
        x, y, z = self.axes()
        Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
        return X, Y, Z

    def cylindrical(self):
        """rho, phi, Z de cada celda (phi = atan2(y, x))."""
        X, Y, Z = self.grids()
        return np.hypot(X, Y), np.arctan2(Y, X), Z


def mesh_from_ovf(fname):
    hdr = read_ovf_header(fname)
    n = tuple(int(hdr[k]) for k in ("xnodes", "ynodes", "znodes"))
    step = tuple(float(hdr[k]) for k in ("xstepsize", "ystepsize", "zstepsize"))
    return Mesh(n, step)


def read_profile(path):
    """Perfil 'z R' (m) como lo escribe profile.py -> (z, R) ordenado en z."""
    d = np.loadtxt(path, comments="#")
    z, R = d[:, 0], d[:, 1]
    o = np.argsort(z)
    return z[o], R[o]


# --------------------------------------------------------------------------- archivos
def find_file(run_dir, pattern, required=True):
    """Busca ``pattern`` (glob) en run_dir, run_dir/*.out y run_dir/analysis."""
    if os.path.isabs(pattern) or os.path.exists(pattern):
        hits = sorted(glob.glob(pattern))
    else:
        hits = []
        for sub in ("", "*.out", "analysis"):
            hits += sorted(glob.glob(os.path.join(run_dir, sub, pattern)))
    if not hits:
        if required:
            raise FileNotFoundError(f"no se encontró '{pattern}' en {run_dir} (ni en *.out/)")
        return None
    return hits[0]


_UNIT = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9, "thz": 1e12}
DEFAULT_FREQ_REGEX = r"f(?P<f>[-+]?\d+(?:[.p]\d*)?(?:[eE][-+]?\d+)?)(?P<unit>[kMGT]?Hz)?"


def parse_frequency(name, regex=DEFAULT_FREQ_REGEX, default_unit="Hz"):
    """Extrae la frecuencia (Hz) de un nombre de archivo.

    La regex debe tener el grupo ``f`` (número; se acepta 'p' como punto decimal)
    y opcionalmente ``unit`` (Hz, MHz, GHz...). Sin unidad se usa ``default_unit``.
    Ejemplos: modemap_f5.250GHz_re.ovf, modemap_f5.25e9_re.ovf, mode_f5p25GHz_im.ovf
    """
    m = None
    for m in re.finditer(regex, os.path.basename(name)):
        pass  # última coincidencia (evita confundir prefijos)
    if m is None:
        raise ValueError(f"no se pudo leer frecuencia de '{name}' con regex {regex!r}")
    val = float(m.group("f").replace("p", "."))
    unit = (m.groupdict().get("unit") or default_unit).lower()
    return val * _UNIT[unit]


def find_mode_pairs(directory, pattern="*_re.ovf", re_tag="_re", im_tag="_im",
                    regex=DEFAULT_FREQ_REGEX, default_unit="Hz"):
    """Empareja archivos ``*_re`` / ``*_im`` y devuelve [(f_Hz, ruta_re, ruta_im)] ordenado en f."""
    out = []
    for fre in sorted(glob.glob(os.path.join(directory, pattern))):
        base = os.path.basename(fre)
        i = base.rfind(re_tag)
        if i < 0:
            continue
        fim = os.path.join(os.path.dirname(fre), base[:i] + im_tag + base[i + len(re_tag):])
        if not os.path.exists(fim):
            continue
        out.append((parse_frequency(base[:i] + base[i + len(re_tag):], regex, default_unit), fre, fim))
    out.sort(key=lambda t: t[0])
    return out


def _natural_key(s):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


def list_snapshots(directory, pattern="m*.ovf"):
    """Lista ordenada (orden natural) de snapshots."""
    return sorted(glob.glob(os.path.join(directory, pattern)), key=_natural_key)
