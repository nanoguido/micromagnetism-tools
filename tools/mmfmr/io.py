"""Input/output for mumax3 output: table.txt, OVF2, z R profiles and meshes.

Conventions
-----------
* Field arrays have shape (nz, ny, nx, ncomp), the same as ``read_ovf``
  in ``skyrmion_info.py``.
* Cell coordinates are centred as in mumax3:
  x_i = (i - (Nx-1)/2) dx  (likewise y, z).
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
    """Columns of a mumax3 table.txt. ``tab["mz"]`` returns the array."""
    columns: dict = field(default_factory=dict)
    units: dict = field(default_factory=dict)
    path: str = ""

    def __getitem__(self, key):
        try:
            return self.columns[key]
        except KeyError:
            raise KeyError(f"column '{key}' does not exist; available: {', '.join(self.columns)}") from None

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
    """Reads a mumax3 table.txt.

    The header ``# t (s)\\tmx ()\\tmy ()...`` defines names and units.
    Rows with a different number of columns (e.g. the truncated last line
    of a running simulation) are dropped.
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
        raise ValueError(f"{path}: no header '# t (s) ...' found")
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
            raise ValueError("OVF without a '# Begin: Data' section")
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
    """Header only (lower-case dict). ``hdr['time']`` = total time or None."""
    with open(fname, "rb") as f:
        return _read_header(f)


def read_ovf(fname, return_header=False):
    """Reads an OVF2 file (Binary 4, Binary 8 or Text).

    Returns ``data, n, step`` with data of shape (nz, ny, nx, ncomp),
    n = [nx, ny, nz] and step = [dx, dy, dz] (m). With ``return_header=True``
    it also returns the header dict.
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
                raise ValueError(f"{fname}: wrong OVF binary4 check value")
            data = np.frombuffer(f.read(4 * cnt), "<f4")
        elif fmt.startswith("Binary 8"):
            check = np.frombuffer(f.read(8), "<f8")[0]
            if abs(check - 123456789012345.0) > 1e-3:
                raise ValueError(f"{fname}: wrong OVF binary8 check value")
            data = np.frombuffer(f.read(8 * cnt), "<f8")
        else:
            data = np.loadtxt(f, max_rows=n[0] * n[1] * n[2]).ravel()
    if data.size != cnt:
        raise ValueError(f"{fname}: truncated file ({data.size} of {cnt} values)")
    data = data.reshape(n[2], n[1], n[0], dim)
    step = [float(hdr[k]) for k in ("xstepsize", "ystepsize", "zstepsize")]
    if return_header:
        return data, n, step, hdr
    return data, n, step


def write_ovf(fname, data, step, title="field", time=None, labels=None, units=None):
    """Writes an OVF2 Binary 4 file readable by mumax3/muview. data: (nz, ny, nx[, ncomp])."""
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
    """Loads a field from .ovf or .npy -> (data (nz,ny,nx,c), step or None, time or None)."""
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
    """mumax3 mesh: centred coordinates of every cell (shape (nz, ny, nx))."""
    n: tuple   # (nx, ny, nz)
    step: tuple  # (dx, dy, dz)

    def axes(self):
        return tuple((np.arange(N) - 0.5 * (N - 1)) * d for N, d in zip(self.n, self.step))

    def grids(self):
        """X, Y, Z with shape (nz, ny, nx)."""
        x, y, z = self.axes()
        Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
        return X, Y, Z

    def cylindrical(self):
        """rho, phi, Z of every cell (phi = atan2(y, x))."""
        X, Y, Z = self.grids()
        return np.hypot(X, Y), np.arctan2(Y, X), Z


def mesh_from_ovf(fname):
    hdr = read_ovf_header(fname)
    n = tuple(int(hdr[k]) for k in ("xnodes", "ynodes", "znodes"))
    step = tuple(float(hdr[k]) for k in ("xstepsize", "ystepsize", "zstepsize"))
    return Mesh(n, step)


def read_profile(path):
    """'z R' profile (m) as written by profile.py -> (z, R) sorted in z."""
    d = np.loadtxt(path, comments="#")
    z, R = d[:, 0], d[:, 1]
    o = np.argsort(z)
    return z[o], R[o]


# --------------------------------------------------------------------------- files
def find_file(run_dir, pattern, required=True):
    """Looks for ``pattern`` (glob) in run_dir, run_dir/*.out and run_dir/analysis."""
    if os.path.isabs(pattern) or os.path.exists(pattern):
        hits = sorted(glob.glob(pattern))
    else:
        hits = []
        for sub in ("", "*.out", "analysis"):
            hits += sorted(glob.glob(os.path.join(run_dir, sub, pattern)))
    if not hits:
        if required:
            raise FileNotFoundError(f"'{pattern}' not found in {run_dir} (nor in *.out/)")
        return None
    return hits[0]


_UNIT = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9, "thz": 1e12}
DEFAULT_FREQ_REGEX = r"f(?P<f>[-+]?\d+(?:[.p]\d*)?(?:[eE][-+]?\d+)?)(?P<unit>[kMGT]?Hz)?"


def parse_frequency(name, regex=DEFAULT_FREQ_REGEX, default_unit="Hz"):
    """Extracts the frequency (Hz) from a file name.

    The regex must have a group ``f`` (a number; 'p' is accepted as decimal point)
    and optionally ``unit`` (Hz, MHz, GHz...). Without a unit ``default_unit`` is used.
    Ejemplos: modemap_f5.250GHz_re.ovf, modemap_f5.25e9_re.ovf, mode_f5p25GHz_im.ovf
    """
    m = None
    for m in re.finditer(regex, os.path.basename(name)):
        pass  # last match (avoids confusing prefixes)
    if m is None:
        raise ValueError(f"could not read a frequency from '{name}' with regex {regex!r}")
    val = float(m.group("f").replace("p", "."))
    unit = (m.groupdict().get("unit") or default_unit).lower()
    return val * _UNIT[unit]


def find_mode_pairs(directory, pattern="*_re.ovf", re_tag="_re", im_tag="_im",
                    regex=DEFAULT_FREQ_REGEX, default_unit="Hz"):
    """Pairs ``*_re`` / ``*_im`` files and returns [(f_Hz, path_re, path_im)] sorted in f."""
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
    """Naturally sorted list of snapshots."""
    return sorted(glob.glob(os.path.join(directory, pattern)), key=_natural_key)
