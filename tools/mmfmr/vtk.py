"""Export complex mode maps to ParaView (VTK XML files, no vtk dependency).

A mode map is the complex amplitude A(r) of every cell at one frequency f, as written
by ext_ModeMaps (modemap_f<f>GHz_re/_im.ovf) or by ``mmfmr modes --snapshots``.
Both use the convention

    A = (2/T) ∫ δm(t) e^{-iωt} dt   ⇒   δm(t) = Re[A e^{iωt}] = |A| cos(ωt + arg A),

so the amplitude of a component is |A_i| and its phase is arg A_i. A mode that rotates
counter-clockwise in the xy plane has phase_y = phase_x − 90°.

Files written
-------------
* ``.vti`` (ImageData) for the full box, or ``.vtu`` (voxels) with only the magnetic
  cells, which is much smaller for a tube inside a box. Coordinates are in nm.
* ``.pvd`` collections: one over frequencies (ParaView's time slider steps through f in
  GHz) and, with animation, one per mode over a period (time = fraction of the period).

Cell arrays (all normalized so that max(amp) = 1; the scale is kept in the field data):
    amp                 √(Σ_i |A_i|²)
    A_re, A_im          vectors Re A and Im A
    amp_x, amp_y, amp_z, phase_x, phase_y, phase_z      Cartesian components
    amp_n, amp_s, amp_phi, phase_n, phase_s, phase_phi  local tube frame (if a normal is given)
    m0, normal, mask    ground state, normal, magnetic mask (if available)
Phases are in degrees in (−180, 180], relative to a common reference (by default the
phase of the largest component in the cell of largest amplitude), so the phase
differences between components and between cells are kept. Where the amplitude of a
component is below ``phase_cut`` (relative to the maximum), its phase is NaN.
"""
from __future__ import annotations

import os
import xml.sax.saxutils as _xs

import numpy as np

__all__ = ["write_vti", "write_vtu", "write_pvd", "mode_fields", "animation_frame",
           "reference_phase"]

_VTK_TYPES = {np.dtype("float32"): "Float32", np.dtype("float64"): "Float64",
              np.dtype("int32"): "Int32", np.dtype("uint8"): "UInt8", np.dtype("int64"): "Int64"}


# --------------------------------------------------------------------------- low-level writers
def _as_cell_array(a, ncell):
    """(nz, ny, nx[, k]) or (ncell[, k]) -> contiguous (ncell, k) little-endian array."""
    a = np.asarray(a)
    if a.dtype == np.float64 or a.dtype == np.float16:
        a = a.astype(np.float32)
    elif a.dtype == bool:
        a = a.astype(np.uint8)
    k = 1
    if a.ndim in (2, 4) and a.shape[-1] in (2, 3, 6, 9) and a.size != ncell:
        k = a.shape[-1]
    a = np.ascontiguousarray(a.reshape(ncell, k)).astype(a.dtype.newbyteorder("<"), copy=False)
    return a, k


def _write_xml(path, head, arrays, field_data, tail):
    """Writes head + <DataArray> (appended raw, UInt64 headers) + tail + appended block."""
    blocks, xml, offset = [], [], 0
    for name, (arr, k) in arrays.items():
        raw = arr.tobytes()
        xml.append(f'<DataArray type="{_VTK_TYPES[arr.dtype.newbyteorder("=")]}" Name="{_xs.escape(name)}" '
                   f'NumberOfComponents="{k}" format="appended" offset="{offset}"/>')
        blocks.append(np.uint64(len(raw)).astype("<u8").tobytes() + raw)
        offset += 8 + len(raw)
    fd = ""
    if field_data:
        items = []
        for name, val in field_data.items():
            v = np.atleast_1d(np.asarray(val, dtype=np.float64))
            items.append(f'<DataArray type="Float64" Name="{_xs.escape(name)}" NumberOfTuples="{v.size}" '
                         f'format="ascii">{" ".join(repr(float(x)) for x in v)}</DataArray>')
        fd = "<FieldData>" + "".join(items) + "</FieldData>"
    with open(path, "wb") as f:
        f.write(head(fd).encode())
        f.write(("<CellData>" + "".join(xml) + "</CellData>").encode())
        f.write(tail.encode())
        f.write(b'<AppendedData encoding="raw">_')
        for b in blocks:
            f.write(b)
        f.write(b"</AppendedData></VTKFile>\n")


def write_vti(path, cell_data, origin, spacing, field_data=None):
    """ImageData with cell data. Arrays are (nz, ny, nx[, k]) in mumax order (x fastest).

    origin : corner of the box (x0, y0, z0); spacing : (dx, dy, dz). Same unit for both.
    """
    first = next(iter(cell_data.values()))
    nz, ny, nx = np.asarray(first).shape[:3]
    ncell = nx * ny * nz
    arrays = {k: _as_cell_array(v, ncell) for k, v in cell_data.items()}
    ext = f"0 {nx} 0 {ny} 0 {nz}"
    org = " ".join(repr(float(v)) for v in origin)
    spc = " ".join(repr(float(v)) for v in spacing)

    def head(fd):
        return ('<?xml version="1.0"?>\n<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" '
                f'header_type="UInt64"><ImageData WholeExtent="{ext}" Origin="{org}" Spacing="{spc}">{fd}'
                f'<Piece Extent="{ext}">')
    _write_xml(path, head, arrays, field_data, "</Piece></ImageData>")


def write_vtu(path, cell_data, mask, origin, spacing, field_data=None):
    """UnstructuredGrid of voxels: only the cells where ``mask`` is True.

    Arrays are given on the full (nz, ny, nx[, k]) grid and are restricted to the mask here.
    """
    mask = np.asarray(mask, bool)
    nz, ny, nx = mask.shape
    kk, jj, ii = np.nonzero(mask)
    ncell = kk.size
    # the 8 corners of every voxel (VTK_VOXEL order: x fastest, then y, then z)
    di = np.array([0, 1, 0, 1, 0, 1, 0, 1]); dj = np.array([0, 0, 1, 1, 0, 0, 1, 1])
    dk = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    cid = ((kk[:, None] + dk) * (ny + 1) + (jj[:, None] + dj)) * (nx + 1) + (ii[:, None] + di)
    uniq, conn = np.unique(cid.ravel(), return_inverse=True)
    pi = uniq % (nx + 1); pj = (uniq // (nx + 1)) % (ny + 1); pk = uniq // ((nx + 1) * (ny + 1))
    pts = np.stack([origin[0] + pi * spacing[0], origin[1] + pj * spacing[1],
                    origin[2] + pk * spacing[2]], axis=1).astype(np.float32)
    arrays = {}
    for name, v in cell_data.items():
        v = np.asarray(v)
        arrays[name] = _as_cell_array(v[mask], ncell)
    geo = {"__points": (np.ascontiguousarray(pts).astype("<f4"), 3),
           "connectivity": (conn.astype("<i8"), 1),
           "offsets": (np.arange(8, 8 * ncell + 1, 8, dtype="<i8"), 1),
           "types": (np.full(ncell, 11, dtype=np.uint8), 1)}

    # Points/Cells go in their own sections: write by hand, reusing the appended layout
    blocks, offset = [], 0
    xml = {}
    for name, (arr, k) in list(arrays.items()) + list(geo.items()):
        raw = arr.tobytes()
        nm = "Points" if name == "__points" else name
        xml[name] = (f'<DataArray type="{_VTK_TYPES[arr.dtype.newbyteorder("=")]}" Name="{_xs.escape(nm)}" '
                     f'NumberOfComponents="{k}" format="appended" offset="{offset}"/>')
        blocks.append(np.uint64(len(raw)).astype("<u8").tobytes() + raw)
        offset += 8 + len(raw)
    fd = ""
    if field_data:
        fd = "<FieldData>" + "".join(
            f'<DataArray type="Float64" Name="{_xs.escape(n)}" NumberOfTuples="{np.size(v)}" format="ascii">'
            f'{" ".join(repr(float(x)) for x in np.atleast_1d(v))}</DataArray>' for n, v in field_data.items()) \
            + "</FieldData>"
    with open(path, "wb") as f:
        f.write(('<?xml version="1.0"?>\n<VTKFile type="UnstructuredGrid" version="1.0" '
                 'byte_order="LittleEndian" header_type="UInt64"><UnstructuredGrid>' + fd +
                 f'<Piece NumberOfPoints="{len(pts)}" NumberOfCells="{ncell}">'
                 f'<Points>{xml["__points"]}</Points>'
                 f'<Cells>{xml["connectivity"]}{xml["offsets"]}{xml["types"]}</Cells>'
                 '<CellData>' + "".join(xml[n] for n in arrays) + '</CellData>'
                 '</Piece></UnstructuredGrid>').encode())
        f.write(b'<AppendedData encoding="raw">_')
        for b in blocks:
            f.write(b)
        f.write(b"</AppendedData></VTKFile>\n")


def write_pvd(path, entries):
    """ParaView collection: entries = [(time, file relative to the .pvd)]."""
    with open(path, "w") as f:
        f.write('<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1"><Collection>\n')
        for t, fn in entries:
            f.write(f'  <DataSet timestep="{float(t)!r}" part="0" file="{_xs.escape(fn)}"/>\n')
        f.write("</Collection></VTKFile>\n")


# --------------------------------------------------------------------------- mode fields
def reference_phase(A, mask=None):
    """Phase (rad) of the largest component in the cell of largest total amplitude."""
    A = np.asarray(A)
    amp2 = np.sum(np.abs(A) ** 2, axis=-1)
    if mask is not None:
        amp2 = np.where(mask, amp2, 0.0)
    idx = np.unravel_index(int(np.argmax(amp2)), amp2.shape)
    c = A[idx]
    return float(np.angle(c[int(np.argmax(np.abs(c)))]))


def _amp_phase(c, cut, scale):
    amp = np.abs(c) / scale
    ph = np.degrees(np.angle(c))
    ph = np.where(amp >= cut, ph, np.nan)
    return amp.astype(np.float32), ph.astype(np.float32)


def mode_fields(A, mask=None, frame=None, phase_ref="max", phase_cut=1e-2, m0=None, normal=None):
    """Cell arrays for one complex map A (nz, ny, nx, 3).

    phase_ref : 'max' (default, see reference_phase), None (absolute phases) or an angle in rad.
    frame     : (e_s, e_φ, n) from modes.tube_frame, for the local components.
    Returns (cell_data, field_data).
    """
    A = np.asarray(A, dtype=np.complex128)
    if mask is None:
        mask = np.any(np.abs(A) > 0, axis=-1)
    A = np.where(mask[..., None], A, 0)
    if phase_ref == "max":
        phi0 = reference_phase(A, mask)
    elif phase_ref is None:
        phi0 = 0.0
    else:
        phi0 = float(phase_ref)
    A = A * np.exp(-1j * phi0)
    amp = np.sqrt(np.sum(np.abs(A) ** 2, axis=-1))
    scale = float(amp.max()) or 1.0
    cd = {"amp": (amp / scale).astype(np.float32),
          "A_re": (A.real / scale).astype(np.float32), "A_im": (A.imag / scale).astype(np.float32)}
    for i, c in enumerate("xyz"):
        cd[f"amp_{c}"], cd[f"phase_{c}"] = _amp_phase(A[..., i], phase_cut, scale)
    if frame is not None:
        es, ephi, n = frame
        for name, e in (("n", n), ("s", es), ("phi", ephi)):
            cd[f"amp_{name}"], cd[f"phase_{name}"] = _amp_phase(np.sum(A * e, axis=-1), phase_cut, scale)
    for k in list(cd):
        if k.startswith("phase_"):
            cd[k] = np.where(mask, cd[k], np.nan).astype(np.float32)
    if m0 is not None:
        cd["m0"] = np.asarray(m0, np.float32)
    if normal is not None:
        cd["normal"] = np.asarray(normal, np.float32)
    cd["mask"] = mask.astype(np.uint8)
    fd = {"amp_max": scale, "phase_ref_deg": float(np.degrees(phi0))}
    return cd, fd


def animation_frame(A_norm, m0, frac, scale=0.3):
    """δm and m at the fraction ``frac`` of the period: δm = Re[A e^{i2π frac}], m = m0 + scale·δm.

    A_norm should be normalized (max |A| = 1); m is renormalized to |m| = 1 where m0 ≠ 0.
    """
    dm = np.real(A_norm * np.exp(2j * np.pi * frac))
    out = {"dm": dm.astype(np.float32)}
    if m0 is not None:
        m = m0 + scale * dm
        nrm = np.linalg.norm(m, axis=-1, keepdims=True)
        out["m"] = np.where(nrm > 0, m / np.maximum(nrm, 1e-30), 0).astype(np.float32)
    return out


def safe_name(f_hz):
    return f"f{f_hz * 1e-9:.4f}GHz"


def crop_slices(mesh_axes, box_nm):
    """Index slices (z, y, x) of the cells whose centres lie in box_nm = (x0,x1,y0,y1,z0,z1)."""
    out = []
    for ax, (lo, hi) in zip(mesh_axes, ((box_nm[0], box_nm[1]), (box_nm[2], box_nm[3]), (box_nm[4], box_nm[5]))):
        a = ax * 1e9
        idx = np.nonzero((a >= lo) & (a <= hi))[0]
        if idx.size == 0:
            raise ValueError(f"empty crop range [{lo}, {hi}] nm")
        out.append(slice(int(idx[0]), int(idx[-1]) + 1))
    return out[2], out[1], out[0]


def relpath(path, start):
    return os.path.relpath(path, start).replace(os.sep, "/")
