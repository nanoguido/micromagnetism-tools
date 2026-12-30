"""VTK export of mode maps: file format, amplitude/phase convention and the CLI."""
import os
import re

import numpy as np

try:
    from . import _common  # noqa: F401
except ImportError:
    import _common  # noqa: F401

from mmfmr.io import Mesh, write_ovf
from mmfmr.modes import cylinder_normal, tube_frame
from mmfmr import vtk as V

NM = 1e-9
_NP = {"Float32": "<f4", "Float64": "<f8", "Int64": "<i8", "Int32": "<i4", "UInt8": "u1"}


def read_vtk_appended(path):
    """Minimal reader for the files written by mmfmr.vtk -> ({name: array}, header text)."""
    raw = open(path, "rb").read()
    i = raw.index(b'<AppendedData encoding="raw">_') + len(b'<AppendedData encoding="raw">_')
    head = raw[:i].decode()
    out = {}
    for m in re.finditer(r'<DataArray type="(\w+)" Name="([^"]+)" NumberOfComponents="(\d+)" '
                         r'format="appended" offset="(\d+)"/>', head):
        typ, name, k, off = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
        n = int(np.frombuffer(raw[i + off:i + off + 8], "<u8")[0])
        a = np.frombuffer(raw[i + off + 8:i + off + 8 + n], _NP[typ])
        out[name] = a.reshape(-1, k) if k > 1 else a
    return out, head


def _tube(R=20 * NM, t=4 * NM, h=2 * NM, L=40 * NM):
    nx = ny = int(np.ceil(2 * (R + t + 2 * h) / h))
    nz = int(L / h)
    mesh = Mesh((nx, ny, nz), (h, h, h))
    X, Y, Z = mesh.grids()
    rho = np.hypot(X, Y)
    return mesh, X, Y, Z, (rho >= R) & (rho < R + t)


def _precessing_map(X, Y, Z, mask, n_az=2):
    """δm rotating CCW about the local normal, with azimuthal pattern e^{-i n φ}:
    A_s = a, A_φ = -i a  (δm_s = a cos(ωt+ψ), δm_φ = a sin(ωt+ψ)), ψ = -nφ."""
    normal = cylinder_normal(X, Y)
    es, ephi, n = tube_frame(X, Y, normal)
    phi = np.arctan2(Y, X)
    a = np.exp(-((Z / (10 * NM)) ** 2)) * np.exp(-1j * n_az * phi) * mask
    A = a[..., None] * es + (-1j * a)[..., None] * ephi
    m0 = n * mask[..., None]
    return A, m0, normal, (es, ephi, n)


def test_mode_fields_convention():
    mesh, X, Y, Z, mask = _tube()
    A, m0, normal, frame = _precessing_map(X, Y, Z, mask)
    cd, fd = V.mode_fields(A, mask, frame, m0=m0, normal=normal)
    assert np.isclose(np.nanmax(cd["amp"]), 1.0)
    big = mask & (cd["amp_s"] > 0.5)
    # δm_φ lags δm_s by 90°: phase_phi - phase_s = -90°
    d = np.angle(np.exp(1j * np.radians(cd["phase_phi"][big] - cd["phase_s"][big])), deg=True)
    assert np.allclose(d, -90, atol=1e-3)
    # the normal component is zero and its phase is masked out
    assert np.nanmax(cd["amp_n"]) < 1e-6 and np.all(np.isnan(cd["phase_n"][mask]))
    # common reference: phase_s is 0 at the reference cell and follows -2φ elsewhere
    ref = np.exp(1j * np.radians(cd["phase_s"][big])) * np.exp(2j * np.arctan2(Y, X)[big])
    assert np.allclose(ref, ref[0], atol=1e-5)
    # Re[A e^{iωt}] at a quarter period equals -Im A
    An = cd["A_re"] + 1j * cd["A_im"]
    fr = V.animation_frame(An, m0, 0.25)
    assert np.allclose(fr["dm"], -cd["A_im"], atol=1e-6)
    assert np.allclose(np.linalg.norm(fr["m"][mask], axis=-1), 1, atol=1e-5)


def test_vti_roundtrip():
    mesh, X, Y, Z, mask = _tube()
    A, m0, normal, frame = _precessing_map(X, Y, Z, mask)
    cd, fd = V.mode_fields(A, mask, frame, m0=m0)
    d = _common.tmpdir("vti")
    p = os.path.join(d, "m.vti")
    V.write_vti(p, cd, (-1.0, -2.0, -3.0), (2.0, 2.0, 2.0), fd)
    arr, head = read_vtk_appended(p)
    nz, ny, nx = mask.shape
    assert f'WholeExtent="0 {nx} 0 {ny} 0 {nz}"' in head
    assert np.array_equal(arr["amp"], cd["amp"].ravel())                # x fastest, then y, z
    assert np.array_equal(arr["A_re"], cd["A_re"].reshape(-1, 3))
    assert np.array_equal(arr["mask"], mask.ravel().astype(np.uint8))
    assert 'Name="amp_max"' in head


def test_vtu_only_magnetic_cells():
    mesh, X, Y, Z, mask = _tube()
    A, m0, normal, frame = _precessing_map(X, Y, Z, mask)
    cd, fd = V.mode_fields(A, mask, frame)
    d = _common.tmpdir("vtu")
    p = os.path.join(d, "m.vtu")
    h = 2.0
    nz, ny, nx = mask.shape
    origin = (-nx * h / 2, -ny * h / 2, -nz * h / 2)
    V.write_vtu(p, cd, mask, origin, (h, h, h), fd)
    arr, head = read_vtk_appended(p)
    N = int(mask.sum())
    assert f'NumberOfCells="{N}"' in head
    assert np.array_equal(arr["amp"], cd["amp"][mask])
    assert np.all(arr["types"] == 11) and arr["offsets"][-1] == 8 * N
    # voxel centres reproduce the cell centres of the mesh
    P = arr["Points"][arr["connectivity"].reshape(N, 8)]
    c = P.mean(axis=1)
    kk, jj, ii = np.nonzero(mask)
    assert np.allclose(c[:, 0], X[kk, jj, ii] / NM, atol=1e-4)
    assert np.allclose(c[:, 2], Z[kk, jj, ii] / NM, atol=1e-4)


def test_cli_vtk(tmp=None):
    from mmfmr.__main__ import main
    mesh, X, Y, Z, mask = _tube()
    A, m0, normal, frame = _precessing_map(X, Y, Z, mask)
    d = _common.tmpdir("clivtk")
    run = os.path.join(d, "run.out")
    os.makedirs(run)
    step = mesh.step
    write_ovf(os.path.join(run, "m_relaxed.ovf"), m0, step, "m")
    write_ovf(os.path.join(run, "normal.ovf"), normal * mask[..., None], step, "normal")
    for f, s in ((3.2, 1.0), (12.0, 0.5)):
        write_ovf(os.path.join(run, f"modemap_f{f:.3f}GHz_re.ovf"), (s * A).real, step, "re")
        write_ovf(os.path.join(run, f"modemap_f{f:.3f}GHz_im.ovf"), (s * A).imag, step, "im")
    out = os.path.join(d, "vtk")
    main(["vtk", d, "--freqs", "3.1", "--vtu", "--animate", "4", "-o", out])
    files = sorted(os.listdir(out))
    assert "modes.pvd" in files and any(f.startswith("mode_f") and f.endswith(".vtu") for f in files)
    assert len([f for f in files if f.endswith(".vtu")]) == 1          # only the map nearest 3.1 GHz
    anim = [f for f in files if f.startswith("anim_") and f.endswith(".pvd")]
    assert len(anim) == 1 and len(os.listdir(os.path.join(out, anim[0][:-4]))) == 4
    arr, head = read_vtk_appended(os.path.join(out, [f for f in files if f.endswith(".vtu")][0]))
    assert {"amp", "phase_n", "phase_s", "phase_phi", "m0", "normal"} <= set(arr)
    main(["vtk", d, "--box=-10,10,-30,30,-10,10", "--no-local", "-o", out + "_box"])
    arr, head = read_vtk_appended(os.path.join(out + "_box", "mode_f3.2000GHz.vti"))
    assert "phase_n" not in arr and 'WholeExtent="0 10 0 28 0 10"' in head


if __name__ == "__main__":
    _common.run_all(dict(globals()))
