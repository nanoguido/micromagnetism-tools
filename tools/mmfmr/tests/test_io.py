"""Lector de tablas, OVF y emparejado de mapas re/im."""
import os

import numpy as np

try:
    from . import _common  # noqa: F401
except ImportError:
    import _common  # noqa: F401

from mmfmr.io import (read_table, read_ovf, write_ovf, find_mode_pairs, parse_frequency,
                      read_ovf_header, Mesh)

TABLE = """# t (s)\tmx ()\tmy ()\tmz ()\tB_extx (T)\tB_exty (T)\tB_extz (T)\text_topologicalchargelattice ()
0\t0.1\t0.2\t0.9\t0\t0\t0.001\t-1
1e-11\t0.11\t0.19\t0.89\t0\t0\t0.0005\t-1
2e-11\t0.12\t0.18\t0.88\t0\t0\t0\t-1
3e-11\t0.13\t0.17
"""


def test_table_parser():
    d = _common.tmpdir("io")
    p = os.path.join(d, "table.txt")
    with open(p, "w") as f:
        f.write(TABLE)
    t = read_table(p)
    assert t.names == ["t", "mx", "my", "mz", "B_extx", "B_exty", "B_extz",
                       "ext_topologicalchargelattice"]
    assert t.units["t"] == "s" and t.units["B_extz"] == "T" and t.units["mz"] == ""
    assert len(t) == 3  # fila truncada descartada
    assert np.allclose(t["mz"], [0.9, 0.89, 0.88])
    try:
        t["nope"]
        raise AssertionError("debió fallar")
    except KeyError:
        pass


def test_ovf_roundtrip_and_pairs():
    d = _common.tmpdir("ovf")
    rng = np.random.default_rng(0)
    data = rng.normal(size=(3, 4, 5, 3)).astype(np.float32)
    step = (2e-9, 2e-9, 1e-9)
    names = {5.25e9: "modemap_f5.250GHz", 7.5e9: "modemap_f7.5e9", 3.1e9: "modemap_f3p1GHz"}
    for f, base in names.items():
        write_ovf(os.path.join(d, base + "_re.ovf"), data * f / 1e9, step, "re", time=1e-9)
        write_ovf(os.path.join(d, base + "_im.ovf"), -data, step, "im")
    write_ovf(os.path.join(d, "lonely_f9GHz_re.ovf"), data, step)  # sin _im -> ignorado
    pairs = find_mode_pairs(d)
    assert [round(p[0] / 1e6) for p in pairs] == [3100, 5250, 7500], pairs
    a, n, st, hdr = read_ovf(pairs[1][1], return_header=True)
    assert n == [5, 4, 3] and np.allclose(st, step)
    assert np.allclose(a, data * 5.25)
    assert np.isclose(hdr["time"], 1e-9)
    assert read_ovf_header(pairs[1][2])["time"] is None
    assert parse_frequency("x_f12.5MHz.ovf") == 12.5e6
    assert parse_frequency("x_f2.5.ovf", default_unit="GHz") == 2.5e9


def test_mumax_testdata_binary8():
    p = os.path.join(_common.TOOLS, "..", "..", "mumax3", "test", "testdata", "binary8.ovf")
    if not os.path.exists(p):
        print("  (sin testdata de mumax3, se omite)")
        return
    a, n, st, hdr = read_ovf(p, return_header=True)
    assert a.shape == (n[2], n[1], n[0], 3) and hdr["time"] is not None


def test_mesh_centered():
    m = Mesh((4, 3, 2), (1.0, 2.0, 3.0))
    x, y, z = m.axes()
    assert np.allclose(x, [-1.5, -0.5, 0.5, 1.5]) and np.allclose(y, [-2, 0, 2]) and np.allclose(z, [-1.5, 1.5])
    X, Y, Z = m.grids()
    assert X.shape == (2, 3, 4)


if __name__ == "__main__":
    _common.run_all(dict(globals()))
