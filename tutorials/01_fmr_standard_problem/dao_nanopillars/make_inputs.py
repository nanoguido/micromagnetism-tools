"""Tutorial 01, part 2: writes the mumax3 inputs that reproduce Dao et al. (2004), "Dynamic susceptibility of
nanopillars" (Nanotechnology 15, S634).

Cases (diameter 50 nm, cubic cells of 5 nm, alpha = 0.015):
  pillar_co_AS<q>  cobalt cylinders, q = height/diameter = 2, 3, 4, 6, 10, 20
  pillar_py_AS<q>  permalloy cylinders, same q
  sph_co_AS<q>     cobalt prolate spheroids, q = c/a = 1, 2, 3, 4, 6, 10, 20

Usage: python make_inputs.py [-o inputs]      (standard library only)
"""
import argparse
import os

MATERIALS = {  # Dao et al., section 2
    "co": dict(Ms=1.4e6, A=30e-12, K1=4.5e5),    # [001] easy axis
    "py": dict(Ms=8.6e5, A=13e-12, K1=-500.0),   # [001] hard axis
}
D, CELL = 50e-9, 5e-9

TEMPLATE = """// Dao et al., Nanotechnology 15, S634 (2004): dynamic susceptibility of nanopillars.
// Case {name}: {shape_doc}, diameter 50 nm, height {h_nm:g} nm (aspect ratio {q:g}), material {mat}.
// Relaxation: LLG with alpha = 0.5 until MaxTorque < 1e-5 T (at most 20 ns).
// Excitation: H(t) = 1000 exp(-1e9 t) A/m along x (perpendicular to the long axis z), alpha = 0.015,
// 10 ns ringdown, table every 5 ps. chi = Ms m_x(w) / H(w) is computed by check.py.

SetGridSize(10, 10, {nz})
SetCellSize({cell:g}, {cell:g}, {cell:g})
SetGeom({shape})

Msat  = {Ms:g}
Aex   = {A:g}
Ku1   = {K1:g}
AnisU = vector(0, 0, 1)

m = Uniform(0.01, 0.01, 1)
alpha = 0.5
TableAdd(MaxTorque)
TableAutoSave(50e-12)
tend := 0.0
for i := 0; i < 40; i++ {{
	tend = tend + 0.5e-9
	if MaxTorque.Get() > 1e-5 {{
		RunWhile(MaxTorque > 1e-5 && t < tend)
	}}
}}
TableSave()
SaveAs(m, "m_relaxed")
Fprintln("summary.txt", "relaxed t", t, "MaxTorque", MaxTorque.Get())

// ---- ringdown
alpha = 0.015
t = 0
h0 := 1000.0 * mu0        // 1000 A/m in tesla
B_ext = vector(h0*exp(-1e9*t), 0, 0)
TableAutoSave(5e-12)
run(10e-9)
Fprintln("summary.txt", "ringdown done t", t)
"""


def cases():
    for mat in ("co", "py"):
        for q in (2, 3, 4, 6, 10, 20):
            yield f"pillar_{mat}_AS{q}", mat, q, "cylinder"
    for q in (1, 2, 3, 4, 6, 10, 20):
        yield f"sph_co_AS{q}", "co", q, "spheroid"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--out", default="inputs")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for name, mat, q, kind in cases():
        h = q * D
        nz = int(round(h / CELL))
        if kind == "cylinder":
            shape, doc = f"Cylinder({D:g}, {h:g})", "circular cylinder"
        else:
            shape, doc = f"Ellipsoid({D:g}, {D:g}, {h:g})", "prolate spheroid"
        txt = TEMPLATE.format(name=name, shape_doc=doc, h_nm=h * 1e9, q=q, mat=mat, nz=nz, cell=CELL, shape=shape,
                              **MATERIALS[mat])
        with open(os.path.join(a.out, name + ".mx3"), "w") as f:
            f.write(txt)
        print(name)


if __name__ == "__main__":
    main()
