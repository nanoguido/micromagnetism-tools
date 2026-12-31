#!/usr/bin/env python3
"""Constrained relaxation at fixed skyrmion radius r (submits one lane-6 job per call).

Start: rigid ansatz (r, w) on the relaxed background. A one-cell ring of spins at rho = r
(all depths of the shell, |rho - r| < 0.5 nm) is frozen (regions.LoadFile + FrozenSpins);
everything else relaxes with the protocol of the free runs (alpha = 0.5, RunWhile(MaxTorque >
2e-4 && t < tend) in 0.5 ns chunks, no FixDt, no Relax()). The frozen ring pins the m.n = 0
contour, so the final E_total is E(r) including the response of the profile and background.

Usage: constrained.py <geom> <r_nm> <w_nm> [--tmax 3e-9] [--time 04:00:00]
Files: tmp_c/<geom>_r<r>/ (ansatz + region OVF, deleted by collect_constrained.py).
"""
import argparse
import os

import numpy as np

import mx3_common as mc
import s2lib
from rigid_scan import submit, log
from mmfmr import io as mio

HERE = os.path.dirname(os.path.abspath(__file__))

PROTO = """
// energies of the start state, before and after loading the region map
{eval0}
regions.LoadFile("{regfile}")
{eval1}
FrozenSpins.SetRegion(1, 1)
mn := Dot(m, ext_normal)
TableAdd(E_total); TableAdd(E_exch); TableAdd(E_anis); TableAdd(E_demag); TableAdd(MaxTorque)
TableAutoSave(10e-12)
tend := 0.0
for i := 0; i < {nchunk}; i++ {{
	tend = tend + 0.5e-9
	if MaxTorque.Get() > 2e-4 {{
		RunWhile(MaxTorque > 2e-4 && t < tend)
		SaveAs(m, "m_checkpoint")
	}}
}}
TableSave()
SaveAs(m, "m_final")
SaveAs(mn, "mn_final")
{eval2}
print("final: t:", t, "E_total:", E_total.Get(), "MaxTorque:", MaxTorque.Get())
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("geom")
    ap.add_argument("r", type=float)
    ap.add_argument("w", type=float)
    ap.add_argument("--tmax", type=float, default=3e-9)
    ap.add_argument("--time", default="04:00:00")
    ap.add_argument("--free", action="store_true", help="no frozen ring: free relaxation from the ansatz")
    a = ap.parse_args()
    geo = s2lib.Geo(a.geom)
    meas = geo.measure()
    kind = "free" if a.free else "constr"
    d = os.path.join(HERE, "tmp_c", f"{a.geom}_{kind}_r{a.r:g}")
    os.makedirs(d, exist_ok=True)
    m, rho = geo.ansatz(a.r * 1e-9, a.w * 1e-9, meas["gamma"], meas["zc"], meas["phic"], gslope=meas["gslope"])
    fm = os.path.join(d, "start.ovf")
    geo.write(fm, m)
    reg = np.zeros(m.shape[:3], np.float32)
    ring = geo.mask & (np.abs(rho - a.r * 1e-9) < 0.5e-9)
    sub = reg[geo.sl]
    sub[ring] = 1.0
    reg[geo.sl] = sub
    fr = os.path.join(d, "ring_regions.ovf")
    mio.write_ovf(fr, reg, (s2lib.C,) * 3, title="regions")
    log(f"{a.geom} r={a.r} w={a.w}: ring cells {int(ring.sum())}")
    script = os.path.join(d, "constrained.mx3")
    with open(script, "w") as fo:
        fo.write(mc.HEADER.format(what=f"constrained relaxation r = {a.r} nm (w0 = {a.w} nm), {a.geom}",
                                  src=s2lib.GEOMS[a.geom][0], profile=s2lib.GEOMS[a.geom][1]))
        fo.write(f'm.LoadFile("{fm}")\n')
        proto = PROTO
        if a.free:
            proto = proto.replace('regions.LoadFile("{regfile}")\n', "").replace("FrozenSpins.SetRegion(1, 1)\n", "")
        fo.write(proto.format(eval0=mc.EVAL.format(out="energies.txt", label="start_noreg"),
                              eval1=mc.EVAL.format(out="energies.txt", label="start_reg"),
                              eval2=mc.EVAL.format(out="energies.txt", label="final"),
                              regfile=fr, nchunk=int(round(a.tmax / 0.5e-9))))
    jid, rundir = submit(script, f"S2{kind}_{a.geom}_r{a.r:g}", s2lib.profile_path(a.geom), a.time)
    log(f"job {jid} -> {rundir}")
    with open(os.path.join(HERE, "constrained_jobs.txt"), "a") as fo:
        fo.write(f"{a.geom}{'_free' if a.free else ''} {a.r:g} {a.w:g} {jid} {rundir} {d}\n")


if __name__ == "__main__":
    main()
