#!/usr/bin/env python3
"""Collects finished constrained relaxations listed in constrained_jobs.txt.

Writes results/constrained_summary.txt with columns
  geom r_target w0 E_start E_final dE_final_vs_relaxed(J) t_final MaxTorque_final
  r_fit w_fit r_s r_u ncore status
and deletes the temporary input OVFs (tmp_c/...) and m_checkpoint.ovf of finished runs.
"""
import os
import shutil
import subprocess

import numpy as np

import s2lib

HERE = os.path.dirname(os.path.abspath(__file__))


def relaxed_energy(g):
    p = os.path.join(HERE, "results", f"{g}_grid.txt")
    e = [float(ln.split()[4]) for ln in open(p) if ln.startswith("relaxed")]
    return np.mean(e)


def main():
    out = []
    for ln in open(os.path.join(HERE, "constrained_jobs.txt")):
        gl, r, w, jid, rundir, tmpd = ln.split()
        g = gl.replace("_free", "")
        if subprocess.run(["squeue", "-h", "-j", jid], capture_output=True, text=True).stdout.strip():
            out.append(f"{gl} {r} {w} running {jid}")
            continue
        en = {}
        fe = os.path.join(rundir, "input.out", "energies.txt")
        if os.path.exists(fe):
            for x in open(fe):
                p = x.split()
                en[p[0]] = [float(v) for v in p[1:]]
        tab = np.loadtxt(os.path.join(rundir, "input.out", "table.txt"))
        tfin, tqfin, Elast = tab[-1, 0], tab[-1, -1], tab[-1, 4]
        status = "ok" if "final" in en else "no-final(timeout?)"
        Efin = en["final"][0] if "final" in en else Elast
        mf = os.path.join(rundir, "input.out", "m_final.ovf")
        if not os.path.exists(mf):
            mf = os.path.join(rundir, "input.out", "m_checkpoint.ovf")
        geo = s2lib.Geo(g, mfile=mf)
        d = geo.measure()
        Erel = relaxed_energy(g)
        out.append(f"{gl} {r} {w} {en.get('start_reg', en.get('start_noreg', [np.nan]))[0]:.10e} {Efin:.10e} {Efin - Erel:+.4e} "
                   f"{tfin:.4e} {tqfin:.3e} {d['r_fit']*1e9:.3f} {d['w_fit']*1e9:.3f} {d['r_s']*1e9:.3f} "
                   f"{d['r_u']*1e9:.3f} {d['ncore']} {status}"
                   + (f" reg_shift={en['start_reg'][0] - en['start_noreg'][0]:+.2e}" if "start_reg" in en else ""))
        if status == "ok":
            shutil.rmtree(tmpd, ignore_errors=True)
            ck = os.path.join(rundir, "input.out", "m_checkpoint.ovf")
            if os.path.exists(ck):
                os.remove(ck)
    with open(os.path.join(HERE, "results", "constrained_summary.txt"), "w") as fo:
        fo.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
