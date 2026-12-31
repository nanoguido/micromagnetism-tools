#!/usr/bin/env python3
"""Rigid-ansatz energy scan E(r, w) for one geometry (runs on the login node, nohup).

Pipeline: generate a batch of ansatz OVFs (numpy, login node) -> submit one mumax3 job on
lane 6 that loads each file with m.LoadFile and prints the energies (no time evolution)
-> collect energies -> delete the OVFs. At most two batches exist on disk at once.

Usage: rigid_scan.py <geom> <tag> --r 3,4,5 --w 4,6,8 [--extra-states relaxed,repeat]
       [--batch 16] [--eps 1.0]
Results: results/<geom>_<tag>.txt with columns
    label r_nm w_nm eps E_total E_exch E_anis E_demag E_Zeeman E_exch(D=0) MaxTorque
"""
import argparse
import os
import shutil
import subprocess
import time

import numpy as np

import mx3_common as mc
import s2lib

HERE = os.path.dirname(os.path.abspath(__file__))
TMP = os.path.join(HERE, "tmp")
RES = os.path.join(HERE, "results")
BUILD = os.path.expanduser("~/micromagnetism/mumax3/builds/20261228-173701_curvilinear-fmr_1a974587_cuda12.9_cc75")
SUBMIT = os.path.expanduser("~/micromagnetism/run/submit.sh")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def free_gb(path):
    st = os.statvfs(path)
    return st.f_bavail * st.f_frsize / 1e9


def submit(script, label, profile, tlim):
    env = dict(os.environ, MM_LANE="6")
    out = subprocess.run([SUBMIT, script, label, "--build", BUILD, "--time", tlim, "--extra", profile],
                         env=env, capture_output=True, text=True, check=True).stdout
    line = [ln for ln in out.splitlines() if ln.startswith(">> job")][0]
    jid, rundir = line.split()[2], line.split()[-1]
    return jid, rundir


def wait_job(jid):
    while True:
        q = subprocess.run(["squeue", "-h", "-j", jid], capture_output=True, text=True).stdout.strip()
        if not q:
            return
        time.sleep(20)


def collect(rundir, labels_meta, outfile):
    f = os.path.join(rundir, "input.out", "energies.txt")
    if not os.path.exists(f):
        log("ERROR: no energies.txt in", rundir)
        return 0
    n = 0
    with open(f) as fin, open(outfile, "a") as fout:
        for ln in fin:
            p = ln.split()
            meta = labels_meta.get(p[0], ("nan", "nan", "nan"))
            fout.write(" ".join([p[0], *meta, *p[1:]]) + "\n")
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("geom")
    ap.add_argument("tag")
    ap.add_argument("--r", default="")
    ap.add_argument("--w", default="")
    ap.add_argument("--pairs", default="", help="r:w,r:w,... instead of the r x w grid")
    ap.add_argument("--eps", type=float, default=1.0)
    ap.add_argument("--extra-states", default="")
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--time", default="00:40:00")
    ap.add_argument("--phic-deg", type=float, default=None,
                    help="place the ansatz at this azimuth (deg) instead of the relaxed centre; "
                         "the relaxed skyrmion is erased (background -> n)")
    a = ap.parse_args()

    os.makedirs(TMP, exist_ok=True)
    os.makedirs(RES, exist_ok=True)
    outfile = os.path.join(RES, f"{a.geom}_{a.tag}.txt")
    geo = s2lib.Geo(a.geom) if a.phic_deg is None else s2lib.Geo(a.geom, box_y=125, x_min=-1e-9)
    meas = geo.measure()
    log("relaxed:", {k: (round(v * 1e9, 3) if k in ("zc", "r_fit", "w_fit") else v) for k, v in meas.items()})
    zc, phic, gamma = meas["zc"], meas["phic"], meas["gamma"]
    clear = None
    if a.phic_deg is not None:
        clear = (zc, phic)
        phic = np.radians(a.phic_deg)
    mfinal = os.path.join(s2lib.run_dir(a.geom), "input.out", "m_final.ovf")

    states = []  # (label, path or None, (r, w, eps))
    for x in filter(None, a.extra_states.split(",")):
        if x == "relaxed":
            states += [(f"relaxed{i}", mfinal, ("nan", "nan", "nan")) for i in range(3)]
        elif x == "fit":
            states += [(f"fit{i}", "FIT", (meas["r_fit"] * 1e9, meas["w_fit"] * 1e9, a.eps)) for i in range(2)]
    if a.pairs:
        pairs = [tuple(map(float, p.split(":"))) for p in a.pairs.split(",")]
    else:
        pairs = [(r, w) for r in map(float, a.r.split(",")) for w in map(float, a.w.split(","))]
    for r, w in pairs:
        states.append((f"r{r:g}_w{w:g}_e{a.eps:g}", None, (r, w, a.eps)))

    batches = [states[i:i + a.batch] for i in range(0, len(states), a.batch)]
    log(f"{len(states)} states in {len(batches)} batches -> {outfile}")
    pending = []  # (jid, rundir, bdir, meta)
    for k, b in enumerate(batches):
        # keep at most one batch waiting/running while generating the next
        while len(pending) >= 2:
            jid, rundir, bdir, meta = pending.pop(0)
            wait_job(jid)
            log(f"job {jid} done: {collect(rundir, meta, outfile)} energies")
            shutil.rmtree(bdir, ignore_errors=True)
        if free_gb(HERE) < 4:
            log("ERROR: less than 4 GB free, stopping")
            break
        bdir = os.path.join(TMP, f"{a.geom}_{a.tag}_b{k}")
        os.makedirs(bdir, exist_ok=True)
        lines, meta = [], {}
        for label, path, (r, w, eps) in b:
            meta[label] = tuple(f"{v:.4g}" if not isinstance(v, str) else v for v in (r, w, eps))
            if path is None or path == "FIT":
                fn = os.path.join(bdir, label + ".ovf")
                if not os.path.exists(fn):
                    m, _ = geo.ansatz(r * 1e-9, w * 1e-9, gamma, zc, phic, eps_ax=eps, gslope=meas["gslope"], clear=clear)
                    geo.write(fn, m)
                path = fn
            lines.append(mc.LOAD_EVAL.format(path=path, out="energies.txt", label=label))
        script = os.path.join(bdir, "energy.mx3")
        with open(script, "w") as fo:
            fo.write(mc.HEADER.format(what=f"rigid ansatz batch {k} of {a.geom}_{a.tag}",
                                      src=s2lib.GEOMS[a.geom][0], profile=s2lib.GEOMS[a.geom][1]))
            fo.write("\n".join(lines))
        jid, rundir = submit(script, f"S2rigid_{a.geom}_{a.tag}_b{k}", s2lib.profile_path(a.geom), a.time)
        log(f"batch {k}: {len(b)} states, job {jid} -> {rundir}")
        pending.append((jid, rundir, bdir, meta))
    for jid, rundir, bdir, meta in pending:
        wait_job(jid)
        log(f"job {jid} done: {collect(rundir, meta, outfile)} energies")
        shutil.rmtree(bdir, ignore_errors=True)
    log("finished")


if __name__ == "__main__":
    main()
