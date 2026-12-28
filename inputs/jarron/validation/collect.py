#!/usr/bin/env python3
"""Resume las corridas val_* : estado (skyrmion/uniforme), energías (J), centro/tamaño, tiempo de pared.
Uso: collect.py [patrón]   (por defecto ~/micromagnetism/run/*val_E*)"""
import glob, os, re, subprocess, sys
from datetime import datetime
pat = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/micromagnetism/run/*val_E*")
SI = os.path.expanduser("~/micromagnetism/tools/skyrmion_info.py")
num = r"([-+0-9.eE]+)"
print("label | exit | wall | E_tot | E_exch | E_dmi | E_anis | E_demag | estado")
for d in sorted(glob.glob(pat)):
    prov = open(f"{d}/PROVENANCE").read()
    lab = re.search(r"label:\s+(\S+)", prov).group(1)
    ex = re.search(r"exit:\s+(.*)", prov); ex = ex.group(1) if ex else "running"
    st, en = re.search(r"start:\s+(\S+)", prov), re.search(r"end:\s+(\S+)", prov)
    wall = (datetime.fromisoformat(en.group(1)) - datetime.fromisoformat(st.group(1))).total_seconds() / 60 if st and en else float("nan")
    log = "".join(open(f).read() for f in glob.glob(f"{d}/slurm-*.log"))
    m = re.search(rf"//E_total: {num}\s+E_exch\+dmi: {num}\s+E_anis: {num}\s+E_demag: {num}", log)
    m0 = re.search(rf"//E_exch \(D=0\): {num}", log)
    E = ""
    if m and m0:
        et, exd, ea, ed = map(float, m.groups()); e0 = float(m0.group(1))
        E = f"{et:.4e} | {e0:.4e} | {exd-e0:.4e} | {ea:.4e} | {ed:.4e}"
    s = ""
    for f in ("mn_relaxed", "mn_polished"):
        p = f"{d}/input.out/{f}.ovf"
        if os.path.exists(p):
            out = subprocess.run([sys.executable, SI, p], capture_output=True, text=True).stdout
            if "sin skyrmion" in out: s += f"{f}: UNIFORME; "
            else:
                n = re.search(r"celdas núcleo (\d+)", out).group(1); z = re.search(r"centro z = (\S+)", out).group(1)
                ph = re.search(r"φ = (\S+)°", out).group(1); rho = re.search(r"ρ medio = (\S+)", out).group(1)
                sz = re.search(r"σz = (\S+)", out).group(1); sa = re.search(r"σarc = (\S+)", out).group(1)
                s += f"{f}: SKY N={n} z={z} φ={ph} ρ={rho} σz={sz} σarc={sa}; "
    print(f"{lab} | {ex} | {wall:.1f} min | {E} | {s}")
