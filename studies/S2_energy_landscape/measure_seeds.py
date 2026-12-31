"""(r, w, helicity, core cells, E_total) of the free relaxations, including the seed-dependence runs."""
import glob, os, re
import s2lib
RUNS = [("A0", "seed12", s2lib.run_dir("A0")), ("Ap10", "seed12", s2lib.run_dir("Ap10")),
        ("Ap20", "seed12", s2lib.run_dir("Ap20")), ("Ap5", "seed12", s2lib.run_dir("Ap5"))]
for d in sorted(glob.glob(os.path.join(s2lib.RUN, "20261231-1232*_blo_D11_R100_*seed*"))):
    g = re.search(r"_(A0|Ap5|Ap10|Ap20)_", d).group(1)
    s = re.search(r"(seed\d+)", d).group(1)
    if s != "seed12":
        RUNS.append((g, s, d))
for g, s, d in RUNS:
    log = open(os.path.join(d, "input.out", "log.txt")).read()
    m = re.search(r"//final: t: (\S+) E_total: (\S+)", log)
    geo = s2lib.Geo(g, mfile=os.path.join(d, "input.out", "m_final.ovf"))
    q = geo.measure()
    print(f"{g:5s} {s:7s} t={float(m.group(1))*1e9:.3f}ns E={float(m.group(2)):.10e} ncore={q['ncore']} "
          f"r_fit={q['r_fit']*1e9:.2f} w_fit={q['w_fit']*1e9:.2f} r_s={q['r_s']*1e9:.2f} r_u={q['r_u']*1e9:.2f} "
          f"gamma={q['gamma']:.3f} {os.path.basename(d)}", flush=True)
