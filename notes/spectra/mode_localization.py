import glob, os, re, sys, numpy as np
sys.path.insert(0, os.environ.get("MM_TOOLS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools")))
from skyrmion_info import read_ovf
for arg in sys.argv[1:]:
    run, fl = arg.split(":"); run = glob.glob(run)[0]
    m0, n, c = read_ovf(f"{run}/input.out/m_relaxed.ovf"); kz = n[2]//2
    j, i = np.unravel_index(np.argmin(m0[kz,:,:,2]), m0[kz,:,:,2].shape)
    yy, xx = np.indices(m0.shape[1:3]); r = np.hypot((xx-i)*c[0], (yy-j)*c[1])*1e9
    fs = {float(re.search(r"f([0-9.]+)GHz_re", p).group(1)): p for p in glob.glob(f"{run}/input.out/modemap_f*GHz_re.ovf")}
    for f in map(float, fl.split(",")):
        k = min(fs, key=lambda x: abs(x-f)); a, _, _ = read_ovf(fs[k]); b, _, _ = read_ovf(fs[k].replace("_re", "_im"))
        d = np.abs(a[kz] + 1j*b[kz]); amp = np.sqrt((d**2).sum(-1))
        near = amp[r < 20].max(); far = amp[r > 50].mean()
        print(f"{run[16:40]:24s} {k:6.2f} GHz  |δm| lejos(>50 nm)/max cerca = {far/near:.3f}")
