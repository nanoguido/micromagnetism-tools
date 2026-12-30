#!/usr/bin/env bash
# Three dipolar tests (Pt/Co/AlOx): flat film with/without dipolar, tilted film with dipolar,
# memory and speed of the tube with dipolar.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/dipolar"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
S="$MM_ROOT/run/submit.sh"
# 1. Flat film: a) 1.5 nm + dipolar (realistic), b) 1.5 nm without dipolar, c) 4 nm without dipolar (current scheme)
fm() { sed -e "s/@CASE@/$1/g" -e "s/@THK@/$2/g" -e "s/@DEMAG@/$3/g" -e "s/@KU@/$4/g" "$IN/flat_modes.mx3.tmpl" > "$OUT/$1.mx3"
       "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 03:00:00; }
fm dip_flat_a_t15_demag 1.5e-9 true  1.3403e6
fm dip_flat_b_t15_local 1.5e-9 false 5.8e5
fm dip_flat_c_t40_local 4e-9   false 5.8e5
# 2. Tilted film with dipolar
for TH in 0 20 45; do
  d="$OUT/dip_tilt_$TH"; mkdir -p "$d"
  python3 - "$TH" "$d/normal_tilt.ovf" <<'PY'
import sys, math
th = math.radians(float(sys.argv[1]))
hdr = ["OOMMF OVF 2.0", "Segment count: 1", "Begin: Segment", "Begin: Header", "Title: uniform normal",
       "meshtype: rectangular", "meshunit: m", "xmin: 0", "ymin: 0", "zmin: 0", "xmax: 1.12e-07", "ymax: 9.6e-08",
       "zmax: 1.12e-07", "valuedim: 3", "valuelabels: n_x n_y n_z", "valueunits: 1 1 1", "Desc: tilted film normal",
       "xbase: 5.6e-08", "ybase: 4.8e-08", "zbase: 5.6e-08", "xnodes: 1", "ynodes: 1", "znodes: 1",
       "xstepsize: 1.12e-07", "ystepsize: 9.6e-08", "zstepsize: 1.12e-07", "End: Header", "Begin: Data Text"]
txt = "".join(f"# {h}\n" for h in hdr) + f"{math.sin(th):.9f} 0 {math.cos(th):.9f}\n# End: Data Text\n# End: Segment\n"
open(sys.argv[2], "w").write(txt)
PY
  sed -e "s/@TH@/$TH/g" "$IN/tilt_demag.mx3.tmpl" > "$d/dip_tilt_$TH.mx3"
  "$S" "$d/dip_tilt_$TH.mx3" "dip_tilt_$TH" --build "$BUILD" --time 02:00:00 --extra "$d/normal_tilt.ovf"
done
# 3. Tube with dipolar
prof="cyl_R50_L75.txt"
python3 "$MM_ROOT/tools/profile.py" gaussian --R0 50 --A 0 --B 100 --zmin -75 --zmax 75 -o "$OUT/$prof" >/dev/null
sed -e "s/@PROFILE@/$prof/g" "$IN/tube_demag.mx3.tmpl" > "$OUT/dip_tube_R50_L75.mx3"
"$S" "$OUT/dip_tube_R50_L75.mx3" dip_tube_R50_L75 --build "$BUILD" --time 06:00:00 --mem 24G --extra "$OUT/$prof"
