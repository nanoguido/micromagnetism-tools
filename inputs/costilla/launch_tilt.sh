#!/usr/bin/env bash
# Tilted film: does the skyrmion depend on the angle between the normal and the mesh?
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/costilla"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
mk() { # tag TH ALONG [CELL]
  local tag=$1 TH=$2 AL=$3 C=${4:-1e-9} d="$OUT/$1"; mkdir -p "$d"
  python3 - "$TH" "$d/normal_tilt.ovf" <<'PY'
import sys, math
th = math.radians(float(sys.argv[1]))
open(sys.argv[2], "w").write(f"""# OOMMF OVF 2.0
# Segment count: 1
# Begin: Segment
# Begin: Header
# Title: uniform normal
# meshtype: rectangular
# meshunit: m
# xmin: 0
# ymin: 0
# zmin: 0
# xmax: 1.12e-07
# ymax: 9.6e-08
# zmax: 1.12e-07
# valuedim: 3
# valuelabels: n_x n_y n_z
# valueunits: 1 1 1
# Desc: tilted film normal
# xbase: 5.6e-08
# ybase: 4.8e-08
# zbase: 5.6e-08
# xnodes: 1
# ynodes: 1
# znodes: 1
# xstepsize: 1.12e-07
# ystepsize: 9.6e-08
# zstepsize: 1.12e-07
# End: Header
# Begin: Data Text
{math.sin(th):.9f} 0 {math.cos(th):.9f}
# End: Data Text
# End: Segment
""")
PY
  sed -e "s/@TH@/$TH/g" -e "s/@ALONG@/$AL/g" -e "s/@CELL@/$C/g" "$IN/tilt.mx3.tmpl" > "$d/$tag.mx3"
  "$MM_ROOT/run/submit.sh" "$d/$tag.mx3" "$tag" --build "$BUILD" --time 01:00:00 --extra "$d/normal_tilt.ovf"
}
mk tilt_std_0 0 false     # control: standard Dind
for TH in ${THS:-0 10 20 30 45}; do mk tilt_$TH $TH true; done
mk tilt_0_c05 0 true 0.5e-9
mk tilt_20_c05 20 true 0.5e-9
