#!/usr/bin/env bash
# Línea de posiciones iniciales en el cuello gaussiano A = -50 nm, B = R = 100 nm (Pt/Co/AlOx).
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/costilla"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
NXY=208; NZ=700; half=$(( NZ/2 ))
prof="gauss_R100_A-50_B100_L${NZ}.txt"
python3 "$MM_ROOT/tools/profile.py" gaussian --R0 100 --A -50 --B 100 --zmin -$half --zmax $half -o "$OUT/$prof" >/dev/null
for Z0 in ${Z0S:-0 20 40 60 80 150 300}; do
  tag="cost_CNscan_z${Z0}"
  sed -e "s/@PROFILE@/$prof/g" -e "s/@NXY@/$NXY/g" -e "s/@NZ@/$NZ/g" -e "s/@Z0@/${Z0}e-9/g" "$IN/tube_scan.mx3.tmpl" > "$OUT/$tag.mx3"
  "$MM_ROOT/run/submit.sh" "$OUT/$tag.mx3" "$tag" --build "$BUILD" --time 06:00:00 --extra "$OUT/$prof"
done
