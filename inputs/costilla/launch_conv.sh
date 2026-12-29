#!/usr/bin/env bash
# Convergencia en el largo: cilindro R = 50 nm, celdas 0.5 nm, extremos libres ±50..±150 nm y PBC ±100 nm.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/costilla"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
CELL=0.5e-9; NXY=216
mk() { # half_nm pbc
  local H=$1 P=$2 tag="conv_L${1}_pbc${2}" NZ=$(( 4*$1 ))
  local prof="cyl_R50_L${H}.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 50 --A 0 --B 100 --zmin -$H --zmax $H --dz 0.25 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@NXY@/$NXY/g" -e "s/@NZ@/$NZ/g" -e "s/@CELL@/$CELL/g" -e "s/@PBCZ@/$P/g" -e "s/@HALF@/$H/g" \
      "$IN/tube_conv.mx3.tmpl" > "$OUT/$tag.mx3"
  "$MM_ROOT/run/submit.sh" "$OUT/$tag.mx3" "$tag" --build "$BUILD" --time 02:00:00 --extra "$OUT/$prof"
}
for H in 50 75 100 150; do mk $H 0; done
mk 100 1
