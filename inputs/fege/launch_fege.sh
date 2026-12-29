#!/usr/bin/env bash
# FeGe (Bloch) a campo cero. Uso: launch_fege.sh tilt | tube | all   (SMOOTH=n para EdgeSmooth, default 0)
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/fege"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
S="$MM_ROOT/run/submit.sh"; SM=${SMOOTH:-0}; what=${1:-all}
tilt() { # TH CELL BOX BOXZ
  local tag="fege_tilt$1_c$2_s$SM"
  sed -e "s/@TH@/$1/g" -e "s/@CELL@/$2/g" -e "s/@BOX@/$3/g" -e "s/@BOXZ@/$4/g" -e "s/@SMOOTH@/$SM/g" \
      "$IN/disk_tilt.mx3.tmpl" > "$OUT/$tag.mx3"
  "$S" "$OUT/$tag.mx3" "$tag" --build "$BUILD" --time 03:00:00 --mem 24G
}
tube() { # R CELL
  local R=$1 C=$2 tag="fege_tube_R$1_c$2_s$SM"
  local NXY NZ; NXY=$(python3 -c "print(int(round((2*$R+8)/($C*1e9))))"); NZ=$(python3 -c "print(int(round(300/($C*1e9))))")
  local prof="fege_cyl_R${R}_L150.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 $R --A 0 --B 100 --zmin -150 --zmax 150 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/$R/g" -e "s/@CELL@/$C/g" -e "s/@NXY@/$NXY/g" -e "s/@NZ@/$NZ/g" -e "s/@SMOOTH@/$SM/g" \
      "$IN/tube.mx3.tmpl" > "$OUT/$tag.mx3"
  "$S" "$OUT/$tag.mx3" "$tag" --build "$BUILD" --time 08:00:00 --mem 32G --extra "$OUT/$prof"
}
if [ "$what" = tilt ] || [ "$what" = all ]; then
  for TH in 0 20 45; do tilt $TH 2e-9 136e-9 136e-9; tilt $TH 1e-9 136e-9 136e-9; done
  tilt 0 0.5e-9 128e-9 12e-9     # disco sin inclinar: caja delgada, convergencia en celda
fi
if [ "$what" = tube ] || [ "$what" = all ]; then
  tube 100 2e-9; tube 100 1e-9; tube 150 2e-9
fi
