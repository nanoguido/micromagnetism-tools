#!/usr/bin/env bash
# Validación Costilla: control plano, tubo uniforme R = 100 nm y cuello gaussiano
# A = -50 nm, B = R = 100 nm (skyrmion en el centro y en el flanco).
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/costilla"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-dmi_0afbb98c*)
[ -n "${SKIP_FLAT:-}" ] || "$MM_ROOT/run/submit.sh" "$IN/flat.mx3" cost_flat --build "$BUILD" --time 01:00:00
mk() { # tag A B NXY NZ Z0nm
  local tag=$1 A=$2 B=$3 NXY=$4 NZ=$5 Z0=$6
  local prof="gauss_R100_A${A}_B${B}.txt"; local half=$(( NZ/2 ))
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 100 --A $A --B $B --zmin -$half --zmax $half -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@NXY@/$NXY/g" -e "s/@NZ@/$NZ/g" -e "s/@Z0@/${Z0}e-9/g" "$IN/tube.mx3.tmpl" > "$OUT/$tag.mx3"
  "$MM_ROOT/run/submit.sh" "$OUT/$tag.mx3" "$tag" --build "$BUILD" --time 04:00:00 --extra "$OUT/$prof"
}
mk cost_UN_z0      0    100 208 256 0
mk cost_CN_B100_z0 -50  100 208 600 0
mk cost_CN_B100_z80 -50 100 208 600 80
