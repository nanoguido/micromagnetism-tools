#!/usr/bin/env bash
# Paso 3 de la multicapa: primeros puntos del diagrama de fase, R = 50 nm, cáscara de 10 nm, B = 50 nm < √2·R.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
S="$MM_ROOT/run/submit.sh"
gt() { # tag A B
  local prof="gauss_R50_A$2_B$3_L75.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 50 --A $2 --B $3 --zmin -75 --zmax 75 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/50/g" -e "s/@THK@/10/g" -e "s/@NXY@/256/g" -e "s/@NZ@/300/g" -e "s/@TDYN@/300/g" -e "s/@CELL@/0.5/g" \
      "$IN/tube_ml_dyn.mx3.tmpl" > "$OUT/$1.mx3"
  "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 10:00:00 --mem 32G --extra "$OUT/$prof"
}
gt ml_tube_R50_Ap10_B50 10 50
gt ml_tube_R50_Am10_B50 -10 50
