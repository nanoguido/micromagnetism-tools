#!/usr/bin/env bash
# Paso 6: gemelo Bloch de la multicapa (Pt/Co/Ta con Dbulk). Film plano 10 nm (relax + ringdown) y tubos R = 100
# (cilindro, A = ±20 con B = R), protocolo v2. Carriles 6, 2, 3, 4: esperan detrás de los trabajos actuales.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
S="$MM_ROOT/run/submit.sh"; BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
lane() { echo $(( $1 - 1 )) > "$MM_ROOT/run/.lane"; }
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
lane 6
sed -e "s/@T@/10/g" "$IN/flat_modes_ml_bloch.mx3.tmpl" > "$OUT/blo_modes_T10.mx3"
"$S" "$OUT/blo_modes_T10.mx3" blo_modes_T10 --build "$BUILD" --time 03:30:00
ml() { # tag A B
  local prof="gauss_R100_A$2_B$3_L100.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 100 --A $2 --B $3 --zmin -100 --zmax 100 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/100/g" -e "s/@THK@/10/g" -e "s/@NXY@/250/g" -e "s/@NZ@/200/g" \
      -e "s/@TDYN@/800/g" -e "s/@CELL@/1/g" "$IN/tube_ml_dyn2_bloch.mx3.tmpl" > "$OUT/$1.mx3"
  "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 03:30:00 --mem 32G --extra "$OUT/$prof"
}
lane 2; ml blo_R100_cyl       0   100
lane 3; ml blo_R100_Ap20_B100  20 100
lane 4; ml blo_R100_Am20_B100 -20 100
