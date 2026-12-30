#!/usr/bin/env bash
# Paso 5: protocolo v2 (solo dinámica con alpha = 0.5, sin relax, límite 3.5 h). Relanza los puntos R = 100 de la
# multicapa que no terminaron o estaban en cola con el protocolo viejo, y FeGe R = 200.
# Grillas con factores pequeños (250 = 2·5³, 210 = 2·3·5·7) para descartar problemas de FFT.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
S="$MM_ROOT/run/submit.sh"; BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
lane() { echo $(( $1 - 1 )) > "$MM_ROOT/run/.lane"; }
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
ml() { # tag A B
  local prof="gauss_R100_A$2_B$3_L100.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 100 --A $2 --B $3 --zmin -100 --zmax 100 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/100/g" -e "s/@THK@/10/g" -e "s/@NXY@/250/g" -e "s/@NZ@/200/g" \
      -e "s/@TDYN@/800/g" -e "s/@CELL@/1/g" "$IN/tube_ml_dyn2.mx3.tmpl" > "$OUT/$1.mx3"
  "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 03:30:00 --mem 32G --extra "$OUT/$prof"
}
FIN="$MM_ROOT/run/inputs/fege"; FOUT="$FIN/gen"; mkdir -p "$FOUT"
fege() { # R NXY
  local R=$1 tag="fege_tube_R$1_c2e-9_v2"
  local prof="fege_cyl_R${R}_L150.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 $R --A 0 --B 100 --zmin -150 --zmax 150 -o "$FOUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/$R/g" -e "s/@CELL@/2e-9/g" -e "s/@NXY@/$2/g" -e "s/@NZ@/150/g" -e "s/@SMOOTH@/0/g" \
      -e "s/@TDYN@/1500/g" "$FIN/tube_dyn2.mx3.tmpl" > "$FOUT/$tag.mx3"
  "$S" "$FOUT/$tag.mx3" "$tag" --build "$BUILD" --time 03:30:00 --mem 32G --extra "$FOUT/$prof"
}
lane 2; ml ml_R100_Am20_B200_v2 -20 200
lane 3; ml ml_R100_Am20_B400_v2 -20 400
lane 4; ml ml_R100_Ap20_B400_v2  20 400
lane 6; fege 200 210
