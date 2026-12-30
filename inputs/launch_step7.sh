#!/usr/bin/env bash
# Paso 7 (tras liberar cuota): barrido de D del gemelo Bloch en film plano (línea 1, en serie, solo relax) y
# relanzamiento de los tubos Néel R = 100 con 1.5 ns de dinámica, más el cuello B = R con semilla desplazada.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
S="$MM_ROOT/run/submit.sh"; BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
lane() { echo $(( $1 - 1 )) > "$MM_ROOT/run/.lane"; }
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
blo() { # D0 (mJ/m2 por Co)
  local tag="blo_flat_T10_D$1"
  sed -e "s/@CASE@/$tag/g" -e "s/@T@/10/g" -e "s/@RSEED@/30/g" -e "s/@D0@/$1/g" "$IN/flat_ml_bloch_Dscan.mx3.tmpl" > "$OUT/$tag.mx3"
  "$S" "$OUT/$tag.mx3" "$tag" --build "$BUILD" --time 01:00:00 --mem 16G
}
ml() { # tag A B zseed
  local prof="gauss_R100_A$2_B$3_L100.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 100 --A $2 --B $3 --zmin -100 --zmax 100 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/100/g" -e "s/@THK@/10/g" -e "s/@NXY@/250/g" -e "s/@NZ@/200/g" \
      -e "s/@TDYN@/1500/g" -e "s/@CELL@/1/g" -e "s/@ZSEED@/$4/g" "$IN/tube_ml_dyn3.mx3.tmpl" > "$OUT/$1.mx3"
  "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 05:00:00 --mem 32G --extra "$OUT/$prof"
}
for D in 0.6 0.7 0.8 0.9 1.0 1.1; do lane 1; blo $D; done
lane 2; ml ml_R100_Am20_B200_v3      -20 200 0
lane 3; ml ml_R100_Am20_B400_v3      -20 400 0
lane 4; ml ml_R100_Ap20_B400_v3       20 400 0
lane 5; ml ml_R100_Am20_B100_z5_v3   -20 100 5
