#!/usr/bin/env bash
# Step 4: R = 100 nm tubes of the Pt/Co/Ta multilayer (1 nm cells, 10 nm shell, ±100 nm) at the
# validation points of theory report v1 (B = R, 2R, 4R; A = ±20 nm; plus the cylinder), and FeGe tubes
# R = 150 and 200 nm (2 nm cells). Lanes set by hand (1, 2, 5, 6) so as not to wait behind
# the jobs still running in lanes 3 and 4.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
S="$MM_ROOT/run/submit.sh"; BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
lane() { echo $(( $1 - 1 )) > "$MM_ROOT/run/.lane"; }
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
ml() { # tag A B
  local prof="gauss_R100_A$2_B$3_L100.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 100 --A $2 --B $3 --zmin -100 --zmax 100 -o "$OUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/100/g" -e "s/@THK@/10/g" -e "s/@NXY@/248/g" -e "s/@NZ@/200/g" \
      -e "s/@TDYN@/300/g" -e "s/@CELL@/1/g" "$IN/tube_ml_dyn.mx3.tmpl" > "$OUT/$1.mx3"
  "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 12:00:00 --mem 32G --extra "$OUT/$prof"
}
FIN="$MM_ROOT/run/inputs/fege"; FOUT="$FIN/gen"; mkdir -p "$FOUT"
fege() { # R
  local R=$1 C=2e-9 tag="fege_tube_R$1_c2e-9_dyn"
  local NXY; NXY=$(python3 -c "print(int(round((2*$R+8)/2)))")
  local prof="fege_cyl_R${R}_L150.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 $R --A 0 --B 100 --zmin -150 --zmax 150 -o "$FOUT/$prof" >/dev/null
  sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/$R/g" -e "s/@CELL@/$C/g" -e "s/@NXY@/$NXY/g" -e "s/@NZ@/150/g" -e "s/@SMOOTH@/0/g" \
      "$FIN/tube.mx3.tmpl" > "$FOUT/$tag.mx3"
  "$S" "$FOUT/$tag.mx3" "$tag" --build "$BUILD" --time 12:00:00 --mem 32G --extra "$FOUT/$prof"
}
lane 1; ml ml_R100_cyl     0   100
lane 1; ml ml_R100_Ap20_B200  20 200
lane 1; ml ml_R100_Am20_B400 -20 400
lane 2; ml ml_R100_Ap20_B100  20 100
lane 2; ml ml_R100_Am20_B200 -20 200
lane 5; ml ml_R100_Am20_B100 -20 100
lane 5; ml ml_R100_Ap20_B400  20 400
lane 6; fege 150
lane 6; fege 200
