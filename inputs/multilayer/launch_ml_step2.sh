#!/usr/bin/env bash
# Paso 2 de la multicapa: espectro en film plano de 10 nm y primer tubo R50 con cáscara de 10 nm.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
S="$MM_ROOT/run/submit.sh"
sed -e "s/@T@/10/g" "$IN/flat_modes_ml.mx3.tmpl" > "$OUT/ml_modes_T10.mx3"
"$S" "$OUT/ml_modes_T10.mx3" ml_modes_T10 --build "$BUILD" --time 06:00:00
prof="cyl_R50_L75.txt"
python3 "$MM_ROOT/tools/profile.py" gaussian --R0 50 --A 0 --B 100 --zmin -75 --zmax 75 -o "$OUT/$prof" >/dev/null
sed -e "s/@PROFILE@/$prof/g" -e "s/@R@/50/g" -e "s/@THK@/10/g" -e "s/@NXY@/216/g" -e "s/@NZ@/300/g" \
    "$IN/tube_ml.mx3.tmpl" > "$OUT/ml_tube_R50_T10.mx3"
"$S" "$OUT/ml_tube_R50_T10.mx3" ml_tube_R50_T10 --build "$BUILD" --time 08:00:00 --mem 24G --extra "$OUT/$prof"
