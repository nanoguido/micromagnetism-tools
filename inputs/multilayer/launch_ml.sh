#!/usr/bin/env bash
# Multicapa Pt/Co/Ta (Woo 2016) como medio efectivo: ¿sobrevive un skyrmion aislado a campo cero
# en función del espesor total? 10 nm (base pedida), 3, 6 y 15 periodos (pila real).
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/multilayer"; OUT="$IN/gen"; mkdir -p "$OUT"
BUILD=$(ls -d $MM_ROOT/mumax3/builds/*curvilinear-fmr_1a974587*)
S="$MM_ROOT/run/submit.sh"
run() { sed -e "s/@CASE@/$1/g" -e "s/@T@/$2/g" -e "s/@RSEED@/$3/g" "$IN/flat_ml.mx3.tmpl" > "$OUT/$1.mx3"
        "$S" "$OUT/$1.mx3" "$1" --build "$BUILD" --time 03:00:00; }
run ml_flat_T10   10    30
run ml_flat_N3    23.7  30
run ml_flat_N6    47.4  40
run ml_flat_N15   118.5 60
