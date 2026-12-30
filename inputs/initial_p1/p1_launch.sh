#!/usr/bin/env bash
# Paso 1: relajación de un skyrmion en nanotubos gaussianos CN / UN / BN, dos posiciones iniciales.
# Genera perfiles y scripts en run/inputs/initial_p1/p1/ y lanza una corrida por caso.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/initial_p1"
OUT="$IN/p1"; mkdir -p "$OUT"
R0=50; B=50
#        nombre  A    NXY
CASES=( "CN -25 104" "UN 0 104" "BN 25 154" )
for c in "${CASES[@]}"; do
  read -r name A NXY <<< "$c"
  prof="gauss_R${R0}_A${A}_B${B}.txt"
  python3 "$MM_ROOT/tools/profile.py" gaussian --R0 $R0 --A $A --B $B --zmin -260 --zmax 260 -o "$OUT/$prof"
  for z0 in 0 60; do
    tag="p1-relax_${name}_A${A}_B${B}_z0-${z0}"
    sed -e "s/@PROFILE@/$prof/g" -e "s/@NXY@/$NXY/g" -e "s/@Z0@/${z0}e-9/g" "$IN/p1_relax.mx3.tmpl" > "$OUT/$tag.mx3"
    "$MM_ROOT/run/submit.sh" "$OUT/$tag.mx3" "$tag" --time 04:00:00 --extra "$OUT/$prof"
  done
done
