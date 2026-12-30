#!/usr/bin/env bash
# Step 1, smooth Gaussian sweep (static: minimize + relax): R0 = 50 nm, A in ±{5,10,15,20} nm, B in {50,100,150} nm.
# Initial skyrmion at z = 0. 1 nm mesh; z covers >= ±3B; 7-smooth xy box.
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/initial_p1"
OUT="$IN/p1_sweep_static"; mkdir -p "$OUT"
R0=50
nxy() { local A=$1; local n=$(( 2*(R0 + (A>0 ? A : 0)) + 4 ));
        for c in 112 128 144 160; do (( c >= n )) && { echo $c; return; }; done; }
declare -A NZ=( [50]=512 [100]=640 [150]=896 )
for B in 50 100 150; do
  for A in -20 -15 -10 -5 5 10 15 20; do
    prof="gauss_R${R0}_A${A}_B${B}.txt"
    half=$(( NZ[$B]/2 ))
    python3 "$MM_ROOT/tools/profile.py" gaussian --R0 $R0 --A $A --B $B --zmin -$half --zmax $half -o "$OUT/$prof" >/dev/null
    tag="p1st_A${A}_B${B}"
    sed -e "s/@PROFILE@/$prof/g" -e "s/@NXY@/$(nxy $A)/g" -e "s/@NZ@/${NZ[$B]}/g" \
        -e "s/@A@/$A/g" -e "s/@B@/$B/g" "$IN/p1_sweep.mx3.tmpl" > "$OUT/$tag.mx3"
    "$MM_ROOT/run/submit.sh" "$OUT/$tag.mx3" "$tag" --time 03:00:00 --extra "$OUT/$prof"
  done
done
