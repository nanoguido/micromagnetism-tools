#!/usr/bin/env bash
# mumax3 vs OOMMF validation (SIMU_P1.py, fig3): skyrmion on a tanh nanotube.
# Usage: validation_launch.sh diag | row <Esp> <list of P> [box100|full] [solver]
#   Main method (user's preference): llg = LLG dynamics with alpha=0.5 until MaxTorque<1e-4 T
#          (capped at 0.2 ns: with Ms=1.1e5 and 1 nm cells, dt~1e-14 s => ~6 GPU hours per ns in 100x100x600;
#          table every 10 ps, mn every 50 ps), then a polishing relax() for diagnosis only (mn_polished.ovf).
#   diag : flat-film control + uniform tube (P=0, box 100x100x600) with relax/minimize/run
#   row  : (default solver relax) phase-diagram row at the given Esp; box100 = SIMU_P1 box (cuts R>50 nm),
#          full = box containing the whole tube (2*(50+|P|)+4 cells)
# UNIFORM=1 in the environment: no reversed core (uniform reference state).
# NORMAL_OOMMF=1 in the environment: uses the SIMU_P1 normal (with its 2*sech tangent) via ext_NormalFromFile.
# Convention (as in SIMU_P1): amp = -P/(2 tanh a), a=-1  =>  R(0) = 50 - P:
#   P > 0 neck (constriction), P < 0 bulge (widening).
set -euo pipefail
source "$HOME/micromagnetism/env.sh"
IN="$MM_ROOT/run/inputs/initial_p1/validation"
GEN="$IN/gen"; mkdir -p "$GEN"
TMPL="$IN/tube_relax.mx3.tmpl"

solve_code() {
  case "$1" in
    relax)    echo "relax()" ;;
    minimize) echo "minimize()" ;;
    run)      echo "run(5e-9)" ;;
    runrelax) echo "run(2e-9); relax()" ;;
    llg)      echo "TableAutoSave(10e-12); AutoSave(mn, 50e-12); RunWhile((MaxTorque.Get() > 1e-4) \&\& (t < 0.2e-9)); TableAutoSave(0); AutoSave(mn, 0)" ;;
    *) echo "unknown solver $1" >&2; exit 2 ;;
  esac
}

tube() {   # tube <Esp> <P> <box100|full> <solver>
  local E=$1 P=$2 box=$3 solver=$4
  local prof="tanh_R50_P${P}_E${E}.txt"
  [[ -f "$GEN/$prof" ]] || python3 "$MM_ROOT/tools/profile.py" tanh --R0 50 --P "$P" --a -1 --h0 -0.6 --E "$E" \
      --zmin -305 --zmax 305 -o "$GEN/$prof"
  local NXY=100
  if [[ $box == full ]]; then
    NXY=$(python3 -c "import math;p=abs(float('$P'));r=50+(p if float('$P')<0 else 0);print(max(104,2*math.ceil(r)+4))")
  fi
  local tag="val_E${E}_P${P}_${box}_${solver}${NORMAL_OOMMF:+_noommf}${UNIFORM:+_uniform}"
  local z0=0; [[ -n "${UNIFORM:-}" ]] && z0=1e-3   # UNIFORM=1: seed outside the mesh -> uniform state (reference)
  local code; code=$(solve_code "$solver")
  local polish=""
  [[ $solver == llg ]] && polish='relax(); SaveAs(mn, "mn_polished"); print("POLISHED E_total:", E_total.Get(), " E_exch+dmi:", E_exch.Get(), " E_anis:", E_anis.Get(), " E_demag:", E_demag.Get())'
  polish=${polish//&/\\&}
  sed -e "s/@PROFILE@/$prof/g" -e "s/@NXY@/$NXY/g" -e "s/@NZ@/600/g" -e "s/@Z0@/$z0/g" \
      -e "s/@SOLVE@/$code/g" -e "s|@POLISH@|$polish|g" "$TMPL" > "$GEN/$tag.mx3"
  local extra=(--extra "$GEN/$prof")
  if [[ -n "${NORMAL_OOMMF:-}" ]]; then   # anisotropy axis and initial m from the SIMU_P1 normal (tangent with 2*sech)
    local nf="normal_oommf_P${P}_E${E}_${NXY}.ovf"
    [[ -f "$GEN/$nf" ]] || python3 "$IN/oommf_normal.py" --P "$P" --E "$E" --nxy "$NXY" --nz 600 -o "$GEN/$nf"
    sed -i "s|^ext_NormalFromProfile(profile)|ext_NormalFromFile(\"$nf\")|" "$GEN/$tag.mx3"
    grep -q "ext_NormalFromFile" "$GEN/$tag.mx3" || { echo "ERROR: the normal was not replaced" >&2; exit 1; }
    extra+=(--extra "$GEN/$nf")
  fi
  ${DRY:+echo} "$MM_ROOT/run/submit.sh" "$GEN/$tag.mx3" "$tag" --time 06:00:00 "${extra[@]}"
}

case "${1:-}" in
  diag)
    "$MM_ROOT/run/submit.sh" "$IN/flat_control.mx3" val_flat_control --time 02:00:00
    for s in relax minimize run; do tube 400 0 box100 $s; done
    ;;
  row)
    E=$2; PS=$3; box=${4:-box100}; solver=${5:-relax}
    for P in ${PS//,/ }; do tube "$E" "$P" "$box" "$solver"; done
    ;;
  *) sed -n '2,9p' "$0"; exit 2 ;;
esac
