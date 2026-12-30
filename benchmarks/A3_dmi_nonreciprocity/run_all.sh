#!/usr/bin/env bash
# Submits one run per DMI value through the provenance wrapper (on the cluster, from this folder).
# Usage: ./run_all.sh [extra submit.sh options, e.g. --build <dir> --time 00:30:00]
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p generated
for D in 0.0 0.5 1.0 1.5 -1.0; do
  tag=$(echo "$D" | sed 's/-/m/; s/\./p/')
  sed "s/^D0 := .*/D0 := ${D}e-3                  \/\/ interfacial DMI (J\/m²)/" input.mx3 > generated/dmi_D${tag}.mx3
  ~/micromagnetism/run/submit.sh generated/dmi_D${tag}.mx3 A3_dmi_D${tag} "$@"
done
