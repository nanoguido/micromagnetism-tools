#!/usr/bin/env bash
# One-command installer for the mumax3 fork with the curvilinear and FMR extensions.
#
#   bash install.sh [install_dir]          default install_dir: ./mumax3-curvilinear
#   NO_TEST=1 bash install.sh              build only (e.g. on a login node without GPU)
#   CUDA_HOME=/path/to/cuda bash install.sh
#
# Needs: an NVIDIA driver, the CUDA toolkit (<= 12.9), Go >= 1.22, gcc and git.
# At the end it prints the path of the mumax3 binary.
set -euo pipefail

DIR="${1:-$PWD/mumax3-curvilinear}"
BRANCH="curvilinear-fmr"
REPO="https://github.com/nanoguido/3.git"

say()  { printf '\033[1m==> %s\033[0m\n' "$*"; }
fail() { printf '\033[31mERROR: %s\033[0m\n' "$*" >&2; exit 1; }

# --- 1. requirements
say "checking requirements"
command -v git >/dev/null || fail "git not found"
command -v gcc >/dev/null || fail "gcc not found"
command -v go  >/dev/null || fail "Go not found: install Go >= 1.22 from https://go.dev/dl/"
GOV=$(go env GOVERSION | sed 's/go//'); echo "    Go $GOV"
if [[ -z "${CUDA_HOME:-}" ]]; then
  for c in /usr/local/cuda /usr/local/cuda-12* /opt/cuda*; do
    [[ -f "$c/include/cuda.h" ]] && CUDA_HOME="$c" && break
  done
fi
[[ -n "${CUDA_HOME:-}" && -f "$CUDA_HOME/include/cuda.h" ]] || fail "CUDA not found: set CUDA_HOME=/path/to/cuda"
echo "    CUDA $CUDA_HOME"
if command -v nvidia-smi >/dev/null; then
  nvidia-smi --query-gpu=name,driver_version --format=csv,noheader | sed 's/^/    GPU /'
else
  echo "    (no nvidia-smi: the build works, but mumax3 needs a GPU to run)"
fi

# --- 2. source
if [[ -d "$DIR/.git" ]]; then
  say "updating $DIR"
  git -C "$DIR" fetch -q origin && git -C "$DIR" checkout -q "$BRANCH" && git -C "$DIR" pull -q --ff-only
else
  say "cloning $REPO ($BRANCH) into $DIR"
  git clone -q --branch "$BRANCH" "$REPO" "$DIR"
fi

# --- 3. build
say "building"
export CC=gcc CXX=g++                                   # cgo must use gcc
export CGO_CFLAGS="-I$CUDA_HOME/include"
export CGO_LDFLAGS="-L$CUDA_HOME/lib64 -L$CUDA_HOME/lib64/stubs"
export LD_LIBRARY_PATH="$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
export GOTOOLCHAIN=local
(cd "$DIR" && GOBIN="$DIR/bin" go install ./cmd/mumax3)

# --- 4. tests of the extensions
if [[ -z "${NO_TEST:-}" ]]; then
  say "testing the extensions"
  cd "$DIR/test"
  for t in ext_curvilinear_anis ext_curvilinear_tube ext_curvilinear_dmi ext_modemaps; do
    if "$DIR/bin/mumax3" "$t.mx3" >/dev/null 2>&1; then echo "    PASS $t"; else echo "    FAIL $t"; fi
  done
fi

say "done"
echo "    binary: $DIR/bin/mumax3"
echo "    add to your shell:  export PATH=\"$DIR/bin:\$PATH\" LD_LIBRARY_PATH=\"$CUDA_HOME/lib64:\$LD_LIBRARY_PATH\""
echo "    first run:          mumax3 hello_normal.mx3   (tutorials/03_curvilinear_anisotropy_dmi)"
