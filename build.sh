#!/usr/bin/env bash
# Builds mumax3 from mumax3/src into an immutable build directory:
#   mumax3/builds/<date>_<branch>_<commit>[-dirty]_cuda<ver>_cc<cc>/
# and updates the mumax3/current link.
#
# Usage: mumax3/build.sh [--allow-dirty] [--no-link]
#   --allow-dirty  build even with uncommitted changes (the diff is stored in the build)
#   --no-link      do not move the "current" link
# Environment variable MM_SRC: build another checkout/worktree (default mumax3/src)
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/env.sh"

ALLOW_DIRTY=0; LINK=1
for a in "$@"; do
  case "$a" in
    --allow-dirty) ALLOW_DIRTY=1 ;;
    --no-link) LINK=0 ;;
    *) echo "unknown option: $a" >&2; exit 2 ;;
  esac
done

SRC="${MM_SRC:-$MM_ROOT/mumax3/src}"
cd "$SRC"
COMMIT=$(git rev-parse --short=8 HEAD)
BRANCH=$(git rev-parse --abbrev-ref HEAD | tr '/' '-')
DIRTY=""
if [[ -n "$(git status --porcelain --untracked-files=no)" ]]; then
  if [[ $ALLOW_DIRTY == 0 ]]; then
    echo "ERROR: $SRC has uncommitted changes. Commit them or use --allow-dirty." >&2
    git status --short >&2
    exit 1
  fi
  DIRTY="-dirty"
fi

TAG="$(date +%Y%m%d-%H%M%S)_${BRANCH}_${COMMIT}${DIRTY}_cuda${CUDA_VER}_cc${CUDA_CC}"
OUT="$MM_ROOT/mumax3/builds/$TAG"
mkdir -p "$OUT/bin" "$OUT/logs"
echo ">> build $TAG"

if ! GOBIN="$OUT/bin" go install -v ./cmd/mumax3 > "$OUT/logs/go-install.log" 2>&1; then
  echo "ERROR: go install failed, see $OUT/logs/go-install.log" >&2
  tail -20 "$OUT/logs/go-install.log" >&2
  mv "$OUT" "$OUT.FAILED"
  exit 1
fi
[[ -n "$DIRTY" ]] && git diff HEAD > "$OUT/uncommitted.diff"

chmod a-w "$OUT/bin/mumax3"
{
  echo "tag:            $TAG"
  echo "date:           $(date -Iseconds)"
  echo "host:           $(hostname)"
  echo "user:           $USER"
  echo "repo:           $(git remote get-url origin)"
  echo "branch:         $(git rev-parse --abbrev-ref HEAD)"
  echo "commit:         $(git rev-parse HEAD)"
  echo "commit_subject: $(git log -1 --format=%s)"
  echo "upstream_base:  $(git merge-base HEAD upstream/master 2>/dev/null || echo n/a)"
  echo "dirty:          ${DIRTY:+yes (see uncommitted.diff)}${DIRTY:-no}"
  echo "go:             $(go version)"
  echo "nvcc:           $(nvcc --version | tail -1)"
  echo "cuda_home:      $CUDA_HOME"
  echo "cuda_cc:        $CUDA_CC"
  echo "gcc:            $($CC --version | head -1)"
  echo "binary_sha256:  $(sha256sum "$OUT/bin/mumax3" | cut -d' ' -f1)"
} > "$OUT/BUILDINFO"
chmod a-w "$OUT/BUILDINFO"

if [[ $LINK == 1 ]]; then
  ln -sfn "builds/$TAG" "$MM_ROOT/mumax3/current"
  echo ">> current -> builds/$TAG"
fi
cat "$OUT/BUILDINFO"
