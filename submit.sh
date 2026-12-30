#!/usr/bin/env bash
# Submits a mumax3 run with its provenance recorded.
#
# Usage: run/submit.sh <script.mx3> <label> [options]
#   --build <dir>      build to use (default: mumax3/current, resolved and frozen)
#   --time HH:MM:SS    slurm time limit (default 02:00:00)
#   --mem M            slurm RAM (default 16G; without it slurm reserves the whole node)
#   --extra <path>     file or folder copied next to the script (e.g. .txt profiles); repeatable
#   --dry              prepare the folder but do not call sbatch
# Environment: MM_LANE=<n> puts the job on the fixed lane mx3_lane<n>
# (e.g. lanes 7-10 for side projects) without advancing the shared counter.
#
# Creates run/<YYYYMMDD-HHMMSS>_<label>_<commit>/ with:
#   input.mx3, extra files, job.slurm, PROVENANCE, and the output input.out/
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/env.sh"

[[ $# -ge 2 ]] || { sed -n '2,12p' "$0"; exit 2; }
SCRIPT="$(realpath "$1")"; LABEL="$2"; shift 2
BUILD="$MM_ROOT/mumax3/current"; TIME="02:00:00"; MEM="16G"; DRY=0; EXTRA=()
LANES="${MM_LANES:-6}"   # maximum concurrent jobs (lanes with dependency=singleton)
while [[ $# -gt 0 ]]; do
  case "$1" in
    --build) BUILD="$2"; shift 2 ;;
    --time)  TIME="$2"; shift 2 ;;
    --mem)   MEM="$2"; shift 2 ;;
    --extra) EXTRA+=("$(realpath "$2")"); shift 2 ;;
    --dry)   DRY=1; shift ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac
done

if grep -n '@[A-Za-z0-9_]*@' "$SCRIPT" >&2; then
  echo "ERROR: $SCRIPT has unreplaced template markers" >&2; exit 1
fi
BUILD="$(realpath "$BUILD")"     # freeze the concrete build, not the link
BIN="$BUILD/bin/mumax3"
[[ -x "$BIN" ]] || { echo "ERROR: $BIN does not exist" >&2; exit 1; }
COMMIT=$(awk '/^commit:/{print substr($2,1,8)}' "$BUILD/BUILDINFO")
DIRTY=$(awk '/^dirty:/{print $2}' "$BUILD/BUILDINFO")
[[ "$DIRTY" == yes ]] && COMMIT="${COMMIT}-dirty"

RUN="$MM_ROOT/run/$(date +%Y%m%d-%H%M%S)_${LABEL}_${COMMIT}"
mkdir -p "$RUN"
cp "$SCRIPT" "$RUN/input.mx3"
for f in "${EXTRA[@]}"; do cp -r "$f" "$RUN/"; done
chmod a-w "$RUN/input.mx3"

# Lane: jobs with the same name run one at a time (singleton), so never more
# than LANES of our jobs run at once.
if [[ -n "${MM_LANE:-}" ]]; then
  LANE="$MM_LANE"   # dedicated lane (e.g. MM_LANE=7); does not advance the shared counter
else
  LANE=$(( $(cat "$MM_ROOT/run/.lane" 2>/dev/null || echo 0) % LANES + 1 ))
  echo $LANE > "$MM_ROOT/run/.lane"
fi
cat > "$RUN/job.slurm" <<EOF
#!/usr/bin/env bash
#SBATCH --job-name=mx3_lane${LANE}
#SBATCH --dependency=singleton
#SBATCH --comment=${LABEL}
#SBATCH --partition=th1-2020-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12   # 48 CPUs / 4 GPUs per node: at most 4 jobs per node
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
#SBATCH --output=${RUN}/slurm-%j.log
set -euo pipefail
source "$MM_ROOT/env.sh"
cd "$RUN"
# The partition does not declare GPUs as GRES: take a free GPU with an atomic
# lock (mkdir) in the node's /tmp, released on exit. Locks of jobs that no
# longer exist are treated as stale.
GPU_ID=""
for try in \$(seq 1 120); do
  for i in \$(nvidia-smi --query-gpu=index --format=csv,noheader); do
    L=/tmp/mx3_gpu_\${i}.lock
    if [[ -d \$L ]] && ! squeue -h -j "\$(cat \$L/jobid 2>/dev/null)" 2>/dev/null | grep -q .; then
      rm -rf \$L
    fi
    USED=\$(nvidia-smi -i \$i --query-gpu=memory.used --format=csv,noheader,nounits)
    if (( USED < 500 )) && mkdir \$L 2>/dev/null; then
      echo \${SLURM_JOB_ID} > \$L/jobid; GPU_ID=\$i; break 2
    fi
  done
  sleep 30
done
[[ -n "\$GPU_ID" ]] || { echo "exit:         FAILED (no free GPU)" >> PROVENANCE; exit 1; }
trap 'rm -rf /tmp/mx3_gpu_\${GPU_ID}.lock' EXIT
{
  echo "slurm_jobid:  \${SLURM_JOB_ID}"
  echo "node:         \$(hostname)"
  echo "gpu_id:       \${GPU_ID}"
  echo "gpu:          \$(nvidia-smi -i \${GPU_ID} --query-gpu=name,uuid,driver_version --format=csv,noheader)"
  echo "start:        \$(date -Iseconds)"
} >> PROVENANCE
STATUS=0
"$BIN" -gpu \${GPU_ID} -cache "$MM_ROOT/run/.kernelcache" input.mx3 || STATUS=\$?
echo "end:          \$(date -Iseconds)" >> PROVENANCE
if [[ \$STATUS == 0 ]]; then echo "exit:         ok" >> PROVENANCE; else echo "exit:         FAILED (\$STATUS)" >> PROVENANCE; fi
exit \$STATUS
EOF

{
  echo "run_dir:       $RUN"
  echo "label:         $LABEL"
  echo "submitted:     $(date -Iseconds)"
  echo "script_source: $SCRIPT"
  echo "script_sha256: $(sha256sum "$RUN/input.mx3" | cut -d' ' -f1)"
  for f in "${EXTRA[@]}"; do
    if [[ -d "$f" ]]; then echo "extra_dir:     $(basename "$f") $(cd "$f" && find . -type f -print0 | sort -z | xargs -0 sha256sum | sha256sum | cut -d' ' -f1)"
    else echo "extra:         $(basename "$f") $(sha256sum "$f" | cut -d' ' -f1)"; fi
  done
  echo "build:         $BUILD"
  echo "binary_sha256: $(sha256sum "$BIN" | cut -d' ' -f1)"
  echo "--- BUILDINFO ---"
  cat "$BUILD/BUILDINFO"
  echo "--- runtime ---"
} > "$RUN/PROVENANCE"

if [[ $DRY == 1 ]]; then
  echo ">> (dry) prepared $RUN"
else
  JID=$(sbatch --parsable "$RUN/job.slurm")
  echo ">> job $JID  ->  $RUN"
fi
