#!/usr/bin/env bash
# Lanza una corrida de mumax3 con su procedencia registrada.
#
# Uso: run/submit.sh <script.mx3> <etiqueta> [opciones]
#   --build <dir>      build a usar (por defecto: mumax3/current, que se resuelve y congela)
#   --time HH:MM:SS    límite de tiempo slurm (por defecto 02:00:00)
#   --mem M            memoria RAM slurm (por defecto 16G; sin esto slurm reserva el nodo entero)
#   --extra <ruta>     archivo o carpeta a copiar junto al script (p.ej. perfiles .txt); repetible
#   --dry              prepara la carpeta pero no ejecuta sbatch
#
# Crea run/<AAAAMMDD-HHMMSS>_<etiqueta>_<commit>/ con:
#   input.mx3, archivos extra, job.slurm, PROVENANCE, y la salida input.out/
set -euo pipefail
source "$(cd "$(dirname "$0")/.." && pwd)/env.sh"

[[ $# -ge 2 ]] || { sed -n '2,12p' "$0"; exit 2; }
SCRIPT="$(realpath "$1")"; LABEL="$2"; shift 2
BUILD="$MM_ROOT/mumax3/current"; TIME="02:00:00"; MEM="16G"; DRY=0; EXTRA=()
LANES="${MM_LANES:-6}"   # máximo de trabajos simultáneos (carriles con dependency=singleton)
while [[ $# -gt 0 ]]; do
  case "$1" in
    --build) BUILD="$2"; shift 2 ;;
    --time)  TIME="$2"; shift 2 ;;
    --mem)   MEM="$2"; shift 2 ;;
    --extra) EXTRA+=("$(realpath "$2")"); shift 2 ;;
    --dry)   DRY=1; shift ;;
    *) echo "opción desconocida: $1" >&2; exit 2 ;;
  esac
done

if grep -n '@[A-Za-z0-9_]*@' "$SCRIPT" >&2; then
  echo "ERROR: $SCRIPT tiene marcadores de plantilla sin reemplazar" >&2; exit 1
fi
BUILD="$(realpath "$BUILD")"     # congela el build concreto, no el enlace
BIN="$BUILD/bin/mumax3"
[[ -x "$BIN" ]] || { echo "ERROR: no existe $BIN" >&2; exit 1; }
COMMIT=$(awk '/^commit:/{print substr($2,1,8)}' "$BUILD/BUILDINFO")
DIRTY=$(awk '/^dirty:/{print $2}' "$BUILD/BUILDINFO")
[[ "$DIRTY" == yes ]] && COMMIT="${COMMIT}-dirty"

RUN="$MM_ROOT/run/$(date +%Y%m%d-%H%M%S)_${LABEL}_${COMMIT}"
mkdir -p "$RUN"
cp "$SCRIPT" "$RUN/input.mx3"
for f in "${EXTRA[@]}"; do cp -r "$f" "$RUN/"; done
chmod a-w "$RUN/input.mx3"

# Carril: los trabajos con el mismo nombre corren de a uno (singleton), así que
# nunca hay más de LANES trabajos nuestros corriendo a la vez.
LANE=$(( $(cat "$MM_ROOT/run/.lane" 2>/dev/null || echo 0) % LANES + 1 ))
echo $LANE > "$MM_ROOT/run/.lane"
cat > "$RUN/job.slurm" <<EOF
#!/usr/bin/env bash
#SBATCH --job-name=mx3_lane${LANE}
#SBATCH --dependency=singleton
#SBATCH --comment=${LABEL}
#SBATCH --partition=th1-2020-gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12   # 48 CPUs / 4 GPUs por nodo: máx. 4 trabajos por nodo
#SBATCH --mem=${MEM}
#SBATCH --time=${TIME}
#SBATCH --output=${RUN}/slurm-%j.log
set -euo pipefail
source "$MM_ROOT/env.sh"
cd "$RUN"
# La partición no declara GPUs como GRES: tomamos una GPU libre con un candado
# atómico (mkdir) en /tmp del nodo, liberado al terminar. Candados de trabajos
# que ya no existen se consideran abandonados.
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
[[ -n "\$GPU_ID" ]] || { echo "exit:         FAILED (sin GPU libre)" >> PROVENANCE; exit 1; }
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
  echo ">> (dry) preparado $RUN"
else
  JID=$(sbatch --parsable "$RUN/job.slurm")
  echo ">> job $JID  ->  $RUN"
fi
