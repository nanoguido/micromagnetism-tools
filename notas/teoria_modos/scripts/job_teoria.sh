#!/bin/bash
#SBATCH --job-name=mx3_lane6
#SBATCH --dependency=singleton
#SBATCH --partition=th1-2020-32
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=slurm-%j.out
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $SLURM_SUBMIT_DIR
echo "start $(date) host $(hostname) job $SLURM_JOB_ID" >> PROVENANCE
python3 -u scripts/barrido.py --out res --nproc 16 --conv > log_barrido.txt 2>&1
echo "barrido done $(date)" >> PROVENANCE
python3 -u scripts/barrido_ab.py --out res --nproc 16 > log_barrido_ab.txt 2>&1
echo "barrido_ab done $(date)" >> PROVENANCE
python3 -u scripts/validacion.py --out res --nproc 16 > log_validacion.txt 2>&1
echo "validacion done $(date)" >> PROVENANCE
