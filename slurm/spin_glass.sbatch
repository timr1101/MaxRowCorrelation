#!/usr/bin/env bash
#SBATCH --job-name=spin-glass
#SBATCH --array=0-99
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=slurm-%A_%a.out

set -euo pipefail

cd "${SLURM_SUBMIT_DIR}/build/linux-glass_cubic_ising_gaussian"
seed=$((SLURM_ARRAY_JOB_ID * 1000 + SLURM_ARRAY_TASK_ID))
exec srun ./simulation --run_id="glass-${SLURM_ARRAY_JOB_ID}" --seed="$seed"
