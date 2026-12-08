#!/bin/bash
# Stage 2: run the chemical network on one finished model per array task.
# Submitted by submit_chemistry.sh, which exports LISTFILE (one model folder per line).
#SBATCH --job-name=diskmint_chem
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4gb
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

# --- environment: edit for your cluster -----------------------------------------------------------
# module load anaconda
# conda activate diskmint
# --------------------------------------------------------------------------------------------------

: "${LISTFILE:?export LISTFILE (one model folder per line)}"
NETWORK="${NETWORK:-reducedRGH22}"      # network shipped with DiskMINT, or a folder with your own
EXTRA="${CHEM_EXTRA_ARGS:-}"            # e.g. "--overwrite" to replace an existing result

MODEL_DIR="$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$LISTFILE")"
echo "[$(date)] task ${SLURM_ARRAY_TASK_ID} on $(hostname): ${MODEL_DIR}"

# G0 and the model name come from <name>_parameters.csv in the model folder
diskmint rerun-chem "$MODEL_DIR" --network "$NETWORK" $EXTRA

echo "[$(date)] done"
