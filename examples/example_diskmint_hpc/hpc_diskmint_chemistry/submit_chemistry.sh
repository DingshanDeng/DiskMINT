#!/bin/bash
# Stage 2: submit one SLURM array per grid folder; one task per model.
#
#   GRIDS_ROOT=/path/to/radmc3d_model_grids bash submit_chemistry.sh
#
# Each grid folder is <GRIDS_ROOT>/<grid>/output/ with the finished models diskmintmodel* (stage 1).
set -euo pipefail

: "${GRIDS_ROOT:?export GRIDS_ROOT (folder with the grid folders of stage 1)}"
NETWORK="${NETWORK:-reducedRGH22}"
MAX_RUNNING="${MAX_RUNNING:-50}"        # concurrent tasks per array
mkdir -p logs

for GRID in "$GRIDS_ROOT"/*/output; do
  GRIDNAME="$(basename "$(dirname "$GRID")")"
  LISTFILE="$GRID/model_list.txt"
  ls -d "$GRID"/diskmintmodel* > "$LISTFILE" 2>/dev/null || true
  N=$(wc -l < "$LISTFILE")
  if [[ "$N" -eq 0 ]]; then
    echo "skip $GRID (no models)"; rm -f "$LISTFILE"; continue
  fi
  echo "submit chemistry for $GRIDNAME ($N models)"
  sbatch --job-name="chem_${GRIDNAME}" --array=0-$((N - 1))%"$MAX_RUNNING" \
         --export=ALL,LISTFILE="$LISTFILE",NETWORK="$NETWORK" run_chemistry.sbatch
done
