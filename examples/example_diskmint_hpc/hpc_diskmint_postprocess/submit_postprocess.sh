#!/bin/bash
# Stage 3: submit SED + continuum and/or line arrays for every grid folder; one task per model.
#
#   GRIDS_ROOT=/path/to/radmc3d_model_grids RESULTS_ROOT=/path/to/results \
#   MOLECULE_DIR=/path/to/lamda_files bash submit_postprocess.sh [sedcont] [line]
#
# With no argument both stages are submitted. Results go to
#   $RESULTS_ROOT/seds/, $RESULTS_ROOT/cont/, $RESULTS_ROOT/lines/<grid>/<molecule>_J<J>/
set -euo pipefail

: "${GRIDS_ROOT:?export GRIDS_ROOT (folder with the grid folders of stage 1)}"
: "${RESULTS_ROOT:?export RESULTS_ROOT (folder for the SEDs, images and cubes)}"
STAGES=("$@"); [[ ${#STAGES[@]} -eq 0 ]] && STAGES=(sedcont line)
MOLECULE="${MOLECULE:-c18o}"
ILINES="${ILINES:-2}"
MAX_RUNNING="${MAX_RUNNING:-50}"
mkdir -p logs "$RESULTS_ROOT/seds" "$RESULTS_ROOT/cont"

for GRID in "$GRIDS_ROOT"/*/output; do
  GRIDNAME="$(basename "$(dirname "$GRID")")"
  LISTFILE="$GRID/model_list.txt"
  ls -d "$GRID"/diskmintmodel* > "$LISTFILE" 2>/dev/null || true
  N=$(wc -l < "$LISTFILE")
  if [[ "$N" -eq 0 ]]; then
    echo "skip $GRID (no models)"; rm -f "$LISTFILE"; continue
  fi
  for STAGE in "${STAGES[@]}"; do
    case "$STAGE" in
      sedcont)
        echo "submit SED + continuum for $GRIDNAME ($N models)"
        sbatch --job-name="sedcont_${GRIDNAME}" --array=0-$((N - 1))%"$MAX_RUNNING" \
               --export=ALL,LISTFILE="$LISTFILE",SED_OUT="$RESULTS_ROOT/seds",CONT_OUT="$RESULTS_ROOT/cont" \
               run_sed_cont.sbatch ;;
      line)
        : "${MOLECULE_DIR:?export MOLECULE_DIR (folder with molecule_<name>.inp)}"
        OUT="$RESULTS_ROOT/lines/${GRIDNAME}/${MOLECULE}_J${ILINES// /_}"
        mkdir -p "$OUT"
        echo "submit $MOLECULE J=$ILINES for $GRIDNAME ($N models)"
        sbatch --job-name="line_${GRIDNAME}_${MOLECULE}" --array=0-$((N - 1))%"$MAX_RUNNING" \
               --export=ALL,LISTFILE="$LISTFILE",LINE_OUT="$OUT",MOLECULE="$MOLECULE",ILINES="$ILINES",MOLECULE_DIR="$MOLECULE_DIR" \
               run_line.sbatch ;;
      *) echo "unknown stage $STAGE (use sedcont, line)"; exit 2 ;;
    esac
  done
done
