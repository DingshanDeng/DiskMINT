#!/bin/bash
# Stage 3b: LTE line cube(s) of one model with a chemistry result per array task.
# Submitted by submit_postprocess.sh, which exports LISTFILE, LINE_OUT, MOLECULE, ILINES, MOLECULE_DIR.
#SBATCH --job-name=diskmint_line
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5gb
#SBATCH --time=2:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

# --- environment: edit for your cluster -----------------------------------------------------------
# module load anaconda
# conda activate diskmint
# --------------------------------------------------------------------------------------------------

: "${LISTFILE:?}" "${LINE_OUT:?}" "${MOLECULE_DIR:?folder with the LAMDA files molecule_<name>.inp}"
MOLECULE="${MOLECULE:-c18o}"
ILINES="${ILINES:-2}"                   # upper J, several allowed: "2 3"
NETWORK="${NETWORK:-reducedRGH22}"
DPC="${DPC:-150}"
FWHM="${FWHM:-0.15,0.15}"
NTHREADS="${SLURM_CPUS_PER_TASK:-1}"

# The stellar mass is read from <name>_parameters.csv of each model. The standard networks give C18O only;
# for 12CO / 13CO pass --abundance-from C18O --abundance-factor <ratio> explicitly.
diskmint line --listfile "$LISTFILE" --task-id "$SLURM_ARRAY_TASK_ID" --skip-existing \
    --outdir "$LINE_OUT" --molecule "$MOLECULE" --iline $ILINES --molecule-dir "$MOLECULE_DIR" \
    --network "$NETWORK" --setthreads "$NTHREADS" \
    --incl 0 --posang 0 --sizeau 1000 --npix 166 --widthkms 5 --linenlam 121 --dpc "$DPC" --fwhm "$FWHM" \
    --remove-workdir
