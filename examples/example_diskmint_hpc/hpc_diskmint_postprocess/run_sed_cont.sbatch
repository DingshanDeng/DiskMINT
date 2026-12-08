#!/bin/bash
# Stage 3a: SED and continuum image(s) of one finished model per array task.
# Submitted by submit_postprocess.sh, which exports LISTFILE, SED_OUT and CONT_OUT.
#SBATCH --job-name=diskmint_sedcont
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=3:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail

# --- environment: edit for your cluster -----------------------------------------------------------
# module load anaconda
# conda activate diskmint
# --------------------------------------------------------------------------------------------------

: "${LISTFILE:?}" "${SED_OUT:?}" "${CONT_OUT:?}"
WAVELENGTHS="${WAVELENGTHS:-1254}"      # micron; ALMA Band 6 (239 GHz) = 1254, Band 7 (285 GHz) = 1051
DPC="${DPC:-150}"
FWHM="${FWHM:-0.15,0.15}"               # arcsec
NTHREADS="${SLURM_CPUS_PER_TASK:-1}"
SEL=(--listfile "$LISTFILE" --task-id "$SLURM_ARRAY_TASK_ID" --skip-existing --setthreads "$NTHREADS")

# SED: model wavelength grid, face-on, no scattering (as the DiskMINT grid). For scattering add
#   --scattering-mode-max 1 --nphot-spec 1e6
diskmint sed "${SEL[@]}" --outdir "$SED_OUT"

# continuum image(s) in Jy/pixel and convolved to Jy/beam
diskmint cont "${SEL[@]}" --outdir "$CONT_OUT" --wavelengths "$WAVELENGTHS" \
    --incl 0 --npix 900 --sizeau 1900 --dpc "$DPC" --fwhm "$FWHM"
