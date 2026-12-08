# DiskMINT on a SLURM cluster: the three stages

These templates run a model grid as SLURM array jobs, one model per array task. They are the scripts used for the
DiskMINT grid paper, with the cluster-specific parts left for you to fill in (`#SBATCH --account=YOUR_ACCOUNT`, the
`module load` / `conda activate` lines).

| Stage | Folder | What it runs | Output, per model |
|---|---|---|---|
| 1 | `hpc_diskmint_radmc3d_models/` | the DiskMINT model (`run_model.py`, see its README) | `<grid>/output/diskmintmodel*/` |
| 2 | `hpc_diskmint_chemistry/` | the chemical network: `diskmint rerun-chem` | `COendgrid-<network>-<name>-cyl.chem` in the model folder |
| 3a | `hpc_diskmint_postprocess/run_sed_cont.sbatch` | `diskmint sed` and `diskmint cont` | `spectrum_<model>.out`; `cont_image_<lam>_<model>[_conv].fits` |
| 3b | `hpc_diskmint_postprocess/run_line.sbatch` | `diskmint line` (LTE line cube from the chemistry result) | `RADMC3D_<mol>_J<J>-<J-1>_<model>_fwhm..._conv.fits` |

Stage 3a needs only stage 1; stage 3b needs stage 2.

## Layout the submit scripts expect

```
$GRIDS_ROOT/
├── <grid 1>/output/diskmintmodel.../   # finished models of stage 1
├── <grid 2>/output/diskmintmodel.../
└── ...
```

Each submit script writes `<grid>/output/model_list.txt` (one model folder per line) and submits one array per
grid; task *i* takes line *i+1* of that list (`--listfile ... --task-id $SLURM_ARRAY_TASK_ID`).

## Running

```bash
# stage 2: chemistry (network shipped with DiskMINT; NETWORK=/path/to/own/network for another)
cd hpc_diskmint_chemistry
GRIDS_ROOT=/path/to/radmc3d_model_grids bash submit_chemistry.sh

# stage 3: SED + continuum, and C18O 2-1 and 3-2 cubes
cd ../hpc_diskmint_postprocess
GRIDS_ROOT=/path/to/radmc3d_model_grids RESULTS_ROOT=/path/to/results \
MOLECULE_DIR=/path/to/lamda_files MOLECULE=c18o ILINES="2 3" bash submit_postprocess.sh
# only one of them:  bash submit_postprocess.sh sedcont   or   bash submit_postprocess.sh line
```

`MOLECULE_DIR` holds the LAMDA files `molecule_<name>.inp` (e.g. `molecule_c18o.inp`, from
<https://home.strw.leidenuniv.nl/~moldata/>). Other settings are environment variables at the top of each
`.sbatch` file: `WAVELENGTHS` (micron, default 1254 = Band 6), `DPC` (150 pc), `FWHM` (0.15" beam), `NETWORK`.

The commands work the same without SLURM, on one or more model folders:

```bash
diskmint sed    output/diskmintmodel... --outdir seds
diskmint cont   output/diskmintmodel... --outdir cont --wavelengths 1254,1051 --dpc 150 --fwhm 0.15
diskmint line   output/diskmintmodel... --outdir lines --molecule c18o --iline 2 3 --molecule-dir lamda/
diskmint sed    --base /path/to/grid --outdir seds          # all model folders under a folder
diskmint sed --help                                          # all options
```

## Notes

- **Scattering.** DiskMINT writes `scattering_mode_max = 0`, so SEDs and images are computed without scattering
  unless you pass `--scattering-mode-max 1` (isotropic). The SED then also needs `--nphot-spec 1e6` or more
  (RADMC-3D's default of 1e4 photons per wavelength gives a noisy SED); images use `--nphot-scat`.
- **Molecules.** The standard networks give the C18O abundance only. `diskmint line --molecule co` therefore stops
  with an error; to scale C18O, say how: `--abundance-from C18O --abundance-factor 560`. This ignores
  isotope-selective photodissociation.
- **Microturbulence.** `--alpha` sets a microturbulent width of sqrt(alpha) c_s. The default 0 (thermal width only)
  is what the grid images used.
- **Scratch.** `--use-scratch` (sed, cont) copies only the RADMC-3D input files of a model to `$SLURM_TMPDIR` and
  runs there, so the model folder on the shared file system is only read.
