#!/bin/bash
## =============================================================================================
## Slurm job array for analysis_diff_0.15_hpc.R (anchored continuous branch), HELIOS
##
## R runs in the same container as the RStudio server (Bioconductor 3.20, R 4.4.2), so the jobs
## use the packages installed from RStudio (/appdata/users/P095206/R/libs/4.4.2).
##
## Submit from the project folder, so the logs go to /home/P095206/sim_project/logs:
##   cd /home/P095206/sim_project && mkdir -p logs
##   sbatch "/home/P095206/simulation_study_sat/R/main_analysis/without duration/continuous/analysis/analysis_diff_0.15_hpc.slurm"
## Check the jobs:             squeue --me
## Usage after a job:          seff <jobid>_<task>   or   sacct -j <jobid>
## After all jobs finished, combine (see combine_results_hpc.R):
##   apptainer exec --bind /appdata/users/P095206 /trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif \
##     Rscript "$HOME/simulation_study_sat/R/main_analysis/without duration/continuous/analysis/combine_results_hpc.R" 0.15 2
##
## Settings below: a FIRST TEST (2 repetitions per cell, 1 bootstrap sample, 4 cores per job).
## Full run (e.g. R = 1000, B = 200): N_REPS=1000, B_REPS=200, CHUNK_SIZE e.g. 50
##   -> --array=1-180 (9 cells x 1000/50 chunks), --cpus-per-task=16, --mem=32G, --time to match
## =============================================================================================
#SBATCH --job-name=anch_cont_0.15
#SBATCH --partition=defq
## one array job per grid cell and chunk: 9 cells x ceiling(N_REPS / CHUNK_SIZE) chunks
#SBATCH --array=1-9
#SBATCH --cpus-per-task=4
## billing is the larger of CPU and memory: keep memory at or below ~2.9 GB per core
#SBATCH --mem=8G
#SBATCH --time=00:30:00
## relative to the folder you submit from (create it first: mkdir -p logs)
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

## ---- run settings: change these, and --array above to 9 x number of chunks ------------------
EFFECT=0.15        # "0", "0.05", "0.15" or "0.3"
N_REPS=2           # repetitions per grid cell
B_REPS=1           # bootstrap samples per repetition
CHUNK_SIZE=2       # repetitions per array job (N_REPS here: one job per grid cell)

## ---- environment ------------------------------------------------------------------------------
# R folder of the git clone (functions and scripts)
export SIM_CODE=/home/P095206/simulation_study_sat/R
# project folder that contains Data/paper (populations in, results out)
export SIM_PROJECT=/home/P095206/sim_project
# R packages installed from the RStudio server (same R version as the container)
export R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2

module load apptainer
CONTAINER=/trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif
BINDPATHS="/appdata/users/P095206,/home/P095206,/trinity/shared/apps/ood_rstudio/Renviron:/usr/local/lib/R/etc/Renviron.site"

SCRIPT="$SIM_CODE/main_analysis/without duration/continuous/analysis/analysis_diff_0.15_hpc.R"
apptainer exec --bind "$BINDPATHS" "$CONTAINER" \
  Rscript "$SCRIPT" "$EFFECT" "$N_REPS" "$B_REPS" "$CHUNK_SIZE"
