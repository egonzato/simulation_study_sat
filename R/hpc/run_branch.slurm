#!/bin/bash
## =============================================================================================
## Slurm job array for run_branch.R on HELIOS: one branch, all its effect sizes in one array
##
## R runs in the same container as the RStudio server (Bioconductor 3.20, R 4.4.2), so the jobs
## use the packages installed from RStudio (/appdata/users/P095206/R/libs/4.4.2).
##
## 1. set BRANCH and the run settings below, and --array to the number of jobs:
##      n_effects x 9 cells x ceiling(N_REPS / CHUNK_SIZE), with %10 = at most 10 jobs at once
##      test   (N_REPS=2,    CHUNK_SIZE=2,  4 effects):  --array=1-36%10
##      pilot  (N_REPS=100,  CHUNK_SIZE=50, 4 effects):  --array=1-72%10
##      full   (N_REPS=1000, CHUNK_SIZE=50, 4 effects):  --array=1-720%10
## 2. submit from the project folder, so the logs go to /home/P095206/sim_project/logs:
##      cd /home/P095206/sim_project && mkdir -p logs
##      sbatch /home/P095206/simulation_study_sat/R/hpc/run_branch.slurm
##    (several branches: copy this file per branch, or change BRANCH and submit again)
## 3. follow:   squeue --me      progress: <results folder>/hpc/progress/
##    usage:    sacct -j <jobid>      seff <jobid>_<task>
## 4. combine, when all jobs finished (seconds; fine on the login node):
##      R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2 apptainer exec --bind /appdata/users/P095206 \
##        /trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif \
##        Rscript /home/P095206/simulation_study_sat/R/hpc/combine_branch.R anchored_continuous 2
##    (or once: echo 'export R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2' >> ~/.bashrc)
## =============================================================================================
#SBATCH --job-name=sat_sim
#SBATCH --partition=defq
#SBATCH --array=1-36%10
#SBATCH --cpus-per-task=4
## billing is the larger of CPU and memory: keep memory at or below ~2.9 GB per core where possible;
## the survival populations (1 million people) are larger than the continuous ones: check with seff in the test
#SBATCH --mem=16G
#SBATCH --time=01:00:00
## relative to the folder you submit from (create it first: mkdir -p logs)
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

## ---- run settings ---------------------------------------------------------------------------------
BRANCH=anchored_continuous   # anchored_continuous, unanchored_continuous, anchored_survival, unanchored_survival
N_REPS=2                     # repetitions per sample-size cell
B_REPS=1                     # bootstrap samples per repetition
CHUNK_SIZE=2                 # repetitions per array job
EFFECTS=""                   # empty = all four, priority first; or e.g. "0,0.15" (adjust --array)

## ---- environment ------------------------------------------------------------------------------
export SIM_CODE=/home/P095206/simulation_study_sat/R
export SIM_PROJECT=/home/P095206/sim_project
export R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2

module load apptainer
CONTAINER=/trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif
BINDPATHS="/appdata/users/P095206,/home/P095206,/trinity/shared/apps/ood_rstudio/Renviron:/usr/local/lib/R/etc/Renviron.site"

apptainer exec --bind "$BINDPATHS" "$CONTAINER" \
  Rscript "$SIM_CODE/hpc/run_branch.R" "$BRANCH" "$N_REPS" "$B_REPS" "$CHUNK_SIZE" "$EFFECTS"
