#!/bin/bash
## =============================================================================================
## Slurm job array for run_branch.R on HELIOS: one branch, all its effect sizes in one array
##
## R runs in the same container as the RStudio server (Bioconductor 3.20, R 4.4.2), so the jobs
## use the packages installed from RStudio (/appdata/users/P095206/R/libs/4.4.2).
##
## Settings come from the sbatch command, so this file never needs editing (and git pull stays clean).
## Submit from the project folder, so the logs go to /home/P095206/sim_project/logs:
##   cd /home/P095206/sim_project && mkdir -p logs
##
##   test  (2 repetitions, 1 bootstrap; the defaults below):
##     sbatch --export=ALL,BRANCH=unanchored_continuous /home/P095206/simulation_study_sat/R/dplyr/hpc/run_branch.slurm
##   pilot (R = 100, B = 50, chunks of 50: 4 effects x 9 cells x 2 chunks = 72 jobs):
##     sbatch --array=1-72%10 --cpus-per-task=16 --mem=16G --time=03:00:00 \
##       --export=ALL,BRANCH=anchored_continuous,N_REPS=100,B_REPS=50,CHUNK_SIZE=50 \
##       /home/P095206/simulation_study_sat/R/dplyr/hpc/run_branch.slurm
##   full  (R = 1000, chunks of 50: 720 jobs): as the pilot, with --array=1-720%10 and N_REPS=1000
##
##   number of jobs (--array) = n_effects x 9 cells x ceiling(N_REPS / CHUNK_SIZE); %10 = at most 10 at once
##   BRANCH: anchored_continuous, unanchored_continuous, anchored_survival, unanchored_survival
##   EFFECTS: empty = all four, priority first; a subset with colons, e.g. EFFECTS=0:0.15
##            (then --array = 2 x 9 x chunks)
##
## Follow:   squeue --me      progress: <results folder>/hpc/progress/
## Usage:    sacct -j <jobid> --format=JobID,State,Elapsed,MaxRSS      seff <jobid>_<task>
## Combine, when all jobs finished (seconds; fine on the login node; N_REPS as submitted):
##   R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2 apptainer exec --bind /appdata/users/P095206 \
##     /trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif \
##     Rscript /home/P095206/simulation_study_sat/R/dplyr/hpc/combine_branch.R <branch> <N_REPS>
##   (or once: echo 'export R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2' >> ~/.bashrc)
## =============================================================================================
## defaults: the quick test; the sbatch command line overrides them
#SBATCH --job-name=sat_sim
#SBATCH --partition=defq
#SBATCH --array=1-36%10
#SBATCH --cpus-per-task=4
## billing is the larger of CPU and memory: keep memory at or below ~2.9 GB per core
## (the quick test peaked at about 1 GB per job)
#SBATCH --mem=8G
#SBATCH --time=01:00:00
## relative to the folder you submit from (create it first: mkdir -p logs)
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

## ---- run settings: from sbatch --export=ALL,NAME=value,..., otherwise these defaults ----------
BRANCH=${BRANCH:-anchored_continuous}
N_REPS=${N_REPS:-2}
B_REPS=${B_REPS:-1}
CHUNK_SIZE=${CHUNK_SIZE:-$N_REPS}
EFFECTS=${EFFECTS:-}

## ---- environment ------------------------------------------------------------------------------
export SIM_CODE=/home/P095206/simulation_study_sat/R/dplyr
export SIM_PROJECT=/home/P095206/sim_project
export R_LIBS_USER=/appdata/users/P095206/R/libs/4.4.2

module load apptainer
CONTAINER=/trinity/shared/apps/ood_rstudio/bioconductor_3.20-R-4.4.2.sif
BINDPATHS="/appdata/users/P095206,/home/P095206,/trinity/shared/apps/ood_rstudio/Renviron:/usr/local/lib/R/etc/Renviron.site"

apptainer exec --bind "$BINDPATHS" "$CONTAINER" \
  Rscript "$SIM_CODE/hpc/run_branch.R" "$BRANCH" "$N_REPS" "$B_REPS" "$CHUNK_SIZE" "$EFFECTS"
