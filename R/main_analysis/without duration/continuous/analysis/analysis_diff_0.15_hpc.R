## =============================================================================================
## Anchored continuous branch: analysis for the HPC (HELIOS), also runs on the laptop
##
## Same analysis as analysis_diff_0.15.qmd. What differs:
##  - paths come from two environment variables, so the script runs on Windows and Linux:
##      SIM_CODE    = the R folder of the git clone (functions, scripts)
##      SIM_PROJECT = the project folder that contains Data/paper (populations, results)
##    laptop: set once in ~/.Renviron; HPC: exported in the Slurm script
##  - settings come from the command line, so the same script serves every run
##  - the cores are the ones Slurm gives to the job, not all the cores of the node
##  - with a Slurm job array, every array job runs one part of the grid and saves its own file;
##    combine_results_hpc.R puts the parts together
##
## Usage
##   RStudio (laptop or HPC RStudio server): set the settings before sourcing, e.g.
##     args_override=c("0.15","2","1")   # effect, n_reps, b_reps (chunk_size optional)
##     source(file.path(Sys.getenv("SIM_CODE"),"main_analysis/without duration/continuous/analysis/analysis_diff_0.15_hpc.R"))
##     without args_override the defaults below are used; with no Slurm array it runs the whole grid
##   progress: every finished repetition adds a line to hpc/progress_<results file>.txt (see the printout)
##   terminal / HPC:   Rscript analysis_diff_0.15_hpc.R <effect> <n_reps> <b_reps> <chunk_size>
##     effect     : effect size in the file names of the populations ("0", "0.05", "0.15", "0.3")
##     n_reps     : repetitions per sample-size scenario (grid cell)
##     b_reps     : bootstrap samples per repetition
##     chunk_size : repetitions per array job (default n_reps: one array job per grid cell)
##   Slurm array:      job k runs grid cell ceiling(k / n_chunks), chunk ((k-1) %% n_chunks) + 1,
##                     with n_chunks = ceiling(n_reps / chunk_size); --array=1-(9 * n_chunks)
## =============================================================================================

## ---- packages (install them once on the HPC, see the Slurm script) --------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
  library(emmeans)
  library(smd)
  library(optmatch)
  library(foreach)
  library(doRNG)
  library(future)
  library(doFuture)
  library(parallelly)
})

## ---- settings ---------------------------------------------------------------------------------
# settings: args_override (set before sourcing in RStudio) or the command line
args=if (exists("args_override")) as.character(args_override) else commandArgs(trailingOnly=TRUE)
effect    =if (length(args)>=1) args[1] else "0.15"
n_reps    =if (length(args)>=2) as.integer(args[2]) else 10
b_reps    =if (length(args)>=3) as.integer(args[3]) else 1
chunk_size=if (length(args)>=4) as.integer(args[4]) else n_reps
# paths: see the header (SIM_CODE, SIM_PROJECT)
if (Sys.getenv("SIM_CODE")=="" || Sys.getenv("SIM_PROJECT")=="") stop("set SIM_CODE and SIM_PROJECT (laptop: ~/.Renviron; HPC: Slurm script)")
code_dir=Sys.getenv("SIM_CODE")
data_dir=file.path(Sys.getenv("SIM_PROJECT"),"Data","paper","main_analysis","without duration","continuous")
out_dir =file.path(data_dir,"hpc")
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
# base seed, the same as analysis_diff_0.15.qmd
seed=11022004

## ---- which part of the grid this job runs -----------------------------------------------------
grid=expand.grid(ntrt=c(20,30,40),nctrl=c(50,100,150))
n_chunks=ceiling(n_reps/chunk_size)
array_id=as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID",unset="0"))
if (array_id==0){
  # no job array: the whole grid in one go (laptop), same seed as the original analysis
  cells=seq_len(nrow(grid)); reps=seq_len(n_reps); job_seed=seed
  out_file=file.path(out_dir,paste0("results_diff_",effect,"_all.rds"))
} else {
  if (array_id>nrow(grid)*n_chunks) stop("SLURM_ARRAY_TASK_ID larger than 9 x number of chunks")
  cell=ceiling(array_id/n_chunks)
  chunk=(array_id-1)%%n_chunks+1
  cells=cell
  reps=((chunk-1)*chunk_size+1):min(chunk*chunk_size,n_reps)
  # one seed per grid cell and chunk: the same part always gives the same results
  job_seed=seed+1000*cell+chunk
  out_file=file.path(out_dir,sprintf("results_diff_%s_cell%d_chunk%03d.rds",effect,cell,chunk))
}
cat(sprintf("effect %s | cells %s | repetitions %d-%d | bootstrap %d | seed %d\n",
            effect,paste(cells,collapse=","),min(reps),max(reps),b_reps,job_seed))

## ---- data and functions -----------------------------------------------------------------------
df=readRDS(file.path(data_dir,paste0("population_diff_",effect,".rds"))) %>%
  filter(timen<=2) %>%
  select(id,timen,trt_overall,trt,aoo,sex,hui_trt,yoo) %>%
  group_by(id,trt) %>%
  filter(!(trt==1 & !(row_number() %in% c(1,2,3,5,7,9)))) %>%
  ungroup()
for (d in c(file.path(code_dir,"functions","wrapper","continuous","without duration"),
            file.path(code_dir,"functions","matching"),
            file.path(code_dir,"functions","regression"))){
  for (f in list.files(d,pattern="\\.R$",full.names=TRUE)) source(f)
}

## ---- methods ----------------------------------------------------------------------------------
ratio=c(1,2,3)
regression_methods=c("raw",
                     "iptw, unstabilised",
                     "iptw, stabilised",
                     "iptw, stabilised, truncated 0.025",
                     "iptw, stabilised, truncated 0.05",
                     "gcomp")
matching_methods=c("exact_greedy",
                   "exact_optimal",
                   "psm_p_greedy_noc",
                   "psm_p_greedy_caliper_01",
                   "psm_p_greedy_caliper_005",
                   "psm_m_greedy_noc",
                   "psm_m_greedy_caliper_01","psm_m_greedy_caliper_005",
                   "psm_p_optimal",
                   "psm_m_optimal")

## ---- tasks --------------------------------------------------------------------------------------
# the same numbering of repetitions (sim) as in the full grid, whichever part this job runs
tasks=expand.grid(rep=reps,cell=cells) %>%
  mutate(ntrt=grid$ntrt[cell],nctrl=grid$nctrl[cell],sim=(cell-1)*n_reps+rep)

## ---- parallel backend: the cores of this job ----------------------------------------------------
# availableCores() follows the cores Slurm gives the job (batch job or RStudio server session);
# on the laptop (no Slurm) it leaves one core free
workers=if (Sys.getenv("SLURM_JOB_ID")!="" || Sys.getenv("SLURM_CPUS_ON_NODE")!="") availableCores() else max(1,availableCores()-1)
options(future.globals.maxSize=2*1024^3)
registerDoFuture()
# forked workers (multicore) are fastest, but RStudio does not allow them (it silently runs on one core):
# multisession there and on Windows, multicore in batch jobs (Rscript / sbatch) on Linux
if (.Platform$OS.type=="unix" && Sys.getenv("RSTUDIO")!="1") plan(multicore,workers=workers) else plan(multisession,workers=workers)
registerDoRNG(job_seed)
cat(sprintf("workers: %d (%s)\n",workers,if (inherits(plan(),"multicore")) "multicore" else if (inherits(plan(),"multisession")) "multisession" else class(plan())[1]))
# progress file: one line per finished repetition (read it while the run goes, e.g. readLines(progress_file))
progress_file=sub("\\.rds$",".txt",file.path(dirname(out_file),paste0("progress_",basename(out_file))))
writeLines(sprintf("%s start: %d repetitions on %d workers",format(Sys.time(),"%H:%M:%S"),nrow(tasks),workers),progress_file)
cat("progress:",progress_file,"\n")

## ---- run ----------------------------------------------------------------------------------------
start.time=proc.time()
results=foreach(t=seq_len(nrow(tasks)),.combine=rbind,
                .packages=c("dplyr","smd","optmatch","lme4","emmeans")) %dopar% {
  t0=Sys.time()
  ntrti=tasks$ntrt[t]
  nctrli=tasks$nctrl[t]
  # sample
  dftrial=trial_sampler(df,id,trt,ntrti,nctrli) %>%
    group_by(id) %>%
    mutate(id=cur_group_id())
  # baseline
  baseline=dftrial %>%
    group_by(id) %>%
    filter(row_number()==1) %>%
    ungroup()
  # smd before
  smdageb=smd(baseline$aoo,baseline$trt)$estimate
  smdsexb=smd(baseline$sex,baseline$trt)$estimate
  # available ratios
  available=ratio[ntrti*ratio<=nctrli]
  # point estimates
  point_regression=bind_rows(run_all_regression(data=dftrial,methods=regression_methods,landmark=2))
  point_matching=bind_rows(lapply(available,function(ratioi){
    run_all_matching(data=dftrial,ratio=ratioi,methods=matching_methods,landmark=2)
  }))
  point_results=bind_rows(point_regression,point_matching)
  # bootstrap
  bootstrap_results_regression=vector("list",b_reps)
  bootstrap_results_matching=vector("list",b_reps)
  for (b in seq_len(b_reps)){
    boot_data=bootstrap_sampler(dftrial,id,trt,ntrti,nctrli)
    bootstrap_results_regression[[b]]=bind_rows(
      run_all_regression(data=boot_data,id=id,methods=regression_methods,landmark=2))
    bootstrap_results_matching[[b]]=bind_rows(lapply(available,function(ratioi){
      run_all_matching(data=boot_data,ratio=ratioi,id=id,methods=matching_methods,landmark=2)
    })) %>% mutate(boot=b)
  }
  bootstrap_results=bind_rows(bind_rows(bootstrap_results_regression),bind_rows(bootstrap_results_matching))
  # no bootstrap (b_reps=0): empty table so that se is NA
  if (nrow(bootstrap_results)==0) bootstrap_results=data.frame(method=character(),ratio=numeric(),result=numeric(),converged=logical())
  se_results=bootstrap_results %>%
    group_by(method,ratio) %>%
    summarise(se=sd(result,na.rm=TRUE),
              mean_converged=mean(converged),
              .groups="drop")
  # progress line (append is safe enough for one short line per repetition)
  secs=as.numeric(difftime(Sys.time(),t0,units="secs"))
  cat(sprintf("%s repetition %d done (cell %d, %d x %d) in %.0f s\n",format(Sys.time(),"%H:%M:%S"),tasks$sim[t],tasks$cell[t],ntrti,nctrli,secs),
      file=progress_file,append=TRUE)
  point_results %>%
    left_join(se_results,by=c("method","ratio")) %>%
    mutate(sim=tasks$sim[t],
           ntrt=ntrti,
           nctrl=nctrli,
           smdageb=smdageb,
           smdsexb=smdsexb,
           secs=secs)
}
elapsed=proc.time()-start.time
done_line=sprintf("done: %d repetitions in %.1f minutes on %d workers = %.2f core-hours (b_reps %d)",
                  nrow(tasks),elapsed["elapsed"]/60,workers,elapsed["elapsed"]*workers/3600,b_reps)
cat(done_line,"\n")
cat(sprintf("%s %s\n",format(Sys.time(),"%H:%M:%S"),done_line),file=progress_file,append=TRUE)

## ---- save ---------------------------------------------------------------------------------------
saveRDS(results,out_file)
cat("saved:",out_file,"\n")
