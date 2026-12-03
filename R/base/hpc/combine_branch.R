## =============================================================================================
## Combine the array jobs of run_branch.R into one results file per effect size
##
## Usage: Rscript combine_branch.R <branch> <n_reps> [effects]
##   for every effect size: binds the job files, checks that every sample-size cell has n_reps
##   repetitions and that nothing is duplicated, and saves
##   <SIM_PROJECT>/Data/paper/<branch folder>/results_<diff_|rr_><effect>_hpc_base.rds
##   (the format of the laptop results, plus the columns effect and secs)
## RStudio: args_override=c("anchored_continuous","2"); source(file.path(Sys.getenv("SIM_CODE"),"hpc/combine_branch.R"))
## =============================================================================================
suppressPackageStartupMessages(library(dplyr))
args=if (exists("args_override")) as.character(args_override) else commandArgs(trailingOnly=TRUE)
if (length(args)<2) stop("usage: combine_branch.R <branch> <n_reps> [effects]")
branch=args[1]; n_reps=as.integer(args[2])
if (Sys.getenv("SIM_PROJECT")=="") stop("set SIM_PROJECT (laptop: ~/.Renviron; HPC: export it, or ~/.Renviron)")
folders=list(anchored_continuous  =c("main_analysis","without duration","continuous"),
             unanchored_continuous=c("main_analysis","with duration","continuous"),
             anchored_survival    =c("main_analysis","without duration","time_to_event"),
             unanchored_survival  =c("main_analysis","with duration","time_to_event"))
if (!branch %in% names(folders)) stop("branch must be one of: ",paste(names(folders),collapse=", "))
prefix=if (grepl("continuous",branch)) "diff_" else "rr_"
all_effects=if (prefix=="diff_") c("0","0.05","0.15","0.3") else c("1","0.75","0.5","0.25")
effects=if (length(args)>=3 && args[3]!="") strsplit(args[3],",")[[1]] else all_effects
data_dir=do.call(file.path,as.list(c(Sys.getenv("SIM_PROJECT"),"Data","paper",folders[[branch]])))
out_dir=file.path(data_dir,"hpc_base")   # base-R matching version

for (eff in effects){
  pattern=paste0("^results_",prefix,gsub(".","\\.",eff,fixed=TRUE),"_cell[0-9]+_chunk[0-9]+\\.rds$")
  files=list.files(out_dir,pattern=pattern,full.names=TRUE)
  if (length(files)==0){cat(sprintf("effect %s: no job files yet\n",eff)); next}
  results=bind_rows(lapply(files,readRDS))
  check=results %>% group_by(ntrt,nctrl) %>% summarise(repetitions=n_distinct(sim),.groups="drop")
  complete=nrow(check)==9 && all(check$repetitions==n_reps)
  cat(sprintf("effect %s: %d job files, %d rows, %s\n",eff,length(files),nrow(results),
              if (complete) "complete" else "INCOMPLETE (failed or unfinished jobs)"))
  if (!complete) print(check)
  if (any(duplicated(results[,c("sim","method","ratio")]))) warning("effect ",eff,": duplicated repetitions (a part was run twice)")
  out_file=file.path(data_dir,paste0("results_",prefix,eff,"_hpc_base.rds"))
  saveRDS(results,out_file)
  cat("  saved:",out_file,"\n")
}
