## =============================================================================================
## HPC (HELIOS) analysis for all four branches of the main analysis
##
##   branch                  timeline     endpoint       effect sizes (population files)
##   anchored_continuous     anchored     continuous     diff 0, 0.05, 0.15, 0.3
##   unanchored_continuous   unanchored   continuous     diff 0, 0.05, 0.15, 0.3
##   anchored_survival       anchored     time-to-event  rr 1, 0.75, 0.5, 0.25
##   unanchored_survival     unanchored   time-to-event  rr 1, 0.75, 0.5, 0.25
##
## Each branch does exactly what its analysis .qmd does (main_analysis/<timeline>/<endpoint>/analysis):
## same data preparation, methods, sampler and bootstrap; only the organisation differs:
##  - all effect sizes of a branch in one Slurm job array, priority effects first
##    (continuous 0 and 0.15, survival 1 and 0.5), then the others
##  - every array job runs one effect size x one sample-size cell x one chunk of repetitions,
##    and saves its own file; combine_branch.R puts them together, one file per effect size
##  - one seed per effect size, cell and chunk, so every part always gives the same results,
##    whatever order the jobs run in
##
## Paths come from two environment variables (laptop: ~/.Renviron; HPC: the Slurm script):
##   SIM_CODE    = the R folder of the git clone
##   SIM_PROJECT = the project folder that contains Data/paper (populations in, results out)
##
## Usage
##   Rscript run_branch.R <branch> <n_reps> <b_reps> [chunk_size] [effects]
##     n_reps     : repetitions per sample-size cell
##     b_reps     : bootstrap samples per repetition
##     chunk_size : repetitions per array job (default n_reps)
##     effects    : subset separated by commas or colons, e.g. "0,0.15" or "0:0.15" (default: all four, priority order)
##   RStudio: set args_override before sourcing, e.g.
##     args_override=c("anchored_continuous","2","1")
##     source(file.path(Sys.getenv("SIM_CODE"),"hpc/run_branch.R"))
##   Slurm array: number of jobs = n_effects x 9 cells x ceiling(n_reps / chunk_size);
##     with no array (laptop, RStudio) the chosen effect sizes run one after the other, whole grid
##   Progress: one line per finished repetition in <results folder>/hpc/progress/
## =============================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(smd)
  library(optmatch)
  library(foreach)
  library(doRNG)
  library(future)
  library(doFuture)
  library(parallelly)
})

## ---- settings ---------------------------------------------------------------------------------
args=if (exists("args_override")) as.character(args_override) else commandArgs(trailingOnly=TRUE)
if (length(args)<3) stop("usage: run_branch.R <branch> <n_reps> <b_reps> [chunk_size] [effects]")
branch    =args[1]
n_reps    =as.integer(args[2])
b_reps    =as.integer(args[3])
chunk_size=if (length(args)>=4 && args[4]!="") as.integer(args[4]) else n_reps
if (Sys.getenv("SIM_CODE")=="" || Sys.getenv("SIM_PROJECT")=="") stop("set SIM_CODE and SIM_PROJECT (laptop: ~/.Renviron; HPC: Slurm script)")
code_dir=Sys.getenv("SIM_CODE")
seed=11022004
grid=expand.grid(ntrt=c(20,30,40),nctrl=c(50,100,150))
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
                   "psm_m_greedy_caliper_01",
                   "psm_m_greedy_caliper_005",
                   "psm_p_optimal",
                   "psm_m_optimal")

## ---- branches -----------------------------------------------------------------------------------
## each branch: where its data are, its effect sizes (all = fixed order for the seeds,
## priority = order of the array jobs), and the functions that load, sample and analyse
continuous_anchored=list(
  data_dir=c("main_analysis","without duration","continuous"), prefix="diff_",
  effects=c("0","0.05","0.15","0.3"), priority=c("0","0.15","0.05","0.3"),
  wrapper="continuous/without duration", packages=c("dplyr","smd","optmatch","lme4","emmeans"),
  load=function(file){
    readRDS(file) %>%
      filter(timen<=2) %>%
      select(id,timen,trt_overall,trt,aoo,sex,hui_trt,yoo) %>%
      group_by(id,trt) %>%
      filter(!(trt==1 & !(row_number() %in% c(1,2,3,5,7,9)))) %>%
      ungroup()
  },
  sample=function(pop,ntrt,nctrl){
    trial_sampler(pop,id,trt,ntrt,nctrl) %>% group_by(id) %>% mutate(id=cur_group_id())
  },
  balance=function(dftrial){
    b=dftrial %>% group_by(id) %>% filter(row_number()==1) %>% ungroup()
    c(smdageb=smd(b$aoo,b$trt)$estimate,smdsexb=smd(b$sex,b$trt)$estimate)
  },
  point=function(dftrial,available){
    bind_rows(bind_rows(run_all_regression(data=dftrial,methods=regression_methods,landmark=2)),
              bind_rows(lapply(available,function(r) run_all_matching(data=dftrial,ratio=r,methods=matching_methods,landmark=2))))
  },
  boot=function(dftrial,ntrt,nctrl,available){
    boot_data=bootstrap_sampler(dftrial,id,trt,ntrt,nctrl)
    bind_rows(bind_rows(run_all_regression(data=boot_data,id=id,methods=regression_methods,landmark=2)),
              bind_rows(lapply(available,function(r) run_all_matching(data=boot_data,ratio=r,id=id,methods=matching_methods,landmark=2))))
  },
  log_scale=FALSE, extra=function(dftrial) list()
)
continuous_unanchored=list(
  data_dir=c("main_analysis","with duration","continuous"), prefix="diff_",
  effects=c("0","0.05","0.15","0.3"), priority=c("0","0.15","0.05","0.3"),
  wrapper="continuous/with duration", packages=c("dplyr","smd","optmatch","lme4","emmeans"),
  load=function(file){
    readRDS(file) %>% select(id,timen,trt,trt_overall,duration,aoo,sex,hui_trt,yoo)
  },
  sample=function(pop,ntrt,nctrl){
    trial_sampler(pop,id,trt_overall,ntrt,nctrl) %>% group_by(id) %>% mutate(id=cur_group_id()) %>% ungroup()
  },
  balance=function(dftrial){
    b=dftrial %>% group_by(id) %>% filter(row_number()==1) %>% ungroup()
    c(smdageb=smd(b$aoo,b$trt_overall)$estimate,smdsexb=smd(b$sex,b$trt_overall)$estimate)
  },
  point=function(dftrial,available){
    bind_rows(lapply(available,function(r) run_all_matching(data=dftrial,ratio=r,id=id,methods=c("duration_matching",matching_methods),landmark=2)))
  },
  boot=function(dftrial,ntrt,nctrl,available){
    boot_data=bootstrap_sampler(dftrial,id,trt_overall,ntrt,nctrl)
    bind_rows(lapply(available,function(r) run_all_matching(data=boot_data,ratio=r,id=id,methods=c("duration_matching",matching_methods),landmark=2)))
  },
  log_scale=FALSE, extra=function(dftrial) list()
)
survival_common=list(
  prefix="rr_", effects=c("1","0.75","0.5","0.25"), priority=c("1","0.5","0.75","0.25"),
  wrapper="time_to_event", packages=c("dplyr","smd","optmatch","survival"),
  sample=function(pop,ntrt,nctrl) trial_sampler(trtsubpop=pop$trt,ctrlsubpop=pop$untrt,ntrt=ntrt,nctrl=nctrl),
  balance=function(dftrial) c(smdageb=smd(dftrial$ageonset,dftrial$trt)$estimate,smdsexb=smd(dftrial$sex,dftrial$trt)$estimate),
  log_scale=TRUE
)
survival_anchored=modifyList(survival_common,list(
  data_dir=c("main_analysis","without duration","time_to_event"),
  # events within 2 years of time zero in the drawn sample (everyone has event=1 eventually)
  extra=function(dftrial) list(events_trt_2y=sum(dftrial$trt==1 & dftrial$timetotal<=730),
                               events_ctrl_2y=sum(dftrial$trt==0 & dftrial$timetotal<=730)),
  load=function(file){
    pop=readRDS(file)
    list(trt  =pop %>% filter(trt==1) %>% select(id,ageonset,sex,calendar,event,timetotal,trt),
         untrt=pop %>% filter(trt==0) %>% select(id,ageonset,sex,calendar,event,timetotal,trt))
  },
  point=function(dftrial,available){
    bind_rows(bind_rows(run_all_regression(data=dftrial,methods=regression_methods,landmark=730)),
              bind_rows(lapply(available,function(r) run_all_matching(data=dftrial,ratio=r,methods=matching_methods,landmark=730))))
  },
  boot=function(dftrial,ntrt,nctrl,available){
    boot_data=bootstrap_sampler(data=dftrial,treatment=trt,ntrt=ntrt,nctrl=nctrl)
    bind_rows(bind_rows(run_all_regression(data=boot_data,methods=regression_methods,landmark=730)),
              bind_rows(lapply(available,function(r) run_all_matching(data=boot_data,ratio=r,methods=matching_methods,landmark=730))))
  }
))
survival_unanchored=modifyList(survival_common,list(
  data_dir=c("main_analysis","with duration","time_to_event"),
  # events within 2 years of treatment start among the trial participants; for the controls time zero
  # depends on the alignment with each participant, so their events are counted after matching only
  extra=function(dftrial) list(events_trt_2y=sum(dftrial$trt==1 & dftrial$time<=730),
                               events_ctrl_2y=NA_real_),
  load=function(file){
    pop=readRDS(file)
    list(trt  =pop %>% filter(trt==1) %>% select(id,ageonset,sex,calendar,event,duration,time,trt),
         untrt=pop %>% filter(trt==0) %>% select(id,ageonset,sex,calendar,event,duration,time,trt))
  },
  point=function(dftrial,available){
    bind_rows(lapply(available,function(r) run_all_matching(data=dftrial,ratio=r,methods=c("duration_matching",matching_methods),landmark=730)))
  },
  boot=function(dftrial,ntrt,nctrl,available){
    boot_data=bootstrap_sampler(data=dftrial,treatment=trt,ntrt=ntrt,nctrl=nctrl)
    bind_rows(lapply(available,function(r) run_all_matching(data=boot_data,ratio=r,methods=c("duration_matching",matching_methods),landmark=730)))
  }
))
branches=list(anchored_continuous=continuous_anchored, unanchored_continuous=continuous_unanchored,
              anchored_survival=survival_anchored,     unanchored_survival=survival_unanchored)
if (!branch %in% names(branches)) stop("branch must be one of: ",paste(names(branches),collapse=", "))
cfg=branches[[branch]]

## effect sizes to run: given subset (in the order given) or all, priority order
effects=if (length(args)>=5 && args[5]!="") strsplit(args[5],"[,:]")[[1]] else cfg$priority
if (!all(effects %in% cfg$effects)) stop("effects for ",branch," must be among: ",paste(cfg$effects,collapse=", "))
data_dir=do.call(file.path,as.list(c(Sys.getenv("SIM_PROJECT"),"Data","paper",cfg$data_dir)))
out_dir=file.path(data_dir,"hpc_base")   # base-R matching version: own folder, so it never overwrites the dplyr results
dir.create(file.path(out_dir,"progress"),recursive=TRUE,showWarnings=FALSE)

## ---- which part this job runs -------------------------------------------------------------------
n_chunks=ceiling(n_reps/chunk_size)
n_jobs=length(effects)*nrow(grid)*n_chunks
array_id=as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID",unset="0"))
if (array_id==0){
  # no job array: every chosen effect size, whole grid, one after the other
  parts=lapply(effects,function(e) list(effect=e,cells=seq_len(nrow(grid)),reps=seq_len(n_reps),chunk=0))
} else {
  if (array_id>n_jobs) stop(sprintf("SLURM_ARRAY_TASK_ID %d larger than the number of jobs (%d = %d effects x 9 cells x %d chunks)",
                                    array_id,n_jobs,length(effects),n_chunks))
  per_effect=nrow(grid)*n_chunks
  e=effects[ceiling(array_id/per_effect)]
  k=(array_id-1)%%per_effect+1
  cell=ceiling(k/n_chunks); chunk=(k-1)%%n_chunks+1
  parts=list(list(effect=e,cells=cell,reps=((chunk-1)*chunk_size+1):min(chunk*chunk_size,n_reps),chunk=chunk))
}

## ---- functions --------------------------------------------------------------------------------------
for (d in c(file.path(code_dir,"functions","wrapper",cfg$wrapper),
            file.path(code_dir,"functions","matching"),
            file.path(code_dir,"functions","regression"))){
  for (f in list.files(d,pattern="\\.R$",full.names=TRUE)) source(f)
}

## ---- parallel backend: the cores of this job ----------------------------------------------------
# all the cores Slurm gives (batch job or RStudio server session); on a laptop one core stays free
workers=if (Sys.getenv("SLURM_JOB_ID")!="" || Sys.getenv("SLURM_CPUS_ON_NODE")!="") availableCores() else max(1,availableCores()-1)
options(future.globals.maxSize=4*1024^3)
registerDoFuture()
# forked workers (multicore) in batch jobs on Linux; RStudio does not allow them (it silently runs on one core)
if (.Platform$OS.type=="unix" && Sys.getenv("RSTUDIO")!="1") plan(multicore,workers=workers) else plan(multisession,workers=workers)
mode=if (inherits(plan(),"multicore")) "multicore" else if (inherits(plan(),"multisession")) "multisession" else class(plan())[1]
cat(sprintf("branch %s | effects %s | repetitions per cell %d | bootstrap %d | chunk size %d | workers %d (%s)\n",
            branch,paste(effects,collapse=","),n_reps,b_reps,chunk_size,workers,mode))

## ---- run every part ------------------------------------------------------------------------------
# the branch functions as separate objects: parallel workers in RStudio (multisession) only receive
# the objects they need if these are not hidden inside a list
f_load=cfg$load; f_sample=cfg$sample; f_balance=cfg$balance; f_point=cfg$point; f_boot=cfg$boot
f_extra=cfg$extra; log_scale=cfg$log_scale; worker_packages=cfg$packages
for (part in parts){
  eff=part$effect
  # one seed per effect size (fixed order), cell and chunk; chunk 0 = whole grid (no array)
  job_seed=seed+1000000*(match(eff,cfg$effects)-1)+(if (part$chunk==0) 0 else 1000*part$cells+part$chunk)
  tag=if (part$chunk==0) sprintf("%s_all",eff) else sprintf("%s_cell%d_chunk%03d",eff,part$cells,part$chunk)
  out_file=file.path(out_dir,sprintf("results_%s%s.rds",cfg$prefix,tag))
  progress_file=file.path(out_dir,"progress",sprintf("progress_%s%s.txt",cfg$prefix,tag))
  pop=f_load(file.path(data_dir,sprintf("population_%s%s.rds",cfg$prefix,eff)))
  # the same numbering of repetitions (sim) as in the full grid, whichever part this job runs
  tasks=expand.grid(rep=part$reps,cell=part$cells) %>%
    mutate(ntrt=grid$ntrt[cell],nctrl=grid$nctrl[cell],sim=(cell-1)*n_reps+rep)
  registerDoRNG(job_seed)
  writeLines(sprintf("%s start: effect %s, %d repetitions on %d workers, seed %d",format(Sys.time(),"%H:%M:%S"),eff,nrow(tasks),workers,job_seed),progress_file)
  cat(sprintf("effect %s | cells %s | repetitions %d-%d | seed %d | progress: %s\n",
              eff,paste(part$cells,collapse=","),min(part$reps),max(part$reps),job_seed,progress_file))
  start.time=proc.time()
  results=foreach(t=seq_len(nrow(tasks)),.combine=rbind,.packages=worker_packages) %dopar% {
    t0=Sys.time()
    ntrti=tasks$ntrt[t]; nctrli=tasks$nctrl[t]
    dftrial=f_sample(pop,ntrti,nctrli)
    bal=f_balance(dftrial)
    available=ratio[ntrti*ratio<=nctrli]
    point_results=f_point(dftrial,available)
    boot_list=vector("list",b_reps)
    for (b in seq_len(b_reps)) boot_list[[b]]=f_boot(dftrial,ntrti,nctrli,available) %>% mutate(boot=b)
    bootstrap_results=bind_rows(boot_list)
    # no bootstrap (b_reps=0): empty table so that se is NA
    if (nrow(bootstrap_results)==0) bootstrap_results=data.frame(method=character(),ratio=numeric(),result=numeric(),converged=logical())
    se_results=bootstrap_results %>%
      group_by(method,ratio) %>%
      summarise(se=sd(result,na.rm=TRUE),
                se_log=if (log_scale) sd(log(result),na.rm=TRUE) else NA_real_,
                mean_converged=mean(converged),
                .groups="drop")
    if (!log_scale) se_results=select(se_results,-se_log)
    secs=as.numeric(difftime(Sys.time(),t0,units="secs"))
    cat(sprintf("%s repetition %d done (cell %d, %d x %d) in %.0f s\n",format(Sys.time(),"%H:%M:%S"),tasks$sim[t],tasks$cell[t],ntrti,nctrli,secs),
        file=progress_file,append=TRUE)
    do.call(mutate,c(list(point_results %>% left_join(se_results,by=c("method","ratio"))),
                     list(effect=eff,sim=tasks$sim[t],ntrt=ntrti,nctrl=nctrli,
                          smdageb=unname(bal["smdageb"]),smdsexb=unname(bal["smdsexb"]),secs=secs),
                     f_extra(dftrial)))
  }
  elapsed=proc.time()-start.time
  done_line=sprintf("done: effect %s, %d repetitions in %.1f minutes on %d workers = %.2f core-hours (b_reps %d)",
                    eff,nrow(tasks),elapsed["elapsed"]/60,workers,elapsed["elapsed"]*workers/3600,b_reps)
  cat(done_line,"\n")
  cat(sprintf("%s %s\n",format(Sys.time(),"%H:%M:%S"),done_line),file=progress_file,append=TRUE)
  saveRDS(results,out_file)
  cat("saved:",out_file,"\n")
  rm(pop); invisible(gc())
}
