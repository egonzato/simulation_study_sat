analyse_call=function(data,landmark=2,methods){
  # branch based on methods
  ## iptw
  if (grepl("iptw",methods)){
    # weighted linear model, without the random intercept: in lmer, weights are precision weights
    # (they scale the residual variance only), so a weighted mixed model does not reweight the people
    # as IPTW requires and leaves part of the confounding; the weighted lm gives the IPTW point estimate,
    # and the bootstrap (which resamples whole people) accounts for the repeated measurements
    fit=lm(hui_trt~hui_baseline+trt*timen+yoo,data=data,weights=w)
  } else if (methods=="raw"){
    # linear mixed model
    fit=suppressMessages(lmer(hui_trt~(1|id)+hui_baseline+trt*timen+yoo,data=data))
  } else if (methods=="gcomp"){
    # linear mixed model
    fit=suppressMessages(lmer(hui_trt~(1|id)+hui_baseline+trt*timen+yoo+aoo+sex,data=data))
  } else {
    fit=suppressMessages(lmer(hui_trt~(1|cluster)+(1|cluster:id)+hui_baseline+trt*timen+yoo,data=data))
    }
  # marginalize
  marginal=emmeans(fit, ~ trt | timen,
                   at = list(timen=landmark),
                   cov.reduce=list(yoo=mean),
                   lmer.df="asymptotic")  # only the estimate is used: skip Kenward-Roger/Satterthwaite df (slow)
  # see contrast
  ate=summary(contrast(marginal, method="trt.vs.ctrl", ref=1))$estimate
  # return
  list(ate=ate,
       singular=if (inherits(fit,"merMod")) isSingular(fit,tol=1e-4) else FALSE)
  }