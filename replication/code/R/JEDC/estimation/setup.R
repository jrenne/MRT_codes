# Load the existing model into a private environment. No estimation is run here.
# The old replication helpers contain top-level work; import only functions.
estimation_context <- function(reference_file, horizon_configuration = "current") {
  suppressPackageStartupMessages({library(Matrix);library(zoo);library(stringr)})
  context <- new.env(parent=globalenv())
  for(path in c('code/R/helpers/0-procedure.R','code/R/helpers/1-procedure.R')) {
    for(definition in parse(path)) {
      is_function <- is.call(definition)&&as.character(definition[[1]])%in%c('<-','=')&&
        is.call(definition[[3]])&&identical(definition[[3]][[1]],as.name('function'))
      if(is_function)eval(definition,envir=context)
    }
  }
  for(path in c('code/R/JEDC/stationary_parameterization.R',
    'code/R/JEDC/empirical_variance_constraints.R','code/R/JEDC/three_moment_constraints.R',
    'code/R/JEDC/evaluation_speedups.R'))sys.source(path,envir=context)
  # The existing serial formula avoids per-evaluation parallel-worker startup.
  context$Make.M0.M1.fast <- context$Make.M0.M1
  context$merge.list <- RCurl::merge.list
  context$install_jedc_evaluation_speedups(envir=context)
  for(path in c('code/R/helpers/function_loadings.cpp','code/R/helpers/kalman_cpp.cpp'))
    Rcpp::sourceCpp(path,cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=context)
  Rcpp::sourceCpp('code/R/JEDC/stationary_cumulants.cpp',
    cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=context)

  reference <- readRDS(reference_file)
  canonical <- 'estimates/templates/historical_model.rds'
  stopifnot(identical(unname(reference$model_md5),unname(tools::md5sum(canonical))))
  saved <- readRDS(canonical)
  sys.source('code/R/US/horizon_config.R', envir=context)
  default_horizons <- context$us_horizon_config('current')
  selection <- default_horizons$selection
  # Fixed settings expected by the historical loadings functions.
  list2env(list(n=saved$n,m=saved$m,q=saved$q,r=saved$r,nbr.horizon.max=5L,
    var.type='infl.gdp',indic.observed='q.o.q',indic.cycle=TRUE,indic.cycle.use=FALSE,
    Indic.5y.in.Xy=1,area='US',freq=4L,H=default_horizons$H,select.inflation.types=selection),envir=context)
  context$reference <- reference
  context$saved <- saved
  context$model_md5 <- tools::md5sum(canonical)
  context$canonical_file <- canonical
  context$observables <- saved$KF.load.final$Y
  context$all_mat <- readRDS('data/processed/all_mat_sparse_4_5_new.RData')
  context$make_model <- function(u)context$decode_three_moment_free(u,
    reference$template,reference$E,reference$free,saved$n,saved$m,saved$q,saved$r,5L,
    'infl.gdp',context$all_mat,reference$target,reference$observation_variance,reference$kurtosis_target)
  context$evaluate_model <- function(model,details=FALSE) {
    kf <- context$prepare.KF.model(model,context$observables)
    ss <- list(nu_t=kf$X%*%t(kf$all.parameters$mu),H=kf$all.parameters$F,N=kf$all.parameters$sigma,
      mu_t=kf$X%*%kf$all.parameters$A,G=t(kf$all.parameters$H),M=kf$all.parameters$delta,
      Sigma_0=kf$P.00,rho_0=kf$xi.00)
    fit <- context$KF_loglik_cycle_cpp(kf$Y,ss,indic_pos_z=kf$indic_pos,
      cycle_indices=ncol(kf$Y)-c(1,0))
    sign_penalty <- if(is.function(context$sign_penalty_function))context$sign_penalty_function(model) else
      sum(abs(sign(model$delta.c[,1])-sign(model$delta.t[,1]))>1)*10000+
        sum(abs(sign(model$delta.c[,2])-sign(model$delta.t[,2]))>1)*10000
    cycle_penalty <- if(is.function(context$cycle_penalty_function))
      context$cycle_penalty_function(fit$cycle_means) else
      sum(ifelse(abs(fit$cycle_means)>=.5,100*fit$cycle_means^2,0))
    value <- -fit$loglik+sign_penalty+cycle_penalty
    if(!details)return(value)
    full <- context$KF_filter_cpp(kf$Y,ss,indic_pos_z=kf$indic_pos)
    stopifnot(abs(full$loglik-fit$loglik)<1e-6)
    list(original=value,gaussian_negative_loglik=-full$loglik-sum(full$penalty_neg_vec),
      negative_state_penalty=sum(full$penalty_neg_vec),negative_state_dates=sum(full$penalty_neg_vec>0),
      sign_penalty=sign_penalty,cycle_penalty=cycle_penalty,cycle_means=fit$cycle_means,kf=kf)
  }
  context$criterion <- function(u,details=FALSE)
    context$evaluate_model(context$make_model(u),details)
  context$configure_us_horizons(context, horizon_configuration)
  context
}
