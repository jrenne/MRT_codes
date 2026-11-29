source('code/R/US/stabilize_fixed_y4.R')
source('code/R/US/horizon_config.R')

covariance_oos_slice_data <- function(data,keep) {
  out<-data;out$dates<-data$dates[keep];out$observables<-data$observables[keep,,drop=FALSE]
  out$offsets<-lapply(data$offsets,function(x)x[keep])
  if(!is.null(data$survey_sd_multipliers))out$survey_sd_multipliers<-data$survey_sd_multipliers[keep,,drop=FALSE]
  for(j in seq_along(out$series)) {
    for(n in c('quarterly','known','published','audit')) {
      x<-data$series[[j]][[n]]
      if(!is.null(dim(x)))out$series[[j]][[n]]<-x[keep,,drop=FALSE] else out$series[[j]][[n]]<-x[keep]
    }
  }
  out
}

covariance_oos_training_data <- function(data,cutoff) {
  train<-covariance_oos_slice_data(data,data$dates<=as.Date(cutoff))
  # Calibrate all SURVEY noise scales on training dates, not the full sample.
  for(j in 1:2)for(h in 1:8)for(moment in c('pe','var','k3rd')) {
    column<-paste0(c('SPF.US.','SPF.US.G.')[j],h,'Q.beta.',moment)
    x<-train$observables[,column]
    if(moment=='pe')x<-x-train$offsets[[column]]
    if(sum(is.finite(x))>=3L) {
      sigma<-switch(moment,pe='sigma.av',var='sigma.var',k3rd='sigma.k3rd')
      train$noise[[sigma]][h,j,3L]<-us_horizon_measurement_sd(train$dates,x)
    }
  }
  train
}

prepare_covariance_oos <- function(source_file,folder,cutoff='2006-12-31',initialization=c('neutral','neutral_trend','warm')) {
  initialization<-match.arg(initialization)
  if(dir.exists(folder))stop('Choose a fresh preparation folder')
  base<-readRDS(source_file);hash<-tools::md5sum(source_file)
  stopifnot(length(base$estimated_parameters)==22L,base$model$q==4L)
  source('code/R/US/horizon_config.R',local=TRUE)
  f<-base;f$calendar_data<-covariance_oos_training_data(base$calendar_data,cutoff)
  f$boundary_solution<-NULL;f$seconds<-0;f$total_seconds<-0;f$stages<-data.frame()
  ctx<-deflator_context_from_fit(f)
  f$new_targets<-list(target=ctx$reference$target,kurtosis_target=ctx$reference$kurtosis_target,
    observation_variance=ctx$reference$observation_variance)
  initial_u<-base$u
  if(initialization!='warm') {
    neutral<-c(delta.t3=.2,delta.t4=0,delta.t7=.1,delta.t8=.01,delta.c2=.1,
      delta.c7=1,delta.c4=-.1,delta.c5=0,Phi.Y.r1=.5,Phi.Y.r6=.6,
      Phi.Y.r11=.95,Phi.Y.r16=.9999,Theta30=.1,Gamma.Y0.r1=.001,Gamma.Y0.r2=.01,
      Amplitude.z1=.001,Amplitude.z2=.0001,nu3=.1,nu4=.1,phi1=.7,phi7=.8,phi13=.7,phi19=.8)
    if(initialization=='neutral_trend') {
      alternative<-c(delta.t3=1,delta.t4=.0001,delta.t7=0,delta.t8=.001,delta.c2=-.1,
        delta.c7=1.5,delta.c4=-.01,delta.c5=.1,Phi.Y.r1=.65,Phi.Y.r6=.7,Phi.Y.r11=.98,
        Gamma.Y0.r2=.02,Amplitude.z2=.00003,nu3=.5,nu4=.05,phi1=.8,phi7=.98,phi19=.9)
      neutral[names(alternative)]<-alternative
    }
    stopifnot(setequal(names(neutral),names(initial_u)))
    initial_u[]<-neutral[names(initial_u)]
  }
  candidates<-list();record<-list()
  for(volscale in c(1,.7,.4,.15))for(gs in c(1,.7,.4)) {
    u<-initial_u
    u[c('Amplitude.z1','Amplitude.z2','Gamma.Y0.r2')]<-u[c('Amplitude.z1','Amplitude.z2','Gamma.Y0.r2')]*volscale
    u['Theta30']<-u['Theta30']*sqrt(volscale)
    u[c('delta.t7','delta.t8','delta.c5','delta.c7')]<-u[c('delta.t7','delta.t8','delta.c5','delta.c7')]*gs
    val<-tryCatch(ctx$criterion(u),error=function(e)Inf)
    record[[length(record)+1L]]<-data.frame(volscale=volscale,gdp_scale=gs,criterion=val)
    candidates[[length(candidates)+1L]]<-u
  }
  scores<-vapply(record,function(x)x$criterion,numeric(1));stopifnot(any(is.finite(scores)))
  f$u<-candidates[[which.min(scores)]]
  map<-deflator_parameter_transforms(names(f$u),ctx);f$eta<-map$to_primitive(f$u)
  f$model<-ctx$make_model(f$u);v<-ctx$evaluate_model(f$model,TRUE)
  f$initial<-f$final<-v[setdiff(names(v),'kf')];f$guard<-ctx$coordinate_guard(f$eta)$value
  f$numerical_stabilization$screen<-FALSE
  if(initialization!='warm') {
    free<-f$estimated_parameters;B<-diag(length(free));dimnames(B)<-list(free,free)
    diag(B)[grepl('^delta',free)]<-.1;B['Gamma.Y0.r1','Gamma.Y0.r1']<-.01
    f$numerical_stabilization$jacobian<-B
  }
  f$numerical_stabilization$initial_gradient_step<-1e-4
  f$prediction_experiment<-list(cutoff=as.Date(cutoff),selected_specification_source=source_file,
    source_md5=hash,training_rows=nrow(f$calendar_data$observables),
    initialization=if(initialization!='warm')paste('Fixed neutral starting values:',initialization,'; diagonal search units; no full-sample parameter values or search metric.') else
      'Full-sample fit used only as numerical warm start; all estimation/calibration uses pre-cutoff observations.',
    selection_scope='Pseudo-out-of-sample conditional on the previously selected model specification, rho4, and measurement scheme.')
  f<-write_fixed_y4_files(f,folder,source_file)
  write.csv(do.call(rbind,record),file.path(folder,'starting_candidates.csv'),row.names=FALSE)
  saveRDS(list(source_file=source_file,source_md5=hash,cutoff=as.Date(cutoff),
    calibration_noise=f$calendar_data$noise),file.path(folder,'split_manifest.rds'))
  stopifnot(identical(hash,tools::md5sum(source_file)))
  print(f$new_targets);message('Training rows: ',nrow(f$calendar_data$observables),'; initial criterion ',v$original)
  invisible(f)
}
