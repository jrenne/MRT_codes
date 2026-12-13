# Numerical replay, with all immutable inputs checked by reproduce.py first.
args<-commandArgs(trailingOnly=TRUE);mode<-args[1];seconds<-as.numeric(args[2])
source('code/R/US/stabilize_fixed_y4.R')
fit_file<-'estimates/retained/fit.rds';f<-readRDS(fit_file)
f$reference_file<-'estimates/templates/reference.rds'
f$calendar_data$measurement_quality$audit_file<-'data/derived/class_adjustment_audit.csv'
ctx<-deflator_context_from_fit(f)
stopifnot(f$model$q==4L,length(f$estimated_parameters)==22L,identical(f$configuration$horizons,5:8),
 !any(grepl('[.]4Q[.]',colnames(ctx$observables))),abs(ctx$criterion(f$u)-f$final$original)<1e-7)
dir.create('output',showWarnings=FALSE)
fresh<-function(path){if(dir.exists(path))stop('Output already exists; archive or remove it before numerical replay: ',path);path}
if(mode=='estimate') {
  seed<-fresh('output/estimate_seed');dir.create(seed)
  saveRDS(f,file.path(seed,'fit.rds'))
  inputs<-c(f$reference_file,ctx$canonical_file,'data/processed/all_mat_sparse_4_5_new.RData',f$calendar_data$source_files,
   f$calendar_data$measurement_quality$audit_file)
  write.csv(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),file.path(seed,'input_checksums.csv'),row.names=FALSE)
  stabilize_fixed_y4(file.path(seed,'fit.rds'),fresh('output/estimate'),seconds=seconds)
  quit(save='no')
}
if(mode=='inference') {
  source('code/R/US/infer_no_z5_converged.R')
  curvature<-'estimates/retained/fine_active_curvature/hessian_1e-05.rds'
  result<-infer_no_z5_converged(fit_file,fresh('output/inference'),curvature)
  stopifnot(isTRUE(result$numerically_valid))
  original<-read.csv('estimates/retained/uncertainty/standard_errors.csv')
  stopifnot(identical(result$table$parameter,original$parameter))
  error<-max(abs(result$table$se_hac4_targets_estimated-original$se_hac4_targets_estimated),na.rm=TRUE)
  stopifnot(error<1e-7)
  seed<-fresh('output/inference_model');dir.create(file.path(seed,'uncertainty'),recursive=TRUE)
  file.copy(fit_file,file.path(seed,'fit.rds'))
  file.copy('output/inference/inference.rds',file.path(seed,'uncertainty/inference.rds'))
  source('code/R/US/report_no_z5_standardized_loadings.R')
  report_no_z5_standardized_loadings(file.path(seed,'fit.rds'),fresh('output/standardized_loadings'))
  a<-read.csv('output/standardized_loadings/standardized_loadings.csv')
  b<-read.csv('estimates/retained/standardized_loadings/standardized_loadings.csv')
  std_error<-max(abs(a$se_hac4-b$se_hac4),na.rm=TRUE)
  stopifnot(std_error<1e-7)
  write.csv(data.frame(check=c('parameter_standard_errors','standardized_loading_standard_errors'),
   maximum_error=c(error,std_error)), 'output/inference/replay_checks.csv',row.names=FALSE)
  quit(save='no')
}
stopifnot(mode=='recompute')
base<-fresh('output/recomputed');dir.create(base)
Sys.setenv(MRT_REPLICATION_OUTPUT=file.path(base,'descriptives'))
source('code/R/JEDC/export_retained_descriptives.R')
Sys.setenv(MRT_REPLICATION_OUTPUT=file.path(base,'joint_risk'))
source('code/R/JEDC/retained_joint_risk.R')
Sys.unsetenv('MRT_REPLICATION_OUTPUT')
source('code/R/US/run_kanzig_cumulant_lp.R')
source('code/R/US/robustness_kanzig_cumulant_lp.R')
oil<-file.path(base,'oil_news');run_kanzig_cumulant_lp(oil,fit_file);robustness_kanzig_cumulant_lp(oil)
for(name in c('lp_responses','robustness_responses')) {
  d<-read.csv(file.path(oil,paste0(name,'.csv')))
  d$lower90<-d$estimate-qt(.95,d$df)*d$se;d$upper90<-d$estimate+qt(.95,d$df)*d$se
  write.csv(d,file.path(oil,paste0(name,'_68_90.csv')),row.names=FALSE)
}
source('code/R/US/run_piffer_cumulant_lp.R');run_piffer_cumulant_lp(file.path(base,'uncertainty_news'))
source('code/R/US/repeat_frozen_annual_comparison.R')
repeat_frozen_annual_comparison('estimates/covariance/training_fit.rds',file.path(base,'covariance_forecasts'),
 'estimates/covariance')
# Independently refit the VAR/DCC benchmark and reproduce its annual simulation.
Y<-f$calendar_data$observables[,c('US.infl','US.growth')]
train<-f$calendar_data$dates<=as.Date('2006-12-31')
var<-fit_covariance_var1(Y,train);dcc<-fit_dcc11(var$errors[train,,drop=FALSE])
path<-predict_dcc11_path(dcc,var$errors);hv<-as.matrix(path[,1:2])
z<-var$errors/sqrt(hv);Q<-dcc11_path(z,dcc$qbar,dcc$par[1],dcc$par[2])$Q_predicted
set.seed(20261127);normal<-array(rnorm(100000L*2L*4L),c(100000L,2L,4L))
template<-readRDS('estimates/covariance/frozen_annual_evaluation.rds')$forecasts
template<-subset(template,horizon==4L&target_type=='sum_quarterly_vintages'&mean_source=='VAR')
dcc_error<-0
for(j in seq_len(nrow(template))) {
  i<-template$origin_index[j]
  actual<-dcc_var_annual_covariance(dcc,hv[i+1,],Q[,,i+1],var$A,4L,normal)$H
  expected<-matrix(c(template$variance_inflation[j],template$covariance[j],template$covariance[j],template$variance_growth[j]),2)
  dcc_error<-max(dcc_error,abs(actual-expected))
}
stopifnot(nrow(template)==71L,dcc_error<1e-6)
write.csv(data.frame(check='refitted_VAR_DCC_annual_covariances',maximum_error=dcc_error),
 file.path(base,'benchmark_checks.csv'),row.names=FALSE)
source('code/R/US/compare_annual_covariance_excluding_2020.R')
compare_annual_covariance_excluding_2020(file.path(base,'covariance'),file.path(base,'covariance_forecasts'))
compare<-function(actual,expected,columns=NULL,tolerance=1e-8) {
  a<-read.csv(actual);b<-read.csv(expected)
  if(!is.null(columns)){a<-a[,columns,drop=FALSE];b<-b[,columns,drop=FALSE]}
  stopifnot(identical(dim(a),dim(b)),identical(names(a),names(b)))
  if ("date" %in% names(a)) stopifnot(identical(a$date,b$date))
  common<-names(a)[vapply(a,is.numeric,logical(1))&names(a)%in%names(b)]
  errors<-vapply(common,function(k){x<-a[[k]];y<-b[[k]];stopifnot(identical(is.na(x),is.na(y)));max(c(0,abs(x-y)),na.rm=TRUE)},numeric(1))
  stopifnot(max(errors)<tolerance)
  data.frame(file=actual,maximum_error=max(errors),tolerance=tolerance)
}
checks<-list(
 compare(file.path(base,'descriptives/states.csv'),'data/derived/descriptives/states.csv'),
 compare(file.path(base,'descriptives/densities/densities.csv'),'data/derived/descriptives/densities/densities.csv'),
 compare(file.path(base,'joint_risk/conditional_correlations.csv'),'data/derived/joint_risk/conditional_correlations.csv'),
 compare(file.path(base,'joint_risk/stagflation_diagnostics.csv'),'data/derived/joint_risk/stagflation_diagnostics.csv'),
 compare(file.path(base,'oil_news/lp_responses_68_90.csv'),'estimates/oil_news/lp_responses_68_90.csv',
  c('estimate','se','lower68','upper68','lower90','upper90')),
 compare(file.path(base,'oil_news/robustness_responses_68_90.csv'),'estimates/oil_news/robustness_responses_68_90.csv',
  c('estimate','se','lower68','upper68','lower90','upper90')),
 compare(file.path(base,'uncertainty_news/lp_responses_68_90.csv'),'estimates/uncertainty_news/lp_responses_68_90.csv'),
 compare(file.path(base,'uncertainty_news/leave_event_out_68_90.csv'),'estimates/uncertainty_news/leave_event_out_68_90.csv'),
 compare(file.path(base,'covariance_forecasts/forecasts.csv'),'estimates/covariance/annual_comparison_converged/forecasts.csv'),
 compare(file.path(base,'covariance/scores.csv'),'estimates/covariance/annual_comparison_excluding_2020_20261128/scores.csv'))
write.csv(do.call(rbind,checks),file.path(base,'replay_checks.csv'),row.names=FALSE)
cat('Numerical replay agrees with the published saved outputs.\n')
