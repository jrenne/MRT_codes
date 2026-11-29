source('code/R/US/covariance_annual_helpers.R')
repeat_frozen_annual_comparison <- function(training_file,output,
 root='estimates/covariance') {
  if(dir.exists(output))stop('Choose a fresh output folder')
  f<-readRDS(training_file)
  stopifnot(isTRUE(f$boundary_solution$kkt_verified),isTRUE(f$numerical_stabilization$screen),
    f$numerical_stabilization$max_score<1e-3,f$numerical_stabilization$step_agreement<1e-3,
    f$numerical_stabilization$probe_gain<1e-5,f$guard<1e-10,
    max(f$calendar_data$dates)<=as.Date('2006-12-31'),length(f$estimated_parameters)==22L)
  frozen<-readRDS(file.path(root,'frozen_annual_evaluation.rds'))
  stopifnot(nrow(frozen$forecasts)>0L) # Release SHA256 manifest checks this frozen input.
  ref_file<-'estimates/retained/fit.rds'
  base<-readRDS(ref_file);forecast<-mrt_annual_forecast(f,base$calendar_data)
  template<-frozen$forecasts;records<-list();n<-0L
  for(j in seq_len(nrow(template))) {
    row<-template[j,];i<-row$origin_index;h<-row$horizon
    HM<-forecast$forecasts[[as.character(h)]]$H[,,i]
    HD<-matrix(c(row$variance_inflation,row$covariance,row$covariance,row$variance_growth),2)
    matrices<-list(MRT=HM,DCC=HD)
    rhoM<-HM[1,2]/sqrt(prod(diag(HM)));rhoD<-HD[1,2]/sqrt(prod(diag(HD)))
    a<-diag(diag(HM));a[1,2]<-a[2,1]<-rhoD*sqrt(prod(diag(HM)))
    b<-diag(diag(HD));b[1,2]<-b[2,1]<-rhoM*sqrt(prod(diag(HD)))
    matrices$MRT_variances_DCC_correlation<-a;matrices$DCC_variances_MRT_correlation<-b
    e<-c(row$target_inflation-row$mean_inflation,row$target_growth-row$mean_growth)
    for(name in names(matrices)) {
      V<-matrices[[name]];stopifnot(min(eigen(V,symmetric=TRUE)$values)>0)
      x<-row;x$model<-name;x$variance_inflation<-V[1,1];x$variance_growth<-V[2,2]
      x$covariance<-V[1,2];x$correlation<-V[1,2]/sqrt(prod(diag(V)))
      x$covariance_mse<-(prod(e)-V[1,2])^2;x$covariance_reduced<-V[1,2]^2-2*prod(e)*V[1,2]
      x$qlike<-as.numeric(determinant(V,logarithm=TRUE)$modulus)+c(t(e)%*%solve(V,e))
      n<-n+1L;records[[n]]<-x
    }
  }
  d<-do.call(rbind,records);d$origin<-as.Date(d$origin)
  dcc<-subset(d,model=='DCC');key<-function(x)paste(x$origin_index,x$horizon,x$target_type,x$mean_source)
  stopifnot(identical(key(dcc),key(template)),max(abs(dcc$qlike-template$qlike))<1e-10,
    max(abs(dcc$covariance_mse-template$covariance_mse))<1e-10)
  scores<-comparisons<-list();keys<-unique(d[c('horizon','target_type','mean_source')])
  dates<-base$calendar_data$dates;T<-length(dates)
  pairs<-list(total=c('DCC','MRT'),correlation_at_DCC_variances=c('DCC','DCC_variances_MRT_correlation'),
    correlation_at_MRT_variances=c('MRT_variances_DCC_correlation','MRT'),
    variances_at_DCC_correlation=c('DCC','MRT_variances_DCC_correlation'),
    variances_at_MRT_correlation=c('DCC_variances_MRT_correlation','MRT'))
  for(j in seq_len(nrow(keys))) {
    k<-keys[j,];x<-subset(d,horizon==k$horizon&target_type==k$target_type&mean_source==k$mean_source)
    for(name in unique(x$model)) {
      y<-subset(x,model==name)
      scores[[length(scores)+1L]]<-data.frame(k,model=name,n=nrow(y),
        covariance_mse=mean(y$covariance_mse),qlike=mean(y$qlike),
        mean_covariance=mean(y$covariance),mean_correlation=mean(y$correlation))
    }
    for(label in names(pairs))for(metric in c('qlike','covariance_reduced')) {
      first<-subset(x,model==pairs[[label]][1]);second<-subset(x,model==pairs[[label]][2])
      stopifnot(identical(first$origin_index,second$origin_index))
      v<-first[[metric]]-second[[metric]];mean<-mean(v)
      grid<-which(dates>as.Date('2006-12-31') & seq_along(dates)<=T-k$horizon)
      IF<-numeric(length(grid));IF[match(first$origin_index,grid)]<-v-mean
      lag<-max(4L,2L*k$horizon);se<-sqrt(hac_sum_covariance(matrix(IF,ncol=1),lag)[1,1])/length(v)
      comparisons[[length(comparisons)+1L]]<-data.frame(k,comparison=label,metric=metric,n=length(v),
        gain_MRT=mean,se_hac=se,lower95=mean-qnorm(.975)*se,upper95=mean+qnorm(.975)*se,hac_lag=lag)
    }
  }
  scores<-do.call(rbind,scores);comparisons<-do.call(rbind,comparisons);dir.create(output,recursive=TRUE)
  write.csv(d,file.path(output,'forecasts.csv'),row.names=FALSE)
  write.csv(scores,file.path(output,'scores.csv'),row.names=FALSE)
  write.csv(comparisons,file.path(output,'score_comparisons.csv'),row.names=FALSE)
  write.csv(data.frame(check=c('identical_dates_and_targets','identical_DCC_losses','identical_common_means',
    'convergence_verified','no_numerical_guard','annual_aggregation'),
    passed=TRUE,error=c(0,max(abs(dcc$qlike-template$qlike)),0,0,f$guard,forecast$aggregation_identity_error)),
    file.path(output,'comparison_audit.csv'),row.names=FALSE)
  saveRDS(list(training_file=training_file,training_md5=tools::md5sum(training_file),
    frozen_reference=frozen$reference_file,frozen_reference_md5=frozen$reference_md5,
    scores=scores,comparisons=comparisons,dates_and_means_frozen=TRUE,training_converged=TRUE),
    file.path(output,'comparison.rds'))
  print(subset(scores,horizon==4&mean_source=='MRT'&target_type=='sum_quarterly_vintages'))
  print(subset(comparisons,horizon==4&mean_source=='MRT'&target_type=='sum_quarterly_vintages'))
  invisible(output)
}
