# Evaluation-only robustness check. All trained parameters, filtered forecasts,
# common means, outcomes and DCC matrices are read from the frozen comparison.
source('code/R/JEDC/estimation/inference_helpers.R')

calendar_quarter_code <- function(x) {
 x<-as.Date(x);4L*as.integer(format(x,'%Y'))+(as.integer(format(x,'%m'))-1L)%/%3L
}
quarter_label <- function(q)paste0(q%/%4L,'T',q%%4L+1L)
annual_window_overlaps_2020 <- function(origin,horizon=4L) {
 start<-calendar_quarter_code(origin);finish<-start+horizon-1L
 start<=2020L*4L+3L & finish>=2020L*4L
}

compare_annual_covariance_excluding_2020 <- function(
 output='estimates/covariance/annual_comparison_excluding_2020_20261128',
 source_folder='estimates/covariance/annual_comparison_converged') {
 if(dir.exists(output))stop('Choose a fresh output directory')
 reference<-'estimates/retained/fit.rds'
 inputs<-c(file.path(source_folder,c('forecasts.csv','scores.csv','score_comparisons.csv','comparison.rds')),
  reference,'code/R/US/compare_annual_covariance_excluding_2020.R','code/R/JEDC/estimation/inference_helpers.R')
 manifest<-readRDS(file.path(source_folder,'comparison.rds'))
 manifest$training_file<-'estimates/covariance/training_fit.rds'
 inputs<-unique(c(inputs,manifest$training_file));hash<-tools::md5sum(inputs)
 stopifnot(isTRUE(manifest$training_converged),unname(tools::md5sum(manifest$training_file))==unname(manifest$training_md5))
 raw<-read.csv(file.path(source_folder,'forecasts.csv'));d<-subset(raw,horizon==4L)
 d$origin<-as.Date(d$origin);d$end_survey_date<-as.Date(d$end_survey_date)
 base<-readRDS(reference);dates<-base$calendar_data$dates;T<-length(dates)
 # The observation at survey Q refers to Q-1. Y[i+1:i+4] consequently
 # covers the economic quarters Q,...,Q+3, verified at survey Q+4.
 start<-calendar_quarter_code(d$origin);finish<-calendar_quarter_code(d$end_survey_date)-1L
 stopifnot(all(finish==start+3L),all(d$origin==dates[d$origin_index]),
  all(d$end_survey_date==dates[d$origin_index+4L]))
 d$target_start_quarter<-quarter_label(start);d$target_end_quarter<-quarter_label(finish)
 d$overlaps_2020<-annual_window_overlaps_2020(d$origin)
 stopifnot(identical(annual_window_overlaps_2020(as.Date(c('2019-01-15','2019-04-15','2020-10-15','2021-01-15'))),c(FALSE,TRUE,TRUE,FALSE)))
 # Same quarterly calendar as the previous evaluation; excluded and missing
 # dates have zero influence, rather than joining 2019 directly to 2021.
 grid<-which(dates>as.Date('2006-12-31')&seq_along(dates)<=T-4L)
 groups<-list(all_windows=rep(TRUE,nrow(d)),exclude_2020=!d$overlaps_2020,overlap_2020=d$overlaps_2020)
 pairs<-list(total=c('DCC','MRT'),correlation_at_DCC_variances=c('DCC','DCC_variances_MRT_correlation'),
  correlation_at_MRT_variances=c('MRT_variances_DCC_correlation','MRT'),
  variances_at_DCC_correlation=c('DCC','MRT_variances_DCC_correlation'),
  variances_at_MRT_correlation=c('DCC_variances_MRT_correlation','MRT'))
 scores<-comparisons<-list();keys<-unique(d[c('target_type','mean_source')]);hac_error<-0
 for(group in names(groups))for(j in seq_len(nrow(keys))) {
  k<-keys[j,];x<-d[groups[[group]]&d$target_type==k$target_type&d$mean_source==k$mean_source,]
  for(model in unique(x$model)) {
   y<-x[x$model==model,]
   scores[[length(scores)+1L]]<-data.frame(group=group,horizon=4L,k,model=model,n=nrow(y),
    covariance_mse=mean(y$covariance_mse),qlike=mean(y$qlike),
    mean_covariance=mean(y$covariance),mean_correlation=mean(y$correlation))
  }
  if(group=='overlap_2020')next
  for(label in names(pairs))for(metric in c('covariance_reduced','qlike')) {
   first<-subset(x,model==pairs[[label]][1]);second<-subset(x,model==pairs[[label]][2])
   stopifnot(identical(first$origin_index,second$origin_index),
    identical(first$mean_inflation,second$mean_inflation),identical(first$mean_growth,second$mean_growth))
   v<-first[[metric]]-second[[metric]];mu<-mean(v);n<-length(v);idx<-match(first$origin_index,grid)
   IF<-numeric(length(grid));IF[idx]<-v-mu;lag<-8L
   se<-sqrt(hac_sum_covariance(matrix(IF,ncol=1),lag)[1,1])/n
   # Independently evaluate Bartlett weights by actual calendar distances.
   distance<-abs(outer(first$origin_index,first$origin_index,'-'))
   W<-pmax(1-distance/(lag+1),0)
   manual<-sqrt(max(0,c(t(v-mu)%*%W%*%(v-mu))))/n
   hac_error<-max(hac_error,abs(manual-se))
   if(metric=='covariance_reduced')stopifnot(max(abs(v-(first$covariance_mse-second$covariance_mse)))<1e-10)
   comparisons[[length(comparisons)+1L]]<-data.frame(group=group,horizon=4L,k,comparison=label,metric=metric,n=n,
    gain_MRT=mu,se_hac=se,lower95=mu-qnorm(.975)*se,upper95=mu+qnorm(.975)*se,hac_lag=lag)
  }
 }
 scores<-do.call(rbind,scores);comparisons<-do.call(rbind,comparisons)
 # Independently reproduce every historical annual score and HAC comparison.
 old_scores<-subset(read.csv(file.path(source_folder,'scores.csv')),horizon==4)
 old_comp<-subset(read.csv(file.path(source_folder,'score_comparisons.csv')),horizon==4)
 key<-function(x,extra)do.call(paste,c(x[c('target_type','mean_source',extra)],sep='|'))
 a<-subset(scores,group=='all_windows');i<-match(key(a,'model'),key(old_scores,'model'))
 score_error<-max(abs(as.matrix(a[c('covariance_mse','qlike')])-as.matrix(old_scores[i,c('covariance_mse','qlike')])))
 a<-subset(comparisons,group=='all_windows');i<-match(key(a,c('comparison','metric')),key(old_comp,c('comparison','metric')))
 comparison_error<-max(abs(as.matrix(a[c('gain_MRT','se_hac')])-as.matrix(old_comp[i,c('gain_MRT','se_hac')])))
 stopifnot(score_error<1e-10,comparison_error<1e-10,hac_error<1e-10)
 contributions<-list()
 for(j in seq_len(nrow(keys))) {
  k<-keys[j,];x<-subset(d,target_type==k$target_type&mean_source==k$mean_source)
  first<-subset(x,model=='DCC');second<-subset(x,model=='MRT')
  stopifnot(identical(first$origin_index,second$origin_index))
  gain<-first$covariance_mse-second$covariance_mse
  for(group in names(groups)) {
   keep<-switch(group,all_windows=rep(TRUE,length(gain)),exclude_2020=!first$overlaps_2020,overlap_2020=first$overlaps_2020)
   contributions[[length(contributions)+1L]]<-data.frame(k,group=group,n=sum(keep),
    total_loss_reduction=sum(gain[keep]),mean_loss_reduction=mean(gain[keep]),
    share_of_full_total_gain=sum(gain[keep])/sum(gain))
  }
 }
 contributions<-do.call(rbind,contributions)
 main<-subset(d,mean_source=='MRT'&target_type=='sum_quarterly_vintages')
 windows<-unique(main[c('origin','origin_index','end_survey_date','target_start_quarter','target_end_quarter','overlaps_2020')])
 windows<-windows[order(windows$origin),];excluded<-subset(windows,overlaps_2020)
 stopifnot(nrow(windows)==71L,nrow(excluded)==7L,
  identical(as.character(excluded$origin),c('2019-04-15','2019-07-15','2019-10-15','2020-01-15','2020-04-15','2020-07-15','2020-10-15')))
 table<-subset(scores,target_type=='sum_quarterly_vintages'&mean_source=='MRT'&group!='overlap_2020')
 baseline<-subset(table,model=='DCC');table$percent_mse_gain<-100*(1-table$covariance_mse/baseline$covariance_mse[match(table$group,baseline$group)])
 dir.create(output,recursive=TRUE)
 write.csv(d[!d$overlaps_2020,],file.path(output,'forecasts.csv'),row.names=FALSE)
 write.csv(scores,file.path(output,'scores.csv'),row.names=FALSE)
 write.csv(comparisons,file.path(output,'score_comparisons.csv'),row.names=FALSE)
 write.csv(windows,file.path(output,'annual_window_audit.csv'),row.names=FALSE)
 write.csv(excluded,file.path(output,'excluded_windows.csv'),row.names=FALSE)
 write.csv(contributions,file.path(output,'gain_contributions.csv'),row.names=FALSE)
 write.csv(table,file.path(output,'before_after_exclusion.csv'),row.names=FALSE)
 write.csv(data.frame(check=c('frozen_source_scores_reproduced','frozen_source_HAC_reproduced',
  'HAC_calendar_distance_identity','quarter_labels_and_boundaries','source_files_unchanged'),
  passed=TRUE,maximum_error=c(score_error,comparison_error,hac_error,0,0)),file.path(output,'audit.csv'),row.names=FALSE)
 stopifnot(identical(hash,tools::md5sum(inputs)))
 write.csv(data.frame(path=inputs,md5=c(hash)),file.path(output,'input_checksums.csv'),row.names=FALSE)
 saveRDS(list(source_folder=source_folder,training_file=manifest$training_file,training_md5=manifest$training_md5,
  reestimation=FALSE,evaluation_only=TRUE,excluded_rule='At least one target economic quarter belongs to calendar year 2020',
  excluded_origins=excluded$origin,hac_lag=8L,calendar_gaps_preserved=TRUE,scores=scores,comparisons=comparisons),
  file.path(output,'comparison.rds'))
 print(table);print(subset(comparisons,group=='exclude_2020'&mean_source=='MRT'&target_type=='sum_quarterly_vintages'))
 print(subset(contributions,mean_source=='MRT'&target_type=='sum_quarterly_vintages'))
 invisible(output)
}
if(sys.nframe()==0L)compare_annual_covariance_excluding_2020()
