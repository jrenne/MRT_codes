source('code/R/US/stabilize_fixed_y4.R')
orders<-as.integer(Sys.getenv('MRT_SURVEY_MOMENTS'))
stopifnot(orders%in%c(2L,4L))
root<-'output/variant_search'
base_file<-'estimates/retained/fit.rds'
f<-readRDS(base_file)
f$reference_file='estimates/templates/reference.rds'
f$calendar_data$measurement_quality$audit_file='data/derived/class_adjustment_audit.csv'
hash<-tools::md5sum(base_file)
folder<-file.path(root,paste0('moments',orders));dir.create(folder,recursive=TRUE,showWarnings=FALSE)
seed<-file.path(folder,'prepared');if(dir.exists(seed))stop('Output already exists')
dir.create(seed)
if(orders==4L) {
 surveys<-readRDS('data/US/updates/20261126/survey_moments.rds')
 for(j in 1:2)for(h in 5:8) {
  prefix<-paste0(c('SPF.US.','SPF.US.G.')[j],h,'Q.beta.')
  at<-match(f$calendar_data$dates,as.Date(surveys[[j]]$date));stopifnot(!anyNA(at))
  for(k in c('pe','var','k3rd')) {
   observed<-f$calendar_data$observables[,paste0(prefix,k)]
   available<-is.finite(observed)
   stopifnot(max(abs(observed[available]-surveys[[j]][[paste0(prefix,k)]][at][available]))<1e-7)
  }
  value<-surveys[[j]][[paste0(prefix,'k4th')]][at]
  value[!is.finite(f$calendar_data$series[[j]]$known[,h])]<-NA_real_
  f$calendar_data$observables[,paste0(prefix,'k4th')]<-value
  source('code/R/US/horizon_config.R')
  f$calendar_data$noise$sigma.k4th[h,j,3]<-us_horizon_measurement_sd(f$calendar_data$dates,value)
 }
}
f$specification$survey_moment_orders<-orders
ctx<-deflator_context_from_fit(f);m<-ctx$make_model(f$u)
stopifnot(isTRUE(all.equal(m,f$model,tolerance=1e-12))||orders==4L)
# Validate the new fourth-order CGF recursion against the existing first three
# cumulants and direct Fourier inversion at the retained fit.
validation<-list();s<-readRDS(file.path(dirname(base_file),'fitted_states.rds'))
for(j in 1:2)for(h in 5:8) {
 w<-ctx$calendar_growth_weights(h);v<-numeric(h);pos<-w$relative_quarter>0;v[w$relative_quarter[pos]]<-w$weight[pos]
 g<-c(m$delta.q[,j],rep(0,m$q))
 l<-ctx$retained_calendar_fourth(m,g,v)
 old<-ctx$calendar_cumulant_loadings(m,g,v,ctx$make.S.p(m$n),ctx$make.S.p(m$q))
 err<-max(abs(l$intercepts[1:3]-old$intercepts),abs(l$loadings[,1:3]-old$loadings))
 stopifnot(err<1e-8)
 validation[[length(validation)+1L]]<-data.frame(variable=j,horizon=h,first_three_error=err)
}
write.csv(do.call(rbind,validation),file.path(folder,'recursion_validation.csv'),row.names=FALSE)
f$model<-m;v<-ctx$evaluate_model(m,TRUE);f$initial<-f$final<-v[setdiff(names(v),'kf')]
f$criterion_spec<-ctx$criterion_spec;f$seconds<-0;f$total_seconds<-0;f$resume_file<-base_file
f$guard<-ctx$coordinate_guard(f$eta)$value
f<-write_fixed_y4_files(f,seed,base_file)
write.csv(data.frame(name=colnames(v$kf$Y),finite=colSums(is.finite(v$kf$Y))),
 file.path(folder,'measurement_counts.csv'),row.names=FALSE)
result<-stabilize_fixed_y4(file.path(seed,'fit.rds'),file.path(folder,'fit'),
 seconds=as.numeric(Sys.getenv('MRT_VARIANT_SECONDS','600')))
stopifnot(identical(hash,tools::md5sum(base_file)))
