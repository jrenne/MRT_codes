# Install a survey-moment selection while retaining the same model coordinates.
install_retained_moment_variant <- function(ctx,orders) {
 stopifnot(orders%in%c(2L,4L))
 Rcpp::sourceCpp('code/R/JEDC/retained_calendar_fourth.cpp',
  cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=ctx)
 prepare<-ctx$prepare.KF.model
 ctx$prepare.KF.model<-function(Model,observables) {
  stopifnot(Model$q==4L,max(abs(Model$Gamma.Y1))==0)
  k<-prepare(Model,observables)
  if(orders==2L)k$Y[,grepl('[.]k3rd$',colnames(k$Y))]<-NA_real_
  if(orders==4L)for(j in 1:2)for(h in ctx$horizon_config$horizons) {
   w<-ctx$calendar_growth_weights(h);future<-numeric(h);pos<-w$relative_quarter>0
   future[w$relative_quarter[pos]]<-w$weight[pos]
   l<-ctx$retained_calendar_fourth(Model,c(Model$delta.q[,j],rep(0,Model$q)),future)
   name<-paste0(c('SPF.US.','SPF.US.G.')[j],h,'Q.beta.k4th');at<-match(name,colnames(k$Y))
   k$all.parameters$A[1,at]<-l$intercepts[4]
   k$all.parameters$H[,at]<-l$loadings[,4]
  }
  k
 }
 ctx$criterion_spec$survey_moment_orders<-orders
 invisible(ctx)
}
