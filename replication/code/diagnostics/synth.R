for(s in c("sensitivity","loadings")){
 x=read.csv(paste0(s,"5e-05.csv"));y=read.csv(paste0(s,"1e-04.csv"))
 i=is.finite(x$ratio); if(s=="loadings"){
  i[17:20]=FALSE
  x$estimate=c(read.csv('estimates/retained/standardized_loadings/standardized_loadings.csv')$standardized_loading,rep(NA,4))
 }
 if(s=="sensitivity"){
  orig=read.csv('estimates/retained/uncertainty/standard_errors.csv')
  stopifnot(max(abs(x$se_old[i]-orig$se_hac4_targets_estimated[i]))<1e-7)
 }
 x=x[i,];y=y[i,];x$percent=100*(x$ratio-1);x$wald_old=abs(x$estimate/x$se_old);x$wald_new=abs(x$estimate/x$se_new)
 print(c(nrow(x),range(x$ratio),median(abs(x$ratio-1)),max(abs(x$se_new-y$se_new)/pmax(x$se_new,y$se_new))))
 stopifnot(all((x$wald_old>qnorm(.975))==(x$wald_new>qnorm(.975))))
 print(x[which.min(abs(x$wald_new-qnorm(.975))),])
 write.csv(x,paste0('audit_',s,'.csv'),row.names=FALSE)
}
