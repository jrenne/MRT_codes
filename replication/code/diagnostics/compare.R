source('code/R/JEDC/estimation/inference_helpers.R')
r='estimates/retained/'
z=readRDS(paste0(r,'standardized_loadings/standardized_loadings.rds'))
b=readRDS(paste0(r,'uncertainty/inference.rds'))
for(h in c(1e-4,5e-5)){
 q=readRDS(paste0('sensitivity',h,'.rds'))
 k=if(h==1e-4)'large' else 'small'
 d=z[[k]];a=b[[k]];p=nrow(a$H)
 ix=d$influence-q$R%*%a$inverse%*%t(d$J[,1:p])
 se=sqrt(diag(hac_sum_covariance(ix,4)))
 y=data.frame(parameter=names(se),se_old=d$se,se_new=se,ratio=se/d$se)
 write.csv(y,paste0('loadings',h,'.csv'),row.names=FALSE)
 if(k=='small'){
  print(y[1:16,]);print(names(se)[which((abs(z$table$standardized_loading)>1.96*d$se[1:16])!=(abs(z$table$standardized_loading)>1.96*se[1:16]))])
 }
}
d=read.csv('estimates/covariance/annual_comparison_converged/forecasts.csv')
d=subset(d,horizon==4 & target_type=='sum_quarterly_vintages' & model=='MRT')
Y=readRDS(paste0(r,'fit.rds'))$calendar_data$observables[,c('US.infl','US.growth')]
# Annual rates built from the same first-available quarterly observations as in the evaluation.
agg=t(sapply(1:nrow(Y),function(i)if(i<4)rep(NA_real_,2) else colSums(Y[(i-3):i,])))
stopifnot(max(abs(agg[d$origin_index+4,]-as.matrix(d[,c("target_inflation","target_growth")])))<1e-7)
l=list()
for(W in c(20,40,60)){
 d$rho=sapply(d$origin_index,function(i){a=agg[(i-W+1):i,];cor(a[,1],a[,2],use='complete.obs')})
 d$loss=(d$error_product-d$rho*sqrt(d$variance_inflation*d$variance_growth))^2
 for(ex in c(0,1))for(m in c('MRT','VAR')){
  x=subset(d,mean_source==m & (ex==0|origin<'2019-04'|origin>='2021'))
  gain=x$loss-x$covariance_mse
  N=length(gain)
  g=numeric(diff(range(x$origin_index))+1)
  g[x$origin_index-min(x$origin_index)+1]=gain-mean(gain)
  err=1.96*sqrt(hac_sum_covariance(matrix(g),8))/N
  l[[length(l)+1]]=data.frame(quarters=W,excl2020=ex,mean=m,n=N,model=mean(x$covariance_mse),rolling=mean(x$loss),gain=mean(gain),lower=mean(gain)-err,upper=mean(gain)+err)
 }
}
w=do.call(rbind,l);print(w);write.csv(w,'rolling.csv',row.names=FALSE)
