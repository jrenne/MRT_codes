h=lapply(Sys.glob('output/heldout/tails*/quantiles.csv'), read.csv)
stopifnot(length(h)==3,all(sapply(h,nrow)==160))
for(r in h){
 stopifnot(identical(r[,2:5],h[[1]][,2:5]),max(abs(r$survey_quantile-h[[1]]$survey_quantile))<1e-8,all(r$horizon==4))
}
d=do.call(rbind,h)
s=aggregate(absolute_error~variable+percentile+moments,d,median)
print(s)
write.csv(s,"heldout.csv",row.names=FALSE)
for(i in Sys.glob('output/heldout/tails*/numerical_checks.csv')){
 z=read.csv(i)
 print(c(max(z$mixture_error),max(z$quantile_step_error),max(z$model_mean_error)))}
