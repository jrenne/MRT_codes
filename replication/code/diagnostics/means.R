source('code/R/US/covariance_annual_helpers.R')
tr=readRDS('estimates/covariance/training_fit.rds')
data=readRDS('estimates/retained/fit.rds')$calendar_data
Y=data$observables[,c('US.infl','US.growth')]
X=fit_covariance_var1(Y,data$dates<=as.Date('2006-12-31'))
F=mrt_annual_forecast(tr,data,4L)$forecasts[['4']]
s=read.csv('estimates/covariance/annual_comparison_converged/forecasts.csv')
x=subset(s,horizon==4&target_type=='sum_quarterly_vintages')
d=subset(x,mean_source=="MRT"&model=='MRT'); i=d$origin_index; stopifnot(length(i)==71L)
ys=t(sapply(i,function(k)colSums(Y[k+1:4,])))
stopifnot(max(abs(ys-as.matrix(d[,c('target_inflation','target_growth')])))<1e-10)
p0=as.matrix(d[,c('mean_inflation','mean_growth')]); p1=F$mean[i,]
v=t(sapply(i,function(j){y=Y[j,];s=0;for(k in 1:4){y=c(X$intercept+X$A%*%y);s=s+y};s}))
stopifnot(max(abs(v-as.matrix(subset(x,model=='MRT'&mean_source=='VAR')[,c('mean_inflation','mean_growth')])))<1e-10)
print(c(max_mean_diff=max(abs(p0-p1)),rms_mean_diff=sqrt(mean((p0-p1)^2))))
qs=split(subset(x,mean_source=="MRT"),subset(x,mean_source=="MRT")$model)
stopifnot(all(sapply(qs,function(a)identical(a$origin_index,i))))
C=sapply(qs,function(a)a$covariance)
stopifnot(max(abs(C[,'MRT']-F$H[1,2,i]))<1e-8)
means=list(preliminary=p0,final=p1,VAR=v)
rows=list()
for(m in names(means))for(g in c('all','excluding_2020')){
 inds=if(g=='all')seq_along(i) else which(d$origin<'2019-04'|d$origin>='2021')
 e=ys-means[[m]];tgt=e[,1]*e[,2]
 loss=(C-tgt)^2
 zz=loss[inds,'DCC']-loss[inds,'MRT'];N=length(zz);a=numeric(max(i)-min(i)+1L);a[i[inds]-min(i)+1L]=zz-mean(zz)
 se=sqrt(hac_sum_covariance(matrix(a,ncol=1),8)[1,1])/N
 rows[[length(rows)+1L]]=data.frame(means=m,period=g,n=N,t(colMeans(loss[inds,])),gain=mean(zz),gain_pct=100*mean(zz)/mean(loss[inds,'DCC']),lo=mean(zz)-qnorm(.975)*se,hi=mean(zz)+qnorm(.975)*se)
}
z=do.call(rbind,rows); print(z,digits=5);write.csv(z,'means.csv',row.names=FALSE)
print(c(max_training_date=as.character(max(tr$calendar_data$dates)),n_train=length(tr$calendar_data$dates)))
print(tr$model$Phi.z)
