# Paired circular moving-block bootstrap over calendar years, including missing dates.
# Recompute the difference of the two medians in each draw. Parameters and states fixed.
set.seed(20261212); B=29999L
rows=list()
for(sample in c("est","out")){
 d=lapply(2:4,function(j){
  x=read.csv(paste0("inputs/",sample,j,".csv"))
  x=x[order(x$variable,x$percentile,x$date,x$horizon),]
  rownames(x)=NULL
  stopifnot(all(x$moments==j),max(abs(x$absolute_error-abs(x$model_quantile-x$survey_quantile)))<1e-8)
  x
 })
 for(x in d)stopifnot(identical(x[,2:5],d[[1]][,2:5]),max(abs(x$survey_quantile-d[[1]]$survey_quantile))<1e-7)
 yrs=as.integer(substr(d[[1]]$date,1,4)); years=seq(min(yrs),max(yrs));n=length(years)
 for(L in c(1,2,3,4,5)){
  k=ceiling(n/L)
  start=matrix(sample.int(n,B*k,replace=TRUE)-1L,B,k)
  draws=(start[,ceiling((1:n)/L)]+rep((0:(n-1))%%L,each=B))%%n+1
  W=matrix(tabulate(c(draws)+rep((0:(B-1))*n,n),nbins=n*B),nrow=B,byrow=TRUE)
  stopifnot(all(rowSums(W)==n))
  for(v in c("real_output","deflator"))for(p in c(5,95)){
   ix=which(d[[1]]$variable==v & d[[1]]$percentile==p)
   stopifnot(length(ix)==if(sample=='est')178 else 40)
   ids=match(yrs[ix],years)
   size=as.numeric(W%*%tabulate(ids,n))
   stopifnot(min(size)>0)
   med=function(x){
    o=order(x);at=numeric(B);ans=numeric(B)
    for(j in o){
     nextat=at+W[,ids[j]]
     ans=ans+x[j]*((at<ceiling(size/2)&nextat>=ceiling(size/2))+(at<=floor(size/2)&nextat>floor(size/2)))/2
     at=nextat
    }
    ans
   }
   x=sapply(d,function(z)z$absolute_error[ix])
   m=apply(x,2,median);boot=apply(x,2,med)
   for(j in c(1,3)){
    delta=m[j]-m[2];g=boot[,j]-boot[,2]
    ci=quantile(g,c(.025,.975),names=FALSE)
    rows[[length(rows)+1]]=data.frame(sample,v,p,L,other=j+1,nobs=nrow(x),other_median=m[j],baseline=m[2],delta,lower=ci[1],upper=ci[2],p_centered=(1+sum(abs(g-delta)>=abs(delta)))/(B+1),mean_diff=mean(x[,j]-x[,2]),win=mean(x[,j]>x[,2]))
   }
  }
 }
}
z=do.call(rbind,rows)
write.csv(z,'paired.csv',row.names=FALSE)
print(subset(z,v=="real_output"&p==5&other==2))
