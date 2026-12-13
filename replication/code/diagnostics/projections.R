source('code/R/US/stabilize_fixed_y4.R')
ans=list()
for(i in 2:4){
  f=readRDS(if(i==3)"estimates/retained/fit.rds" else paste0("estimates/moment_variants/moments",i,"/fit/fit.rds"))
  ctx=deflator_context_from_fit(f)
  k=ctx$prepare.KF.model(f$model,ctx$observables);v=k$all.parameters
  ss=list(nu_t=k$X%*%t(v$mu),H=v$F,N=v$sigma,mu_t=k$X%*%v$A,G=t(v$H),M=v$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
  z=ctx$KF_filter_cpp(k$Y,ss,k$indic_pos)
  penalty=c(z$penalty_neg_vec)
  stopifnot(abs(sum(penalty)-f$final$negative_state_penalty)<1e-6)
  xx=z$W.updated[k$indic_pos==1,]
  cat(i,'drivers exactly zero',rowSums(xx==0),'\n')
  ans[[i-1]]=data.frame(cumulants=i, sample=length(penalty), criterion=f$final$original,
  negative_updates=sum(penalty>0),above_tolerance=sum(sqrt(penalty/1e5)>1e-8),above_1e_4=sum(sqrt(penalty/1e5)>1e-4),largest=sqrt(max(penalty)/1e5),penalty=sum(penalty), cycle=f$final$cycle_penalty)
}
x=do.call(rbind,ans);print(x); write.csv(x,'projections.csv',row.names=FALSE)
