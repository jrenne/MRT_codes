tempdir=function(...) file.path(getwd(),'cache')
source('code/R/US/infer_no_z5_converged.R')
f=readRDS('estimates/retained/fit.rds')
b=readRDS('estimates/retained/uncertainty/inference.rds')
ctx=deflator_context_from_fit(f); map=deflator_parameter_transforms(names(f$u),ctx)
A=b$coordinate_matrix
T=nrow(ctx$observables);p=ncol(A)
ev=function(x){
 e=f$eta;e[rownames(A)]=e[rownames(A)]+c(A%*%x)
 u=map$to_natural(e);u[names(f$fixed_parameters)]=f$fixed_parameters
 m=ctx$make_model(u);k=ctx$prepare.KF.model(m,ctx$observables);v=k$all.parameters
 ss=list(nu_t=k$X%*%t(v$mu),H=v$F,N=v$sigma,mu_t=k$X%*%v$A,
      G=t(v$H),M=v$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
 z=ctx$KF_filter_cpp(k$Y,ss,k$indic_pos)
 C=t(z$Obs.updated[ncol(k$Y)-c(1,0),])
 list(C=C,gamma=c(z$penalty_neg_vec),clip=z$W.updated[k$indic_pos==1,]==0,score=-c(z$loglik.vector)+ctx$cycle_penalty_function(colMeans(C))/T)
}
x0=ev(rep(0,p));C=x0$C;mu=colMeans(C)
stopifnot(abs(sum(x0$score)-f$final$original)<1e-7,all(abs(mu)>.5))
M=sweep(b$empirical_influence,2,b$target_scale,'/')/T
for(h in c(1e-4,5e-5)){
 d=if(h==1e-4)b$large else b$small
 G=R=S=matrix(0,T,p)
 for(i in 1:p){
  x=diag(p)[,i]*h;xp=ev(x);xm=ev(-x)
  stopifnot(all(xp$clip==x0$clip),all(xm$clip==x0$clip))
  D=(xp$C-xm$C)/(2*h)
  R[,i]=200/T*(sweep(C,2,mu)%*%colMeans(D)+sweep(D,2,colMeans(D))%*%(mu-.5*sign(mu)))
  G[,i]=(xp$gamma-xm$gamma)/(2*h)
  S[,i]=(xp$score-xm$score)/(2*h)
 }
 print(c(h,max(abs(S-d$scores)),max(abs(colSums(R)))))
 stopifnot(max(abs(S-d$scores))<1e-5)
 J=d$J[,1:p]
 adj=function(scores){eta=-(scores+M%*%t(d$cross))%*%d$inverse
  inf=eta%*%t(J)+M%*%t(d$J[,p+1:5]);list(se=sqrt(diag(hac_sum_covariance(inf,4))),inf=inf,eta=eta%*%t(A))}
 old=adj(S);new=adj(S+R)
 z=data.frame(parameter=rownames(J),estimate=b$table$estimate,se_old=old$se,se_new=new$se,ratio=new$se/old$se)
 print(z[is.finite(z$ratio),][order(abs(log(z$ratio[is.finite(z$ratio)])),decreasing=TRUE)[1:6],])
 print(z[which((abs(z$estimate)>1.96*z$se_old)!=(abs(z$estimate)>1.96*z$se_new)),])
 write.csv(z,paste0('sensitivity',h,'.csv'),row.names=FALSE)
 saveRDS(list(new=new,old=old,R=R,G=G),paste0('sensitivity',h,'.rds'))
}
