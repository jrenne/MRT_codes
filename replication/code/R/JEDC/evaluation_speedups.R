# Local exact algebraic speedups for the isolated JEDC estimation environment.
# Historical helper definitions remain available for reference comparisons.
make_parameters_model_reusing_moments <- function(model,var.type,all_mat=NULL) {
 n<-nrow(model$Theta);m<-nrow(model[[2]]);q<-length(c(model$nu));r<-length(c(model$pi.bar))
 expanded<-make.parameters.trend.cycle.model(model,var.type,n,m,q,r)
 model$Phi.Y<-expanded$Phi.Y;model$Gamma.Y1<-expanded$Gamma.Y1
 model$Gamma.Y0<-expanded$Gamma.Y0;model$delta<-expanded$delta
 if(indic.observed=='y.o.y'||indic.observed=='')model$delta.q<-model$delta
 else if(indic.observed=='q.o.q') {
  model$delta.q<-cbind(model$delta[,1],model$delta[,2])
  model$delta.q[(2*m+1):n,]<-0
 }
 mu.z<-matrix(model$mu,q,1)*matrix(model$nu,q,1)
 Phi.z<-(matrix(model$mu,q,1)%*%matrix(1,1,q))*t(model$phi)
 Gamma.z0<-matrix(model$mu,q,1)*matrix(model$mu,q,1)*matrix(model$nu,q,1)
 Gamma.z1<-2*t(((matrix(model$mu,q,1)*matrix(model$mu,q,1))%*%matrix(1,1,q))*t(model$phi))
 mu.X<-rbind(matrix(-model$Theta%*%Phi.z%*%solve(diag(q)-Phi.z)%*%mu.z,ncol=1),matrix(mu.z,ncol=1))
 Phi.X<-rbind(cbind(model$Phi.Y,model$Theta%*%Phi.z),cbind(matrix(0,q,n),Phi.z))
 lambda<-make.Lambda(model,mu.z,Phi.z,Gamma.z0,Gamma.z1)
 if(is.null(all_mat)) {
  M.0<-matrix(0,(n+q)^3,1);M.1<-matrix(0,(n+q)^3,n+q)
 } else {
  third<-Make.M0.M1.fast(model,mu.z,Phi.z,Gamma.z0,Gamma.z1,all_mat)
  M.0<-as.matrix(third$M0);M.1<-as.matrix(third$M1)
 }
 merge.list(model,list(r=r,n=n,m=m,q=q,mu.z=mu.z,Phi.z=Phi.z,Gamma.z0=Gamma.z0,Gamma.z1=Gamma.z1,
  mu.X=mu.X,Phi.X=Phi.X,Lambda.0=lambda$Lambda.0,Lambda.1=lambda$Lambda.1,M.0=M.0,M.1=M.1))
}

unc_moments_from_core <- function(Model,S.n.input=NaN,S.q.input=NaN) {
 n<-Model$n;q<-Model$q;m<-Model$m
 core<-c(seq_len(m),n+seq_len(q));lag<-if(n>m)seq.int(m+1L,n) else integer()
 transition<-Model$Phi.X
 mean<-c(solve(diag(n+q)-transition,Model$mu.X))
 innovation<-Qfunction(Model,mean)
 # Fall back to the existing generic solver for other state architectures.
 if(length(lag)==0L||any(transition[core,lag,drop=FALSE]!=0)||
    any(innovation[lag,,drop=FALSE]!=0)||any(innovation[,lag,drop=FALSE]!=0))
  return(unc.moments.X.reference(Model,S.n.input,S.q.input))
 A<-transition[core,core,drop=FALSE];B<-transition[lag,core,drop=FALSE]
 D<-transition[lag,lag,drop=FALSE]
 powers<-list(diag(length(lag)));power<-D
 for(i in seq_along(lag)) {
  if(all(power==0))break
  powers[[length(powers)+1L]]<-power;power<-power%*%D
 }
 if(any(power!=0))return(unc.moments.X.reference(Model,S.n.input,S.q.input))
 dimension<-length(core)
 V<-matrix(Matrix::solve(diag(dimension^2)-kronecker(A,A),tol=1e-100)%*%
  c(innovation[core,core,drop=FALSE]),dimension,dimension)
 filters<-lapply(powers,function(power)power%*%B)
 d<-length(filters);A_power<-vector('list',d+1L);A_power[[1]]<-diag(dimension)
 for(i in seq_len(d))A_power[[i+1L]]<-A_power[[i]]%*%A
 cross<-matrix(0,dimension,length(lag));lags<-matrix(0,length(lag),length(lag))
 for(i in seq_len(d)) {
  cross<-cross+A_power[[i+1L]]%*%V%*%t(filters[[i]])
  for(j in seq_len(d)) {
   covariance<-if(i<=j)A_power[[j-i+1L]]%*%V else V%*%t(A_power[[i-j+1L]])
   lags<-lags+filters[[i]]%*%covariance%*%t(filters[[j]])
  }
 }
 full<-matrix(0,n+q,n+q)
 full[core,core]<-V;full[core,lag]<-cross;full[lag,core]<-t(cross);full[lag,lag]<-lags
 list(X.mom.1=mean,X.mom.2=full)
}

install_jedc_evaluation_speedups <- function(envir=parent.frame()) {
 if(!exists('make.parameters.model.reference',envir=envir,inherits=FALSE))
  assign('make.parameters.model.reference',get('make.parameters.model',envir=envir),envir=envir)
 if(!exists('unc.moments.X.reference',envir=envir,inherits=FALSE))
  assign('unc.moments.X.reference',get('unc.moments.X',envir=envir),envir=envir)
 assign('make.parameters.model',make_parameters_model_reusing_moments,envir=envir)
 assign('unc.moments.X',unc_moments_from_core,envir=envir)
 invisible(TRUE)
}
