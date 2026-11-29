# Exact block solution of the stationary Lyapunov equation. The model family,
# stationary initialization, filter and criterion are unchanged.
unc_moments_diagonal_affine <- function(Model,S.n.input=NaN,S.q.input=NaN) {
 n<-Model$n;m<-Model$m;q<-Model$q
 stopifnot(all(Model$Gamma.Y1==0),all(Model$Phi.z==diag(diag(Model$Phi.z))),
  all(Model$Phi.Y[seq_len(m),seq_len(m)]==diag(diag(Model$Phi.Y)[seq_len(m)])))
 rho<-diag(Model$Phi.Y)[seq_len(m)];phi<-diag(Model$Phi.z);theta<-Model$Theta[seq_len(m),,drop=FALSE]
 zmean<-c(Model$mu.z)/(1-phi);vz<-c(Model$nu)*c(Model$mu)^2/(1-phi)^2
 C<-sweep(theta,2,vz,'*')/(1-outer(rho,phi))
 cross_term<-diag(rho,m)%*%C%*%diag(phi,q)%*%t(theta)
 numerator<-cross_term+t(cross_term)+sweep(theta,2,vz,'*')%*%t(theta)+diag(c(Model$Gamma.Y0)[seq_len(m)],m)
 yy<-numerator/(1-outer(rho,rho))
 V<-rbind(cbind(yy,C),cbind(t(C),diag(vz,q)))
 core<-c(seq_len(m),n+seq_len(q));lag<-seq.int(m+1L,n)
 A<-Model$Phi.X[core,core,drop=FALSE];B<-Model$Phi.X[lag,core,drop=FALSE];D<-Model$Phi.X[lag,lag,drop=FALSE]
 powers<-list(diag(length(lag)));power<-D
 for(i in seq_along(lag)) {if(all(power==0))break;powers[[length(powers)+1L]]<-power;power<-power%*%D}
 stopifnot(all(power==0))
 filters<-lapply(powers,function(power)power%*%B);d<-length(filters)
 A_power<-vector('list',d+1L);A_power[[1]]<-diag(length(core))
 for(i in seq_len(d))A_power[[i+1L]]<-A_power[[i]]%*%A
 cross<-matrix(0,length(core),length(lag));lags<-matrix(0,length(lag),length(lag))
 for(i in seq_len(d)) {
  cross<-cross+A_power[[i+1L]]%*%V%*%t(filters[[i]])
  for(j in seq_len(d)) {
   covariance<-if(i<=j)A_power[[j-i+1L]]%*%V else V%*%t(A_power[[i-j+1L]])
   lags<-lags+filters[[i]]%*%covariance%*%t(filters[[j]])
  }
 }
 full<-matrix(0,n+q,n+q);full[core,core]<-V;full[core,lag]<-cross;full[lag,core]<-t(cross);full[lag,lag]<-lags
 list(X.mom.1=c(rep(0,n),zmean),X.mom.2=full)
}
install_analytic_stationary_moments <- function(ctx) {
 stopifnot(ctx$volatility_mode=='no_z5');ctx$unc.moments.X<-unc_moments_diagonal_affine
 ctx$criterion_spec$stationary_moments_algorithm<-'analytic diagonal-affine Lyapunov solution'
 invisible(ctx)
}

quarterly_variance_diagonal_affine <- function(raw,observation_variance) {
 stopifnot(all(raw$Gamma.Y1.r==0),all(raw$phi==diag(diag(raw$phi))),
  all(raw$Phi.Y.r==diag(diag(raw$Phi.Y.r))),all(raw$delta.t[1:2,]==0))
 rho<-diag(raw$Phi.Y.r)[1:2];phi<-c(raw$mu)*diag(raw$phi)
 stopifnot(all(phi<1),all(phi>=0),all(rho<1),all(rho>=0))
 theta<-raw$Theta[1:2,,drop=FALSE]
 v<-2*rowSums(sweep(theta^2,2,c(raw$nu)*c(raw$mu)^2/(1-phi),'*')/
  ((1+rho)*(1-outer(rho,phi))))+2*c(raw$Gamma.Y0.r[1:2])/(1+rho)
 b<-colSums(raw$delta.c[1:2,,drop=FALSE]^2*v)+c(observation_variance)
 rho<-diag(raw$Phi.Y.r)[3:4]
 a<-t(vapply(1:2,function(k)raw$delta.t[3:4,k]^2+2*(1-rho)*raw$delta.c[3:4,k]*
  (raw$delta.t[3:4,k]+raw$delta.c[3:4,k]),numeric(2)))
 list(A=a,b=c(b),rcond=rcond(a))
}

install_stable_diagonal_algebra <- function(ctx) {
 install_analytic_stationary_moments(ctx)
 Rcpp::sourceCpp('code/R/US/stable_gamma_cumulants.cpp',env=ctx)
 ctx$quarterly_variance_system<-quarterly_variance_diagonal_affine
 ctx$quarterly_fourth_contributions_cpp<-ctx$stable_quarterly_fourth_contributions_cpp
 ctx$criterion_spec$diagonal_algebra<-'exact scaled gamma cumulants, analytic quarterly variances and stationary Lyapunov solution'
 invisible(ctx)
}
