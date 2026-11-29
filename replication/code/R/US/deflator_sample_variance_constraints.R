# Expected unbiased sample variance, using the actual quarterly observation
# masks. Only second moments are corrected; inflation kurtosis remains a
# stationary Pearson-kurtosis restriction with its ACTUAL stationary variance.
deflator_sample_variance_design <- function(observables,dates) {
  quarter<-4L*as.integer(format(dates,"%Y"))+(as.integer(format(dates,"%m"))-1L)%/%3L
  stopifnot(length(quarter)==nrow(observables),!anyDuplicated(quarter),all(diff(quarter)>0))
  lapply(c("US.infl","US.growth"),function(name) {
    at<-quarter[is.finite(observables[,name])];n<-length(at)
    if(n<2L)stop("Insufficient quarterly observations.")
    gaps<-outer(at,at,"-")
    count<-tabulate(gaps[gaps>0],nbins=max(at)-min(at))
    stopifnot(sum(count)==n*(n-1)/2)
    list(n=n,lags=seq_along(count),pairs=count,weight=2*count/(n*(n-1)))
  })
}

deflator_sample_variance_system <- function(raw,observation_variance,design) {
  long<-quarterly_variance_system(raw,observation_variance)
  q<-length(raw$nu);theta<-raw$Theta[1:2,,drop=FALSE]
  pz<-(c(raw$mu)%o%rep(1,q))*t(raw$phi)
  zb<-stationary_z_mean(raw)
  g0<-c(raw$mu)^2*c(raw$nu)
  g1<-2*t((c(raw$mu)^2%o%rep(1,q))*t(raw$phi))
  bz<-diag(c(g0+t(g1)%*%zb),q)
  qy<-theta%*%bz%*%t(theta)+
    diag(c(raw$Gamma.Y0.r[1:2]+t(raw$Gamma.Y1.r[,1:2,drop=FALSE])%*%zb),2)
  innovation<-rbind(cbind(qy,theta%*%bz),cbind(bz%*%t(theta),bz))
  F<-rbind(cbind(raw$Phi.Y.r[1:2,1:2,drop=FALSE],theta%*%pz),
    cbind(matrix(0,q,2),pz))
  d<-q+2L
  V<-matrix(solve(diag(d*d)-kronecker(F,F),c(innovation)),d,d)
  maxlag<-max(vapply(design,function(x)max(x$lags),integer(1)))
  C<-array(0,c(2,2,maxlag+2L));K<-V
  for(h in 0:(maxlag+1L)) {C[,,h+1L]<-K[1:2,1:2];K<-F%*%K}
  b<-long$b;A<-matrix(0,2,2)
  for(j in 1:2) {
    s<-design[[j]];load<-raw$delta.c[1:2,j]
    autocov<-vapply(s$lags,function(h)
      c(crossprod(load,(2*C[,,h+1L]-C[,,h+2L]-C[,,h])%*%load)),numeric(1))
    b[j]<-b[j]-sum(s$weight*autocov)
    for(k in 1:2) {
      rho<-raw$Phi.Y.r[k+2L,k+2L];a<-1-rho
      trend<-raw$delta.t[k+2L,j];cycle<-raw$delta.c[k+2L,j]
      R<-sum(s$weight*rho^(s$lags-1L))
      # Stable near rho=1: avoid subtracting two almost equal O(1) terms.
      mean_correction<-sum(s$weight*(-expm1(s$lags*log(rho))))
      A[j,k]<-trend^2*mean_correction+cycle*(trend+cycle)*(2*a+a^2*R)
    }
  }
  list(A=A,b=c(b),rcond=rcond(A),stationary=long,design=design)
}

decode_deflator_sample_variances <- function(u,template,E,free,n,m,q,r,nbr.horizon.max,
    var.type,all_mat,target,observation_variance,kurtosis_target,design) {
  if(length(kurtosis_target)!=1L||!is.finite(kurtosis_target)||kurtosis_target<=3)
    stop("This experiment retains only the stationary inflation kurtosis restriction.")
  amplitudes<-unname(u[c("Amplitude.z1","Amplitude.z2")])
  if(any(!is.finite(amplitudes))||any(amplitudes<=0))stop("Invalid inflation amplitudes.")
  natural<-u;names(natural)[match(c("Amplitude.z1","Amplitude.z2"),names(natural))]<-c("nu1","nu2")
  template[names(natural)]<-natural;template["Theta1"]<-1
  ee<-E;ee[free,1]<-unname(template)
  raw<-Retrieve.initial.par.trend.cycle.model(ee,n,m,q,r,nbr.horizon.max)
  raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
  system<-deflator_sample_variance_system(raw,observation_variance,design)
  if(!is.finite(system$rcond)||system$rcond<1e-12)stop("Singular expected-sample variance mapping.")
  variances<-c(solve(system$A,c(target)-system$b))
  if(any(!is.finite(variances))||any(variances<=0))stop("Nonpositive implied factor variances.")
  slots<-stationary_coordinate_slots(rownames(E)[free])
  coordinates<-data.frame(factor=3:4,variance=variances,share=c(template[slots[3:4]]))
  raw<-decode_persistent_stationary(raw,coordinates)
  stationary_variance<-c(system$stationary$A%*%variances+system$stationary$b)
  reference<-quarterly_fourth_contributions(raw)
  unit_fourth<-sum(reference[1,1:2]);remaining<-sum(reference[1,3:5])
  theta_squared<-((kurtosis_target-3)*stationary_variance[1]^2-remaining)/unit_fourth
  if(!is.finite(theta_squared)||theta_squared<=0||unit_fourth<=0)
    stop("No positive inflation-kurtosis solution with expected-sample variance targets.")
  raw$Theta[1,1:2]<-c(1,-1)*sqrt(theta_squared);raw$nu[1:2]<-amplitudes/theta_squared
  contributions<-reference;contributions[,1:2]<-reference[,1:2]*theta_squared
  implied<-3+rowSums(contributions)/stationary_variance^2
  stopifnot(abs(implied[1]-kurtosis_target)<1e-8)
  model<-make.parameters.model(raw,var.type,all_mat)
  model$empirical_variance_constraint<-list(mode="expected_sample",target=target,
    observation_variance=observation_variance,coordinates=coordinates,mapping=system,
    expected_sample_variance=c(system$A%*%variances+system$b),stationary_variance=stationary_variance)
  model$empirical_kurtosis_constraint<-list(target=kurtosis_target,
    variance_basis="stationary_observed",inflation_amplitudes=amplitudes,theta_squared=theta_squared,
    fourth_contributions=contributions,implied_kurtosis=implied,unit_fourth=unit_fourth,remaining_fourth=remaining)
  model
}

# Independent full-state covariance calculation; not used by the algebraic
# decoder or inside optimization. Includes fixed iid measurement variances.
deflator_expected_sample_variances <- function(model,observation_variance,design) {
  V<-unc.moments.X(model)$X.mom.2
  L<-rbind(model$delta.q,matrix(0,model$q,2L))
  maxlag<-max(vapply(design,function(x)max(x$lags),integer(1)))
  gamma<-matrix(0,maxlag+1L,2);K<-V
  for(h in 0:maxlag) {
    gamma[h+1L,]<-diag(t(L)%*%K%*%L);K<-model$Phi.X%*%K
  }
  vapply(1:2,function(j)gamma[1,j]+observation_variance[j]-
    sum(design[[j]]$weight*gamma[design[[j]]$lags+1L,j]),numeric(1))
}
