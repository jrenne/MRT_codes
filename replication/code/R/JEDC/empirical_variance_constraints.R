# Exact restrictions on the variances of observed quarterly inflation/growth.
# Requires stationary_parameterization.R and the existing model helpers.
empirical_quarterly_variances <- function(observables) {
  yy<-as.matrix(observables[,c('US.infl','US.growth'),drop=FALSE])
  if(any(colSums(is.finite(yy))<2L)||any(is.infinite(yy)))
    stop('Invalid quarterly observations for variance targets.')
  # Use each series' observed estimation sample, as in the reported empirical
  # variances. GDP is missing at the final inflation observation.
  stats::setNames(apply(yy,2,var,na.rm=TRUE),c('Inflation qoq','GDP growth qoq'))
}

quarterly_observation_variances <- function(model) {
  kf<-model$KF.load.final
  indices<-match(c('US.infl','US.growth'),colnames(kf$Y))
  sd<-as.matrix(kf$all.parameters$delta)[,indices,drop=FALSE]
  if(any(!is.finite(sd))||any(apply(sd,2,function(x)diff(range(x)))>1e-14))
    stop('The trial requires constant quarterly observation-error variances.')
  stats::setNames(sd[1,]^2,c('Inflation qoq','GDP growth qoq'))
}

quarterly_variance_system <- function(raw,observation_variance) {
  stopifnot(length(observation_variance)==2L,all(is.finite(observation_variance)),
            all(observation_variance>=0))
  check_persistent_structure(raw)
  if(any(abs(raw$delta.t[1:2,])>1e-14)||
     any(abs(raw$Phi.Y.r[1:2,3:4])>1e-14))
    stop('The variance elimination requires autonomous cyclical factors with zero trend loadings.')
  q<-length(raw$nu);theta<-raw$Theta[1:2,,drop=FALSE]
  pz<-(c(raw$mu)%o%rep(1,q))*t(raw$phi)
  if(max(Mod(eigen(pz,only.values=TRUE)$values))>=1||
     max(Mod(eigen(raw$Phi.Y.r,only.values=TRUE)$values))>=1)
    stop('Nonstationary parameters.')
  zb<-stationary_z_mean(raw)
  if(any(!is.finite(zb))||any(zb<=0))stop('Invalid volatility means.')
  # Small autonomous (Y1,Y2,z) covariance system, independent in covariance
  # of Y3,Y4. This gives the contribution b without a second full model build.
  g0<-c(raw$mu)^2*c(raw$nu)
  g1<-2*t((c(raw$mu)^2%o%rep(1,q))*t(raw$phi))
  bz<-diag(c(g0+t(g1)%*%zb),q)
  qy<-theta%*%bz%*%t(theta)+
    diag(c(raw$Gamma.Y0.r[1:2]+t(raw$Gamma.Y1.r[,1:2,drop=FALSE])%*%zb),2)
  innovation<-rbind(cbind(qy,theta%*%bz),cbind(bz%*%t(theta),bz))
  transition<-rbind(cbind(raw$Phi.Y.r[1:2,1:2,drop=FALSE],theta%*%pz),
                    cbind(matrix(0,q,2),pz))
  d<-q+2L
  vv<-matrix(solve(diag(d*d)-kronecker(transition,transition),c(innovation)),d,d)
  lag_cov<-(transition%*%vv)[1:2,1:2,drop=FALSE]
  diff_cov<-2*vv[1:2,1:2,drop=FALSE]-lag_cov-t(lag_cov)
  cyc_load<-raw$delta.c[1:2,,drop=FALSE]
  b<-diag(t(cyc_load)%*%diff_cov%*%cyc_load)+c(observation_variance)
  rho<-diag(raw$Phi.Y.r)[3:4]
  a<-t(vapply(1:2,function(k)
    raw$delta.t[3:4,k]^2+2*(1-rho)*raw$delta.c[3:4,k]*
      (raw$delta.t[3:4,k]+raw$delta.c[3:4,k]),numeric(2)))
  list(A=a,b=c(b),rcond=rcond(a))
}

impose_quarterly_variances <- function(raw,target,shares,observation_variance,
                                      allow_boundary=FALSE) {
  system<-quarterly_variance_system(raw,observation_variance)
  if(!is.finite(system$rcond)||system$rcond<1e-12)
    stop('Singular observable-variance mapping.')
  v<-c(solve(system$A,c(target)-system$b))
  if(any(!is.finite(v))||any(v<=0))stop('Nonpositive implied factor variance.')
  coords<-data.frame(factor=3:4,variance=v,share=c(shares))
  model<-decode_persistent_stationary(raw,coords,allow_boundary=allow_boundary)
  list(raw=model,coordinates=coords,system=system)
}

decode_empirical_variance_free <- function(u,template,E,free,n,m,q,r,
                                           nbr.horizon.max,var.type,all_mat,target,observation_variance) {
  template[names(u)]<-u
  raw_names<-rownames(E)[free]
  slots<-stationary_coordinate_slots(raw_names)
  ee<-E;ee[free,1]<-unname(template)
  raw<-Retrieve.initial.par.trend.cycle.model(ee,n,m,q,r,nbr.horizon.max)
  raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
  constrained<-impose_quarterly_variances(raw,target,template[slots[3:4]],observation_variance)
  model<-make.parameters.model(constrained$raw,var.type,all_mat)
  model$empirical_variance_constraint<-list(target=target,observation_variance=observation_variance,
    coordinates=constrained$coordinates,mapping=constrained$system)
  model
}

# Persistences are effective transition coefficients, including mu for z.
# No upper ceiling such as .99 or .999999: logit coordinates map to (0,1).
empirical_variance_transforms <- function(u,E,free,raw) {
  slots<-stationary_coordinate_slots(rownames(E)[free])
  all_names<-rownames(E)[free];tr<-E[free,3]
  names(tr)<-all_names
  all_names[slots]<-c('Var.Y3','Var.Y4','Share.Y3','Share.Y4')
  names(tr)<-all_names;tr[slots[3:4]]<-1
  # Three-moment coordinates replace the two inflation gamma shapes by
  # positive variance amplitudes, eliminating Theta1 through kurtosis.
  tr[c('Amplitude.z1','Amplitude.z2')]<-2
  type<-tr[names(u)];multiplier<-rep(1,length(u));names(multiplier)<-names(u)
  for(i in which(grepl('^phi[0-9]+$',names(u)))) {
    j<-as.integer(sub('phi','',names(u)[i]));row<-((j-1L)%%length(raw$mu))+1L
    multiplier[i]<-raw$mu[row]
  }
  encode<-function(v){
    z<-v
    for(i in seq_along(z)) {
      if(type[i]%in%c(1,4))z[i]<-qlogis(v[i]*multiplier[i])
      else if(type[i]==2)z[i]<-log(v[i])
      else if(type[i]==3)z[i]<-log(-v[i])
    }
    z
  }
  decode<-function(z){
    v<-z
    for(i in seq_along(v)) {
      if(type[i]%in%c(1,4))v[i]<-plogis(z[i])/multiplier[i]
      else if(type[i]==2)v[i]<-exp(z[i])
      else if(type[i]==3)v[i]<- -exp(z[i])
    }
    if(any(!is.finite(v))||any(v[type%in%c(1,4)]*multiplier[type%in%c(1,4)]>=1)||
       any(v[type%in%c(1,4)]<=0))stop('Invalid transformed parameters.')
    names(v)<-names(u);v
  }
  list(encode=encode,decode=decode,type=type,multiplier=multiplier)
}
