# A first diagnostic extension, without changing the saved estimation modes.
# Two shares reuse the mean-normalized average of z1--z4 in the Gaussian
# innovation variances of Y3/Y4. Theta retains its original upper two pairs.
source("code/R/US/deflator_no_z5.R")

load_variance_reuse_cumulants <- function(ctx) {
  Rcpp::sourceCpp("code/R/US/variance_reuse_cumulants.cpp",
    cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=ctx)
  invisible(ctx)
}

variance_reuse_cumulants <- function(ctx,raw) {
  stopifnot(all(c(raw$mu)==1),all(raw$Theta[3:4,]==0),
    all(raw$Theta[1,3:4]==0),all(raw$Theta[2,1:2]==0),
    all(raw$Gamma.Y1.r[,1:2]==0),all(raw$delta.t[1:2,]==0),
    all(raw$phi==diag(diag(raw$phi))),all(raw$Phi.Y.r==diag(diag(raw$Phi.Y.r))))
  out<-ctx$variance_reuse_quarterly_cpp(diag(raw$Phi.Y.r),diag(raw$phi),
    raw$Theta[1:4,1:4,drop=FALSE],raw$Gamma.Y1.r,raw$delta.t,raw$delta.c)
  lapply(out,function(x)sweep(x,2,c(raw$nu),"*"))
}

make_variance_reuse_model <- function(ctx,base_model,amplitudes,shares=c(0,0)) {
  stopifnot(base_model$q==4L,length(shares)==2L,all(is.finite(shares)),
    all(shares>=0),all(shares<=1),all(base_model$Gamma.Y1.r==0),
    all(base_model$Theta[3:4,]==0))
  raw<-ctx$Model.to.model(base_model)
  variance_reuse_raw_model(ctx,raw,amplitudes,shares)
}

variance_reuse_raw_model <- function(ctx,raw,amplitudes,shares) {
  stopifnot(length(raw$nu)==4L,length(shares)==2L,all(is.finite(shares)),
    all(shares>=0),all(shares<=1))
  q<-c(raw$Gamma.Y0.r)[3:4]
  raw$Theta[1,1:2]<-c(1,-1);raw$nu[1:2]<-amplitudes
  raw$Gamma.Y0.r[3:4]<-q*(1-shares)
  set_gamma<-function(raw) {
    means<-c(raw$nu)/(1-diag(raw$phi))
    raw$Gamma.Y1.r[,3:4]<-outer(1/(4*means),q*shares)
    raw
  }
  raw<-set_gamma(raw)
  unit<-variance_reuse_cumulants(ctx,raw)$fourth
  target<-(ctx$reference$kurtosis_target-3)*ctx$reference$target[1]^2
  theta_squared<-(target-sum(unit[1,3:4]))/sum(unit[1,1:2])
  if(!is.finite(theta_squared)||theta_squared<=0)stop("No positive inflation-kurtosis solution.")
  raw$Theta[1,1:2]<-c(1,-1)*sqrt(theta_squared)
  raw$nu[1:2]<-amplitudes/theta_squared
  raw<-set_gamma(raw)
  # The disconnected fifth slot is only for existing cached tensor assembly.
  padded<-raw;padded$Theta<-cbind(raw$Theta,0)
  padded$Gamma.Y1.r<-rbind(raw$Gamma.Y1.r,0)
  padded$nu<-matrix(c(raw$nu,1),5,1);padded$mu<-matrix(1,5,1)
  padded$phi<-matrix(0,5,5);padded$phi[1:4,1:4]<-raw$phi
  m<-prune_disconnected_z5(ctx$make.parameters.model(padded,"infl.gdp",ctx$all_mat))
  for(sigma in names(ctx$calendar_data$noise))m[[sigma]]<-ctx$calendar_data$noise[[sigma]][5:8,,,drop=FALSE]
  m$horizon_config<-ctx$horizon_config;m$volatility_mode<-"variance_reuse"
  m$variance_reuse<-list(shares=setNames(shares,c("Y3","Y4")),weights=rep(.25,4),
    average_innovation_variance=q,theta_squared=theta_squared,
    normalization="V_t = sum_j z_j,t/E[z_j,t] / 4")
  m
}

variance_reuse_share_names <- function()c("VolShare.Y3","VolShare.Y4")

install_deflator_variance_reuse <- function(ctx,prototype) {
  install_deflator_no_z5(ctx,prototype)
  base_names<-setdiff(names(prototype),no_z5_removed_parameters())
  extra<-variance_reuse_share_names();all_names<-c(base_names,extra)
  base_map<-ctx$parameter_map(base_names)
  ctx$parameter_map<-function(parameter_names) {
    stopifnot(identical(parameter_names,all_names))
    list(table=rbind(base_map$table,data.frame(parameter=extra,transform="identity; bounds [0,1]",multiplier=1,inverse="eta")),
      to_primitive=function(u) {
        stopifnot(identical(names(u),all_names));c(base_map$to_primitive(u[base_names]),u[extra])
      },to_natural=function(eta) {
        stopifnot(identical(names(eta),all_names));c(base_map$to_natural(eta[base_names]),eta[extra])
      })
  }
  old_guard<-ctx$coordinate_guard
  ctx$coordinate_guard<-function(eta) {
    point<-eta;point[extra]<-0;out<-old_guard(point);out$gradient[extra]<-0;out
  }
  load_variance_reuse_cumulants(ctx)
  ref<-ctx$reference
  ctx$make_model<-function(u) {
    stopifnot(identical(names(u),all_names),all(is.finite(u)),
      abs(u["Phi.Y.r16"]-ctx$fixed_parameters[[1]])<1e-14,
      u["Phi.Y.r11"]<=u["Phi.Y.r16"]+1e-12,
      all(u[extra]>=0),all(u[extra]<=1))
    u[names(ctx$fixed_parameters)]<-ctx$fixed_parameters
    natural<-u[base_names]
    names(natural)[match(c("Amplitude.z1","Amplitude.z2"),names(natural))]<-c("nu1","nu2")
    template<-ref$template;template[names(natural)]<-natural;template["Theta1"]<-1
    ee<-ref$E;ee[ref$free,1]<-unname(template)
    raw<-ctx$Retrieve.initial.par.trend.cycle.model(ee,ctx$saved$n,ctx$saved$m,5L,ctx$saved$r,5L)
    raw$Theta[1,1:2]<-c(1,-1);raw$Theta[2,4]<- -raw$Theta[2,3]
    raw$Theta[,5]<-0;raw$Gamma.Y1.r[,]<-0
    raw$nu[5]<-1;raw$mu[5]<-1;raw$phi[5,]<-0;raw$phi[,5]<-0
    system<-ctx$quarterly_variance_system(raw,ref$observation_variance)
    if(!is.finite(system$rcond)||system$rcond<1e-12)stop("Singular variance mapping.")
    variance<-c(solve(system$A,c(ref$target)-system$b))
    if(any(!is.finite(variance))||any(variance<=0))stop("Nonpositive implied innovation variances.")
    rho<-diag(raw$Phi.Y.r)[3:4]
    raw$Gamma.Y0.r[3:4]<-variance*(1-rho)*(1+rho)
    raw$Theta<-raw$Theta[,1:4,drop=FALSE];raw$Gamma.Y1.r<-raw$Gamma.Y1.r[1:4,,drop=FALSE]
    raw$nu<-raw$nu[1:4,,drop=FALSE];raw$mu<-raw$mu[1:4,,drop=FALSE];raw$phi<-raw$phi[1:4,1:4,drop=FALSE]
    m<-variance_reuse_raw_model(ctx,raw,u[c("Amplitude.z1","Amplitude.z2")],c(u[extra]))
    m$empirical_variance_constraint<-list(target=ref$target,observation_variance=ref$observation_variance,
      mapping=system)
    m$empirical_kurtosis_constraint<-list(target=ref$kurtosis_target,
      theta_squared=m$variance_reuse$theta_squared)
    m
  }
  ctx$quarterly_fourth_contributions<-function(raw)variance_reuse_cumulants(ctx,raw)$fourth
  ctx$volatility_mode<-"variance_reuse"
  ctx$criterion_spec$volatility_mode<-"variance_reuse"
  ctx$criterion_spec$theta_restriction<-"original two opposite upper pairs; zero lower rows"
  ctx$criterion_spec$persistent_innovations<-"two bounded variance shares reuse mean-normalized z1-z4"
  invisible(ctx)
}
