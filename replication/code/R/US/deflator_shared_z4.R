# Four additional unrestricted relative loadings; z5 is absent. Each gamma
# pair enters a persistent factor with equal and opposite coefficients.
shared_z4_names <- function()c("b31","b32","b41","b42")

shared_z4_variance_system <- function(raw,observation_variance) {
  r<-diag(raw$Phi.Y.r);p<-diag(raw$phi)[1:4];nu<-c(raw$nu)[1:4]
  theta<-raw$Theta[1:4,1:4,drop=FALSE]
  vz<-nu/(1-p)^2
  cross<-sweep(theta,2,vz,"*")/(1-outer(r,p))
  g<-cross%*%diag(p)%*%t(theta)
  noise<-c(raw$Gamma.Y0.r);noise[3:4]<-0
  V<-(sweep(theta,2,vz,"*")%*%t(theta)+sweep(g,1,r,"*")+
    sweep(t(g),2,r,"*")+diag(noise))/(1-outer(r,r))
  lag<-diag(r)%*%V+theta%*%diag(p)%*%t(cross)
  W<-raw$delta.t+raw$delta.c;C<-raw$delta.c
  b<-diag(t(W)%*%V%*%W+t(C)%*%V%*%C-t(W)%*%lag%*%C-t(C)%*%t(lag)%*%W)+observation_variance
  rr<-r[3:4]
  A<-t(vapply(1:2,function(j)raw$delta.t[3:4,j]^2+
    2*(1-rr)*raw$delta.c[3:4,j]*(raw$delta.t[3:4,j]+raw$delta.c[3:4,j]),numeric(2)))
  list(A=A,b=c(b),rcond=rcond(A),gamma_base_covariance=V)
}

install_deflator_shared_z4 <- function(ctx,prototype) {
  source("code/R/US/deflator_no_z5.R",local=TRUE)
  install_deflator_no_z5(ctx,prototype)
  base_names<-setdiff(names(prototype),no_z5_removed_parameters())
  extra<-shared_z4_names();all_names<-c(base_names,extra)
  base_map<-ctx$parameter_map(base_names)
  ctx$parameter_map<-function(parameter_names) {
    stopifnot(identical(parameter_names,all_names))
    list(table=rbind(base_map$table,data.frame(parameter=extra,transform="identity",multiplier=1,inverse="eta")),
      to_primitive=function(u) {
        stopifnot(identical(names(u),all_names));c(base_map$to_primitive(u[base_names]),u[extra])
      },to_natural=function(eta) {
        stopifnot(identical(names(eta),all_names));c(base_map$to_natural(eta[base_names]),eta[extra])
      })
  }
  original_guard<-ctx$coordinate_guard
  ctx$coordinate_guard<-function(eta) {
    point<-eta;point[extra]<-0
    out<-original_guard(point);out$gradient[extra]<-0;out
  }
  Rcpp::sourceCpp("code/R/US/shared_gamma_cumulants.cpp",cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=ctx)
  fourth<-function(raw) {
    stopifnot(all(raw$Gamma.Y1.r==0),all(c(raw$mu)[1:4]==1),all(raw$delta.t[1:2,]==0))
    unit<-ctx$shared_gamma_quarterly_cumulants_cpp(diag(raw$Phi.Y.r),diag(raw$phi)[1:4],
      raw$Theta[1:4,1:4,drop=FALSE],raw$delta.t,raw$delta.c)$fourth
    out<-sweep(unit,2,c(raw$nu)[1:4],"*")
    if(any(!is.finite(out))||any(out< -1e-8))stop("Invalid shared-gamma fourth cumulants.")
    dimnames(out)<-list(c("Inflation qoq","GDP growth qoq"),paste0("z",1:4));out
  }
  ref<-ctx$reference
  build<-function(u) {
    stopifnot(identical(names(u),all_names),all(is.finite(u)),
      abs(u["Phi.Y.r16"]-ctx$fixed_parameters[[1]])<1e-14,
      u["Phi.Y.r11"]<=u["Phi.Y.r16"]+1e-12)
    u["Phi.Y.r16"]<-ctx$fixed_parameters[[1]]
    natural<-u[base_names]
    names(natural)[match(c("Amplitude.z1","Amplitude.z2"),names(natural))]<-c("nu1","nu2")
    template<-ref$template;template[names(natural)]<-natural;template["Theta1"]<-1
    ee<-ref$E;ee[ref$free,1]<-unname(template)
    raw<-ctx$Retrieve.initial.par.trend.cycle.model(ee,ctx$saved$n,ctx$saved$m,5L,ctx$saved$r,5L)
    raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
    pair_scale<-c(raw$Theta[1,1],raw$Theta[1,1],raw$Theta[2,3],raw$Theta[2,3])
    raw$Theta[3,1:4]<-c(u["b31"],-u["b31"],u["b32"],-u["b32"])*pair_scale
    raw$Theta[4,1:4]<-c(u["b41"],-u["b41"],u["b42"],-u["b42"])*pair_scale
    raw$Theta[,5]<-0;raw$Gamma.Y1.r[,]<-0
    raw$nu[5]<-1;raw$mu[5]<-1;raw$phi[5,]<-0;raw$phi[,5]<-0
    system<-shared_z4_variance_system(raw,ref$observation_variance)
    if(!is.finite(system$rcond)||system$rcond<1e-12)stop("Singular shared-gamma variance mapping.")
    gaussian_variance<-c(solve(system$A,c(ref$target)-system$b))
    if(any(!is.finite(gaussian_variance))||any(gaussian_variance<=0))stop("Nonpositive implied Gaussian variance.")
    rho<-diag(raw$Phi.Y.r)[3:4]
    raw$Gamma.Y0.r[3:4]<-gaussian_variance*(1-rho)*(1+rho)
    contributions<-fourth(raw)
    # All first-pair Theta loadings scale together by theta1. With amplitudes
    # theta1^2*nu1/2 held fixed, covariance is invariant and fourth cumulants
    # from the first pair scale by theta1^2: the same scalar exact elimination.
    theta2<-((ref$kurtosis_target-3)*ref$target[1]^2-sum(contributions[1,3:4]))/sum(contributions[1,1:2])
    if(!is.finite(theta2)||theta2<=0)stop("Infeasible shared-gamma inflation kurtosis.")
    raw$Theta[,1:2]<-raw$Theta[,1:2,drop=FALSE]*sqrt(theta2)
    raw$nu[1:2]<-c(u[c("Amplitude.z1","Amplitude.z2")])/theta2
    model<-ctx$make.parameters.model(raw,"infl.gdp",ctx$all_mat)
    model$empirical_variance_constraint<-list(target=ref$target,observation_variance=ref$observation_variance,
      coordinates=data.frame(factor=3:4,variance=diag(system$gamma_base_covariance)[3:4]+gaussian_variance,
        gaussian_variance=gaussian_variance),mapping=system)
    model$empirical_kurtosis_constraint<-list(target=ref$kurtosis_target,theta_squared=theta2)
    for(sigma in names(ctx$calendar_data$noise))model[[sigma]]<-ctx$calendar_data$noise[[sigma]][5:8,,,drop=FALSE]
    model$horizon_config<-ctx$horizon_config
    prune_disconnected_z5(model)
  }
  ctx$make_model<-build;ctx$quarterly_fourth_contributions<-fourth
  ctx$volatility_mode<-"shared_z4"
  ctx$criterion_spec$volatility_mode<-"shared_z4"
  ctx$criterion_spec$theta_restriction<-"paired opposite loadings; four unrestricted relative coefficients"
  ctx$criterion_spec$persistent_innovations<-"shared centered gamma shocks and independent constant Gaussian noise"
  invisible(ctx)
}
