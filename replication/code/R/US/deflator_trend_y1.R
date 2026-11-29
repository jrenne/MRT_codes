# One signed extra coefficient delta.t1: Y1 enters price-trend increments.
# Original Theta and all state dynamics are retained, with four z only.
install_deflator_trend_y1 <- function(ctx,prototype,y3_normalization="inflation_cycle") {
  source("code/R/US/deflator_shared_z4.R",local=TRUE)
  source("code/R/US/deflator_no_z5.R",local=TRUE)
  stopifnot(y3_normalization=="inflation_cycle",ctx$loading_sign_mode=="unrestricted")
  install_deflator_no_z5(ctx,prototype,y3_normalization)
  base_names<-setdiff(names(prototype),no_z5_removed_parameters())
  base_names[base_names=="delta.c3"]<-"delta.c7"
  extra<-"delta.t1";all_names<-c(base_names,extra);base_map<-ctx$parameter_map(base_names)
  ctx$parameter_map<-function(parameter_names) {
    stopifnot(identical(parameter_names,all_names))
    list(table=rbind(base_map$table,data.frame(parameter=extra,transform="identity",multiplier=1,inverse="eta")),
      to_primitive=function(u) {
        stopifnot(identical(names(u),all_names));c(base_map$to_primitive(u[base_names]),u[extra])
      },to_natural=function(eta) {
        stopifnot(identical(names(eta),all_names));c(base_map$to_natural(eta[base_names]),eta[extra])
      })
  }
  old_guard<-ctx$coordinate_guard
  ctx$coordinate_guard<-function(eta) {
    at<-eta;at[extra]<-0;g<-old_guard(at);g$gradient[extra]<-0;g
  }
  Rcpp::sourceCpp("code/R/US/trend_y1_gamma_cumulants.cpp",cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=ctx)
  fourth<-function(raw) {
    stopifnot(all(raw$Gamma.Y1.r==0),all(c(raw$mu)[1:4]==1),
      all(raw$Theta[3:4,]==0),all(raw$delta.t[1:2,][-1]==0))
    out<-sweep(ctx$trend_y1_gamma_cumulants_cpp(diag(raw$Phi.Y.r),diag(raw$phi)[1:4],
      raw$Theta[1:4,1:4,drop=FALSE],raw$delta.t,raw$delta.c,4L),2,c(raw$nu)[1:4],"*")
    if(any(!is.finite(out))||any(out< -1e-8))stop("Invalid fourth cumulants")
    dimnames(out)<-list(c("Inflation qoq","GDP growth qoq"),paste0("z",1:4));out
  }
  ref<-ctx$reference
  ctx$make_model<-function(u) {
    stopifnot(identical(names(u),all_names),all(is.finite(u)),
      abs(u["Phi.Y.r16"]-ctx$fixed_parameters[[1]])<1e-14,
      u["Phi.Y.r11"]<=ctx$fixed_parameters[[1]]+1e-12)
    u["Phi.Y.r16"]<-ctx$fixed_parameters[[1]]
    natural<-u[setdiff(base_names,"delta.c7")]
    names(natural)[match(c("Amplitude.z1","Amplitude.z2"),names(natural))]<-c("nu1","nu2")
    template<-ref$template;template[names(natural)]<-natural;template["Theta1"]<-1
    ee<-ref$E;ee[ref$free,1]<-unname(template)
    raw<-ctx$Retrieve.initial.par.trend.cycle.model(ee,ctx$saved$n,ctx$saved$m,5L,ctx$saved$r,5L)
    raw$delta.c[3,1]<-1;raw$delta.c[3,2]<-unname(u["delta.c7"])
    raw$delta.t[1,1]<-unname(u[extra])
    raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
    raw$Theta[3:4,]<-0;raw$Theta[,5]<-0;raw$Gamma.Y1.r[,]<-0
    raw$nu[5]<-1;raw$mu[5]<-1;raw$phi[5,]<-0;raw$phi[,5]<-0
    system<-shared_z4_variance_system(raw,ref$observation_variance)
    if(!is.finite(system$rcond)||system$rcond<1e-12)stop("Singular variance mapping")
    variance<-c(solve(system$A,c(ref$target)-system$b))
    if(any(!is.finite(variance))||any(variance<=0))stop("Nonpositive Gaussian innovation variance")
    rho<-diag(raw$Phi.Y.r)[3:4];raw$Gamma.Y0.r[3:4]<-variance*(1-rho)*(1+rho)
    k4<-fourth(raw)
    theta2<-((ref$kurtosis_target-3)*ref$target[1]^2-sum(k4[1,3:4]))/sum(k4[1,1:2])
    if(!is.finite(theta2)||theta2<=0)stop("Infeasible inflation kurtosis equality")
    raw$Theta[1,1:2]<-c(1,-1)*sqrt(theta2)
    raw$nu[1:2]<-c(u[c("Amplitude.z1","Amplitude.z2")])/theta2
    model<-prune_disconnected_z5(ctx$make.parameters.model(raw,"infl.gdp",ctx$all_mat))
    model$volatility_mode<-"trend_y1"
    model$empirical_variance_constraint<-list(target=ref$target,observation_variance=ref$observation_variance,
      coordinates=data.frame(factor=3:4,variance=variance),mapping=system)
    model$empirical_kurtosis_constraint<-list(target=ref$kurtosis_target,theta_squared=theta2)
    for(sigma in names(ctx$calendar_data$noise))model[[sigma]]<-ctx$calendar_data$noise[[sigma]][5:8,,,drop=FALSE]
    model$horizon_config<-ctx$horizon_config;model
  }
  ctx$quarterly_fourth_contributions<-fourth
  ctx$volatility_mode<-"trend_y1";ctx$criterion_spec$volatility_mode<-"trend_y1"
  ctx$criterion_spec$trend_restriction<-"Only delta.t[1,1] additionally free; original Theta retained"
  invisible(ctx)
}
