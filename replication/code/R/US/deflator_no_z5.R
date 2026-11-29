# Exact nested restriction: remove the common volatility of Y3/Y4, replacing
# their innovation variances by constants calibrated to the same two targets.
no_z5_removed_parameters <- function()c("Share.Y3","Share.Y4","nu5","phi25")

prune_disconnected_z5 <- function(model) {
  stopifnot(model$q==5L,all(model$Theta[,5]==0),all(model$Gamma.Y1[5,]==0),
    all(model$phi[5,-5]==0),all(model$phi[-5,5]==0))
  d<-model$n+5L;keep<-seq_len(d-1L)
  index2<-c(array(seq_len(d^2),c(d,d))[keep,keep])
  index3<-c(array(seq_len(d^3),c(d,d,d))[keep,keep,keep])
  for(name in c("nu","mu","mu.z","Gamma.z0"))model[[name]]<-as.matrix(model[[name]])[1:4,,drop=FALSE]
  for(name in c("phi","Phi.z","Gamma.z1"))model[[name]]<-model[[name]][1:4,1:4,drop=FALSE]
  model$Theta<-model$Theta[,1:4,drop=FALSE]
  model$Gamma.Y1.r<-model$Gamma.Y1.r[1:4,,drop=FALSE]
  model$Gamma.Y1<-model$Gamma.Y1[1:4,,drop=FALSE]
  model$mu.X<-model$mu.X[keep,,drop=FALSE]
  model$Phi.X<-model$Phi.X[keep,keep,drop=FALSE]
  model$Lambda.0<-model$Lambda.0[index2,,drop=FALSE]
  model$Lambda.1<-model$Lambda.1[index2,keep,drop=FALSE]
  model$M.0<-model$M.0[index3,,drop=FALSE]
  model$M.1<-model$M.1[index3,keep,drop=FALSE]
  model$q<-4L;model$volatility_mode<-"no_z5"
  model
}

install_deflator_no_z5 <- function(ctx,prototype,y3_normalization="gdp_cycle") {
  stopifnot(ctx$moment_mode=="three",ctx$variance_mode=="stationary",ctx$filter_mode=="historical")
  y3_normalization<-match.arg(y3_normalization,c("gdp_cycle","inflation_cycle"))
  if(y3_normalization=="inflation_cycle")stopifnot(ctx$loading_sign_mode=="unrestricted")
  removed<-no_z5_removed_parameters();full_names<-names(prototype)
  legacy_names<-setdiff(full_names,removed);reduced_names<-legacy_names
  if(y3_normalization=="inflation_cycle")reduced_names[reduced_names=="delta.c3"]<-"delta.c7"
  full_map<-parameter_transforms(full_names,ctx$saved$mu,ctx$loading_sign_mode)
  anchor<-prototype;anchor[c("Share.Y3","Share.Y4")]<-.5
  anchor_eta<-full_map$to_primitive(anchor)
  ctx$parameter_map<-function(parameter_names) {
    stopifnot(identical(parameter_names,reduced_names))
    table<-full_map$table[match(legacy_names,full_map$table$parameter),]
    table$parameter<-reduced_names
    list(table=table,
      to_primitive=function(u) {
        stopifnot(identical(names(u),reduced_names))
        full<-anchor;full[legacy_names]<-unname(u)
        setNames(full_map$to_primitive(full)[legacy_names],reduced_names)
      },to_natural=function(eta) {
        stopifnot(identical(names(eta),reduced_names))
        full<-anchor_eta;full[legacy_names]<-unname(eta)
        setNames(full_map$to_natural(full)[legacy_names],reduced_names)
      })
  }
  ref<-ctx$reference;old_fourth<-ctx$quarterly_fourth_contributions
  build_full<-function(u,dummy_nu=1,dummy_mu=1,dummy_phi=0) {
    stopifnot(identical(names(u),reduced_names),all(is.finite(u)),
      abs(u["Phi.Y.r16"]-ctx$fixed_parameters[[1]])<1e-14,
      u["Phi.Y.r11"]<=u["Phi.Y.r16"]+1e-12)
    natural<-u
    if(y3_normalization=="inflation_cycle")natural<-natural[names(natural)!="delta.c7"]
    names(natural)[match(c("Amplitude.z1","Amplitude.z2"),names(natural))]<-c("nu1","nu2")
    template<-ref$template;template[names(natural)]<-natural;template["Theta1"]<-1
    ee<-ref$E;ee[ref$free,1]<-unname(template)
    raw<-ctx$Retrieve.initial.par.trend.cycle.model(ee,ctx$saved$n,ctx$saved$m,5L,ctx$saved$r,5L)
    if(y3_normalization=="inflation_cycle") {
      raw$delta.c[3,1]<-1
      raw$delta.c[3,2]<-unname(u["delta.c7"])
    }
    raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
    raw$Theta[,5]<-0;raw$Gamma.Y1.r[,]<-0
    # The fifth slot exists only while assembling the precomputed cumulant
    # tensors; it is independent, disconnected, and is then actually removed.
    raw$nu[5]<-dummy_nu;raw$mu[5]<-dummy_mu;raw$phi[5,]<-0;raw$phi[,5]<-0;raw$phi[5,5]<-dummy_phi
    system<-ctx$quarterly_variance_system(raw,ref$observation_variance)
    if(!is.finite(system$rcond)||system$rcond<1e-12)stop("Singular variance mapping.")
    variance<-c(solve(system$A,c(ref$target)-system$b))
    if(any(!is.finite(variance))||any(variance<=0))stop("Inadmissible constant innovation variances.")
    rho<-diag(raw$Phi.Y.r)[3:4]
    raw$Gamma.Y0.r[3:4]<-variance*(1-rho)*(1+rho)
    fourth<-old_fourth(raw)
    theta2<-((ref$kurtosis_target-3)*ref$target[1]^2-sum(fourth[1,3:5]))/sum(fourth[1,1:2])
    if(!is.finite(theta2)||theta2<=0)stop("Infeasible inflation kurtosis equality.")
    raw$Theta[1,1:2]<-c(1,-1)*sqrt(theta2)
    raw$nu[1:2]<-c(u[c("Amplitude.z1","Amplitude.z2")])/theta2
    model<-ctx$make.parameters.model(raw,"infl.gdp",ctx$all_mat)
    model$empirical_variance_constraint<-list(target=ref$target,observation_variance=ref$observation_variance,
      coordinates=data.frame(factor=3:4,variance=variance,share=0),mapping=system)
    model$empirical_kurtosis_constraint<-list(target=ref$kurtosis_target,theta_squared=theta2)
    for(sigma in names(ctx$calendar_data$noise))model[[sigma]]<-ctx$calendar_data$noise[[sigma]][5:8,,,drop=FALSE]
    model$horizon_config<-ctx$horizon_config
    model
  }
  ctx$make_model_padded_no_z5<-build_full
  ctx$make_model<-function(u)prune_disconnected_z5(build_full(u))
  ctx$quarterly_fourth_contributions<-function(raw) {
    if(length(raw$nu)==5L)return(old_fourth(raw))
    stopifnot(length(raw$nu)==4L,all(raw$Gamma.Y1.r==0))
    out<-ctx$quarterly_fourth_contributions_cpp(diag(raw$Phi.Y.r),cbind(raw$Theta,0),
      raw$delta.t,raw$delta.c,matrix(0,5,4),c(c(raw$nu),1),c(c(raw$mu),1),
      c(c(raw$mu)*diag(raw$phi),0))[,1:4,drop=FALSE]
    dimnames(out)<-list(c("Inflation qoq","GDP growth qoq"),paste0("z",1:4));out
  }
  ctx$volatility_mode<-"no_z5";ctx$q<-4L
  ctx$criterion_spec$volatility_mode<-"no_z5"
  ctx$criterion_spec$persistent_innovations<-"constant Gaussian variances; no common-volatility driver"
  ctx$y3_normalization<-y3_normalization
  ctx$criterion_spec$y3_normalization<-y3_normalization
  invisible(ctx)
}
