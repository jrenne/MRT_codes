# Adapt the existing C2 kernel to the deflator context and historical API.
# Penalties remain the context's callbacks: unrestricted deltas stay unrestricted.
deflator_positive_part <- function(x,width) {
  stopifnot(length(x)==length(width),all(is.finite(width)),all(width>=0))
  result<-pmax(x,0);inside<-width>0&abs(x)<width
  t<-x[inside]/width[inside]
  result[inside]<-width[inside]*(1+t)^3*(3-t)/16
  result
}

install_deflator_c2 <- function(ctx,width) {
  Rcpp::sourceCpp("code/R/JEDC/estimation/smooth_filter.cpp",
    cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=ctx)
  stopifnot(length(width)==ctx$saved$n+ctx$saved$q,all(is.finite(width)),all(width>=0))
  ctx$smoothing_width<-unname(width)
  ctx$KF_loglik_cycle_cpp<-function(Y,StateSpace,indic_pos_z,cycle_indices) {
    stopifnot(identical(as.integer(cycle_indices),as.integer(ncol(Y)-c(1,0))))
    ctx$KF_smooth_cpp(Y,StateSpace,indic_pos_z,ctx$smoothing_width,FALSE,TRUE)
  }
  ctx$KF_filter_cpp<-function(Y,StateSpace,indic_pos_z) {
    a<-ctx$KF_smooth_cpp(Y,StateSpace,indic_pos_z,ctx$smoothing_width,TRUE,TRUE,TRUE)
    list(loglik=a$loglik,loglik.vector=-a$contributions,
      W.updated=a$updated,W.predicted=a$predicted_states,
      P.updated=a$updated_covariances,P.predicted=a$predicted_covariances,
      Obs.updated=t(StateSpace$mu_t)+StateSpace$G%*%a$updated,
      Obs.predicted=t(StateSpace$mu_t)+StateSpace$G%*%a$predicted_states,
      penalty_neg_vec=a$penalty,raw_updated=a$raw_updated,c2_details=a)
  }
  ctx$project_positive<-function(x,indices)deflator_positive_part(x,ctx$smoothing_width[indices])
  invisible(ctx)
}
