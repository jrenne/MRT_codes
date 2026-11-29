# The original criterion is unchanged. Curvature regularization is used ONLY
# to choose invertible optimizer coordinates, never for standard errors.
source("code/R/US/fixed_y4_estimation.R")

fixed_y4_optimizer_metric <- function(H) {
  stopifnot(isSymmetric(H),all(is.finite(H)))
  p<-nrow(H);B<-diag(p);dimnames(B)<-dimnames(H)
  # Keep the almost-flat share direction free, on its own numerical axis.
  active<-which(rownames(H)!="Share.Y4")
  s<-1/sqrt(pmax(abs(diag(H)[active]),1))
  e<-eigen(diag(s)%*%H[active,active,drop=FALSE]%*%diag(s),symmetric=TRUE)
  floor<-max(1e-3,1e-3*max(abs(e$values)))
  B[active,active]<-diag(s)%*%e$vectors%*%diag(1/sqrt(pmax(abs(e$values),floor)))
  stopifnot(max(abs(solve(B)%*%B-diag(p)))<1e-7)
  list(jacobian=B,original_eigenvalues=e$values,metric_floor=floor)
}

stabilize_fixed_y4 <- function(resume_file,output,seconds=600,initial_gradient_step=NULL,
    stage_seconds=c(nlminb=85,`Nelder-Mead`=30,BFGS=85),first_order_tolerance=1e-3) {
  stopifnot(length(seconds)==1L,is.finite(seconds),seconds>0)
  stopifnot(length(first_order_tolerance)==1L,is.finite(first_order_tolerance),first_order_tolerance>0)
  stopifnot(setequal(names(stage_seconds),c("nlminb","Nelder-Mead","BFGS")),all(is.finite(stage_seconds)),all(stage_seconds>0))
  if(dir.exists(output))stop("Choose a fresh output directory.")
  base<-readRDS(resume_file);hash<-tools::md5sum(resume_file)
  if(is.null(initial_gradient_step))initial_gradient_step<-
    if(is.null(base$numerical_stabilization$initial_gradient_step))1e-3 else
      base$numerical_stabilization$initial_gradient_step
  stopifnot(length(initial_gradient_step)==1L,is.finite(initial_gradient_step),initial_gradient_step>0)
  stopifnot(identical(base$fixed_parameters,c(Phi.Y.r16=.9999)))
  inputs<-read.csv(file.path(dirname(resume_file),"input_checksums.csv"))
  stopifnot(all(unname(tools::md5sum(inputs$path))==inputs$md5))
  ctx<-deflator_context_from_fit(base)
  map<-deflator_parameter_transforms(names(base$u),ctx)
  free<-deflator_fit_free_names(base)
  expected<-if(base$specification$volatility_mode%in%c("no_z5","ar2_y1_profile"))22L else
    if(base$specification$volatility_mode%in%c("single_z2_y3","trend_y1"))23L else 26L
  restrictions<-base$specification$parameter_restrictions
  if(!is.null(restrictions))expected<-expected-length(c(restrictions$zero,names(restrictions$equalities)))
  stopifnot(length(free)==expected)
  curvature_file<-file.path(dirname(resume_file),"curvature_scaled_steps","hessian_5e-05.rds")
  if(!file.exists(curvature_file))curvature_file<-file.path(dirname(resume_file),"curvature","hessian_5e-05.rds")
  local_curvature<-file.path(dirname(resume_file),"curvature_optimizer_coordinates","curvature.rds")
  if(file.exists(local_curvature)) {
    d<-readRDS(local_curvature);stopifnot(identical(unname(d$fit_md5),unname(hash)))
    at<-which(free!="Share.Y4");e<-eigen(d$H[at,at,drop=FALSE],symmetric=TRUE)
    stopifnot(min(e$values)>0,identical(rownames(d$jacobian),free))
    floor<-max(e$values)*1e-8
    B<-d$jacobian
    B[,at]<-B[,at,drop=FALSE]%*%e$vectors%*%diag(1/sqrt(pmax(e$values,floor)))
    geometry<-list(jacobian=B,original_eigenvalues=e$values,metric_floor=floor,
      source="Locally verified positive curvature of the 25-parameter block; Share.Y4 stays free")
    curvature_file<-local_curvature
  } else if(file.exists(curvature_file)) {
    d<-readRDS(curvature_file);stopifnot(identical(unname(d$fit_md5),unname(hash)),identical(rownames(d$H),free))
    geometry<-fixed_y4_optimizer_metric(d$H)
  } else if(!is.null(base$numerical_stabilization$jacobian)) {
    geometry<-list(jacobian=base$numerical_stabilization$jacobian,
      source="Saved invertible optimizer metric; exact preparation/resume need not recompute curvature")
  } else stop("A saved curvature diagnostic is required for the initial stabilization.")
  B<-geometry$jacobian
  stopifnot(identical(rownames(B),free),max(abs(solve(B)%*%B-diag(length(free))))<1e-7)
  natural_variance<-isTRUE(base$specification$gaussian_y1_direct)&&
    identical(base$specification$volatility_mode,"no_z5")
  variance_axis<-"Gamma.Y0.r1"
  if(natural_variance)stopifnot(all(B[variance_axis,setdiff(free,variance_axis)]==0),B[variance_axis,variance_axis]>0)
  dir.create(output,recursive=TRUE)
  code_files<-c("code/R/US/stabilize_fixed_y4.R","code/R/US/fixed_y4_estimation.R",
    "code/R/US/deflator_calendar_context.R","code/R/US/deflator_refinement.R",
    "code/R/helpers/0-procedure.R","code/R/helpers/1-procedure.R",
    "code/R/helpers/function_loadings.cpp","code/R/helpers/kalman_cpp.cpp",
    if(!is.null(base$calendar_data$survey_sd_multipliers))"code/R/US/deflator_bin_quality.R",
    if(identical(base$specification$volatility_mode,"no_z5"))"code/R/US/deflator_no_z5.R",
    if(natural_variance)"code/R/US/deflator_no_z5_natural_variance.R",
    if(!is.null(restrictions))"code/R/US/deflator_no_z5_restrictions.R",
    if(identical(base$specification$volatility_mode,"shared_z4"))
      c("code/R/US/deflator_no_z5.R","code/R/US/deflator_shared_z4.R","code/R/US/shared_gamma_cumulants.cpp"),
    if(identical(base$specification$volatility_mode,"single_z2_y3"))
      c("code/R/US/deflator_no_z5.R","code/R/US/deflator_shared_z4.R",
        "code/R/US/deflator_single_z2_y3.R","code/R/US/shared_gamma_cumulants.cpp"),
    if(identical(base$specification$volatility_mode,"trend_y1"))
      c("code/R/US/deflator_no_z5.R","code/R/US/deflator_shared_z4.R",
        "code/R/US/deflator_trend_y1.R","code/R/US/trend_y1_gamma_cumulants.cpp"),
    if(identical(base$specification$volatility_mode,"ar2_y1_profile"))
      c("code/R/US/deflator_no_z5.R","code/R/US/deflator_ar2_y1.R","code/R/US/ar2_gamma_cumulants.cpp"),
    if(file.exists(curvature_file))curvature_file)
  code_hash<-tools::md5sum(code_files)
  write.csv(data.frame(path=code_files,md5=c(code_hash)),file.path(output,"optimizer_checksums.csv"),row.names=FALSE)
  saveRDS(geometry,file.path(output,"optimizer_metric.rds"))
  state<-new.env();state$eta<-base$eta[free]
  state$raw<-ctx$criterion(base$u);state$guard<-ctx$coordinate_guard(base$eta)$value
  stopifnot(abs(state$raw-base$final$original)<1e-7)
  state$total<-state$raw+state$guard;state$calls<-0L;state$invalid<-0L
  state$stages<-list();state$progress<-list();state$phase<-"start"
  began<-proc.time()[3];deadline<-began+seconds
  check_time<-function()if(proc.time()[3]>=deadline)stop(structure(list(message="Stabilization budget reached",call=NULL),
    class=c("fixed_y4_budget","error","condition")))
  lift<-function(x) {
    full<-base$eta;full[free]<-x
    if(!is.null(restrictions))full<-map$to_primitive(map$to_natural(full))
    full
  }
  checkpoint<-function() {
    full<-lift(state$eta);u<-map$to_natural(full);u[names(base$fixed_parameters)]<-base$fixed_parameters
    saveRDS(list(eta=full,u=u,original=state$raw,guard=state$guard,
      fixed_parameters=base$fixed_parameters,estimated_parameters=free,
      seconds=proc.time()[3]-began,phase=state$phase,calls=state$calls),file.path(output,"checkpoint.rds"))
  }
  value<-function(x,retain=TRUE) {
    check_time();state$calls<-state$calls+1L
    v<-tryCatch({
      full<-lift(x);raw<-ctx$criterion(map$to_natural(full));guard<-ctx$coordinate_guard(full)$value
      if(!is.finite(raw+guard))stop("Nonfinite trial")
      if(retain&&raw+guard<state$total){state$eta<-x;state$raw<-raw;state$guard<-guard;state$total<-raw+guard}
      raw+guard
    },error=function(e){if(inherits(e,"fixed_y4_budget"))stop(e);state$invalid<-state$invalid+1L;1e12})
    if(state$calls%%200L==0L) {
      state$progress[[length(state$progress)+1L]]<-data.frame(seconds=proc.time()[3]-began,
        original=state$raw,guard=state$guard,phase=state$phase,evaluations=state$calls)
      checkpoint();message(round(proc.time()[3]-began,1)," s; criterion ",signif(state$raw,12),"; ",state$phase)
    }
    v
  }
  # Initial stage removes the nonzero score. Later stages reduce the numerical
  # derivative step; all derivatives are in comparable curvature coordinates.
  schedule<-expand.grid(method=c("nlminb","Nelder-Mead","BFGS"),cycle=1:8,stringsAsFactors=FALSE)
  last_gradient<-last_agreement<-last_gain<-Inf;screen<-FALSE
  for(stage in seq_len(nrow(schedule))) {
    if(proc.time()[3]>=deadline||screen)break
    cycle<-schedule$cycle[stage];method<-schedule$method[stage]
    h<-initial_gradient_step/if(cycle==1)1 else if(cycle==2)10 else 50
    anchor<-state$eta;zero<-setNames(numeric(length(free)),free)
    state$phase<-paste(cycle,method,"h",h)
    stage_start<-proc.time()[3];before<-state$raw
    stage_end<-min(deadline,stage_start+stage_seconds[[method]])
    stage_fn<-function(y,retain=TRUE) {
      if(proc.time()[3]>=stage_end)stop(structure(list(message="Stabilization stage budget reached",call=NULL),
        class=c("fixed_y4_budget","error","condition")))
      value(setNames(c(anchor+B%*%y),free),retain)
    }
    gradient<-function(y)c(deflator_controlled_gradient(stage_fn,y,h))
    lower<-setNames(rep(-Inf,length(free)),free)
    if(natural_variance)lower[variance_axis]<- -anchor[variance_axis]/B[variance_axis,variance_axis]
    answer<-tryCatch(switch(method,
      nlminb=nlminb(zero,stage_fn,gradient=gradient,
        lower=lower,
        control=list(iter.max=500L,eval.max=15000L,rel.tol=1e-13,x.tol=1e-10)),
      BFGS=if(natural_variance)optim(zero,stage_fn,gr=gradient,method="L-BFGS-B",lower=lower,
        control=list(maxit=1000L,factr=1e-2,pgtol=1e-8)) else
        optim(zero,stage_fn,gr=gradient,method="BFGS",control=list(maxit=500L,reltol=1e-13)),
      `Nelder-Mead`=optim(zero,function(y)stage_fn(.01*y),method="Nelder-Mead",
        control=list(maxit=1500L,reltol=1e-13))),error=function(e)e)
    state$stages[[length(state$stages)+1L]]<-data.frame(cycle=cycle,method=method,step=h,
      seconds=proc.time()[3]-stage_start,before=before,after=state$raw,
      code=if(inherits(answer,"error"))NA_integer_ else answer$convergence,
      message=if(inherits(answer,"error"))conditionMessage(answer) else if(is.null(answer$message))"" else answer$message)
    checkpoint()
    # Read-only first-order checks never retain their probe points.
    if(method!="Nelder-Mead"&&proc.time()[3]<deadline-8)tryCatch({
      point<-state$eta
      diagnostic<-function(y)value(setNames(c(point+B%*%y),free),FALSE)
      g1<-deflator_controlled_gradient(diagnostic,zero,2e-5)
      g2<-deflator_controlled_gradient(diagnostic,zero,1e-5)
      at_variance_bound<-natural_variance&&state$eta[variance_axis]==0
      if(at_variance_bound) {
        g1[variance_axis]<-min(g1[variance_axis],0)
        g2[variance_axis]<-min(g2[variance_axis],0)
      }
      last_gradient<-max(abs(g2));last_agreement<-max(abs(g1-g2))
      direction<- -g2/max(1,sqrt(sum(g2^2)))
      gains<-vapply(c(1e-4,1e-3,1e-2),function(a)state$total-diagnostic(a*direction),numeric(1))
      last_gain<-max(c(0,gains))
      screen<-last_gradient<first_order_tolerance&&last_agreement<1e-3&&last_gain<1e-5&&state$guard<1e-10&&
        attr(g1,"one_sided")==as.integer(at_variance_bound)&&attr(g2,"one_sided")==as.integer(at_variance_bound)
      message("Curvature-coordinate score: ",signif(last_gradient,6),"; agreement ",signif(last_agreement,6),
        "; descent gain ",signif(last_gain,6),"; screen ",screen)
    },error=function(e)message(conditionMessage(e)))
  }
  elapsed<-proc.time()[3]-began;full<-lift(state$eta);u<-map$to_natural(full)
  u[names(base$fixed_parameters)]<-base$fixed_parameters
  fit<-base;fit$eta<-full;fit$u<-u;fit$model<-ctx$make_model(u)
  v<-ctx$evaluate_model(fit$model,TRUE);fit$final<-v[setdiff(names(v),"kf")]
  fit$initial<-base$final;fit$resume_file<-resume_file;fit$seconds<-elapsed
  fit$total_seconds<-if(is.null(base$total_seconds))elapsed else base$total_seconds+elapsed
  fit$guard<-ctx$coordinate_guard(full)$value;fit$stages<-do.call(rbind,state$stages)
  fit$numerical_stabilization<-list(method="invertible curvature coordinates; nlminb / centered NM / BFGS",
    jacobian=B,screen=screen,max_score=last_gradient,step_agreement=last_agreement,
    probe_gain=last_gain,criterion_unchanged=TRUE,calls=state$calls,invalid=state$invalid,
    initial_gradient_step=initial_gradient_step)
  fit$numerical_stabilization$stage_seconds<-stage_seconds
  fit$numerical_stabilization$first_order_tolerance<-first_order_tolerance
  fit<-write_fixed_y4_files(fit,output,resume_file)
  write.csv(fit$stages,file.path(output,"stages.csv"),row.names=FALSE)
  if(length(state$progress))write.csv(do.call(rbind,state$progress),file.path(output,"progress.csv"),row.names=FALSE)
  stopifnot(fit$final$original+fit$guard<=base$final$original+base$guard+1e-7,
    identical(base$calendar_data,fit$calendar_data),identical(base$new_targets,fit$new_targets),
    identical(hash,tools::md5sum(resume_file)),identical(code_hash,tools::md5sum(code_files)))
  message("Completed stabilization: ",signif(base$final$original,12)," -> ",signif(fit$final$original,12),
    "; ",elapsed," seconds; ",normalizePath(output))
  invisible(fit)
}

if(sys.nframe()==0L)stabilize_fixed_y4(
  Sys.getenv("MRT_DEFLATOR_RESUME","estimates/fixed_y4_09999_20261126/fit.rds"),
  Sys.getenv("MRT_DEFLATOR_OUTPUT","estimates/fixed_y4_stabilization_10min_20261126"),
  as.numeric(Sys.getenv("MRT_DEFLATOR_SECONDS","600")))
