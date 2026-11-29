# Profile the largest persistence of the exchangeable factors 3/4, keeping
# EXACTLY the saved candidate's criterion, data and moment restrictions.
source("code/R/main_US_deflator.R")

y4_profile_project <- function(ctx,u,rho) {
  # Warm-start construction only: preserve mean innovation variances and each
  # factor's two observable variance contributions when changing persistence.
  old<-ctx$make_model(u);out<-u
  previous<-unname(u[c("Phi.Y.r11","Phi.Y.r16")])
  next_rho<-c(min(previous[1],rho),rho)
  for(k in 1:2) {
    if(next_rho[k]==previous[k])next
    cycle<-old$delta.c[k+2,];trend<-old$delta.t[k+2,]
    ratio<-sqrt(((1-next_rho[k])*(1+next_rho[k]))/((1-previous[k])*(1+previous[k])))
    d<-(trend+(1-previous[k])*cycle)*ratio-(1-next_rho[k])*cycle
    out[if(k==1)c("delta.t3","delta.t7") else c("delta.t4","delta.t8")]<-d
  }
  out[c("Phi.Y.r11","Phi.Y.r16")]<-next_rho
  out
}

y4_profile_coordinates <- function(seed,ctx,rho,scale) {
  map<-parameter_transforms(names(seed),ctx$saved$mu,ctx$loading_sign_mode)
  eta<-map$to_primitive(seed);eta["Phi.Y.r16"]<-qlogis(rho)
  free<-setdiff(names(eta),"Phi.Y.r16")
  upper<-setNames(rep(Inf,length(free)),free)
  upper["Phi.Y.r11"]<-qlogis(rho)
  decode<-function(x) {
    stopifnot(identical(names(x),free))
    if(any(x>upper+1e-12))stop("Ordering violation: Y4 is the most persistent factor.")
    full<-eta;full[free]<-x
    u<-map$to_natural(full);u["Phi.Y.r16"]<-rho
    list(u=u,eta=full)
  }
  list(eta=eta,free=free,upper=upper,scale=scale[free],decode=decode)
}

y4_profile_diagnostic <- function(ctx,u,rho,scale) {
  co<-y4_profile_coordinates(u,ctx,rho,scale);x<-co$eta[co$free]
  raw<-function(x)tryCatch(ctx$criterion(co$decode(x)$u),error=function(e)NA_real_)
  center<-raw(x);derivatives<-list()
  for(h in c(1e-6,5e-7)) {
    rows<-lapply(seq_along(x),function(i) {
      step<-h*co$scale[i];plus<-minus<-x
      plus[i]<-plus[i]+step;minus[i]<-minus[i]-step
      bound<-plus[i]>co$upper[i]
      fp<-if(bound)NA_real_ else raw(plus);fm<-raw(minus)
      method<-if(is.finite(fp)&&is.finite(fm))"central" else if(bound&&is.finite(fm))"upper_bound_backward" else "unavailable"
      g<-if(method=="central")(fp-fm)/(2*h) else if(method=="upper_bound_backward")(center-fm)/h else NA_real_
      data.frame(parameter=names(x)[i],step=h,method=method,gradient=g)
    })
    derivatives[[length(derivatives)+1L]]<-do.call(rbind,rows)
  }
  g1<-derivatives[[1]]$gradient;g2<-derivatives[[2]]$gradient
  full_eta<-co$eta;guard<-ctx$coordinate_guard(full_eta)
  total_gradient<-g2+guard$gradient[co$free]*co$scale
  bound<-is.finite(co$upper)&x>=co$upper-1e-8
  projected<-g2;projected[bound&is.finite(g2)&g2<0]<-0
  projected_total<-total_gradient
  projected_total[bound&is.finite(total_gradient)&total_gradient<0]<-0
  available<-all(is.finite(c(g1,g2)))
  agreement<-if(available)max(abs(g1-g2)) else NA_real_
  probe<-NA_real_
  if(available) {
    direction<- -projected_total/max(1,sqrt(sum(projected_total^2)))
    gains<-vapply(c(1e-6,1e-5,1e-4),function(a) {
      at<-pmin(x+a*co$scale*direction,co$upper);point<-co$decode(at)
      value<-raw(at)+ctx$coordinate_guard(point$eta)$value
      center+guard$value-value
    },numeric(1))
    probe<-max(c(0,gains),na.rm=TRUE)
  }
  passed<-available&&max(abs(projected))<1e-3&&agreement<1e-3&&
    is.finite(probe)&&probe<1e-5&&guard$value<1e-10
  list(summary=data.frame(rho=rho,criterion=center,guard=guard$value,
    max_projected_gradient=if(available)max(abs(projected)) else NA_real_,
    step_disagreement=agreement,best_probe_gain=probe,ordering_boundary=any(bound),
    stationary=passed),derivatives=do.call(rbind,derivatives))
}

y4_profile_pass <- function(ctx,base,starts,rho,scale,seconds,folder,pass) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  began<-proc.time()[3];deadline<-began+seconds
  check_time<-function()if(proc.time()[3]>=deadline)stop(structure(list(message="Profile budget reached",call=NULL),
    class=c("y4_profile_budget","error","condition")))
  state<-new.env();state$best<-Inf;state$raw<-Inf;state$eta<-NULL;state$u<-NULL
  state$calls<-0L;state$invalid<-0L;state$stages<-list();state$phase<-"starts"
  checkpoint<-function()if(!is.null(state$u))saveRDS(list(u=state$u,eta=state$eta,rho=rho,
    original=state$raw,total=state$best,seconds=proc.time()[3]-began,pass=pass,phase=state$phase),file.path(folder,"checkpoint.rds"))
  evaluate<-function(u) {
    check_time();state$calls<-state$calls+1L
    answer<-tryCatch({
      co<-y4_profile_coordinates(u,ctx,rho,scale);point<-co$decode(co$eta[co$free])
      value<-ctx$criterion(point$u);guard<-ctx$coordinate_guard(point$eta)$value
      if(!is.finite(value+guard))stop("Nonfinite profile criterion.")
      if(value+guard<state$best) {
        state$best<-value+guard;state$raw<-value;state$u<-point$u;state$eta<-point$eta
      }
      value+guard
    },error=function(e){state$invalid<-state$invalid+1L;1e12})
    if(state$calls%%100L==0L) {
      checkpoint();message("rho=",rho,"; pass ",pass,"; ",round(proc.time()[3]-began,1),"s; ",signif(state$raw,10))
    }
    answer
  }
  for(u in starts) {
    projected<-tryCatch(y4_profile_project(ctx,u,rho),error=function(e)NULL)
    if(!is.null(projected))evaluate(projected)
    direct<-u;direct["Phi.Y.r11"]<-min(direct["Phi.Y.r11"],rho);direct["Phi.Y.r16"]<-rho
    evaluate(direct)
  }
  if(is.null(state$u))stop("No feasible starting point at profile rho=",rho)
  initial<-state$raw
  for(restart in 1:3)for(method in c("nlminb","Nelder-Mead")) {
    if(proc.time()[3]>=deadline)break
    state$phase<-paste(restart,method)
    co<-y4_profile_coordinates(state$u,ctx,rho,scale)
    anchor<-co$eta[co$free]
    stage_end<-if(method=="nlminb")min(deadline,proc.time()[3]+.75*(deadline-proc.time()[3])) else deadline
    fn<-function(y) {
      if(proc.time()[3]>=stage_end)stop(structure(list(message="Profile stage budget reached",call=NULL),
        class=c("y4_profile_budget","error","condition")))
      x<-anchor+co$scale*y
      if(any(x>co$upper+1e-12))return(1e12)
      decoded<-tryCatch(co$decode(x)$u,error=function(e)NULL)
      if(is.null(decoded))return(1e12)
      evaluate(decoded)
    }
    start<-proc.time()[3];before<-state$raw
    answer<-tryCatch(if(method=="nlminb")nlminb(setNames(rep(0,length(anchor)),names(anchor)),fn,
      gradient=function(y)c(deflator_controlled_gradient(fn,y,1e-6)),
      upper=(co$upper-anchor)/co$scale,
      control=list(iter.max=1000L,eval.max=10000L,rel.tol=1e-11,x.tol=1e-9)) else
      optim(setNames(rep(0,length(anchor)),names(anchor)),fn,method="Nelder-Mead",control=list(maxit=3000L)),
      error=function(e)e)
    state$stages[[length(state$stages)+1L]]<-data.frame(pass=pass,method=method,
      seconds=proc.time()[3]-start,before=before,after=state$raw,
      code=if(inherits(answer,"error"))NA_integer_ else answer$convergence,
      message=if(inherits(answer,"error"))conditionMessage(answer) else if(is.null(answer$message))"" else answer$message)
    checkpoint()
  }
  elapsed<-proc.time()[3]-began
  final<-ctx$evaluate_model(ctx$make_model(state$u),TRUE)
  fit<-base;fit$u<-state$u;fit$eta<-state$eta;fit$model<-ctx$make_model(state$u)
  fit$final<-final[setdiff(names(final),"kf")];fit$initial<-list(original=initial)
  fit$guard<-state$best-state$raw;fit$seconds<-elapsed
  fit$resume_file<-base$profile_source_file
  fit$total_seconds<-if(is.null(base$total_seconds))elapsed else base$total_seconds+elapsed
  fit$profile<-list(parameter="largest persistence of factors 3/4",rho=rho,pass=pass,
    free_parameters=26L,scale=scale,ordering="rho3 <= rho4",calls=state$calls,invalid=state$invalid)
  fit$stages<-do.call(rbind,state$stages)
  saveRDS(fit,file.path(folder,"fit.rds"));write.csv(fit$stages,file.path(folder,"stages.csv"),row.names=FALSE)
  checkpoint();message("Completed rho=",rho," pass=",pass,"; criterion=",signif(final$original,12))
  fit
}

run_y4_profile <- function(base_file,output,seconds_per_pass=60) {
  if(dir.exists(output))stop("Choose a fresh profile directory.")
  base<-readRDS(base_file);ctx<-deflator_context_from_fit(base)
  base$profile_source_file<-base_file
  stopifnot(deflator_fit_loading_mode(base)=="unrestricted",deflator_fit_moment_mode(base)=="three",
    deflator_fit_variance_mode(base)=="stationary",identical(base$configuration$horizons,5:8),
    abs(ctx$criterion(base$u)-base$final$original)<1e-7,
    base$u["Phi.Y.r11"]<=base$u["Phi.Y.r16"])
  dir.create(output,recursive=TRUE)
  files<-c(base_file,"code/R/US/profile_y4_persistence.R","code/R/US/deflator_calendar_context.R",
    "code/R/JEDC/estimation/setup.R","code/R/JEDC/estimation/parameters.R",
    "code/R/US/deflator_refinement.R","code/R/JEDC/three_moment_constraints.R",
    "code/R/JEDC/empirical_variance_constraints.R","code/R/JEDC/stationary_parameterization.R",
    "code/R/JEDC/evaluation_speedups.R","code/R/helpers/0-procedure.R","code/R/helpers/1-procedure.R",
    "code/R/helpers/function_loadings.cpp","code/R/helpers/kalman_cpp.cpp","code/R/JEDC/stationary_cumulants.cpp")
  hashes<-tools::md5sum(files)
  write.csv(data.frame(path=files,md5=unname(hashes)),file.path(output,"code_and_input_checksums.csv"),row.names=FALSE)
  scale<-setNames(rep(1,length(base$eta)),names(base$eta))
  load<-grepl("^delta[.][tc]",names(scale));scale[load]<-pmax(abs(base$u[load]),.02)
  grid<-sort(unique(c(.99,.995,.999,.9999,unname(base$u["Phi.Y.r16"]))))
  best<-vector("list",length(grid));rows<-list()
  for(pass in 1:2) {
    previous<-NULL
    for(index in if(pass==1)rev(seq_along(grid)) else seq_along(grid)) {
      rho<-grid[index];starts<-list(base$u)
      if(!is.null(best[[index]]))starts<-c(starts,list(best[[index]]$u))
      if(!is.null(previous))starts<-c(starts,list(previous$u))
      label<-paste0("rho_",formatC(rho,format="f",digits=12))
      f<-y4_profile_pass(ctx,base,starts,rho,scale,seconds_per_pass,
        file.path(output,label,paste0("pass_",pass)),pass)
      if(is.null(best[[index]])||f$final$original+f$guard<best[[index]]$final$original+best[[index]]$guard)best[[index]]<-f
      previous<-best[[index]]
      rows[[length(rows)+1L]]<-data.frame(rho=rho,pass=pass,initial=f$initial$original,
        criterion=f$final$original,guard=f$guard,seconds=f$seconds)
      write.csv(do.call(rbind,rows),file.path(output,"progress.csv"),row.names=FALSE)
      saveRDS(list(base_file=base_file,grid=grid,best=best,scale=scale,progress=do.call(rbind,rows)),
        file.path(output,"profile.rds"))
    }
  }
  stopifnot(identical(hashes,tools::md5sum(files)))
  message("Profile optimization completed: ",normalizePath(output))
  invisible(best)
}

if(sys.nframe()==0L)run_y4_profile(
  Sys.getenv("MRT_Y4_PROFILE_START","estimates/unrestricted_loadings_20min_20261126/fit.rds"),
  Sys.getenv("MRT_Y4_PROFILE_OUTPUT","estimates/y4_persistence_profile_20261126"),
  as.numeric(Sys.getenv("MRT_Y4_PROFILE_SECONDS","60")))
