# Optimizer controls only: the objective and primitive coordinates are unchanged.
deflator_controlled_gradient <- function(fn,x,step=1e-6,invalid_value=1e11) {
  g<-setNames(numeric(length(x)),names(x));center<-NULL;one_sided<-0L
  for(i in seq_along(x)) {
    plus<-minus<-x;plus[i]<-plus[i]+step;minus[i]<-minus[i]-step
    fp<-fn(plus);fm<-fn(minus)
    valid_p<-is.finite(fp)&&fp<invalid_value
    valid_m<-is.finite(fm)&&fm<invalid_value
    if(valid_p&&valid_m)g[i]<-(fp-fm)/(2*step) else {
      if(!valid_p&&!valid_m)stop("No feasible controlled gradient probe.")
      if(is.null(center))center<-fn(x)
      if(!is.finite(center)||center>=invalid_value)stop("Infeasible gradient center.")
      g[i]<-if(valid_p)(fp-center)/step else (center-fm)/step
      one_sided<-one_sided+1L
    }
  }
  attr(g,"one_sided")<-one_sided
  g
}

deflator_refinement_optimizer <- function(state,objective,began,deadline,checkpoint,guard_function=coordinate_guard) {
  state$gradient_calls<-0L;state$stationarity_screen<-FALSE
  alternating_end<-began+.7*(deadline-began)
  step<-1e-6
  run_stage<-function(method,cycle,maxit,phase_deadline,final=FALSE) {
    if(proc.time()[3]>=min(deadline,phase_deadline))return(invisible(NULL))
    state$phase<-paste(if(final)"final" else "alternating",cycle,method)
    started<-proc.time()[3];before<-state$raw;total_before<-state$total
    phase_objective<-function(x) {
      if(proc.time()[3]>=phase_deadline)stop(structure(list(message="Refinement phase budget reached",call=NULL),
        class=c("deflator_phase_budget","error","condition")))
      objective(x)
    }
    gradient<-function(x) {
      state$gradient_calls<-state$gradient_calls+1L
      c(deflator_controlled_gradient(phase_objective,x,step))
    }
    answer<-tryCatch(if(method=="nlminb")nlminb(state$eta,phase_objective,gradient=gradient,
      control=list(iter.max=maxit,eval.max=20000L,rel.tol=1e-10,x.tol=1e-9)) else
      optim(state$eta,phase_objective,method="Nelder-Mead",control=list(maxit=maxit)),error=function(e)e)
    # Verify any apparent nlminb completion using TWO derivative steps, the
    # original primitive guard and short descent probes, within the same budget.
    diagnostic_gradient<-diagnostic_agreement<-diagnostic_gain<-NA_real_
    if(method=="nlminb"&&proc.time()[3]<min(deadline,phase_deadline)-5)tryCatch({
      anchor<-state$eta
      anchor_raw<-state$raw;anchor_total<-state$total;anchor_guard<-state$guard
      diagnostic_objective<-function(x) {
        # Diagnostic probes must not replace the very point being certified.
        on.exit({state$eta<-anchor;state$raw<-anchor_raw
          state$total<-anchor_total;state$guard<-anchor_guard},add=TRUE)
        phase_objective(x)
      }
      center<-diagnostic_objective(anchor)
      g1<-deflator_controlled_gradient(diagnostic_objective,anchor,1e-6)
      g2<-deflator_controlled_gradient(diagnostic_objective,anchor,5e-7)
      diagnostic_gradient<-max(abs(g2));diagnostic_agreement<-max(abs(g1-g2))
      direction<- -c(g2)/max(1,sqrt(sum(g2^2)))
      values<-vapply(c(1e-7,1e-6,1e-5),function(alpha)diagnostic_objective(anchor+alpha*direction),numeric(1))
      diagnostic_gain<-max(c(0,center-values))
      state$stationarity_screen<-diagnostic_gradient<1e-3&&diagnostic_agreement<1e-3&&
        diagnostic_gain<1e-5&&guard_function(anchor)$value<1e-10&&
        attr(g1,"one_sided")==0L&&attr(g2,"one_sided")==0L
    },error=function(e){
      if(!inherits(e,c("deflator_phase_budget","deflator_budget")))message("Stationarity check: ",conditionMessage(e))
    })
    state$stages[[length(state$stages)+1L]]<-data.frame(cycle=cycle,method=method,
      seconds=proc.time()[3]-started,code=if(inherits(answer,"error"))NA_integer_ else answer$convergence,
      original_before=before,original_after=state$raw,total_gain=total_before-state$total,
      message=if(inherits(answer,"error"))conditionMessage(answer) else if(is.null(answer$message))"" else answer$message,
      phase=state$phase,iteration_limit=maxit,
      iterations=if(inherits(answer,"error")||is.null(answer$iterations))NA_integer_ else answer$iterations,
      gradient_calls=state$gradient_calls,diagnostic_max_gradient=diagnostic_gradient,
      diagnostic_step_agreement=diagnostic_agreement,diagnostic_probe_gain=diagnostic_gain)
    checkpoint()
    invisible(answer)
  }
  for(cycle in 1:20) {
    for(method in c("Nelder-Mead","nlminb","Nelder-Mead")) {
      if(proc.time()[3]>=alternating_end||state$stationarity_screen)break
      run_stage(method,cycle,if(method=="nlminb")250L else 1500L,alternating_end)
    }
    if(proc.time()[3]>=alternating_end||state$stationarity_screen)break
  }
  # Reserve the last 30% for local refinement. If nlminb stops early without
  # passing the screen, a short simplex pass permits a fresh local restart.
  for(restart in 1:20) {
    if(proc.time()[3]>=deadline||state$stationarity_screen)break
    run_stage("nlminb",restart,2000L,deadline,TRUE)
    if(proc.time()[3]>=deadline||state$stationarity_screen)break
    run_stage("Nelder-Mead",restart,500L,deadline,TRUE)
  }
  invisible(state)
}
