# Fixed-point diagnostics only: no optimizer, no retained descent-probe point.
source("code/R/JEDC/estimation/setup.R")
source("code/R/JEDC/estimation/parameters.R")
source("code/R/US/deflator_calendar_context.R")

deflator_convergence_diagnostics <- function(fit_file, output_prefix,
    steps=c(1e-4,5e-5),probe_steps=c(1e-4,1e-3,1e-2)) {
  fit<-readRDS(fit_file)
  ctx<-deflator_context_from_fit(fit)
  map<-deflator_parameter_transforms(names(fit$u),ctx)
  free<-setdiff(names(fit$eta),names(ctx$fixed_parameters))
  eta<-fit$eta[free]
  criterion<-function(point) {
    full<-fit$eta;full[free]<-point
    ctx$criterion(map$to_natural(full))
  }
  center<-criterion(eta)
  stopifnot(abs(center-fit$final$original)<1e-7)
  safe<-function(point)tryCatch({v<-criterion(point);if(!is.finite(v))NA_real_ else v},error=function(e)NA_real_)
  stopifnot(length(steps)==2L,all(steps>0),length(probe_steps)>0,all(probe_steps>0))
  derivatives<-lapply(steps,function(h){
    rows<-lapply(seq_along(eta),function(i){
      plus<-minus<-eta;plus[i]<-plus[i]+h;minus[i]<-minus[i]-h
      fp<-safe(plus);fm<-safe(minus)
      method<-if(is.finite(fp)&&is.finite(fm))"central" else if(is.finite(fp))"forward" else if(is.finite(fm))"backward" else "unavailable"
      g<-switch(method,central=(fp-fm)/(2*h),forward=(fp-center)/h,backward=(center-fm)/h,unavailable=NA_real_)
      data.frame(parameter=names(eta)[i],step=h,method=method,original_gradient=g)
    })
    do.call(rbind,rows)
  })
  g1<-derivatives[[1]]$original_gradient;g2<-derivatives[[2]]$original_gradient
  guard<-ctx$coordinate_guard(eta)
  gradient<-g2+guard$gradient
  available<-all(is.finite(gradient))
  # Three predeclared small steps check for a remaining descent direction.
  # They are diagnostics, not an additional optimization or a new candidate.
  probes<-if(available){
    direction<- -gradient/max(1,sqrt(sum(gradient^2)))
    do.call(rbind,lapply(probe_steps,function(alpha){
      point<-eta+alpha*direction;raw<-safe(point);penalty<-ctx$coordinate_guard(point)$value
      data.frame(step=alpha,original=raw,guard=penalty,total=raw+penalty,
        gain=center+guard$value-raw-penalty)
    }))
  }else data.frame(step=numeric(),original=numeric(),guard=numeric(),total=numeric(),gain=numeric())
  agreement<-if(all(is.finite(c(g1,g2))))max(abs(g1-g2)) else NA_real_
  max_gradient<-if(available)max(abs(gradient)) else NA_real_
  gains<-probes$gain[is.finite(probes$gain)]
  max_gain<-if(length(gains))max(c(0,gains)) else NA_real_
  # These are screening thresholds in the saved primitive coordinates, not a
  # certification of identification, curvature, boundary regularity or inference.
  noncentral<-sum(vapply(derivatives,function(x)sum(x$method!="central"),integer(1)))
  screening<-available&&is.finite(agreement)&&max_gradient<1e-3&&agreement<1e-3&&
    is.finite(max_gain)&&max_gain<1e-5&&guard$value<1e-10&&noncentral==0L
  summary<-data.frame(original=center,guard=guard$value,total=center+guard$value,larger_step=steps[1],smaller_step=steps[2],
    max_original_gradient=if(all(is.finite(g2)))max(abs(g2)) else NA_real_,
    max_total_gradient=max_gradient,gradient_norm=if(available)sqrt(sum(gradient^2)) else NA_real_,
    step_disagreement=agreement,noncentral_derivatives=noncentral,
    best_probe_gain=max_gain,first_order_screen_passed=screening)
  write.csv(do.call(rbind,derivatives),paste0(output_prefix,"_gradients.csv"),row.names=FALSE)
  write.csv(probes,paste0(output_prefix,"_descent_probes.csv"),row.names=FALSE)
  write.csv(summary,paste0(output_prefix,"_summary.csv"),row.names=FALSE)
  saveRDS(list(fit_file=fit_file,fit_md5=tools::md5sum(fit_file),
    diagnostic_md5=tools::md5sum("code/R/US/deflator_convergence_diagnostics.R"),eta=eta,
    fixed_parameters=ctx$fixed_parameters,
    summary=summary,derivatives=derivatives,probes=probes,
    caveat="Saved primitive coordinates; original-criterion screen requires an inactive numerical guard and central derivatives; no curvature or boundary certification."),
    paste0(output_prefix,".rds"))
  message("Fixed-point convergence diagnostics: ",output_prefix)
  print(summary)
  invisible(summary)
}

deflator_cycle_threshold_diagnostic <- function(fit_file, gradient_file, output_file) {
  f<-readRDS(fit_file);ctx<-deflator_context_from_fit(f)
  map<-deflator_parameter_transforms(names(f$u),ctx)
  g<-read.csv(gradient_file);g<-g[g$step==min(g$step),]
  parameters<-head(g$parameter[order(abs(g$original_gradient),decreasing=TRUE)],2)
  rows<-list()
  for(name in c("base",parameters))for(h in if(name=="base")0 else c(-1e-4,-5e-5,-1e-6,1e-6,5e-5,1e-4)) {
    eta<-f$eta;if(name!="base")eta[name]<-eta[name]+h
    m<-ctx$make_model(map$to_natural(eta));a<-ctx$evaluate_model(m,TRUE);k<-a$kf;z<-k$all.parameters
    ss<-list(nu_t=k$X%*%t(z$mu),H=z$F,N=z$sigma,mu_t=k$X%*%z$A,G=t(z$H),M=z$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
    fast<-ctx$KF_loglik_cycle_cpp(k$Y,ss,k$indic_pos,ncol(k$Y)-c(1L,0L))
    rows[[length(rows)+1L]]<-data.frame(parameter=name,step=h,criterion=a$original,
      gaussian=a$gaussian_negative_loglik,negative_state=a$negative_state_penalty,
      cycle_penalty=a$cycle_penalty,cycle_inflation=fast$cycle_means[1],cycle_growth=fast$cycle_means[2])
  }
  result<-do.call(rbind,rows);write.csv(result,output_file,row.names=FALSE)
  invisible(result)
}
