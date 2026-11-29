# Fixed-point curvature only. No optimizer, parameter fixing or eigenvalue repair.
source("code/R/JEDC/estimation/setup.R")
source("code/R/JEDC/estimation/parameters.R")
source("code/R/US/deflator_calendar_context.R")
source("code/R/US/deflator_convergence_diagnostics.R")

deflator_fd_hessian <- function(evaluate,x,h,progress=FALSE,coordinate_scale=rep(1,length(x))) {
  stopifnot(length(coordinate_scale)==length(x),all(is.finite(coordinate_scale)),all(coordinate_scale>0))
  increments<-h*coordinate_scale
  p<-length(x);cache<-new.env(parent=emptyenv());calls<-0L
  at<-function(offset) {
    key<-paste(offset,collapse=",")
    if(!exists(key,cache,inherits=FALSE)) {
      value<-evaluate(x+increments*offset)
      stopifnot(all(is.finite(value$terms)))
      assign(key,value,cache);calls<<-calls+1L
    }
    get(key,cache,inherits=FALSE)
  }
  zero<-numeric(p);base<-at(zero)$terms
  H<-matrix(0,p,p,dimnames=list(names(x),names(x)));g<-setNames(numeric(p),names(x))
  for(i in seq_len(p)) {
    plus<-minus<-zero;plus[i]<-1;minus[i]<- -1
    fp<-at(plus)$terms;fm<-at(minus)$terms
    H[i,i]<-sum((fp-base)+(fm-base))/increments[i]^2
    g[i]<-sum(fp-fm)/(2*increments[i])
    if(i<p)for(j in (i+1L):p) {
      pp<-pm<-mp<-mm<-zero
      pp[c(i,j)]<-1;pm[i]<-1;pm[j]<- -1
      mp[i]<- -1;mp[j]<-1;mm[c(i,j)]<- -1
      H[i,j]<-H[j,i]<-sum((at(pp)$terms-at(pm)$terms)-(at(mp)$terms-at(mm)$terms))/(4*increments[i]*increments[j])
    }
    if(progress&&i%%3L==0L)message("Curvature h=",h,": row ",i,"/",p,"; ",calls," evaluations")
  }
  list(H=H,gradient=g,step=h,coordinate_scale=coordinate_scale,evaluations=calls)
}

diagnose_deflator_curvature <- function(fit_file,max_seconds=240,output_folder=NULL,coordinate_scale=NULL) {
  folder<-if(is.null(output_folder))file.path(dirname(fit_file),"curvature") else output_folder
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  hash<-tools::md5sum(fit_file);fit<-readRDS(fit_file)
  code_files<-c("code/R/US/deflator_curvature_diagnostics.R","code/R/US/deflator_calendar_context.R","code/R/JEDC/estimation/parameters.R",
    "code/R/JEDC/estimation/setup.R","code/R/helpers/0-procedure.R","code/R/helpers/1-procedure.R",
    "code/R/helpers/function_loadings.cpp","code/R/helpers/kalman_cpp.cpp",
    "code/R/JEDC/stationary_parameterization.R","code/R/JEDC/empirical_variance_constraints.R",
    "code/R/JEDC/three_moment_constraints.R","code/R/JEDC/evaluation_speedups.R",
    "code/R/JEDC/stationary_cumulants.cpp","code/R/US/deflator_four_moment_constraints.R",
    "code/R/US/deflator_smooth_context.R","code/R/JEDC/estimation/smooth_filter.cpp",
    "code/R/US/deflator_sample_variance_constraints.R",
    fit$reference_file,"data/processed/all_mat_sparse_4_5_new.RData")
  code_hash<-tools::md5sum(code_files)
  ctx<-deflator_context_from_fit(fit)
  map<-deflator_parameter_transforms(names(fit$u),ctx)
  free<-setdiff(names(fit$eta),names(ctx$fixed_parameters))
  eta0<-fit$eta[free]
  if(is.null(coordinate_scale))coordinate_scale<-setNames(rep(1,length(free)),free)
  stopifnot(identical(names(coordinate_scale),free),all(is.finite(coordinate_scale)),all(coordinate_scale>0))
  write.csv(data.frame(parameter=free,coordinate_scale=c(coordinate_scale),
    larger_increment=1e-4*c(coordinate_scale),smaller_increment=5e-5*c(coordinate_scale)),
    file.path(folder,"finite_difference_steps.csv"),row.names=FALSE)
  began<-proc.time()[3];deadline<-began+max_seconds
  state<-new.env();state$calls<-0L;state$clip_changes<-0L;state$cycle_changes<-0L
  state$base_clip<-state$base_cycle<-NULL
  evaluate<-function(eta) {
    if(proc.time()[3]>=deadline)stop("Curvature diagnostic budget reached.")
    full<-fit$eta;full[free]<-eta
    model<-ctx$make_model(map$to_natural(full));kf<-ctx$prepare.KF.model(model,ctx$observables)
    p<-kf$all.parameters
    ss<-list(nu_t=kf$X%*%t(p$mu),H=p$F,N=p$sigma,mu_t=kf$X%*%p$A,
      G=t(p$H),M=p$delta,Sigma_0=kf$P.00,rho_0=kf$xi.00)
    filtered<-ctx$KF_filter_cpp(kf$Y,ss,kf$indic_pos)
    means<-rowMeans(filtered$Obs.updated[ncol(kf$Y)-c(1L,0L),,drop=FALSE])
    cycle<-ctx$cycle_penalty_function(means)
    sign_penalty<-ctx$sign_penalty_function(model)
    clip<-filtered$W.updated[kf$indic_pos==1L,,drop=FALSE]==0
    regime<-abs(means)>=.5
    if(is.null(state$base_clip)) {
      state$base_clip<-clip;state$base_cycle<-regime
      state$clip_tally<-matrix(0L,nrow(clip),ncol(clip));state$positive_indices<-which(kf$indic_pos==1L)
    }
    state$clip_tally<-state$clip_tally+(clip!=state$base_clip)
    state$clip_changes<-state$clip_changes+as.integer(any(clip!=state$base_clip))
    state$cycle_changes<-state$cycle_changes+as.integer(any(regime!=state$base_cycle))
    state$calls<-state$calls+1L
    list(terms=c(-c(filtered$loglik.vector),cycle,sign_penalty),cycle_means=means)
  }
  base<-evaluate(eta0)
  stopifnot(abs(sum(base$terms)-fit$final$original)<1e-7)
  # Boundary distances use effective probabilities, including phi multipliers.
  table<-map$table[match(free,map$table$parameter),]
  type<-table$transform;probability<-fit$u[free]*table$multiplier
  distance<-ifelse(type=="logit",pmin(probability,1-probability),abs(fit$u[free]))
  distance[type=="identity"]<-Inf
  boundary<-data.frame(parameter=free,estimate=unname(fit$u[free]),eta=unname(eta0),
    transform=type,distance_to_boundary=unname(distance),near_boundary=distance<1e-6)
  write.csv(boundary,file.path(folder,"boundary_distances.csv"),row.names=FALSE)
  derivatives<-list();errors<-character()
  for(h in c(1e-4,5e-5)) {
    state$clip_changes<-0L;state$cycle_changes<-0L;state$clip_tally[]<-0L
    name<-file.path(folder,paste0("hessian_",format(h,scientific=TRUE),".rds"))
    if(file.exists(name)) {
      d<-readRDS(name);stopifnot(identical(unname(d$fit_md5),unname(hash)),identical(d$code_md5,code_hash),
        identical(d$coordinate_scale,coordinate_scale))
    } else {
      d<-tryCatch(deflator_fd_hessian(evaluate,eta0,h,TRUE,coordinate_scale),error=function(e)e)
      if(inherits(d,"error")){errors<-c(errors,conditionMessage(d));break}
      d$fit_md5<-hash;d$code_md5<-code_hash;d$clip_changes<-state$clip_changes;d$cycle_changes<-state$cycle_changes
      d$clip_tally<-state$clip_tally
      saveRDS(d,name)
    }
    derivatives[[length(derivatives)+1L]]<-d
  }
  # First-order diagnostics are computed independently at the saved point.
  first_order_file<-file.path(dirname(fit_file),"convergence_after.rds")
  first_order<-if(file.exists(first_order_file))readRDS(first_order_file) else NULL
  if(!is.null(first_order)&&identical(first_order$fit_md5,hash)&&
     identical(first_order$diagnostic_md5,tools::md5sum("code/R/US/deflator_convergence_diagnostics.R")))stationarity<-first_order$summary else
    stationarity<-deflator_convergence_diagnostics(fit_file,file.path(folder,"stationarity"),
      steps=c(1e-6,5e-7),probe_steps=c(1e-7,1e-6,1e-5))
  summary<-data.frame(complete_hessians=length(derivatives),
    max_gradient=stationarity$max_original_gradient,stationarity_passed=stationarity$first_order_screen_passed,
    guard=fit$guard,near_boundary_parameters=sum(boundary$near_boundary),
    hessian_relative_difference=NA_real_,minimum_scaled_eigenvalue=NA_real_,
    maximum_scaled_eigenvalue=NA_real_,condition_number=NA_real_,
    max_curvature_scaled_gradient=NA_real_,
    clipping_regime_changes=NA_integer_,cycle_regime_changes=NA_integer_,filter_mode=ctx$filter_mode,
    local_curvature_ready=FALSE)
  if(length(derivatives)==2L) {
    H<-derivatives[[2]]$H
    # Units for comparing curvature only; the inference Hessian is never floored.
    scale<-1/sqrt(pmax(abs(diag(H)),1));S<-diag(scale)
    scaled<-S%*%H%*%S;e<-eigen(scaled,symmetric=TRUE)
    summary$hessian_relative_difference<-norm(S%*%(H-derivatives[[1]]$H)%*%S,"F")/max(norm(scaled,"F"),1e-12)
    summary$minimum_scaled_eigenvalue<-min(e$values);summary$maximum_scaled_eigenvalue<-max(e$values)
    summary$condition_number<-max(abs(e$values))/min(abs(e$values))
    summary$max_curvature_scaled_gradient<-max(abs(scale*derivatives[[2]]$gradient))
    summary$clipping_regime_changes<-sum(vapply(derivatives,function(x)x$clip_changes,integer(1)))
    summary$cycle_regime_changes<-sum(vapply(derivatives,function(x)x$cycle_changes,integer(1)))
    summary$local_curvature_ready<-summary$stationarity_passed&&summary$guard<1e-10&&
      summary$near_boundary_parameters==0L&&summary$hessian_relative_difference<.05&&
      min(e$values)>0&&summary$condition_number<1e8&&
      (ctx$filter_mode=="c2"||summary$clipping_regime_changes==0L)&&summary$cycle_regime_changes==0L
    directions<-do.call(rbind,lapply(seq_len(min(5L,length(e$values))),function(k) {
      v<-c(S%*%e$vectors[,length(e$values)-k+1L]);v<-v/sqrt(sum(v^2))
      at<-head(order(abs(v),decreasing=TRUE),5L)
      data.frame(direction=k,eigenvalue=tail(e$values,k)[1],parameter=names(eta0)[at],loading=v[at])
    }))
    write.csv(directions,file.path(folder,"weak_curvature_directions.csv"),row.names=FALSE)
    write.csv(H,file.path(folder,"hessian_primitive_coordinates.csv"))
    saveRDS(list(H=H,scaling=scale,eigenvalues=e$values,fit_md5=hash,
      note="Hessian of penalized raw criterion; no numerical guard, eigenvalue correction or inversion used for inference."),
      file.path(folder,"curvature.rds"))
  }
  switch_records<-lapply(derivatives,function(d) {
    at<-which(d$clip_tally>0,arr.ind=TRUE)
    if(!nrow(at))return(NULL)
    data.frame(step=d$step,date=fit$calendar_data$dates[at[,2]],
      latent_state_index=state$positive_indices[at[,1]],
      changed_probes=d$clip_tally[at])
  })
  switches<-if(any(vapply(switch_records,function(x)!is.null(x),logical(1))))do.call(rbind,switch_records) else
    data.frame(step=numeric(),date=character(),latent_state_index=integer(),changed_probes=integer())
  write.csv(switches,file.path(folder,"projection_switches.csv"),row.names=FALSE)
  write.csv(summary,file.path(folder,"summary.csv"),row.names=FALSE)
  writeLines(c("Courbure locale du candidat déflateur : diagnostic à paramètres fixes", "",
    paste("Critère reconstruit :",format(sum(base$terms),digits=13)),
    paste("Hessiennes complètes :",summary$complete_hessians,"; pas de référence 1e-4 et 5e-5, multipliés par les échelles de finite_difference_steps.csv."),
    "Les Hessiennes et gradients sont exprimés dans les coordonnées primitives, après division par les incréments effectifs.",
    paste("Gradient maximal :",format(summary$max_gradient,digits=10)),
    paste("Stationnarité de premier ordre :",summary$stationarity_passed),
    paste("Paramètres à moins de 1e-6 d'une frontière :",paste(boundary$parameter[boundary$near_boundary],collapse=", ")),
    paste("Écart relatif entre Hessiennes :",format(summary$hessian_relative_difference,digits=10)),
    paste("Valeurs propres extrêmes en unités comparables :",summary$minimum_scaled_eigenvalue,"/",summary$maximum_scaled_eigenvalue),
    paste("Conditionnement :",summary$condition_number),
    paste("Gradient maximal en unités de courbure diagonale :",summary$max_curvature_scaled_gradient),
    paste("Changements de régime de projection :",summary$clipping_regime_changes),
    if(ctx$filter_mode=="c2")"Avec le filtre C2, les raccordements de projection ont deux dérivées continues ; leurs changements de branche ne sont pas des coudes." else
      "Le filtre historique conserve sa projection dure à zéro.",
    paste("Changements de régime de pénalité de cycle :",summary$cycle_regime_changes),
    paste("Diagnostics locaux favorables à une étape d'inférence :",summary$local_curvature_ready),
    "La Hessienne est calculée sur le critère pénalisé, sans garde numérique et sans correction de ses valeurs propres.",
    "Loin d'un point stationnaire, ces courbures dépendent des coordonnées : elles ne valident pas des écarts-types.",
    "Une inversion de Hessienne ne prendrait pas en compte l'incertitude des moments empiriques imposés exactement.",
    "Les écarts-types définitifs nécessitent une étape d'inférence adaptée aux contraintes estimées et aux paramètres proches des frontières.",
    "Aucun écart-type n'est publié par ce diagnostic ; aucun paramètre n'est modifié.",
    if(length(errors))paste("Calcul interrompu :",paste(errors,collapse=" ; ")) else "Calcul terminé.",
    paste("Durée des diagnostics :",round(proc.time()[3]-began,3),"secondes.")),
    file.path(folder,"bilan.txt"),useBytes=TRUE)
  write.csv(data.frame(path=code_files,md5=unname(code_hash)),file.path(folder,"code_checksums.csv"),row.names=FALSE)
  stopifnot(identical(hash,tools::md5sum(fit_file)),identical(code_hash,tools::md5sum(code_files)))
  print(summary);invisible(summary)
}

if(sys.nframe()==0L)diagnose_deflator_curvature(file.path(
  Sys.getenv("MRT_DEFLATOR_OUTPUT","estimates/refinement_20min_20261126"),"fit.rds"))
