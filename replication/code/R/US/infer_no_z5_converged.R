# Conditional local sandwich inference for the retained AR1 no-z5 model.
# The unregularized criterion curvature is recomputed; no search ridge is used.
source("code/R/US/stabilize_fixed_y4.R")
source("code/R/US/deflator_curvature_diagnostics.R")
source("code/R/JEDC/estimation/inference_helpers.R")

infer_no_z5_converged <- function(fit_file,folder,curvature_file,steps=c(1e-4,5e-5)) {
  if(dir.exists(folder))stop("Choose a fresh inference folder")
  f<-readRDS(fit_file);hash<-tools::md5sum(fit_file)
  stopifnot(f$specification$volatility_mode=="no_z5",identical(f$estimated_parameters,deflator_fit_free_names(f)),f$guard==0)
  ctx<-deflator_context_from_fit(f);map<-deflator_parameter_transforms(names(f$u),ctx)
  boundary<-if(isTRUE(f$boundary_solution$kkt_verified))f$boundary_solution$parameter else character()
  regular<-setdiff(f$estimated_parameters,boundary);p<-length(regular);n<-p+5L
  B<-f$numerical_stabilization$jacobian[regular,regular,drop=FALSE]
  d<-readRDS(curvature_file)
  if(!is.null(d$fit_md5))stopifnot(identical(unname(d$fit_md5),unname(hash)))
  H0<-d$H
  if(nrow(H0)!=p)stop("The curvature file must cover exactly the regular directions")
  eig<-eigen(H0,symmetric=TRUE);stopifnot(min(eig$values)>0)
  A<-B%*%eig$vectors%*%diag(1/sqrt(eig$values));rownames(A)<-regular
  # The three exact moment targets and the two plug-in quarterly means all
  # come from this sample. Their covariance with criterion scores is retained.
  Y<-ctx$observables;T<-nrow(Y)
  mean0<-colMeans(Y[,c("US.infl","US.growth"),drop=FALSE],na.rm=TRUE)
  target0<-c(ctx$reference$target,ctx$reference$kurtosis_target)
  target_scale<-c(.02,.02,.02,.02,.02)
  target_names<-c("log_variance_inflation","log_variance_growth","log_kurtosis_inflation","mean_inflation","mean_growth")
  base_build<-ctx$make_model_padded_no_z5
  prune<-get("prune_disconnected_z5",envir=environment(base_build),inherits=TRUE)
  calls<-0L;changes<-0L;cycle_changes<-0L;base_clip<-base_cycle<-NULL
  dir.create(folder,recursive=TRUE);began<-proc.time()[3]
  evaluate<-function(z) {
    e<-f$eta;e[regular]<-e[regular]+c(A%*%z[seq_len(p)])
    u<-map$to_natural(e);u[names(f$fixed_parameters)]<-f$fixed_parameters
    ref<-ctx$reference
    ref$target[]<-target0[1:2]*exp(target_scale[1:2]*z[p+1:2])
    ref$kurtosis_target<-target0[3]*exp(target_scale[3]*z[p+3L])
    ref$E[grep("^pi.bar",rownames(ref$E)),1]<-mean0+target_scale[4:5]*z[p+4:5]
    build<-base_build;environment(build)<-list2env(list(ref=ref),parent=environment(base_build))
    m<-prune(build(u));k<-ctx$prepare.KF.model(m,Y);v<-k$all.parameters
    ss<-list(nu_t=k$X%*%t(v$mu),H=v$F,N=v$sigma,mu_t=k$X%*%v$A,
      G=t(v$H),M=v$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
    filtered<-ctx$KF_filter_cpp(k$Y,ss,k$indic_pos)
    means<-rowMeans(filtered$Obs.updated[ncol(k$Y)-c(1L,0L),,drop=FALSE])
    clip<-filtered$W.updated[k$indic_pos==1L,,drop=FALSE]==0;cyc<-abs(means)>=.5
    if(is.null(base_clip)){base_clip<<-clip;base_cycle<<-cyc}
    changes<<-changes+as.integer(any(clip!=base_clip))
    cycle_changes<<-cycle_changes+as.integer(any(cyc!=base_cycle))
    # The nonseparable mean-cycle penalty is a deterministic regularizer:
    # its curvature enters the bread, with its total derivative spread equally
    # across dates and removed by centering the empirical score covariance.
    contributions<- -c(filtered$loglik.vector)+ctx$cycle_penalty_function(means)/T
    stopifnot(ctx$sign_penalty_function(m)==0)
    reported<-c(u,Theta1=unname(m$Theta[1,1]),nu1=unname(m$nu[1]),nu2=unname(m$nu[2]),
      Gamma.Y0.r3=unname(m$Gamma.Y0.r[3]),Gamma.Y0.r4=unname(m$Gamma.Y0.r[4]),
      pi.bar1=unname(m$pi.bar[1]),pi.bar2=unname(m$pi.bar[2]),
      Var.Y3=unname(k$P.00[3,3]),Var.Y4=unname(k$P.00[4,4]))
    calls<<-calls+1L
    list(contributions=contributions,reported=reported)
  }
  zero<-numeric(n);base<-evaluate(zero)
  stopifnot(abs(sum(base$contributions)-f$final$original)<1e-7)
  # Choose target increments from their actual diagonal curvature, without
  # modifying the target values or imposing restrictions on their uncertainty.
  for(j in 1:5) {
    plus<-minus<-zero;plus[p+j]<-1e-4;minus[p+j]<- -1e-4
    diagonal<-sum((evaluate(plus)$contributions-base$contributions)+
      (evaluate(minus)$contributions-base$contributions))/1e-8
    target_scale[j]<-target_scale[j]/sqrt(max(abs(diagonal),1))
  }
  ds<-list()
  for(h in steps) {
    changes<-cycle_changes<-0L
    ans<-inference_derivatives(evaluate,n,setNames(rep(1,n),c(paste0("direction_",seq_len(p)),target_names)),
      rep(FALSE,n),h,TRUE)
    ans$clip_changes<-changes;ans$cycle_changes<-cycle_changes;ans$fit_md5<-hash
    saveRDS(ans,file.path(folder,paste0("derivatives_",format(h,scientific=TRUE),".rds")))
    ds[[length(ds)+1L]]<-ans
  }
  IF<-cbind(empirical_target_influence(Y),matrix(0,T,2))
  for(j in 1:2) {
    x<-Y[,c("US.infl","US.growth")[j]];ok<-is.finite(x)
    IF[ok,3+j]<-T/sum(ok)*(x[ok]-mean(x[ok]))
  }
  M<-sweep(IF,2,target_scale,"/")/T
  calculate<-function(d) {
    H<-d$H[seq_len(p),seq_len(p),drop=FALSE]
    ev<-eigen(H,symmetric=TRUE)$values
    if(min(ev)<=0)stop("Unregularized inference curvature is not positive definite")
    inv<-solve(H);cross<-d$H[seq_len(p),p+1:5,drop=FALSE]
    S<-d$contribution_derivatives[,seq_len(p),drop=FALSE];J<-d$output_jacobian
    influence<- -(S+M%*%t(cross))%*%inv%*%t(J[,seq_len(p),drop=FALSE])+
      M%*%t(J[,p+1:5,drop=FALSE])
    fixed<- -S%*%inv%*%t(J[,seq_len(p),drop=FALSE])
    Vs<-lapply(c(0L,4L,8L,12L),function(lag)hac_sum_covariance(influence,lag))
    names(Vs)<-c("0","4","8","12")
    list(H=H,inverse=inv,cross=cross,scores=S,J=J,influence=influence,covariances=Vs,
      fixed_covariance=hac_sum_covariance(fixed,4L),
      curvature_covariance=J[,seq_len(p),drop=FALSE]%*%inv%*%t(J[,seq_len(p),drop=FALSE]),
      eigenvalues=ev,newton_gain=sum(d$gradient[seq_len(p)]*(inv%*%d$gradient[seq_len(p)]))/2)
  }
  results<-lapply(ds,calculate);small<-tail(results,1)[[1]];large<-results[[1]]
  se<-function(V)sqrt(pmax(diag(V),0))
  cholH<-chol(small$H)
  relH<-solve(t(cholH),large$H)%*%solve(cholH)
  rel_eig<-eigen((relH+t(relH))/2,symmetric=TRUE)$values
  restrictions<-f$specification$parameter_restrictions
  fixed_zero<-if(is.null(restrictions))character() else restrictions$zero
  tied<-if(is.null(restrictions))character() else names(restrictions$equalities)
  excluded<-names(base$reported)%in%c(boundary,names(f$fixed_parameters),fixed_zero)
  step_se<-abs(se(small$covariances[["4"]])-se(large$covariances[["4"]]))/
    pmax(se(small$covariances[["4"]]),se(large$covariances[["4"]]),1e-12)
  valid<-max(abs(rel_eig-1))<.1&&max(step_se[!excluded])<.05&&
    all(vapply(ds,function(x)x$clip_changes+x$cycle_changes,integer(1))==0L)&&small$newton_gain<1e-7
  table<-data.frame(parameter=names(base$reported),estimate=c(base$reported),
    se_hac4_targets_estimated=se(small$covariances[["4"]]),
    se_hac4_targets_fixed=se(small$fixed_covariance),se_inverse_hessian_targets_fixed=se(small$curvature_covariance),
    se_hac0=se(small$covariances[["0"]]),se_hac8=se(small$covariances[["8"]]),se_hac12=se(small$covariances[["12"]]),
    step_relative_difference=step_se,
    status=ifelse(names(base$reported)%in%boundary,"boundary_no_symmetric_se",
      ifelse(names(base$reported)%in%c(names(f$fixed_parameters),fixed_zero),"fixed_restriction_no_se",
        if(valid)"numerically_valid_conditional_sandwich" else "provisional_unstable")))
  table$status[table$parameter%in%tied]<-if(valid)"tied_parameter_conditional_sandwich" else "provisional_unstable"
  table[excluded,grep("^se_",names(table))]<-NA_real_
  write.csv(table,file.path(folder,"standard_errors.csv"),row.names=FALSE)
  Q<-small$scores+M%*%t(small$cross)
  eta_influence<- -Q%*%small$inverse%*%t(A)
  eta_covariance<-hac_sum_covariance(eta_influence,4L)
  eta_se<-sqrt(pmax(diag(eta_covariance),0))
  intervals<-data.frame(parameter=regular,estimate=c(f$u[regular]),primitive_se=eta_se,
    lower95=NA_real_,upper95=NA_real_,ordering_boundary_crossed=FALSE)
  for(i in seq_along(regular)) {
    name<-regular[i];j<-match(name,map$table$parameter);type<-map$table$transform[j]
    trans<-function(x)if(type=="log")exp(x) else if(type=="negative_log")-exp(x) else
      if(type=="logit")plogis(x)/map$table$multiplier[j] else x
    ends<-trans(f$eta[name]+c(-1,1)*qnorm(.975)*eta_se[i])
    intervals[i,c("lower95","upper95")]<-range(ends)
    if(name=="Phi.Y.r11")intervals$ordering_boundary_crossed[i]<-max(ends)>f$fixed_parameters[[1]]
  }
  intervals$status<-if(valid)"approximate_conditional_Wald_transformed_scale" else "provisional_unstable"
  write.csv(intervals,file.path(folder,"interior_intervals.csv"),row.names=FALSE)
  write.csv(data.frame(target=target_names,scale=target_scale,
    se_target=hac_sum_covariance(IF,4L)[cbind(1:5,1:5)]^.5/T),
    file.path(folder,"empirical_target_uncertainty.csv"),row.names=FALSE)
  saveRDS(list(table=table,numerically_valid=valid,fit_md5=hash,regular_parameters=regular,
    boundary_parameters=boundary,coordinate_matrix=A,
    empirical_influence=IF,target_scale=target_scale,
    large=large,small=small,intervals=intervals,eta_covariance=eta_covariance,
    relative_hessian_eigenvalues=rel_eig,seconds=proc.time()[3]-began),
    file.path(folder,"inference.rds"))
  writeLines(c(paste("Inférence locale pour le modèle AR1 sans z5 à",length(f$estimated_parameters),"paramètres"), "",
    paste("Validation numérique des deux pas :",valid),
    paste("Spectre relatif des Hessiennes :",paste(range(rel_eig),collapse=" / ")),
    paste("Écart relatif maximal des écarts-types :",max(step_se[!excluded])),
    paste("Gain de Newton local prévu :",small$newton_gain),
    paste("Paramètres au bord, sans écart-type symétrique :",paste(boundary,collapse=", ")),
    "Sandwich Bartlett HAC : quatre trimestres, sensibilité 0/8/12.",
    "Incertitude des deux variances, de la kurtosis et des deux moyennes empiriques incluse, avec covariance des scores.",
    "Écarts-types conditionnels à rho4=0.9999, aux normalisations, aux erreurs de mesure et à la face de frontière éventuelle.",
    "Les restrictions zéro/égalité éventuelles sont conditionnées ; leur choix exploratoire n'est pas inclus dans ces écarts-types.",
    "Le critère conserve la pénalité historique des états négatifs ; la pénalité de cycle moyen est traitée comme régularisation déterministe.",
    "Aucune garde numérique, ridge ou réparation spectrale ne participe à la covariance.",
    "Ce calcul ne valide pas une couverture en petit échantillon ni une inférence inconditionnelle de frontière."),
    file.path(folder,"note_inference.txt"))
  stopifnot(identical(hash,tools::md5sum(fit_file)))
  print(table);print(c(numerically_valid=valid,max_step_difference=max(step_se[!excluded]),newton_gain=small$newton_gain))
  invisible(list(table=table,numerically_valid=valid))
}
