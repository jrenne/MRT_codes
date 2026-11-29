# One-quarter predictive covariance, frozen training parameters, causal states.
source('code/R/US/prepare_covariance_oos.R')
source('code/R/US/dcc_garch_benchmark.R')
source('code/R/JEDC/estimation/inference_helpers.R')

covariance_oos_mrt_path <- function(training_fit,full_data) {
  ctx<-deflator_context_from_fit(training_fit);m<-ctx$make_model(training_fit$u)
  # Use TRAINING targets and noise scales, but apply the fixed measurement map
  # to data arriving after the cutoff. Restore the context's observables after
  # constructing it; no targets or mean levels are recalibrated on test data.
  data<-full_data;data$noise<-training_fit$calendar_data$noise
  prepare<-ctx$prepare.KF.model
  environment(prepare)<-list2env(list(data=data),parent=environment(prepare))
  observables<-data$observables[,colnames(ctx$observables),drop=FALSE]
  k<-prepare(m,observables);v<-k$all.parameters
  stopifnot(max(abs(v$F-m$Phi.X))<1e-12)
  at<-match(c('US.infl','US.growth'),colnames(k$Y))
  G<-t(v$H[,at,drop=FALSE]);expectedG<-t(rbind(m$delta.q,matrix(0,m$q,2)))
  stopifnot(max(abs(G-expectedG))<1e-12)
  ss<-list(nu_t=k$X%*%t(v$mu),H=v$F,N=v$sigma,mu_t=k$X%*%v$A,
    G=t(v$H),M=v$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
  filtered<-ctx$KF_filter_cpp(k$Y,ss,k$indic_pos)
  T<-nrow(k$Y);mean<-matrix(NA_real_,T,2);H<-Hknown<-array(NA_real_,c(2,2,T))
  covariance_error<-mean_error<-0;mineig<-Inf
  for(i in seq_len(T-1L)) {
    state<-filtered$W.updated[,i];P<-filtered$P.updated[[i]]
    Q<-ctx$Qfunction(m,state);Qaffine<-matrix(m$Lambda.0+m$Lambda.1%*%state,length(state),length(state))
    stopifnot(max(abs(Q-Qaffine))<1e-8)
    forecast<-c(m$mu.X+m$Phi.X%*%state)
    mean[i+1L,]<-c(m$pi.bar)+c(G%*%forecast)
    V<-m$Phi.X%*%P%*%t(m$Phi.X)+Q
    R<-diag(ctx$reference$observation_variance,2)
    H[,,i+1L]<-(G%*%V%*%t(G))+R
    Hknown[,,i+1L]<-G%*%Q%*%t(G)+R
    mineig<-min(mineig,min(eigen(H[,,i+1L],symmetric=TRUE)$values))
    covariance_error<-max(covariance_error,abs(H[,,i+1L]-filtered$M.predicted[[i+1L]][at,at]))
    mean_error<-max(mean_error,abs(mean[i+1L,]-filtered$Obs.predicted[at,i+1L]))
  }
  stopifnot(covariance_error<1e-7,mean_error<1e-7,mineig>0)
  # Independent causal-prefix check across the test sample.
  prefix<-min(T-1L,sum(full_data$dates<=as.Date('2015-12-31')))
  prefixSS<-ss;prefixSS$nu_t<-ss$nu_t[1:prefix,,drop=FALSE]
  prefixSS$mu_t<-ss$mu_t[1:prefix,,drop=FALSE];prefixSS$M<-ss$M[1:prefix,,drop=FALSE]
  short<-ctx$KF_filter_cpp(k$Y[1:prefix,,drop=FALSE],prefixSS,k$indic_pos)
  prefix_error<-max(abs(short$W.updated-filtered$W.updated[,1:prefix]))
  stopifnot(prefix_error<1e-10)
  list(mean=mean,H=H,H_known_state=Hknown,observed=k$Y[,at,drop=FALSE],filtered=filtered,
    checks=c(KF_covariance=covariance_error,KF_mean=mean_error,prefix_invariance=prefix_error,
      minimum_predictive_eigenvalue=mineig))
}

covariance_oos_comparison <- function(training_file,reference_file,output,cutoff='2006-12-31') {
  if(dir.exists(output))stop('Choose a fresh output folder')
  f<-readRDS(training_file);base<-readRDS(reference_file)
  hashes<-tools::md5sum(c(training_file,reference_file))
  stopifnot(max(f$calendar_data$dates)<=as.Date(cutoff),length(f$estimated_parameters)==22L,
    f$model$q==4L,identical(f$configuration$horizons,5:8))
  dir.create(output,recursive=TRUE)
  path<-covariance_oos_mrt_path(f,base$calendar_data)
  dates<-base$calendar_data$dates;T<-length(dates)
  training<-dates<=as.Date(cutoff)
  errors<-path$observed-path$mean
  dcc<-fit_dcc11(errors[training,,drop=FALSE])
  dpath<-predict_dcc11_path(dcc,errors)
  # Equality of fixed-parameter past forecasts when future errors are removed.
  prefix<-sum(dates<=as.Date('2015-12-31'))
  short<-predict_dcc11_path(dcc,errors[1:prefix,,drop=FALSE])
  stopifnot(max(abs(as.matrix(short)-as.matrix(dpath[1:prefix,])))<1e-12)
  to_moments<-function(H) {
    a<-t(vapply(2:T,function(i)c(H[1,1,i],H[2,2,i],H[1,2,i]),numeric(3)))
    a<-rbind(rep(NA_real_,3),a)
    data.frame(variance_inflation=a[,1],variance_growth=a[,2],covariance=a[,3],
      correlation=a[,3]/sqrt(a[,1]*a[,2]))
  }
  mrt<-to_moments(path$H);known<-to_moments(path$H_known_state)
  # Four corners: variance source, correlation source. Identical errors/means.
  corners<-list(MRT=cbind(mrt[,1:2],correlation=mrt$correlation),
    DCC=cbind(dpath[,1:2],correlation=dpath$correlation),
    MRT_variances_DCC_correlation=cbind(mrt[,1:2],correlation=dpath$correlation),
    DCC_variances_MRT_correlation=cbind(dpath[,1:2],correlation=mrt$correlation))
  origin<-c(as.Date(NA),dates[-T])
  valid<-!is.na(origin)&origin>as.Date(cutoff)&rowSums(is.finite(errors))==2L
  grid<-which(!is.na(origin)&origin>as.Date(cutoff))
  rows<-list();loss<-list()
  for(name in names(corners)) {
    x<-corners[[name]];covariance<-x$correlation*sqrt(x[,1]*x[,2]);den<-x[,1]*x[,2]-covariance^2
    stopifnot(all(den[valid]>0),all(is.finite(den[valid])))
    qlike<-log(den)+(x[,2]*errors[,1]^2+x[,1]*errors[,2]^2-2*covariance*errors[,1]*errors[,2])/den
    proxy<-errors[,1]*errors[,2]
    mse<-(proxy-covariance)^2
    # Reduced covariance loss cancels the noisy, model-independent proxy^2.
    reduced<-covariance^2-2*proxy*covariance
    loss[[name]]<-data.frame(qlike=qlike,covariance_mse=mse,covariance_reduced=reduced)
    rows[[name]]<-data.frame(model=name,origin=origin,target_survey_date=dates,
      target_quarter=ifelse(is.na(origin),NA,paste0(format(origin,'%Y'),'Q',(as.integer(format(origin,'%m'))-1L)%/%3L+1L)),
      inflation=path$observed[,1],growth=path$observed[,2],
      common_mean_inflation=path$mean[,1],common_mean_growth=path$mean[,2],
      error_product=proxy,variance_inflation=x[,1],variance_growth=x[,2],correlation=x$correlation,
      covariance=covariance,qlike=qlike,covariance_mse=mse,evaluated=valid)
  }
  records<-do.call(rbind,rows)
  summary<-do.call(rbind,lapply(names(corners),function(name) {
    x<-rows[[name]][valid,]
    data.frame(model=name,n=nrow(x),mean_qlike=mean(x$qlike),covariance_mse=mean(x$covariance_mse),
      mean_covariance=mean(x$covariance),mean_correlation=mean(x$correlation))
  }))
  compare<-function(first,second,label,metric='qlike',subset=rep(TRUE,T)) {
    d<-loss[[first]][[metric]]-loss[[second]][[metric]]
    mask<-valid&subset;mu<-mean(d[mask]);influence<-rep(0,length(grid))
    good<-mask[grid];influence[good]<-d[grid][good]-mu
    se<-sqrt(hac_sum_covariance(matrix(influence,ncol=1),4L)[1,1])/sum(mask)
    data.frame(comparison=label,metric=metric,n=sum(mask),gain_second=mu,se_hac4=se,
      lower95=mu-qnorm(.975)*se,upper95=mu+qnorm(.975)*se)
  }
  comparisons<-list()
  for(metric in c('qlike','covariance_reduced')) {
    comparisons[[length(comparisons)+1L]]<-compare('DCC','MRT','Total: DCC minus MRT',metric)
    comparisons[[length(comparisons)+1L]]<-compare('DCC','DCC_variances_MRT_correlation','MRT correlation at DCC variances',metric)
    comparisons[[length(comparisons)+1L]]<-compare('MRT_variances_DCC_correlation','MRT','MRT correlation at MRT variances',metric)
    comparisons[[length(comparisons)+1L]]<-compare('DCC','MRT_variances_DCC_correlation','MRT variances at DCC correlation',metric)
    comparisons[[length(comparisons)+1L]]<-compare('DCC_variances_MRT_correlation','MRT','MRT variances at MRT correlation',metric)
    for(period in c('2007-2019','2020-2026','excluding2020')) {
      mask<-switch(period,'2007-2019'=origin<as.Date('2020-01-01'),
        '2020-2026'=origin>=as.Date('2020-01-01'),excluding2020=format(origin,'%Y')!='2020')
      mask[is.na(mask)]<-FALSE
      comparisons[[length(comparisons)+1L]]<-compare('DCC','MRT',paste('Total:',period),metric,mask)
      comparisons[[length(comparisons)+1L]]<-compare('DCC','DCC_variances_MRT_correlation',
        paste('MRT correlation at DCC variances:',period),metric,mask)
      comparisons[[length(comparisons)+1L]]<-compare('MRT_variances_DCC_correlation','MRT',
        paste('MRT correlation at MRT variances:',period),metric,mask)
    }
  }
  comparisons<-do.call(rbind,comparisons)
  write.csv(summary,file.path(output,'scores.csv'),row.names=FALSE)
  write.csv(comparisons,file.path(output,'score_comparisons.csv'),row.names=FALSE)
  write.csv(records,file.path(output,'forecasts_and_outcomes.csv'),row.names=FALSE)
  mean_checks<-do.call(rbind,lapply(c('training','evaluation'),function(period) {
    mask<-if(period=='training')training&rowSums(is.finite(errors))==2L else valid
    data.frame(period=period,variable=c('inflation','growth'),n=sum(mask),
      bias=colMeans(errors[mask,,drop=FALSE]),rmse=sqrt(colMeans(errors[mask,,drop=FALSE]^2)))
  }))
  write.csv(mean_checks,file.path(output,'common_mean_diagnostics.csv'),row.names=FALSE)
  write.csv(data.frame(check=names(path$checks),value=path$checks),file.path(output,'forecast_checks.csv'),row.names=FALSE)
  params<-rbind(data.frame(block='GARCH_inflation',parameter=names(dcc$margins[[1]]$par),value=dcc$margins[[1]]$par),
    data.frame(block='GARCH_growth',parameter=names(dcc$margins[[2]]$par),value=dcc$margins[[2]]$par),
    data.frame(block='DCC',parameter=names(dcc$par),value=dcc$par))
  write.csv(params,file.path(output,'dcc_parameters.csv'),row.names=FALSE)
  write.csv(data.frame(training_cutoff=cutoff,training_rows=nrow(f$calendar_data$observables),
    criterion=f$final$original,numerical_convergence_verified=isTRUE(f$numerical_stabilization$screen),
    last_scaled_score=f$numerical_stabilization$max_score,
    last_step_agreement=f$numerical_stabilization$step_agreement),
    file.path(output,'mrt_training_status.csv'),row.names=FALSE)
  write.csv(data.frame(block=c('inflation','growth','correlation'),
    selected_kind=c(dcc$margins[[1]]$kind,dcc$margins[[2]]$kind,dcc$kind),
    initial_variance=c(if(is.null(dcc$margins[[1]]$initial_variance))NA_real_ else dcc$margins[[1]]$initial_variance,
      if(is.null(dcc$margins[[2]]$initial_variance))NA_real_ else dcc$margins[[2]]$initial_variance,NA_real_)),
    file.path(output,'dcc_selected_blocks.csv'),row.names=FALSE)
  write.csv(dcc$starts,file.path(output,'dcc_multistart.csv'),row.names=FALSE)
  for(j in 1:2)write.csv(dcc$margins[[j]]$starts,file.path(output,paste0('garch_',j,'_multistart.csv')),row.names=FALSE)
  saveRDS(list(training_file=training_file,reference_file=reference_file,source_md5=hashes,
    cutoff=cutoff,dcc=dcc,mrt=mrt,mrt_known_state=known,losses=loss,valid=valid,
    forecast_mean=path$mean,errors=errors,dates=dates,origin=origin,
    summary=summary,comparisons=comparisons,
    common_mean='One-step filtered MRT mean supplied to BOTH covariance methods.',
    inference_scope='HAC4 score-difference uncertainty conditional on frozen fitted parameters; exploratory split and specification.'),
    file.path(output,'comparison.rds'))
  writeLines(c('Premier essai pseudo-hors-echantillon : covariance inflation / PIB, taux trimestriels au trimestre suivant.',
    paste('Parametres et calibrations estimes exclusivement sur les dates <=',cutoff),
    'Parametres fixes ensuite; les filtres mettent a jour les etats avec les observations nouvellement disponibles.',
    paste('Convergence numerique de la reestimation MRT verifiee:',isTRUE(f$numerical_stabilization$screen)),
    'Les dates du fichier sont celles des enquetes; la realisation macro de chaque ligne porte sur le trimestre precedent.',
    'Une prevision a origine Q est donc evaluee avec la realisation du trimestre Q disponible a l enquete Q+1.',
    'Moyenne commune: prevision filtree du modele MRT, pour isoler les differences de covariance.',
    'Le benchmark est backward-looking pour les variances/correlations; sa moyenne commune utilise l information SPF du MRT.',
    'MRT: covariance predictive comprenant incertitude sur l etat et bruit de mesure macro fixe .15/.20.',
    'Aucun etat lisse ou observation SPF 4Q utilise. Les moments macro, moyennes et erreurs SPF sont recalibres sur training.',
    'DCC(1,1), deux GARCH(1,1), QML gaussienne en deux etapes, et candidats CCC/ARCH aux frontieres naturelles.',
    'Une eventuelle limite IGARCH/EWMA (omega=0, a+b=1) est estimee explicitement avec variance initiale libre; aucun cap de persistance.',
    'Qbar est la moyenne training des produits de residus standardises, sans recentrage additionnel de la moyenne commune.',
    'Valeurs manquantes: recursion sur esperance du carre/produit de l innovation, aucun trimestre supprime du calendrier.',
    'QLIKE = log(det H) + e transpose H inverse e. Perte covariance seule = (e_pi*e_g - H12)^2.',
    'Les differences de la perte reduite covariance sont exactement celles du MSE; le terme commun (e_pi*e_g)^2 est retire.',
    'Hybrides: memes moyennes et memes realisations; variances/correlations echangees separement.',
    'Comparaisons: gain positif en faveur de la seconde methode; HAC Bartlett 4 trimestres, calendrier manquant conserve.',
    'Pas de couverture garantie en petit echantillon ni propagation de l incertitude des parametres dans ces IC de score.',
    'Specification, rho4 et schema de mesure selectionnes precedemment sur l ensemble des donnees: exercice exploratoire conditionnel.',
    paste('Initialisation:',f$prediction_experiment$initialization),
    'Serie pseudo-temps-reel issue des vintages historiques disponibles dans le cache actuel; pas de reconstitution des fichiers tels que distribues alors.'),
    file.path(output,'method.txt'))
  stopifnot(identical(hashes,tools::md5sum(c(training_file,reference_file))))
  print(params);print(summary);print(comparisons)
  invisible(list(summary=summary,comparisons=comparisons))
}
