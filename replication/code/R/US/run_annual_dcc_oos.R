source('code/R/US/covariance_annual_helpers.R')
run_annual_dcc_oos <- function(root='estimates/covariance',draws=100000L,output_name='annual_comparison_final') {
  reference<-'estimates/retained/fit.rds'
  training_file<-file.path(root,'training_fit.rds');f<-readRDS(training_file);base<-readRDS(reference)
  hashes<-tools::md5sum(c(training_file,reference));data<-base$calendar_data;dates<-data$dates;T<-length(dates)
  output<-file.path(root,output_name);if(dir.exists(output))stop('Choose a fresh output folder')
  dir.create(output,recursive=TRUE)
  Y<-data$observables[,c('US.infl','US.growth')];train<-dates<=as.Date('2006-12-31')
  stopifnot(max(f$calendar_data$dates)<=as.Date('2006-12-31'))
  mrt<-mrt_annual_forecast(f,data);var<-fit_covariance_var1(Y,train)
  dcc<-fit_dcc11(var$errors[train,,drop=FALSE]);dpath<-predict_dcc11_path(dcc,var$errors)
  hv<-as.matrix(dpath[,1:2]);z<-var$errors/sqrt(hv);qpath<-dcc11_path(z,dcc$qbar,dcc$par[1],dcc$par[2])$Q_predicted
  set.seed(20261127);normal<-array(rnorm(draws*2*4),c(draws,2,4))
  records<-list();mc<-list();counter<-0L
  for(h in c(1L,4L))for(i in which(dates>as.Date('2006-12-31') & seq_along(dates)<=T-h)) {
    if(any(!is.finite(Y[i,])))next
    x<-Y[i,];mean_var<-c(0,0)
    for(k in seq_len(h)){x<-c(var$intercept+var$A%*%x);mean_var<-mean_var+x}
    HD<-dcc_var_annual_covariance(dcc,hv[i+1,],qpath[,,i+1],var$A,h,normal)
    HM<-mrt$forecasts[[as.character(h)]]$H[,,i];mean_mrt<-mrt$forecasts[[as.character(h)]]$mean[i,]
    M<-list(MRT=HM,DCC=HD$H)
    rho<-vapply(M,function(V)V[1,2]/sqrt(prod(diag(V))),numeric(1))
    for(name in c('MRT_variances_DCC_correlation','DCC_variances_MRT_correlation')) {
      vsource<-if(startsWith(name,'MRT'))'MRT' else 'DCC';rsource<-if(vsource=='MRT')'DCC' else 'MRT'
      V<-diag(diag(M[[vsource]]));V[1,2]<-V[2,1]<-rho[rsource]*sqrt(prod(diag(V)));M[[name]]<-V
    }
    target_types<-if(h==1L)'sum_quarterly_vintages' else c('sum_quarterly_vintages','verification_vintage')
    for(target_type in target_types) {
      if(target_type=='sum_quarterly_vintages') {
        future<-Y[i+seq_len(h),,drop=FALSE]
        if(any(!is.finite(future)))next
        target<-colSums(future)
      } else {
        future<-lapply(data$series,function(s)s$published[i+h,as.character((1-h):0)])
        if(any(!is.finite(unlist(future))))next
        target<-vapply(future,sum,numeric(1))
      }
      for(mean_source in c('MRT','VAR')) {
        mu<-if(mean_source=='MRT')mean_mrt else mean_var;e<-target-mu;proxy<-prod(e)
        for(name in names(M)) {
          V<-M[[name]];stopifnot(min(eigen(V,symmetric=TRUE)$values)>0)
          counter<-counter+1L
          records[[counter]]<-data.frame(origin=dates[i],origin_index=i,end_survey_date=dates[i+h],horizon=h,
            model=name,target_type=target_type,mean_source=mean_source,
            mean_inflation=mu[1],mean_growth=mu[2],target_inflation=target[1],target_growth=target[2],
            error_product=proxy,variance_inflation=V[1,1],variance_growth=V[2,2],
            covariance=V[1,2],correlation=V[1,2]/sqrt(prod(diag(V))),
            covariance_mse=(proxy-V[1,2])^2,covariance_reduced=V[1,2]^2-2*proxy*V[1,2],
            qlike=as.numeric(determinant(V,logarithm=TRUE)$modulus)+c(t(e)%*%solve(V,e)))
        }
      }
    }
    mc[[length(mc)+1L]]<-data.frame(origin=dates[i],horizon=h,covariance_mc_se=HD$mc_se_covariance)
  }
  d<-do.call(rbind,records);d$origin<-as.Date(d$origin);summary<-list();comparisons<-list()
  keys<-unique(d[c('horizon','target_type','mean_source')])
  pairs<-list(total=c('DCC','MRT'),correlation_at_DCC_variances=c('DCC','DCC_variances_MRT_correlation'),
    correlation_at_MRT_variances=c('MRT_variances_DCC_correlation','MRT'),
    variances_at_DCC_correlation=c('DCC','MRT_variances_DCC_correlation'),
    variances_at_MRT_correlation=c('DCC_variances_MRT_correlation','MRT'))
  for(j in seq_len(nrow(keys))) {
    key<-keys[j,];x<-subset(d,horizon==key$horizon&target_type==key$target_type&mean_source==key$mean_source)
    for(name in unique(x$model)) {
      y<-x[x$model==name,]
      summary[[length(summary)+1L]]<-data.frame(key,model=name,n=nrow(y),
        covariance_mse=mean(y$covariance_mse),qlike=mean(y$qlike),
        mean_covariance=mean(y$covariance),mean_correlation=mean(y$correlation))
    }
    for(label in names(pairs))for(metric in c('qlike','covariance_reduced')) {
      first<-x[x$model==pairs[[label]][1],];second<-x[x$model==pairs[[label]][2],]
      stopifnot(identical(first$origin_index,second$origin_index))
      values<-first[[metric]]-second[[metric]];mu<-mean(values)
      grid<-which(dates>as.Date('2006-12-31') & seq_along(dates)<=T-key$horizon)
      influence<-numeric(length(grid));influence[match(first$origin_index,grid)]<-values-mu
      lag<-max(4L,2L*key$horizon);se<-sqrt(hac_sum_covariance(matrix(influence,ncol=1),lag)[1,1])/length(values)
      comparisons[[length(comparisons)+1L]]<-data.frame(key,comparison=label,metric=metric,n=length(values),
        gain_MRT=mu,se_hac=se,lower95=mu-qnorm(.975)*se,upper95=mu+qnorm(.975)*se,hac_lag=lag)
    }
  }
  summary<-do.call(rbind,summary);comparisons<-do.call(rbind,comparisons)
  write.csv(d,file.path(output,'forecasts.csv'),row.names=FALSE)
  write.csv(summary,file.path(output,'scores.csv'),row.names=FALSE)
  write.csv(comparisons,file.path(output,'score_comparisons.csv'),row.names=FALSE)
  write.csv(do.call(rbind,mc),file.path(output,'monte_carlo_precision.csv'),row.names=FALSE)
  write.csv(var$coefficients,file.path(output,'var_coefficients.csv'))
  write.csv(data.frame(block=c('inflation','growth','correlation'),kind=c(dcc$margins[[1]]$kind,dcc$margins[[2]]$kind,dcc$kind)),
    file.path(output,'dcc_selected_blocks.csv'),row.names=FALSE)
  saveRDS(list(training_file=training_file,reference_file=reference,source_md5=hashes,
    scores=summary,comparisons=comparisons,var=var,dcc=dcc,draws=draws,seed=20261127,
    aggregation_identity_error=mrt$aggregation_identity_error,
    training_convergence_verified=isTRUE(f$numerical_stabilization$screen),numerical_guard=f$guard),
    file.path(output,'comparison.rds'))
  writeLines(c('Horizon 4 = cumul des quatre taux trimestriels FUTURS, ni taux trimestriel a t+4, ni cible annuelle calendaire SPF.',
    'Benchmark: VAR(1) pour la dynamique des moyennes et DCC-GARCH(1,1) pour les innovations.',
    'VAR et DCC estimes exclusivement avant 2007; memes parametres fixes ensuite. Mean_source MRT ou VAR est COMMUN aux quatre covariances.',
    'DCC annuel: somme des covariances futures des innovations ponderees par les reponses du VAR; simulation gaussienne Rao-Blackwellisee.',
    'MRT annuel: recursion affine augmentee du cumul, avec incertitude sur etat filtre et quatre bruits de mesure.',
    'Audit: egalite avec la representation du glissement sur quatre trimestres en date terminale et avec le calcul a un pas.',
    'Cible principale sum_quarterly_vintages: somme des taux de chaque trimestre observes dans leur millesime contemporain.',
    'Sensibilite verification_vintage: quatre taux calcules dans le meme millesime de verification terminal.',
    'Les origines a realisations initiales manquantes et les cibles non disponibles ne sont pas notees; calendrier DCC conserve.',
    'Moyennes communes aux quatre matrices pour chaque mean_source; analyse VAR commune fournie en sensibilite.',
    'HAC 8 trimestres a horizon annuel, HAC 4 a un pas. Les fenetres annuelles se chevauchent.',
    'Comparaison exploratoire: reestimation MRT avant 2007 NON certifiee convergee; garde numerique active sur un petit parametre.',
    'Ne pas interpreter ces chiffres comme une preuve de superiorite ou une validation definitive de covariance.',
    'Le modele retenu a 22 parametres sur echantillon complet reste inchange.'),file.path(output,'method.txt'))
  stopifnot(identical(hashes,tools::md5sum(c(training_file,reference))))
  print(subset(summary,mean_source=='MRT'&target_type=='sum_quarterly_vintages'))
  print(subset(comparisons,mean_source=='MRT'&target_type=='sum_quarterly_vintages'))
  invisible(list(scores=summary,comparisons=comparisons))
}
if(sys.nframe()==0L)run_annual_dcc_oos()
