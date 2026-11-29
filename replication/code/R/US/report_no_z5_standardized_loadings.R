# All trend-increment/cycle loadings per unconditional SD of Y, including
# uncertainty of state variances and their covariance with the loadings.
source('code/R/US/stabilize_fixed_y4.R')
source('code/R/JEDC/estimation/inference_helpers.R')
report_no_z5_standardized_loadings <- function(fit_file,folder) {
  if(dir.exists(folder))stop('Choose a fresh output folder')
  f<-readRDS(fit_file);hash<-tools::md5sum(fit_file)
  a<-readRDS(file.path(dirname(fit_file),'uncertainty/inference.rds'))
  stopifnot(a$numerically_valid,identical(unname(a$fit_md5),unname(hash)),length(f$estimated_parameters)==22L,
    is.null(f$specification$parameter_restrictions),f$model$q==4L)
  ctx<-deflator_context_from_fit(f);map<-deflator_parameter_transforms(names(f$u),ctx)
  regular<-a$regular_parameters;p<-length(regular);A<-a$coordinate_matrix
  Y<-ctx$observables;T<-nrow(Y);means<-colMeans(Y[,c('US.infl','US.growth'),drop=FALSE],na.rm=TRUE)
  target0<-c(ctx$reference$target,ctx$reference$kurtosis_target)
  base_build<-ctx$make_model_padded_no_z5
  prune<-get('prune_disconnected_z5',envir=environment(base_build),inherits=TRUE)
  names16<-c(paste0('delta.t',1:8),paste0('delta.c',1:8))
  evaluate<-function(z) {
    e<-f$eta;e[regular]<-e[regular]+c(A%*%z[seq_len(p)])
    u<-map$to_natural(e);u[names(f$fixed_parameters)]<-f$fixed_parameters
    ref<-ctx$reference
    ref$target[]<-target0[1:2]*exp(a$target_scale[1:2]*z[p+1:2])
    ref$kurtosis_target<-target0[3]*exp(a$target_scale[3]*z[p+3L])
    ref$E[grep('^pi.bar',rownames(ref$E)),1]<-means+a$target_scale[4:5]*z[p+4:5]
    build<-base_build;environment(build)<-list2env(list(ref=ref),parent=environment(base_build))
    m<-prune(build(u));k<-ctx$prepare.KF.model(m,Y)
    sdY<-sqrt(diag(k$P.00)[1:4]);raw<-cbind(m$delta.t,m$delta.c)
    std<-sweep(raw,1,sdY,'*')
    c(setNames(c(std),names16),setNames(sdY,paste0('sd.Y',1:4)))
  }
  zero<-numeric(p+5L);values<-evaluate(zero)
  M<-sweep(a$empirical_influence,2,a$target_scale,'/')/T
  calculate<-function(h,inf) {
    J<-matrix(0,length(values),p+5L,dimnames=list(names(values),NULL))
    for(j in seq_len(ncol(J))) {
      plus<-minus<-zero;plus[j]<-h;minus[j]<- -h
      J[,j]<-(evaluate(plus)-evaluate(minus))/(2*h)
    }
    influence<- -(inf$scores+M%*%t(inf$cross))%*%inf$inverse%*%t(J[,seq_len(p),drop=FALSE])+
      M%*%t(J[,p+1:5,drop=FALSE])
    V<-hac_sum_covariance(influence,4L)
    list(J=J,influence=influence,covariance=V,se=sqrt(pmax(diag(V),0)),step=h)
  }
  large<-calculate(1e-4,a$large);small<-calculate(5e-5,a$small)
  relative<-abs(small$se-large$se)/pmax(small$se,large$se,1e-12)
  # Independent product-rule check against previously audited joint covariance.
  est<-setNames(a$table$estimate,a$table$parameter);V<-a$small$covariances[['4']]
  comparisons<-numeric()
  for(name in c('delta.t3','delta.t7','delta.c7','delta.t4','delta.t8','delta.c4')) {
    vn<-if(name%in%c('delta.t3','delta.t7','delta.c7'))'Var.Y3' else 'Var.Y4'
    g<-setNames(numeric(length(est)),names(est));g[name]<-sqrt(est[vn]);g[vn]<-est[name]/(2*sqrt(est[vn]))
    expected<-sqrt(c(t(g)%*%V%*%g))
    comparisons[name]<-abs(small$se[name]-expected)/max(expected,1e-12)
  }
  stopifnot(max(relative)<.05,max(comparisons)<1e-4)
  raw<-c(f$model$delta.t,f$model$delta.c)
  table<-data.frame(parameter=names16,factor=rep(paste0('Y',1:4),4),
    component=rep(c('trend_increment','trend_increment','cycle','cycle'),each=4),
    variable=rep(c('deflator','real_output','deflator','real_output'),each=4),
    raw_loading=raw,raw_loading_estimated=names16%in%f$estimated_parameters,
    standardized_loading=values[1:16],se_hac4=small$se[1:16],
    lower95=values[1:16]-qnorm(.975)*small$se[1:16],
    upper95=values[1:16]+qnorm(.975)*small$se[1:16],
    absolute_wald_ratio=ifelse(small$se[1:16]>0,abs(values[1:16])/small$se[1:16],NA_real_),
    se_step_difference=relative[1:16])
  table$status<-ifelse(raw==0 & !table$raw_loading_estimated,'structural_zero',
    ifelse(table$raw_loading_estimated,'estimated_loading','fixed_raw_normalization_estimated_state_sd'))
  structural<-table$status=='structural_zero'
  table[structural,c('se_hac4','lower95','upper95','absolute_wald_ratio')]<-NA_real_
  state<-data.frame(factor=paste0('Y',1:4),unconditional_sd=values[17:20],se_hac4=small$se[17:20])
  dir.create(folder,recursive=TRUE)
  write.csv(table,file.path(folder,'standardized_loadings.csv'),row.names=FALSE)
  write.csv(state,file.path(folder,'state_standard_deviations.csv'),row.names=FALSE)
  saveRDS(list(table=table,state_sd=state,large=large,small=small,fit_md5=hash,
    max_se_step_difference=max(relative),product_rule_check=comparisons),file.path(folder,'standardized_loadings.rds'))
  writeLines(c('Standardisation: delta_ij * sqrt(Var(Y_i)) avec variance inconditionnelle du modele.',
    'Tendance: chargement dans la VARIATION de tendance; cycle: chargement dans le NIVEAU du cycle.',
    'Les sorties restent dans leurs unites originales; aucune division par l ecart-type du prix/PIB.',
    'Propagation par la fonction d influence complete: HAC4, trois moments empiriques et deux moyennes avec leurs covariances.',
    'Les normalisations brutes non nulles ont un ecart-type standardise car la variance du facteur est estimee.',
    'Les zeros structurels ne sont pas des coefficients estimes precisement.',
    'Inference locale conditionnelle a rho4=0.9999, a la face Gamma1=0 et aux autres choix du modele de reference.',
    'Les rapports coefficient/ecart-type sont indicatifs de precision locale; ils ne prouvent pas une identification forte.',
    paste('Difference maximale des SE entre pas:',max(relative)),
    paste('Erreur relative maximale du controle independant par produit:',max(comparisons))),file.path(folder,'method.txt'))
  stopifnot(identical(hash,tools::md5sum(fit_file)))
  print(table,digits=7);print(state,digits=7)
  invisible(table)
}
if(sys.nframe()==0L) {
  p<-'estimates/retained/fit.rds'
  report_no_z5_standardized_loadings(p,file.path(dirname(p),'standardized_loadings'))
}
