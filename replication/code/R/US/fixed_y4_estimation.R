# Adopt and resume an explicitly fixed Y4 persistence. Uses the tested profile
# optimizer to remove rho4 from estimation and retain rho3 <= rho4 ordering.
source("code/R/US/profile_y4_persistence.R")

write_fixed_y4_files <- function(fit,folder,source_file) {
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  ctx<-deflator_context_from_fit(fit)
  fixed<-deflator_fit_fixed_parameters(fit);free<-deflator_fit_free_names(fit)
  count<-if(identical(fit$specification$volatility_mode,"no_z5"))22L else
    if(identical(fit$specification$volatility_mode,"ar2_y1_profile"))22L else
    if(fit$specification$volatility_mode%in%c("single_z2_y3","trend_y1"))23L else
    if(identical(fit$specification$volatility_mode,"variance_reuse"))24L else 26L
  restrictions<-fit$specification$parameter_restrictions
  if(!is.null(restrictions)) {
    stopifnot(fit$specification$volatility_mode=="no_z5")
    count<-count-length(c(restrictions$zero,names(restrictions$equalities)))
  }
  stopifnot(length(fixed)==1L,fit$u["Phi.Y.r16"]==fixed[[1]],length(free)==count,
    fit$u["Phi.Y.r11"]<=fixed[[1]]+1e-12)
  model<-ctx$make_model(fit$u);v<-ctx$evaluate_model(model,TRUE)
  stopifnot(abs(v$original-fit$final$original)<1e-7)
  fit$model<-model;fit$criterion_spec<-ctx$criterion_spec
  if(!is.null(restrictions))fit$eta<-deflator_parameter_transforms(names(fit$u),ctx)$to_primitive(fit$u)
  fit$estimated_parameters<-free
  fit$estimation_restrictions<-list(fixed_parameters=fixed,
    ordering="Phi.Y.r11 <= Phi.Y.r16; Y4 labels the more persistent factor",
    parameter_restrictions=restrictions)
  fit$optimization<-list(profile="fixed_y4",free_parameters=count,fixed_parameters=fixed,
    stationarity_screen=FALSE)
  if(!is.null(fit$numerical_stabilization)) {
    fit$optimization$profile<-"fixed_y4_stabilized"
    fit$optimization$curvature_coordinate_screen<-fit$numerical_stabilization$screen
  }
  saveRDS(fit,file.path(folder,"fit.rds"))
  inputs<-unique(c(source_file,fit$reference_file,ctx$canonical_file,
    "data/processed/all_mat_sparse_4_5_new.RData",fit$calendar_data$source_files,
    fit$calendar_data$measurement_quality$audit_file))
  write.csv(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),
    file.path(folder,"input_checksums.csv"),row.names=FALSE)
  write.csv(data.frame(parameter=names(fit$u),value=c(fit$u),estimated=names(fit$u)%in%free),
    file.path(folder,"parameters.csv"),row.names=FALSE)
  write.csv(data.frame(parameter=names(fixed),value=c(fixed),estimated=FALSE),
    file.path(folder,"fixed_parameters.csv"),row.names=FALSE)
  map<-deflator_parameter_transforms(names(fit$u),ctx)
  write.csv(transform(map$table,estimated=parameter%in%free),
    file.path(folder,"coordinate_transforms.csv"),row.names=FALSE)
  variance<-ctx$stationary_observable_moments(model)$variance[1:2]+ctx$reference$observation_variance
  kurtosis<-3+rowSums(ctx$quarterly_fourth_contributions(ctx$Model.to.model(model)))/variance^2
  stopifnot(max(abs(variance-fit$new_targets$target))<1e-8,
    abs(kurtosis[1]-fit$new_targets$kurtosis_target)<1e-8)
  write.csv(data.frame(variable=c("deflator","real_output"),variance=variance,kurtosis=kurtosis),
    file.path(folder,"stationary_moments.csv"),row.names=FALSE)
  if(!file.exists(file.path(folder,"progress.csv")))write.csv(data.frame(seconds=0,
    original=fit$final$original,guard=fit$guard),file.path(folder,"progress.csv"),row.names=FALSE)
  saveRDS(list(u=fit$u,eta=fit$eta,original=fit$final$original,guard=fit$guard,
    fixed_parameters=fixed,estimated_parameters=free,seconds=fit$seconds),file.path(folder,"checkpoint.rds"))
  writeLines(c("Spécification retenue : persistance de Y4 fixée", "",
    paste("Phi.Y.r16 =",format(fixed[[1]],digits=15),"; exclu de l'optimisation."),
    paste(count,"autres paramètres libres ; ordre rho3 <= rho4 conservé pour les facteurs échangeables."),
    paste("Source :",source_file),paste("Critère :",format(fit$final$original,digits=14)),
    paste("Filtre :",deflator_fit_filter_mode(fit),"; contraintes :",deflator_fit_moment_mode(fit),
      "; variances :",deflator_fit_variance_mode(fit)),
    "Déflateur, 5Q–8Q, signes des delta libres, pénalité PIB continue ; 4Q hors estimation.",
    paste("Les reprises héritent du paramètre fixé et utilisent",count,"paramètres libres."),
    if(identical(fit$specification$volatility_mode,"shared_z4"))
      "Essai sans z5 : quatre coefficients Theta supplémentaires, opposés par paire, partagent z1–z4 avec Y3/Y4." else
      if(identical(fit$specification$volatility_mode,"trend_y1"))
        "Essai sans z5 : seul delta.t[1,1] ajouté ; Y1 entre dans la variation de tendance des prix ; Theta initial conservé." else
      if(identical(fit$specification$volatility_mode,"single_z2_y3"))
        "Essai sans z5 : un seul chargement libre Theta[3,2] = b.z2.Y3 * Theta[1,2] ; normalisation inflation de Y3 conservée." else
      if(identical(fit$specification$volatility_mode,"ar2_y1_profile"))
        paste("Profil AR2 de Y1 : a2 =",fit$specification$ar2_y1$a2,"fixé ; 22 paramètres de nuisance réestimés, quatre z, 18 états.") else
      if(identical(fit$specification$volatility_mode,"variance_reuse"))
        "Essai sans z5 : deux parts de variance font intervenir z1-z4 dans les innovations de Y3/Y4 ; bas de Theta nul." else
      if(identical(fit$specification$volatility_mode,"no_z5"))"Essai sans z5 : Y3 et Y4 ont des innovations gaussiennes à variance constante." else
        "Spécification à cinq facteurs de volatilité.",
    "Les dérivées et une éventuelle inférence sont conditionnelles à cette valeur fixée.",
    "La convergence et les écarts-types ne sont pas validés par la fixation du paramètre.",
    if(fit$seconds<.1)"Adoption seulement : aucune nouvelle optimisation." else
      paste("Temps de cette reprise :",fit$seconds,"secondes.")),file.path(folder,"bilan.txt"),useBytes=TRUE)
  invisible(fit)
}

activate_fixed_y4_fit <- function(path) {
  f<-readRDS(path)
  stopifnot(identical(f$fixed_parameters,c(Phi.Y.r16=.9999)),
    identical(f$configuration$horizons,5:8),length(f$estimated_parameters)==26L,
    f$u["Phi.Y.r16"]==.9999)
  current<-"estimates/current_specification.rds"
  if(file.exists(current)&&!file.exists(file.path(dirname(path),"previous_current_specification.rds")))
    file.copy(current,file.path(dirname(path),"previous_current_specification.rds"))
  manifest<-list(fit_file=path,fit_md5=unname(tools::md5sum(path)),
    fixed_parameters=f$fixed_parameters,horizons=5:8,criterion=f$final$original,
    description="User-selected deflator specification; fixed rho4=0.9999; 26 free nuisance parameters")
  saveRDS(manifest,current)
  writeLines(c(paste("Candidat courant :",path),"Persistance de Y4 fixée à 0.9999 ; 26 paramètres libres.",
    paste("Critère :",format(f$final$original,digits=14))),
    "estimates/current_specification.txt")
  invisible(manifest)
}

adopt_fixed_y4 <- function(source_file,folder,rho=.9999,activate=TRUE) {
  if(dir.exists(folder))stop("Choose a new adoption directory.")
  f<-readRDS(source_file);hash<-tools::md5sum(source_file)
  stopifnot(abs(f$u["Phi.Y.r16"]-rho)<1e-14,
    deflator_fit_loading_mode(f)=="unrestricted",deflator_fit_moment_mode(f)=="three",
    deflator_fit_variance_mode(f)=="stationary",identical(f$configuration$horizons,5:8))
  f$fixed_parameters<-c(Phi.Y.r16=rho);f$u["Phi.Y.r16"]<-rho
  f$source_profile<-f$profile;f$profile<-NULL
  f$resume_file<-source_file;f$initial<-f$final;f$seconds<-0;f$stages<-data.frame()
  f<-write_fixed_y4_files(f,folder,source_file)
  if(activate)activate_fixed_y4_fit(file.path(folder,"fit.rds"))
  stopifnot(identical(hash,tools::md5sum(source_file)))
  invisible(f)
}

run_fixed_y4_estimation <- function(seconds,output,resume_file) {
  if(dir.exists(output))stop("Choose a fresh output directory.")
  f<-readRDS(resume_file);fixed<-deflator_fit_fixed_parameters(f)
  stopifnot(identical(names(fixed),"Phi.Y.r16"),f$u["Phi.Y.r16"]==fixed[[1]])
  checks<-read.csv(file.path(dirname(resume_file),"input_checksums.csv"))
  stopifnot(all(unname(tools::md5sum(checks$path))==checks$md5))
  ctx<-deflator_context_from_fit(f)
  if(seconds>0) {
    scale<-setNames(rep(1,length(f$eta)),names(f$eta))
    load<-grepl("^delta[.][tc]",names(scale));scale[load]<-pmax(abs(f$u[load]),.02)
    f$profile_source_file<-resume_file
    f<-y4_profile_pass(ctx,f,list(f$u),fixed[[1]],scale,seconds,output,1L)
    f$fixed_parameters<-fixed
  } else {
    f$initial<-f$final;f$seconds<-0;f$stages<-data.frame();f$resume_file<-resume_file
  }
  write_fixed_y4_files(f,output,resume_file)
  message("Fixed-Y4 results: ",normalizePath(output))
  invisible(f$model)
}
