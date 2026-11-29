# New US workflow: deflator, contemporaneous vintages, known published past.
# Run from MRT_codes. Default prepares/evaluates; explicitly set seconds to fit.
source("code/R/JEDC/estimation/setup.R")
source("code/R/JEDC/estimation/parameters.R")
source("code/R/US/deflator_calendar_context.R")
source("code/R/US/deflator_refinement.R")
source("code/R/US/deflator_smooth_context.R")

run_deflator_calendar <- function(seconds = 0, horizons = 5:8, output = NULL,
    resume_file = NULL, data_file = NULL, start_file = NULL, cycle_penalty_mode = NULL,
    solver_profile = "alternating", loading_sign_mode = NULL, moment_mode = NULL,
    filter_mode = NULL, smoothing_relative_width = NULL, variance_mode = NULL) {
  solver_profile<-match.arg(solver_profile,c("alternating","refine"))
  if (length(seconds)!=1L || !is.finite(seconds) || seconds<0) stop("Invalid time budget.")
  if (is.null(output)) output <- file.path("results/US/deflator_calendar",format(Sys.time(),"%Y%m%d_%H%M%S"))
  if (dir.exists(output)) stop("Choose a new output directory; existing results are preserved.")
  if(!is.null(resume_file)&&(!is.null(data_file)||!is.null(start_file)))
    stop("Exact resume cannot be combined with a data update or a different start.")
  if(xor(is.null(data_file),is.null(start_file)))stop("A data update needs both data_file and start_file.")
  current_file<-"estimates/current_specification.rds"
  if(is.null(resume_file)&&is.null(start_file)&&is.null(data_file)&&
     identical(horizons,5:8)&&file.exists(current_file)) {
    current<-readRDS(current_file)
    stopifnot(identical(unname(tools::md5sum(current$fit_file)),current$fit_md5))
    resume_file<-current$fit_file
  }
  previous_file <- if(!is.null(resume_file))resume_file else if(!is.null(start_file))start_file else
    "estimates/templates/reference.rds"
  previous <- readRDS(previous_file)
  previous_penalty_mode<-deflator_fit_penalty_mode(previous)
  previous_loading_mode<-deflator_fit_loading_mode(previous)
  previous_moment_mode<-deflator_fit_moment_mode(previous)
  previous_filter_mode<-deflator_fit_filter_mode(previous)
  previous_variance_mode<-deflator_fit_variance_mode(previous)
  if(is.null(cycle_penalty_mode))cycle_penalty_mode<-previous_penalty_mode
  if(is.null(loading_sign_mode))loading_sign_mode<-previous_loading_mode
  if(is.null(moment_mode))moment_mode<-previous_moment_mode
  if(is.null(filter_mode))filter_mode<-previous_filter_mode
  if(is.null(variance_mode))variance_mode<-previous_variance_mode
  variance_mode<-match.arg(variance_mode,c("stationary","expected_sample"))
  moment_mode<-match.arg(moment_mode,c("three","four"))
  filter_mode<-match.arg(filter_mode,c("historical","c2"))
  if(length(deflator_fit_fixed_parameters(previous))) {
    if(is.null(resume_file)||!identical(previous$configuration$horizons,horizons)||
       cycle_penalty_mode!=previous_penalty_mode||loading_sign_mode!=previous_loading_mode||
       moment_mode!=previous_moment_mode||filter_mode!=previous_filter_mode||
       variance_mode!=previous_variance_mode||!is.null(smoothing_relative_width))
      stop("The fixed-Y4 candidate requires an exact resume with its saved specification.")
    if(seconds>0&&(solver_profile=="refine"||!is.null(previous$numerical_stabilization))) {
      source("code/R/US/stabilize_fixed_y4.R")
      return(invisible(stabilize_fixed_y4(resume_file,output,seconds)$model))
    }
    source("code/R/US/fixed_y4_estimation.R")
    return(run_fixed_y4_estimation(seconds,output,resume_file))
  }
  if(previous_moment_mode=="four"&&moment_mode=="three")stop("Resume a three-moment fit to restore three-moment coordinates.")
  if(!is.null(resume_file)) {
    stopifnot(identical(previous$configuration$horizons,horizons),
      !is.null(previous$calendar_data),!is.null(previous$eta))
    checks<-read.csv(file.path(dirname(resume_file),"input_checksums.csv"))
    stopifnot(all(unname(tools::md5sum(checks$path))==checks$md5))
  }
  updated_data<-if(is.null(data_file))NULL else readRDS(data_file)
  ctx <- deflator_calendar_context(previous$reference_file,horizons,
    if(!is.null(resume_file))previous$calendar_data else updated_data,cycle_penalty_mode,loading_sign_mode,moment_mode,
    variance_mode=variance_mode)
  starting_u<-if(moment_mode!=previous_moment_mode)ctx$encode_deflator_four_moments(previous$u) else previous$u
  prepared <- if(!is.null(data_file)) {
    stopifnot(identical(previous$configuration$horizons,horizons),
      length(updated_data$dates)>length(previous$calendar_data$dates))
    candidate<-tryCatch(ctx$make_model(starting_u),error=function(e)NULL)
    if(!is.null(candidate))list(u=starting_u,model=candidate,
      changes=data.frame(parameter=character(),before=numeric(),after=numeric())) else
      prepare_deflator_start(ctx,starting_u,previous$new_targets$target)
  } else if(is.null(resume_file))
    prepare_deflator_start(ctx,starting_u,readRDS(previous$reference_file)$target) else
    list(u=starting_u,model=ctx$make_model(starting_u),
      changes=data.frame(parameter=character(),before=numeric(),after=numeric()))
  smoothing<-list(mode=filter_mode)
  if(filter_mode=="c2") {
    relative<-if(is.null(smoothing_relative_width)) {
      if(previous_filter_mode=="c2")previous$smoothing$relative_width else .001
    } else smoothing_relative_width
    stopifnot(length(relative)==1L,is.finite(relative),relative>=0)
    if(previous_filter_mode=="c2") {
      if(previous$smoothing$relative_width==0&&relative!=0)stop("A positive reference band is required to rescale a zero-width fit.")
      width<-if(previous$smoothing$relative_width==0)previous$smoothing$width else
        previous$smoothing$width*relative/previous$smoothing$relative_width
    } else {
      k<-ctx$prepare.KF.model(prepared$model,ctx$observables)
      width<-numeric(length(k$indic_pos))
      width[k$indic_pos==1]<-relative*ctx$stationary_z_mean(ctx$Model.to.model(prepared$model))
    }
    install_deflator_c2(ctx,width);ctx$filter_mode<-"c2"
    smoothing<-list(mode="c2",width=width,relative_width=relative,stable_linear_algebra=TRUE,
      reference="Fixed reference widths, rescaled only by an explicit change of relative width")
  }
  map <- parameter_transforms(names(prepared$u),ctx$saved$mu,ctx$loading_sign_mode)
  eta <- if(is.null(resume_file)||moment_mode!=previous_moment_mode)map$to_primitive(prepared$u) else previous$eta
  if(!is.null(resume_file)&&previous_loading_mode!=loading_sign_mode) {
    encoded<-map$to_primitive(prepared$u)
    free_loadings<-grepl("^delta[.][tc]",names(eta))
    eta[free_loadings]<-encoded[free_loadings]
  }
  stopifnot(max(abs(map$to_natural(eta)-prepared$u))<1e-14)
  initial <- ctx$evaluate_model(prepared$model,TRUE)
  previous_start<-NULL
  if(!is.null(resume_file)) {
    old_ctx<-deflator_context_from_fit(previous)
    previous_start<-old_ctx$evaluate_model(old_ctx$make_model(previous$u),TRUE)
    stopifnot(abs(previous_start$original-previous$final$original)<1e-7,
      abs(old_ctx$coordinate_guard(previous$eta)$value-previous$guard)<1e-10,
      identical(ctx$model_md5,previous$model_md5),
      identical(initial$kf$Y,previous_start$kf$Y))
    if(moment_mode==previous_moment_mode&&variance_mode==previous_variance_mode)
      stopifnot(identical(initial$kf$all.parameters,previous_start$kf$all.parameters))
  }
  prior_seconds<-if(is.null(resume_file))0 else if(is.null(previous$total_seconds))previous$seconds else previous$total_seconds
  message("Starting criterion: ",format(initial$original,digits=14),
    if(!is.null(data_file))"; previous deflator start, updated data and exact constraints" else
      if(is.null(resume_file))"; prepared start" else if(previous_loading_mode!=loading_sign_mode)
        "; same natural parameters, re-encoded loading coordinates" else if(moment_mode!=previous_moment_mode)
          "; parameters projected onto four exact moments" else if(variance_mode!=previous_variance_mode)
            "; same free coordinates, new variance calibration" else "; exact saved eta resumed without rescaling")
  message("Cycle penalty: ",previous_penalty_mode," -> ",cycle_penalty_mode)
  message("Loading signs: ",previous_loading_mode," -> ",loading_sign_mode,
    if(previous_loading_mode!=loading_sign_mode)"; natural loadings preserved, optimizer coordinates re-encoded" else "")
  message("Exact moments: ",previous_moment_mode," -> ",moment_mode,"; filter: ",previous_filter_mode," -> ",filter_mode)
  message("Variance targets: ",previous_variance_mode," -> ",variance_mode)
  dir.create(output,recursive=TRUE)
  data <- ctx$calendar_data
  saveRDS(data,file.path(output,"calendar_data.rds"))
  for(j in 1:2) write.csv(data$series[[j]]$audit,
    file.path(output,paste0(c("deflator","real_output")[j],"_vintage_audit.csv")),row.names=FALSE)
  write.csv(prepared$changes,file.path(output,"starting_point_changes.csv"),row.names=FALSE)
  inputs<-unique(c(if(!is.null(data$source_files))data$source_files else
    c("data/US/raw/PQvQd.xlsx","data/US/raw/ROUTPUTQvQd.xlsx",
      "data/processed/survey.DATA.US.with.param.xlsx"),data_file,previous_file,previous$reference_file))
  write.csv(data.frame(path=inputs,md5=unname(tools::md5sum(inputs))),file.path(output,"input_checksums.csv"),row.names=FALSE)
  state<-new.env();state$eta<-eta;state$raw<-initial$original
  state$guard<-ctx$coordinate_guard(eta)$value;state$total<-state$raw+state$guard
  state$calls<-0L;state$invalid<-0L;state$stages<-list();state$progress<-list();state$phase<-"start"
  began<-proc.time()[3];deadline<-began+seconds
  checkpoint<-function()saveRDS(list(eta=state$eta,u=map$to_natural(state$eta),
    original=state$raw,guard=state$guard,seconds=proc.time()[3]-began,
    calls=state$calls,invalid=state$invalid,phase=state$phase,
    previous_seconds=prior_seconds,total_seconds=prior_seconds+proc.time()[3]-began),file.path(output,"checkpoint.rds"))
  objective<-function(eta) {
    if(proc.time()[3]>=deadline)stop(structure(list(message="Trial time budget reached",call=NULL),
      class=c("deflator_budget","error","condition")))
    state$calls<-state$calls+1L
    answer<-tryCatch({
      raw<-ctx$criterion(map$to_natural(eta));guard<-ctx$coordinate_guard(eta)$value
      if(!is.finite(raw+guard))stop("Nonfinite criterion")
      if(raw+guard<state$total){state$eta<-eta;state$raw<-raw;state$guard<-guard;state$total<-raw+guard}
      raw+guard
    },error=function(e){state$invalid<-state$invalid+1L;1e12})
    if(state$calls%%200L==0L){
      state$progress[[length(state$progress)+1L]]<-data.frame(seconds=proc.time()[3]-began,
        evaluations=state$calls,original=state$raw,guard=state$guard,phase=state$phase)
      checkpoint();message(round(proc.time()[3]-began,1)," s; criterion ",signif(state$raw,10),"; ",state$phase)
    }
    answer
  }
  if(seconds>0&&solver_profile=="refine") {
    deflator_refinement_optimizer(state,objective,began,deadline,checkpoint,ctx$coordinate_guard)
  } else if(seconds>0) for(cycle in 1:10) {
    for(method in c("Nelder-Mead","nlminb","Nelder-Mead")) {
      if(proc.time()[3]>=deadline)break
      t0<-proc.time()[3];before<-state$raw;before_total<-state$total;state$phase<-paste(cycle,method)
      answer<-tryCatch(if(method=="nlminb")nlminb(state$eta,objective,
        control=list(iter.max=40L,eval.max=2000L)) else optim(state$eta,objective,
        method=method,control=list(maxit=2000L)),deflator_budget=function(e)e,error=function(e)e)
      state$stages[[length(state$stages)+1L]]<-data.frame(cycle=cycle,method=method,
        seconds=proc.time()[3]-t0,code=if(inherits(answer,"error"))NA_integer_ else answer$convergence,
        original_before=before,original_after=state$raw,total_gain=before_total-state$total,
        message=if(inherits(answer,"error"))conditionMessage(answer) else if(is.null(answer$message))"" else answer$message)
      checkpoint()
    }
    if(proc.time()[3]>=deadline)break
  }
  elapsed<-proc.time()[3]-began
  u<-map$to_natural(state$eta);model<-ctx$make_model(u)
  final<-ctx$evaluate_model(model,TRUE)
  variance<-ctx$stationary_observable_moments(model)$variance[1:2]+ctx$reference$observation_variance
  kurtosis<-3+rowSums(ctx$quarterly_fourth_contributions(ctx$Model.to.model(model)))/variance^2
  calibrated_variance<-if(variance_mode=="expected_sample")
    ctx$deflator_expected_sample_variances(model,ctx$reference$observation_variance,ctx$sample_variance_design) else variance
  stopifnot(max(abs(calibrated_variance-ctx$reference$target))<1e-8,
    max(abs(kurtosis[if(moment_mode=="four")1:2 else 1]-ctx$reference$kurtosis_target))<1e-8)
  counts<-colSums(is.finite(ctx$observables))
  write.csv(data.frame(observable=names(counts),n=unname(counts)),file.path(output,"coverage.csv"),row.names=FALSE)
  sd<-final$kf$all.parameters$delta[1,]
  write.csv(data.frame(observable=colnames(ctx$observables),standard_deviation=sd),
    file.path(output,"measurement_errors.csv"),row.names=FALSE)
  write.csv(data.frame(variable=c("deflator","real_output"),variance=variance,kurtosis=kurtosis),
    file.path(output,"stationary_moments.csv"),row.names=FALSE)
  write.csv(data.frame(variable=c("deflator","real_output"),variance_target=c(ctx$reference$target),
    calibrated_variance=c(calibrated_variance),mode=variance_mode),
    file.path(output,"variance_calibration.csv"),row.names=FALSE)
  write.csv(data.frame(parameter=names(u),start=unname(prepared$u),candidate=unname(u)),
    file.path(output,"parameters.csv"),row.names=FALSE)
  write.csv(data.frame(date=data$dates,as.data.frame(data$offsets,check.names=FALSE)),
    file.path(output,"known_contributions.csv"),row.names=FALSE)
  stages<-if(length(state$stages))do.call(rbind,state$stages) else data.frame()
  write.csv(stages,file.path(output,"optimizer_stages.csv"),row.names=FALSE)
  if(length(state$progress))write.csv(do.call(rbind,state$progress),file.path(output,"progress.csv"),row.names=FALSE)
  saveRDS(list(u=u,eta=state$eta,model=model,configuration=ctx$horizon_config,
    reference_file=previous$reference_file,new_targets=ctx$reference[c("target","kurtosis_target","observation_variance")],
    calendar_data=data,model_md5=ctx$model_md5,initial=initial[setdiff(names(initial),"kf")],
    final=final[setdiff(names(final),"kf")],guard=state$guard,seconds=elapsed,stages=stages,
    resume_file=resume_file,data_file=data_file,start_file=start_file,criterion_spec=ctx$criterion_spec,smoothing=smoothing,
    coordinate_spec=list(loading_sign_mode=loading_sign_mode,table=map$table),
    optimization=list(profile=solver_profile,controlled_gradient=solver_profile=="refine",
      gradient_step=if(solver_profile=="refine")1e-6 else NA_real_,
      nlminb_iteration_limit=if(solver_profile=="refine")250L else 40L,
      final_nlminb_iteration_limit=if(solver_profile=="refine")2000L else NA_integer_,
      final_budget_fraction=if(solver_profile=="refine").3 else NA_real_,
      stationarity_screen=if(is.null(state$stationarity_screen))FALSE else state$stationarity_screen),
    criterion_transition=list(from=previous_penalty_mode,to=cycle_penalty_mode,
      loading_signs_from=previous_loading_mode,loading_signs_to=loading_sign_mode,
      moments_from=previous_moment_mode,moments_to=moment_mode,filter_from=previous_filter_mode,filter_to=filter_mode,
      variance_from=previous_variance_mode,variance_to=variance_mode,
      previous_start=if(is.null(previous_start))NULL else previous_start[setdiff(names(previous_start),"kf")]),
    previous_seconds=prior_seconds,total_seconds=prior_seconds+elapsed),file.path(output,"fit.rds"))
  checkpoint()
  writeLines(c("US : déflateur et horizons calendaires, passé publié traité comme connu",
    paste("Horizons :",paste(horizons,collapse=", "),"trimestres ; plafond 8Q."),
    if(identical(horizons,5:8))"4Q est exclu des données et du filtre d'estimation ; diagnostic ultérieur seulement." else
      "Configuration expérimentale avec horizons supplémentaires.",
    "Densités PGDP et inflation réalisée du déflateur ; aucune réalisation CPI dans ce modèle.",
    "État à Q-1 pour l'enquête Q ; niveaux publiés issus du millésime de cette enquête.",
    "La cible annuelle est l'approximation existante par la moyenne de quatre taux sur quatre trimestres.",
    "Sa contribution passée complète est retirée des moyennes observées ; les trois cumulants futurs sont recalculés.",
    "Les révisions futures et l'incertitude sur la partie publiée sont ignorées (approche 1).",
    "Les erreurs trimestrielles fixes 0.15 et 0.20 restent des hypothèses explicites ; les erreurs SPF sont recalibrées.",
    if(moment_mode=="four")"Deux variances empiriques et deux kurtosis imposées exactement par des systèmes algébriques." else
      "Deux variances empiriques et kurtosis du déflateur recalculées sur les réalisations.",
    paste("Filtre :",filter_mode,if(filter_mode=="c2")paste("; largeur relative fixe",smoothing$relative_width) else ""),
    paste("Calibration des deux variances :",variance_mode,
      "; kurtosis de l'inflation conservée comme restriction stationnaire, pas correction de kurtosis en échantillon fini."),
    "Les estimations CPI et leurs caches sont historiques et n'ont pas été remplacés.",
    paste("Observations scalaires :",sum(counts)),
    paste("Critère de départ / candidat :",format(initial$original,digits=13),"/",format(final$original,digits=13)),
    paste("Pénalité d'états négatifs au départ / candidat :",format(initial$negative_state_penalty,digits=10),"/",format(final$negative_state_penalty,digits=10)),
    paste("Critère gaussien négatif final :",format(final$gaussian_negative_loglik,digits=12)),
    paste("Pénalité de cycle finale :",format(final$cycle_penalty,digits=12)),
    paste("Spécification de la pénalité de cycle :",cycle_penalty_mode),
    paste("Contraintes de signe des chargements libres :",loading_sign_mode),
    paste("Profil d'optimisation :",solver_profile),
    paste("Garde numérique finale :",state$guard),
    paste("Durée d'optimisation :",elapsed,"s ; évaluations :",state$calls),
    paste("Durée cumulée d'optimisation :",prior_seconds+elapsed,"s."),
    if(!is.null(resume_file))paste("Reprise des paramètres économiques sans reprojection du candidat :",resume_file) else
      if(!is.null(data_file))paste("Données actualisées :",data_file,"; départ depuis le candidat déflateur :",start_file) else
        "Départ préparé depuis le modèle historique.",
    if(seconds>0)"Essai borné : convergence non certifiée, aucune inférence recalculée." else "Préparation seulement : aucune optimisation."),
    file.path(output,"bilan.txt"),useBytes=TRUE)
  stopifnot(identical(ctx$model_md5,tools::md5sum(ctx$canonical_file)))
  message("Results: ",normalizePath(output));invisible(model)
}

if(sys.nframe()==0L) {
  seconds<-as.numeric(Sys.getenv("MRT_DEFLATOR_SECONDS","0"))
  output<-Sys.getenv("MRT_DEFLATOR_OUTPUT","")
  mode<-Sys.getenv("MRT_DEFLATOR_HORIZONS","5:8")
  resume<-Sys.getenv("MRT_DEFLATOR_RESUME","")
  data_file<-Sys.getenv("MRT_DEFLATOR_DATA_FILE","")
  start_file<-Sys.getenv("MRT_DEFLATOR_START","")
  penalty_mode<-Sys.getenv("MRT_DEFLATOR_CYCLE_PENALTY","")
  solver_profile<-Sys.getenv("MRT_DEFLATOR_SOLVER_PROFILE","alternating")
  loading_mode<-Sys.getenv("MRT_DEFLATOR_LOADING_SIGNS","")
  moment_mode<-Sys.getenv("MRT_DEFLATOR_MOMENTS","")
  filter_mode<-Sys.getenv("MRT_DEFLATOR_FILTER","")
  relative_width<-Sys.getenv("MRT_DEFLATOR_C2_WIDTH","")
  variance_mode<-Sys.getenv("MRT_DEFLATOR_VARIANCE_MODE","")
  if(!mode%in%c("1:8","4:8","5:8"))stop("MRT_DEFLATOR_HORIZONS must be 5:8, 1:8 or 4:8")
  run_deflator_calendar(seconds,switch(mode,"1:8"=1:8,"4:8"=4:8,"5:8"=5:8),if(nzchar(output))output else NULL,
    if(nzchar(resume))resume else NULL,if(nzchar(data_file))data_file else NULL,
    if(nzchar(start_file))start_file else NULL,if(nzchar(penalty_mode))penalty_mode else NULL,solver_profile,
    if(nzchar(loading_mode))loading_mode else NULL,
    if(nzchar(moment_mode))moment_mode else NULL,if(nzchar(filter_mode))filter_mode else NULL,
    if(nzchar(relative_width))as.numeric(relative_width) else NULL,
    if(nzchar(variance_mode))variance_mode else NULL)
}
