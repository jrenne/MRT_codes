# Approach 1: every published quarterly growth rate is a known constant.
# Historical CPI replication and its empirical restrictions are kept separate.
deflator_cycle_penalty <- function(cycle_means, mode="legacy") {
  mode<-match.arg(mode,c("legacy","gdp_squared_hinge","both_squared_hinge"))
  if(length(cycle_means)!=2L||any(!is.finite(cycle_means)))stop("Invalid cycle means.")
  terms<-ifelse(abs(cycle_means)>=.5,100*cycle_means^2,0)
  if(mode=="gdp_squared_hinge")terms[2]<-100*pmax(abs(cycle_means[2])-.5,0)^2
  if(mode=="both_squared_hinge")terms<-100*pmax(abs(cycle_means)-.5,0)^2
  sum(terms)
}

deflator_fit_penalty_mode <- function(fit) {
  if(is.null(fit$criterion_spec$cycle_penalty_mode))"legacy" else fit$criterion_spec$cycle_penalty_mode
}

deflator_fit_loading_mode <- function(fit) {
  if(is.null(fit$criterion_spec$loading_sign_mode))"legacy" else fit$criterion_spec$loading_sign_mode
}

deflator_fit_moment_mode <- function(fit) {
  if(is.null(fit$criterion_spec$moment_mode))"three" else fit$criterion_spec$moment_mode
}

deflator_fit_filter_mode <- function(fit) {
  if(is.null(fit$smoothing$mode))"historical" else fit$smoothing$mode
}

deflator_fit_variance_mode <- function(fit) {
  if(is.null(fit$criterion_spec$variance_mode))"stationary" else fit$criterion_spec$variance_mode
}

deflator_fit_fixed_parameters <- function(fit) {
  if(is.null(fit$fixed_parameters))numeric() else fit$fixed_parameters
}

deflator_fit_free_names <- function(fit) {
  r<-fit$specification$parameter_restrictions
  removed<-if(is.null(r))character() else c(r$zero,names(r$equalities))
  setdiff(names(fit$u),c(names(deflator_fit_fixed_parameters(fit)),removed))
}

deflator_delta_sign_penalty <- function(model,mode="legacy") {
  mode<-match.arg(mode,c("legacy","unrestricted"))
  if(mode=="unrestricted")return(0)
  sum(abs(sign(model$delta.c[,1])-sign(model$delta.t[,1]))>1)*10000+
    sum(abs(sign(model$delta.c[,2])-sign(model$delta.t[,2]))>1)*10000
}

deflator_loading_guard <- function(eta,mode="legacy") {
  mode<-match.arg(mode,c("legacy","unrestricted"))
  if(mode=="legacy")return(coordinate_guard(eta))
  # A numerical log-coordinate guard must not become a magnitude restriction
  # on the unrestricted loadings, which now use their natural coordinates.
  free_loadings<-grepl("^delta[.][tc]",names(eta))
  at<-eta;at[free_loadings]<-0
  result<-coordinate_guard(at);result$gradient[free_loadings]<-0
  result
}

deflator_parameter_transforms <- function(parameter_names,ctx) {
  if(is.function(ctx$parameter_map))ctx$parameter_map(parameter_names) else
    parameter_transforms(parameter_names,ctx$saved$mu,ctx$loading_sign_mode)
}

deflator_y3_normalization <- function(fit) {
  if(is.null(fit$specification$y3_normalization))"gdp_cycle" else fit$specification$y3_normalization
}

# Change only Y3's units. A zero loading in the destination chart cannot serve
# as a normalization; the new inflation chart itself allows delta.c7 = 0.
deflator_y3_recoordinate <- function(u,from="gdp_cycle",to="inflation_cycle") {
  from<-match.arg(from,c("gdp_cycle","inflation_cycle"))
  to<-match.arg(to,c("gdp_cycle","inflation_cycle"))
  if(from==to)return(u)
  old<-if(from=="gdp_cycle")"delta.c3" else "delta.c7"
  new<-if(to=="gdp_cycle")"delta.c3" else "delta.c7"
  s<-unname(u[old]);stopifnot(length(s)==1L,is.finite(s),s!=0)
  u[c("delta.t3","delta.t7")]<-u[c("delta.t3","delta.t7")]/s
  u[old]<-1/s;names(u)[names(u)==old]<-new
  u
}

deflator_context_from_fit <- function(fit) {
  fit$reference_file <- "estimates/templates/reference.rds"
  ctx<-deflator_calendar_context(fit$reference_file,
  fit$configuration$horizons,fit$calendar_data,deflator_fit_penalty_mode(fit),deflator_fit_loading_mode(fit),
  deflator_fit_moment_mode(fit),deflator_fit_filter_mode(fit),fit$smoothing$width,deflator_fit_variance_mode(fit),
  deflator_fit_fixed_parameters(fit))
  if(identical(fit$specification$volatility_mode,"no_z5")) {
    source("code/R/US/deflator_no_z5.R",local=TRUE)
    install_deflator_no_z5(ctx,fit$specification$prototype_u,deflator_y3_normalization(fit))
    if(isTRUE(fit$specification$gaussian_y1_direct)) {
      source("code/R/US/deflator_no_z5_natural_variance.R",local=TRUE)
      install_no_z5_natural_variance(ctx,names(fit$u))
    }
    if(isTRUE(fit$specification$gaussian_y2_direct)) {
      source("code/R/US/deflator_no_z5_natural_variance.R",local=TRUE)
      install_no_z5_natural_variance(ctx,names(fit$u),"Gamma.Y0.r2")
    }
    if(identical(fit$specification$amplitude_coordinates,"stationary_variance")) {
      source("code/R/US/deflator_stationary_amplitude_coordinates.R",local=TRUE)
      install_stationary_amplitude_coordinates(ctx,names(fit$u))
    }
    if(isTRUE(fit$specification$stable_diagonal_algebra)) {
      source("code/R/US/deflator_analytic_stationary_moments.R",local=TRUE)
      install_stable_diagonal_algebra(ctx)
    }
    if(!is.null(fit$specification$parameter_restrictions)) {
      source("code/R/US/deflator_no_z5_restrictions.R",local=TRUE)
      install_no_z5_restrictions(ctx,names(fit$u),fit$specification$parameter_restrictions)
    }
  }
  if(identical(fit$specification$volatility_mode,"shared_z4")) {
    source("code/R/US/deflator_shared_z4.R",local=TRUE)
    install_deflator_shared_z4(ctx,fit$specification$prototype_u)
  }
  if(identical(fit$specification$volatility_mode,"single_z2_y3")) {
    source("code/R/US/deflator_single_z2_y3.R",local=TRUE)
    install_deflator_single_z2_y3(ctx,fit$specification$prototype_u,deflator_y3_normalization(fit))
  }
  if(identical(fit$specification$volatility_mode,"trend_y1")) {
    source("code/R/US/deflator_trend_y1.R",local=TRUE)
    install_deflator_trend_y1(ctx,fit$specification$prototype_u,deflator_y3_normalization(fit))
  }
  if(identical(fit$specification$volatility_mode,"ar2_y1_profile")) {
    source("code/R/US/deflator_ar2_y1.R",local=TRUE)
    install_deflator_ar2_y1(ctx,fit$specification$prototype_u,fit$specification$ar2_y1$a2,
      isTRUE(fit$specification$ar2_y1$gaussian_y1_direct))
  }
  if(identical(fit$specification$volatility_mode,"variance_reuse")) {
    source("code/R/US/deflator_variance_reuse.R",local=TRUE)
    install_deflator_variance_reuse(ctx,fit$specification$prototype_u)
  }
  if(!is.null(fit$specification$survey_moment_orders)) {
    source("code/R/JEDC/retained_moment_variants.R",local=TRUE)
    install_retained_moment_variant(ctx,fit$specification$survey_moment_orders)
  }
  ctx
}

deflator_calendar_context <- function(reference_file, horizons = 5:8, data = NULL,
    cycle_penalty_mode="legacy",loading_sign_mode="legacy",moment_mode="three",
    filter_mode="historical",smoothing_width=NULL,variance_mode="stationary",fixed_parameters=numeric()) {
  if (!identical(horizons, 1:8) && !identical(horizons, 4:8) && !identical(horizons, 5:8))
    stop("Choose 5:8 (reference), 1:8 or 4:8; maximum horizon is 8Q.")
  ctx <- estimation_context(reference_file)
  cycle_penalty_mode<-match.arg(cycle_penalty_mode,c("legacy","gdp_squared_hinge","both_squared_hinge"))
  loading_sign_mode<-match.arg(loading_sign_mode,c("legacy","unrestricted"))
  moment_mode<-match.arg(moment_mode,c("three","four"))
  filter_mode<-match.arg(filter_mode,c("historical","c2"))
  variance_mode<-match.arg(variance_mode,c("stationary","expected_sample"))
  if(variance_mode=="expected_sample"&&moment_mode!="three")stop("Expected-sample experiment uses the three-moment coordinates.")
  ctx$variance_mode<-variance_mode
  if(length(fixed_parameters))stopifnot(identical(names(fixed_parameters),"Phi.Y.r16"),
    is.finite(fixed_parameters[1]),fixed_parameters[1]>0,fixed_parameters[1]<1)
  ctx$fixed_parameters<-fixed_parameters
  ctx$moment_mode<-moment_mode;ctx$filter_mode<-filter_mode
  ctx$project_positive<-function(x,indices)pmax(x,0)
  ctx$loading_sign_mode<-loading_sign_mode
  ctx$sign_penalty_function<-function(model)deflator_delta_sign_penalty(model,loading_sign_mode)
  ctx$coordinate_guard<-function(eta)deflator_loading_guard(eta,loading_sign_mode)
  ctx$cycle_penalty_function<-function(cycle_means)deflator_cycle_penalty(cycle_means,cycle_penalty_mode)
  ctx$criterion_spec<-list(cycle_penalty_mode=cycle_penalty_mode,loading_sign_mode=loading_sign_mode,moment_mode=moment_mode,
    variance_mode=variance_mode,kurtosis_basis="stationary_observed",
    threshold=.5,coefficient=100,
    inflation=if(cycle_penalty_mode=="both_squared_hinge")"100*max(abs(m)-0.5,0)^2" else
      "100*m^2 if abs(m)>=0.5, zero otherwise",
    gdp=if(cycle_penalty_mode=="legacy")"100*m^2 if abs(m)>=0.5, zero otherwise" else "100*max(abs(m)-0.5,0)^2")
  sys.source("code/R/US/deflator_calendar_data.R", envir = ctx)
  data <- if (is.null(data)) ctx$build_deflator_calendar_data() else data
  sys.source("code/R/US/deflator_sample_variance_constraints.R",envir=ctx)
  design<-ctx$deflator_sample_variance_design(data$observables,data$dates)
  ctx$sample_variance_design<-design
  original_prepare <- ctx$prepare.KF.model
  if(!is.null(data$survey_sd_multipliers)) {
    sys.source("code/R/US/deflator_bin_quality.R",envir=ctx)
    ctx$criterion_spec$survey_measurement_quality<-data$measurement_quality
  }
  ref <- ctx$reference
  ref$target <- ctx$empirical_quarterly_variances(data$observables)
  ref$kurtosis_target <- ctx$empirical_inflation_kurtosis(data$observables)
  sys.source("code/R/US/deflator_four_moment_constraints.R",envir=ctx)
  if(moment_mode=="four")ref$kurtosis_target<-ctx$empirical_deflator_kurtoses(data$observables)
  # These existing fixed standard deviations are explicit assumptions, not
  # inherited CPI variance/kurtosis targets. They remain configurable here.
  ref$observation_variance <- c("Inflation qoq" = .15^2, "GDP growth qoq" = .2^2)
  means <- colMeans(data$observables[, c("US.infl", "US.growth")], na.rm = TRUE)
  mean_rows <- grep("^pi.bar", rownames(ref$E))
  stopifnot(length(mean_rows) == 2L)
  ref$E[mean_rows, 1] <- unname(means)
  ctx$reference <- ref
  ctx$calendar_data <- data
  size <- length(horizons)
  ctx$H <- cbind(horizons, horizons)
  ctx$nbr.horizon.max <- size
  ctx$select.inflation.types <- array(0, c(size, 2L, 4L))
  ctx$select.inflation.types[, , 3L] <- 1111
  columns <- colnames(data$observables)
  survey_horizon <- suppressWarnings(as.integer(sub(".*[.]([1-8])Q[.].*", "\\1", columns)))
  keep <- !grepl("[.]([1-8])Q[.]",columns) | survey_horizon%in%horizons
  ctx$observables <- data$observables[, keep, drop = FALSE]
  ctx$horizon_config <- list(name = paste0("deflator_",min(horizons),"q_8q"),
    horizons = horizons, inflation_measure = data$inflation_measure,
    information_convention = data$information_convention, known_past = TRUE,
    diagnostic_horizons = if(identical(horizons,5:8))4L else integer())
  ctx$make_model <- function(u) {
    if(length(fixed_parameters)) {
      if(any(abs(u[names(fixed_parameters)]-fixed_parameters)>1e-14))
        stop("Y4 persistence is fixed in this specification.")
      u[names(fixed_parameters)]<-fixed_parameters
      if(u["Phi.Y.r11"]>fixed_parameters[[1]]+1e-12)
        stop("Ordering violation: Y4 is the most persistent factor.")
    }
    if(variance_mode=="expected_sample") {
      model<-ctx$decode_deflator_sample_variances(u,ref$template,ref$E,ref$free,
        ctx$saved$n,ctx$saved$m,ctx$saved$q,ctx$saved$r,5L,"infl.gdp",ctx$all_mat,
        ref$target,ref$observation_variance,ref$kurtosis_target,design)
    } else {
      decode<-if(moment_mode=="four")ctx$decode_deflator_four_moments else ctx$decode_three_moment_free
      model <- decode(u, ref$template, ref$E, ref$free,
        ctx$saved$n, ctx$saved$m, ctx$saved$q, ctx$saved$r, 5L,
        "infl.gdp", ctx$all_mat, ref$target, ref$observation_variance, ref$kurtosis_target)
    }
    for (sigma in names(data$noise)) model[[sigma]] <- data$noise[[sigma]][horizons, , , drop = FALSE]
    model$horizon_config <- ctx$horizon_config
    model
  }
  ctx$prepare.KF.model <- function(Model, observables) {
    kf <- original_prepare(Model, observables)
    kf$raw_Y <- kf$Y
    n <- Model$n; q <- Model$q
    sn <- ctx$make.S.p(n); sq <- ctx$make.S.p(q)
    for (j in 1:2) {
      prefix <- c("SPF.US.", "SPF.US.G.")[j]
      realized <- match(c("US.infl", "US.growth")[j], colnames(kf$Y))
      kf$all.parameters$delta[, realized] <- sqrt(ref$observation_variance[j])
      gamma <- c(Model$delta.q[, j], rep(0, q))
      for (h in horizons) {
        w <- ctx$calendar_growth_weights(h)
        future <- numeric(h)
        positive <- w$relative_quarter > 0
        future[w$relative_quarter[positive]] <- w$weight[positive]
        load <- ctx$calendar_cumulant_loadings(Model, gamma, future, sn, sq)
        means <- paste0(prefix, h, "Q.beta.pe")
        known <- data$offsets[[means]]
        column <- match(means, colnames(kf$Y))
        kf$Y[, column] <- kf$Y[, column] - known
        for (k in 1:3) {
          column <- match(paste0(prefix, h, "Q.beta.", c("pe", "var", "k3rd")[k]), colnames(kf$Y))
          kf$all.parameters$A[1, column] <- load$intercepts[k] + if (k == 1L) sum(future) * Model$pi.bar[j] else 0
          kf$all.parameters$H[, column] <- load$loadings[, k]
        }
        for (moment in c(pe = "sigma.av", var = "sigma.var", k3rd = "sigma.k3rd", k4th = "sigma.k4th")) {
          suffix <- switch(moment, sigma.av = "pe", sigma.var = "var", sigma.k3rd = "k3rd", sigma.k4th = "k4th")
          column <- match(paste0(prefix, h, "Q.beta.", suffix), colnames(kf$Y))
          kf$all.parameters$delta[, column] <- Model[[moment]][match(h, horizons), j, 3L]
        }
      }
    }
    kf$known_contribution <- data$offsets
    if(!is.null(data$survey_sd_multipliers))
      kf<-ctx$deflator_apply_bin_sd_multipliers(kf,data)
    kf
  }
  if(filter_mode=="c2") {
    if(is.null(smoothing_width))stop("C2 requires fixed smoothing widths.")
    source("code/R/US/deflator_smooth_context.R",local=TRUE)
    install_deflator_c2(ctx,smoothing_width)
  }
  ctx
}

# Change the units of the old inflation block to obtain a feasible starting
# point under the new exact moments. This is preparation, not optimization.
prepare_deflator_start <- function(ctx, previous_u, previous_target) {
  scale <- sqrt((ctx$reference$target[1] - ctx$reference$observation_variance[1]) /
                  (previous_target[1] - ctx$reference$observation_variance[1]))
  failures <- character()
  for (factor in c(1, .8, 1.2, .6, 1.4)) {
    s <- unname(scale * factor)
    u <- previous_u
    u[c("delta.t3", "delta.t4", "delta.c2", "delta.c3", "delta.c4")] <-
      u[c("delta.t3", "delta.t4", "delta.c2", "delta.c3", "delta.c4")] * s
    u[c("Gamma.Y0.r1", "Amplitude.z1", "Amplitude.z2")] <-
      u[c("Gamma.Y0.r1", "Amplitude.z1", "Amplitude.z2")] * s^2
    u["delta.c5"] <- u["delta.c5"] / s
    result <- tryCatch(ctx$make_model(u), error = function(e) e)
    if (!inherits(result, "error")) return(list(u = u, model = result, scale = s,
      changes = data.frame(parameter = names(u), before = unname(previous_u), after = unname(u))))
    failures <- c(failures, conditionMessage(result))
  }
  stop("No feasible deflator start found: ", paste(unique(failures), collapse = "; "))
}
