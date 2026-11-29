# SPF horizons are measured to the end of the calendar target year, in quarters.
# Keep 4Q measurement slots even when masked, to reproduce historical models.
us_horizon_config <- function(name = "current") {
  choices <- c("current", "with_4q")
  if (length(name) != 1L || !name %in% choices)
    stop("Unknown horizon configuration. Choose: ", paste(choices, collapse = ", "))
  horizons <- list(inflation = 4:8, growth = 4:8)
  size <- max(lengths(horizons))
  H <- matrix(NA_real_, size, 2L)
  selection <- array(0, c(size, 2L, 4L))
  for (j in 1:2) {
    H[seq_along(horizons[[j]]), j] <- horizons[[j]]
    selection[seq_along(horizons[[j]]), j, 3L] <- 1111
  }
  list(name = name, horizons = horizons, H = H, selection = selection,
       excluded = if (name == "with_4q") integer() else 4L)
}

# Same outlier removal and spline calibration as make.stdv.measure, without plots.
us_horizon_measurement_sd <- function(dates, values) {
  keep <- is.finite(values)
  x <- as.numeric(dates[keep]); y <- values[keep]
  keep <- y <= mean(y) + 2 * sd(y)
  x <- x[keep]; y <- y[keep]
  keep <- y >= mean(y) - 2 * sd(y)
  x <- x[keep]; y <- y[keep]
  value <- if (length(y) > 10L)
    sd(residuals(smooth.spline(x, y, df = max(10, length(y) / 7)))) else sd(y)
  if (!is.finite(value) || value <= 0) stop("Cannot calibrate a new measurement error.")
  value
}

# Install only in a private estimation context; stored models are never changed.
configure_us_horizons <- function(context, name = "current") {
  config <- us_horizon_config(name)
  original <- context$observables
  if (name == "current") {
    context$horizon_config <- config
    return(invisible(context))
  }
  input <- as.data.frame(readxl::read_excel("data/processed/Output.US.xlsx"))
  if (nrow(input) != nrow(original)) stop("Saved estimation sample differs from the input sample.")
  shared <- intersect(colnames(original), names(input))
  # Check row alignment against actually observed values, allowing deliberate masks.
  for (column in shared) {
    keep <- is.finite(original[, column])
    if (any(!is.finite(input[[column]][keep])) ||
        any(abs(input[[column]][keep] - original[keep, column]) > 1e-12))
      stop("Input and saved sample do not align: ", column)
  }
  y <- list(); sigmas <- list(); measurement_sd <- numeric()
  prefixes <- c("SPF.US.", "SPF.US.G.")
  moments <- c(pe = "sigma.av", var = "sigma.var", k3rd = "sigma.k3rd", k4th = "sigma.k4th")
  for (sigma in moments) sigmas[[sigma]] <- array(NaN, dim(config$selection))
  for (j in 1:2) {
    realized <- c("US.infl", "US.growth")[j]
    y[[realized]] <- original[, realized]
    for (moment in names(moments)) for (h in config$horizons[[j]]) {
      column <- paste0(prefixes[j], h, "Q.beta.", moment)
      if (!column %in% colnames(original)) stop("Missing input: ", column)
      values <- original[, column]
      if (h == 4L && !h %in% config$excluded) values <- input[[column]]
      # Retain the moment specification and any original sample exclusions.
      active <- any(is.finite(original[, paste0(prefixes[j], "5Q.beta.", moment)]))
      if (!active || h %in% config$excluded) values[] <- NA_real_
      y[[column]] <- values
      sigma <- moments[[moment]]
      position <- match(h, config$horizons[[j]])
      sigmas[[sigma]][position, j, 3L] <- context$saved[[sigma]][h - 3L, j, 3L]
      measurement_sd[column] <- sigmas[[sigma]][position, j, 3L]
    }
  }
  for (column in c("US.log.cpi.cycle", "US.log.gdp.cycle")) y[[column]] <- original[, column]
  context$observables <- as.matrix(as.data.frame(y, check.names = FALSE))
  context$H <- config$H
  context$select.inflation.types <- config$selection
  context$nbr.horizon.max <- nrow(config$H)
  context$horizon_config <- config
  # Decode the same economic parameters and exact moment restrictions first.
  # Measurement errors are fixed, as in the original estimator. Existing slots
  # are preserved, including the previously masked 4Q slots.
  make_original <- context$make_model
  context$make_model <- function(u) {
    model <- make_original(u)
    for (sigma in names(sigmas)) model[[sigma]] <- sigmas[[sigma]]
    model$horizon_config <- config
    model
  }
  # A wholly missing 4Q variance makes the historical filter fall back to
  # constant errors for ALL third/fourth cumulants of that variable. Restoring
  # 4Q must not silently change the noise rule at existing horizons. Make the
  # inherited constant-standard-deviation convention explicit for these trials.
  prepare_original <- context$prepare.KF.model
  context$prepare.KF.model <- function(Model, observables) {
    kf <- prepare_original(Model, observables)
    columns <- match(names(measurement_sd), colnames(kf$Y))
    stopifnot(!anyNA(columns))
    kf$all.parameters$delta[, columns] <- matrix(rep(measurement_sd,
      each = nrow(kf$Y)), nrow(kf$Y))
    kf
  }
  context$measurement_error_convention <- "Fixed standard deviations; shared horizons unchanged."
  invisible(context)
}
