# Real-time published quarterly growth and the annual SPF approximation.
# A survey in quarter Q conditions on the last completed quarter Q-1.
quarter_index <- function(year, quarter) 4L * as.integer(year) + as.integer(quarter) - 1L

calendar_growth_weights <- function(h) {
  if (length(h) != 1L || !h %in% 1:8) stop("Calendar horizon must be 1Q-8Q.")
  data.frame(relative_quarter = seq.int(h - 6L, h),
             weight = c(1, 2, 3, 4, 3, 2, 1) / 4)
}

published_calendar_series <- function(path, prefix, survey_dates) {
  raw <- as.data.frame(readxl::read_excel(path, na = c("#N/A", "NA", "#VALUE!")))
  period <- as.character(raw$DATE)
  row_index <- quarter_index(substr(period, 1, 4), sub(".*Q", "", period))
  if (anyNA(row_index) || anyDuplicated(row_index)) stop("Invalid vintage row dates: ", path)
  years <- as.integer(format(survey_dates, "%Y"))
  quarters <- (as.integer(format(survey_dates, "%m")) - 1L) %/% 3L + 1L
  survey_index <- quarter_index(years, quarters)
  columns <- paste0(prefix, sprintf("%02d", years %% 100L), "Q", quarters)
  published <- matrix(NA_real_, length(survey_dates), 6L,
    dimnames = list(NULL, as.character(-5:0)))
  status <- rep("missing_vintage", length(survey_dates))
  for (i in seq_along(survey_dates)) {
    column <- columns[i]
    if (!column %in% names(raw)) next
    levels <- suppressWarnings(as.numeric(raw[[column]]))
    if (!any(is.finite(levels))) next
    state_quarter <- survey_index[i] - 1L
    for (s in -5:0) {
      indices <- match(state_quarter + c(s - 1L, s), row_index)
      if (!anyNA(indices) && all(is.finite(levels[indices])) && all(levels[indices] > 0))
        published[i, as.character(s)] <- 100 * log(levels[indices[2]] / levels[indices[1]])
    }
    status[i] <- if (all(is.finite(published[i, ]))) "complete" else "incomplete_history"
  }
  known <- matrix(0, length(survey_dates), 8L, dimnames = list(NULL, paste0(1:8, "Q")))
  for (h in 1:8) {
    w <- calendar_growth_weights(h)
    past <- w[w$relative_quarter <= 0, ]
    if (nrow(past)) known[, h] <- c(published[, as.character(past$relative_quarter), drop = FALSE] %*% past$weight)
  }
  list(quarterly = published[, "0"], published = published, known = known,
    audit = data.frame(survey_date = as.Date(survey_dates), survey_year = years,
      survey_quarter = quarters, state_quarter_index = survey_index - 1L,
      vintage = columns, status = status), source = path)
}

build_deflator_calendar_data <- function(dates=NULL, price_path="data/US/raw/PQvQd.xlsx",
    growth_path="data/US/raw/ROUTPUTQvQd.xlsx", surveys=NULL) {
  if(is.null(dates)) {
    input <- as.data.frame(readxl::read_excel("data/processed/Output.US.xlsx"))
    dates <- as.Date(input$date)
  }
  dates<-as.Date(dates)
  if(anyNA(dates)||anyDuplicated(dates)||is.unsorted(dates))stop("Invalid survey dates.")
  price <- published_calendar_series(price_path, "P", dates)
  growth <- published_calendar_series(growth_path, "ROUTPUT", dates)
  series <- list(price, growth)
  if(is.null(surveys))surveys <- lapply(1:2, function(j) as.data.frame(readxl::read_excel(
    "data/processed/survey.DATA.US.with.param.xlsx", sheet = j)))
  y <- list(); noise <- list(); offsets <- list()
  moment_names <- c(pe = "sigma.av", var = "sigma.var", k3rd = "sigma.k3rd", k4th = "sigma.k4th")
  for (name in moment_names) noise[[name]] <- array(NaN, c(8L, 2L, 4L))
  for (j in 1:2) {
    y[[c("US.infl", "US.growth")[j]]] <- series[[j]]$quarterly
    sheet <- surveys[[j]]
    if (anyDuplicated(sheet$date)) stop("Duplicate survey dates.")
    indices <- match(dates, as.Date(sheet$date))
    prefix <- c("SPF.US.", "SPF.US.G.")[j]
    for (moment in names(moment_names)) for (h in 1:8) {
      name <- paste0(prefix, h, "Q.beta.", moment)
      values <- sheet[[name]][indices]
      if (length(values) != length(dates)) stop("Missing survey column: ", name)
      # No later vintage is substituted for an unavailable contemporaneous one.
      values[!is.finite(series[[j]]$known[, h])] <- NA_real_
      if (moment == "k4th") values[] <- NA_real_
      y[[name]] <- values
      calibration_values <- if (moment == "pe") values - series[[j]]$known[, h] else values
      noise[[moment_names[[moment]]]][h, j, 3L] <- if (moment == "k4th") 1 else
        tryCatch(us_horizon_measurement_sd(dates, calibration_values),
          error = function(e) stop(name, ": ", conditionMessage(e)))
      if (moment == "pe") offsets[[name]] <- series[[j]]$known[, h]
    }
  }
  # Compatibility slots only: cycles are latent, never HP-filter observations.
  y[["US.log.cpi.cycle"]] <- rep(NA_real_, length(dates))
  y[["US.log.gdp.cycle"]] <- rep(NA_real_, length(dates))
  list(dates = dates, observables = as.matrix(as.data.frame(y, check.names = FALSE)),
    offsets = offsets, noise = noise, series = series,
    inflation_measure = "GDP/GNP deflator (contemporaneous vintage)",
    information_convention = "Survey quarter Q; state and published growth at Q-1; no later-vintage fallback")
}
