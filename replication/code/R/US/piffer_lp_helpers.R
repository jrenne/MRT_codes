# Piffer--Podstawski author data, with no hand-selected or sign-adjusted events.
source('code/R/US/kanzig_lp_helpers.R')

read_piffer_events <- function(folder='data/external/uncertainty_lp_20261128/author_files') {
 suppressPackageStartupMessages(library(readxl))
 gold <- as.data.frame(suppressMessages(read_excel(file.path(folder,'Download_20250430_Gold_Price.xls'),
  sheet='Rearranged',skip=1,col_names=FALSE)))
 num <- function(x)suppressWarnings(as.numeric(x))
 date <- as.Date(sprintf('%04d-%02d-%02d',num(gold[[2]]),num(gold[[3]]),num(gold[[4]])))
 quotes <- rbind(data.frame(date=date,slot=0L,price=num(gold[[5]])),
  data.frame(date=date,slot=1L,price=num(gold[[6]])))
 quotes <- quotes[is.finite(quotes$price)&quotes$price>0,]
 quotes$time <- 2*as.numeric(quotes$date)+quotes$slot
 quotes <- quotes[order(quotes$time),];stopifnot(!anyDuplicated(quotes$time))
 raw <- as.data.frame(suppressMessages(read_excel(file.path(folder,'Events_Database.xlsx'),sheet='Database of events')))
 events <- data.frame(id=seq_len(nrow(raw)),
  date=as.Date(sprintf('%04d-%02d-%02d',raw$Year,raw$Month,raw$Day)),
  position=as.integer(raw[['Position in day (gold)']]),event=raw$Event,
  baseline=raw[['Used in baseline analysis']]==1,
  historical_return=num(raw[['% variation of gold price']]))
 stopifnot(nrow(events)==124L,sum(events$baseline)==45L,all(events$position%in%1:3))
 events$gold_return <- events$pre_price <- events$post_price <- NA_real_
 events$pre_date <- events$post_date <- as.Date(NA)
 events$pre_slot <- events$post_slot <- NA_integer_
 for(i in seq_len(nrow(events))) {
  # Position 1 = before AM; 2 = between AM and PM; 3 = after PM.
  boundary <- 2*as.numeric(events$date[i])+events$position[i]-1L
  before <- tail(which(quotes$time<boundary),1L);after <- head(which(quotes$time>=boundary),1L)
  stopifnot(length(before)==1L,length(after)==1L)
  events$gold_return[i] <- quotes$price[after]/quotes$price[before]-1
  events$pre_price[i] <- quotes$price[before];events$post_price[i] <- quotes$price[after]
  events$pre_date[i] <- quotes$date[before];events$post_date[i] <- quotes$date[after]
  events$pre_slot[i] <- quotes$slot[before];events$post_slot[i] <- quotes$slot[after]
 }
 # Use current quote data rather than the historical return annotation in Excel.
 # Reproduce the unweighted monthly instrument supplied by the authors.
 monthly <- as.data.frame(suppressMessages(read_excel(file.path(folder,'Instrument.xls'),col_names=FALSE)))
 names(monthly) <- c('year','month','published_proxy','published_GK')
 selected <- events[events$baseline,];stopifnot(!anyDuplicated(selected$date))
 sums <- tapply(selected$gold_return,format(selected$date,'%Y-%m'),sum)
 reconstructed <- numeric(nrow(monthly));ix <- match(names(sums),sprintf('%04d-%02d',monthly$year,monthly$month))
 stopifnot(!anyNA(ix));reconstructed[ix] <- sums
 monthly$reconstructed_proxy <- reconstructed
 error <- max(abs(reconstructed-monthly$published_proxy))
 stopifnot(error<1e-12,all(is.finite(selected$gold_return)))
 list(events=selected,all_events=events,quotes=quotes,monthly=monthly,
  monthly_error=error,coverage_start=min(date),coverage_end=max(date))
}

piffer_survey_exposure <- function(calendar,events,start,end,cutoff_days=0L,
                                   date_convention='available') {
 out <- calendar;out$cutoff <- out$deadline-cutoff_days
 out$previous_cutoff <- c(as.Date(NA),head(out$cutoff,-1))
 out$proxy <- NA_real_;out$event_count <- NA_integer_;out$event_ids <- NA_character_
 # The full instrument is measurable only after the post-event fixing.
 event_date <- if(date_convention=='available')events$post_date else events$date
 for(i in seq_len(nrow(out))) {
  if(is.na(out$previous_cutoff[i])||out$previous_cutoff[i]<start||out$cutoff[i]>end)next
  take <- event_date>out$previous_cutoff[i]&event_date<=out$cutoff[i]
  out$proxy[i] <- sum(events$gold_return[take]);out$event_count[i] <- sum(take)
  out$event_ids[i] <- paste(events$id[take],collapse=';')
 }
 out
}

piffer_controls <- function(shock,macro,qcode,y) {
 controls <- model.matrix(~factor(qcode%%4L+1L))[, -1,drop=FALSE]
 for(lag in 1:4)controls <- cbind(controls,kanzig_lag(shock,lag),apply(macro,2,kanzig_lag,k=lag))
 cbind(controls,sapply(1:4,function(lag)kanzig_lag(y,lag)))
}

piffer_projection <- function(y,shock,controls,origins,qcode) {
 ans <- kanzig_local_projection(y,shock,controls,origins,qcode,8L)
 critical <- qt(.95,ans$df)
 ans$lower90 <- ans$estimate-critical*ans$se
 ans$upper90 <- ans$estimate+critical*ans$se
 ans
}
