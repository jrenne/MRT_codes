# Local projections using the Piffer--Podstawski uncertainty proxy.
# All affine parameters and filtered cumulants remain frozen.
source('code/R/US/piffer_lp_helpers.R')

run_piffer_cumulant_lp <- function(output='estimates/uncertainty_news') {
 if(dir.exists(output))stop('Choose a fresh output directory')
 base <- 'estimates/oil_news'
 data <- 'data/external/uncertainty_lp_20261128/author_files'
 fit_file <- 'estimates/retained/fit.rds'
 files <- c(fit_file,file.path(base,c('filtered_cumulants.csv','filtered_reconstruction.rds','numerical_checks.csv')),
  file.path(data,c('Download_20250430_Gold_Price.xls','Events_Database.xlsx','Instrument.xls','READ ME.txt','MAIN_Compute_instrument.m')),
  'data/external/uncertainty_lp_20261128/source_manifest.json',
  'data/external/kanzig_lp_20261128/spf-release-dates.txt',
  'code/R/US/run_piffer_cumulant_lp.R','code/R/US/piffer_lp_helpers.R',
  'code/R/US/kanzig_lp_helpers.R','code/R/JEDC/estimation/inference_helpers.R')
 stopifnot(all(file.exists(files)))
 hashes <- tools::md5sum(files)
 stopifnot(unname(hashes[fit_file])=='bcefbc9ed535067dd46807950fabafb2')
 f <- readRDS(fit_file);reconstruction <- readRDS(file.path(base,'filtered_reconstruction.rds'))
 frozen <- read.csv(file.path(base,'filtered_cumulants.csv'))
 dates <- as.Date(f$calendar_data$dates);qc <- kanzig_qcode(dates)
 stopifnot(length(f$estimated_parameters)==22L,f$model$q==4L,identical(f$configuration$horizons,5:8),
  identical(reconstruction$dates,f$calendar_data$dates),all(diff(qc)==1L))
 outcomes <- list();outcome_meta <- list();reconstruction_error <- 0
 for(j in 1:2)for(h in c(4L,8L)) {
  variable <- c('deflator','real_output')[j]
  block <- frozen[frozen$variable==variable&frozen$horizon==h,]
  ys <- lapply(1:3,function(r)block$value[block$cumulant==r])
  stopifnot(all(vapply(1:3,function(r)identical(block$qcode[block$cumulant==r],qc),logical(1))),all(ys[[2]]>0))
  l <- reconstruction$loadings[[paste(j,h,sep='_')]]
  expected <- t(reconstruction$filtered_states)%*%l$loadings+
   matrix(rep(l$intercepts,each=length(qc)),length(qc),3)
  expected[,1] <- expected[,1]+4*f$model$pi.bar[j]
  reconstruction_error <- max(reconstruction_error,abs(do.call(cbind,ys)-expected))
  ys[[4]] <- ys[[3]]/ys[[2]]^1.5
  for(r in 1:4) {
   key <- paste(variable,h,r,sep='|');outcomes[[key]] <- ys[[r]]
   outcome_meta[[key]] <- list(variable=variable,horizon=h,cumulant=r,
    outcome=if(r<4)paste0('cumulant_',r) else 'standardized_skewness')
  }
 }
 stopifnot(reconstruction_error<1e-10)
 calendar <- read_kanzig_spf_deadlines('data/external/kanzig_lp_20261128/spf-release-dates.txt')
 source <- read_piffer_events(data);events <- source$events
 macro <- f$calendar_data$observables[,c('US.infl','US.growth')]
 exposure <- piffer_survey_exposure(calendar,events,source$coverage_start,source$coverage_end)
 idx <- match(qc,exposure$qcode);raw <- exposure$proxy[idx]
 usable <- function(raw) {
  keep <- is.finite(raw)
  for(lag in 1:4)keep <- keep&is.finite(kanzig_lag(raw,lag))&
   rowSums(is.finite(apply(macro,2,kanzig_lag,k=lag)))==2L
  for(y in outcomes) {
   for(lag in 1:4)keep <- keep&is.finite(kanzig_lag(y,lag))
   for(lead in 0:8)keep <- keep&is.finite(kanzig_lead(y,lead))
  }
  which(keep)
 }
 origins <- usable(raw);pre <- origins[qc[origins]+8L<=2019L*4L+3L]
 stopifnot(length(origins)>120L,length(pre)>90L)
 scale <- sd(raw[origins]);center <- mean(raw[origins]);shock <- (raw-center)/scale
 # Audit every selected event, including those outside the usable SPF sample.
 assigned <- vapply(events$post_date,function(x){i<-which(exposure$cutoff>=x);if(length(i))i[1] else NA_integer_},integer(1))
 events$assigned_survey <- exposure$quarter[assigned];events$assigned_qcode <- exposure$qcode[assigned]
 events$deadline <- exposure$cutoff[assigned];events$previous_deadline <- exposure$previous_cutoff[assigned]
 in_window <- !is.na(events$previous_deadline)&events$post_date>events$previous_deadline
 events$used_as_origin <- in_window&events$assigned_qcode%in%qc[origins]
 events$used_pre_covid <- in_window&events$assigned_qcode%in%qc[pre]
 events$days_before_deadline <- as.integer(events$deadline-events$post_date)
 origin_events <- events[events$used_as_origin&abs(events$gold_return)>1e-12,]
 origin_events <- origin_events[order(-abs(origin_events$gold_return)),]
 origin_events$rank <- seq_len(nrow(origin_events))
 origin_events$event_energy_share <- origin_events$gold_return^2/sum(origin_events$gold_return^2)
 # Energy concentration is reported for both individual events and survey totals.
 survey_energy <- raw[origins]^2
 energy <- data.frame(quarter=kanzig_qlabel(qc[origins]),qcode=qc[origins],
  proxy=raw[origins],event_count=exposure$event_count[idx[origins]],
  energy_share=survey_energy/sum(survey_energy))
 energy <- energy[order(-energy$energy_share),]
 dir.create(output,recursive=TRUE)
 write.csv(events,file.path(output,'selected_events_with_spf_assignment.csv'),row.names=FALSE)
 write.csv(source$all_events,file.path(output,'all_event_returns.csv'),row.names=FALSE)
 write.csv(source$monthly,file.path(output,'monthly_proxy_reproduction.csv'),row.names=FALSE)
 write.csv(origin_events,file.path(output,'event_dominance.csv'),row.names=FALSE)
 write.csv(energy,file.path(output,'survey_exposure_dominance.csv'),row.names=FALSE)
 write.csv(exposure,file.path(output,'exposure_baseline.csv'),row.names=FALSE)
 controls <- lapply(outcomes,function(y)piffer_controls(shock,macro,qc,y))
 responses <- list();samples <- list()
 add_block <- function(specification,sample,at,shock=shock,controls=controls) {
  for(key in names(outcomes)) {
   meta <- outcome_meta[[key]];y <- outcomes[[key]]
   for(lead in 0:8) {
    ans <- piffer_projection(kanzig_lead(y,lead),shock,controls[[key]],at,qc)
    responses[[length(responses)+1L]] <<- data.frame(specification=specification,sample=sample,
     variable=meta$variable,horizon=meta$horizon,cumulant=meta$cumulant,outcome=meta$outcome,lp_lead=lead,ans)
   }
  }
  samples[[length(samples)+1L]] <<- data.frame(specification=specification,sample=sample,n=length(at),
   first=kanzig_qlabel(min(qc[at])),last=kanzig_qlabel(max(qc[at])),last_response=kanzig_qlabel(max(qc[at])+8L),
   proxy_sd=scale,proxy_sd_gold_percentage_points=100*scale,
   nonzero_exposures=sum(abs(raw[at])>1e-12),selected_events=sum(events$assigned_qcode%in%qc[at]&in_window))
 }
 # Explicit arguments avoid lazy-evaluation self-reference in the block helper.
 add_block('baseline','full',origins,shock,controls)
 add_block('baseline','pre_covid',pre,shock,controls)
 omitted <- list()
 # Remove the exposure origin and all four observations where it is a shock lag.
 # Keep the dependent variables, baseline scale, and remaining control rows fixed.
 for(sample in c('full','pre_covid')) {
  at <- if(sample=='full')origins else pre
  eligible <- origin_events[origin_events$assigned_qcode%in%qc[at],]
  for(top in c(1L,3L,4L)) {
   selected <- head(eligible,top)
   remove_qc <- unique(as.vector(outer(selected$assigned_qcode,0:4,'+')))
   retained <- at[!qc[at]%in%remove_qc]
   add_block(paste0('without_top_',top),'full',retained,shock,controls)
   # Correct sample tag independently of the ranking (pre-Covid ranks exclude Covid).
   for(i in (length(responses)-143L):length(responses))responses[[i]]$sample <- sample
   samples[[length(samples)]]$sample <- sample
   omitted[[length(omitted)+1L]] <- data.frame(specification=paste0('without_top_',top),sample=sample,
    event_id=selected$id,event=selected$event,assigned_survey=selected$assigned_survey,
    gold_return=selected$gold_return,removed_origins=length(at)-length(retained))
  }
 }
 # Boundary-date sensitivity, with unchanged proxy units and a common sample.
 earlier <- piffer_survey_exposure(calendar,events,source$coverage_start,source$coverage_end,14L)
 eraw <- earlier$proxy[match(qc,earlier$qcode)];eshock <- (eraw-center)/scale
 common <- intersect(origins,usable(eraw));ec <- lapply(outcomes,function(y)piffer_controls(eshock,macro,qc,y))
 add_block('cutoff_0_common','full',common,shock,controls)
 add_block('cutoff_minus_14days','full',common,eshock,ec)
 write.csv(earlier,file.path(output,'exposure_minus_14days.csv'),row.names=FALSE)
 # Check the event-date versus instrument-availability convention explicitly.
 occurrence <- piffer_survey_exposure(calendar,events,source$coverage_start,source$coverage_end,0L,'event')
 occurrence_raw <- occurrence$proxy[match(qc,occurrence$qcode)]
 allocation_error <- max(abs(occurrence_raw-raw),na.rm=TRUE)
 write.csv(occurrence,file.path(output,'exposure_event_date.csv'),row.names=FALSE)
 # Leave every active event out, both narrowly and including its lagged controls.
 influence <- list()
 for(i in seq_len(nrow(origin_events))) {
  event <- origin_events[i,]
  for(method in c('origin_only','origin_and_four_lags')) {
   rmqc <- event$assigned_qcode+if(method=='origin_only')0L else 0:4
   retained <- origins[!qc[origins]%in%rmqc]
   for(key in names(outcomes)) {
    meta <- outcome_meta[[key]]
    for(lead in 0:8) {
     ans <- piffer_projection(kanzig_lead(outcomes[[key]],lead),shock,controls[[key]],retained,qc)
     influence[[length(influence)+1L]] <- data.frame(event_id=event$id,event=event$event,
      assigned_survey=event$assigned_survey,rank=event$rank,method=method,
      variable=meta$variable,horizon=meta$horizon,cumulant=meta$cumulant,outcome=meta$outcome,lp_lead=lead,ans)
    }
   }
  }
 }
 influence <- do.call(rbind,influence);responses <- do.call(rbind,responses);samples <- do.call(rbind,samples)
 stopifnot(nrow(responses)==10L*144L,all(is.finite(responses$estimate)),all(responses$regressors==21L),
  all(responses$lower90<=responses$lower68),all(responses$upper90>=responses$upper68))
 prior_checks <- read.csv(file.path(base,'numerical_checks.csv'))
 checks <- data.frame(check=c('author_monthly_proxy','frozen_filtered_cumulants','filter_prefix_invariance',
  'event_date_vs_availability_exposure','OLS_FWL_identity','HAC_calendar_identity'),
  error=c(source$monthly_error,reconstruction_error,prior_checks$error[prior_checks$check=='filter_prefix_invariance'],
   allocation_error,max(c(responses$fwl_error,influence$fwl_error)),max(c(responses$calendar_hac_error,influence$calendar_hac_error))))
 write.csv(responses,file.path(output,'lp_responses_68_90.csv'),row.names=FALSE)
 write.csv(influence,file.path(output,'leave_event_out_68_90.csv'),row.names=FALSE)
 # Compare the same set of responses across the 25 separate event deletions.
 baseline <- subset(responses, specification=='baseline' & sample=='full')
 case_id <- function(d) with(d,paste(variable,horizon,cumulant,lp_lead))
 groups <- split(influence,paste(influence$method,case_id(influence)))
 summaries <- lapply(unique(influence$method),function(m) {
  do.call(rbind,lapply(seq_len(nrow(baseline)),function(i) {
   ref <- baseline[i,]
   block <- groups[[paste(m,case_id(ref))]]
   stopifnot(nrow(block)==nrow(origin_events))
   change <- abs(block$estimate-ref$estimate)
   data.frame(method=m,ref[c('variable','horizon','cumulant','lp_lead')],baseline=ref$estimate,
    min_estimate=min(block$estimate),max_estimate=max(block$estimate),
    negative_estimates=sum(block$estimate<0),positive_estimates=sum(block$estimate>0),
    intervals_exclude_zero_negative=sum(block$upper90<0),intervals_exclude_zero_positive=sum(block$lower90>0),
    most_influential_event=block$event[which.max(change)],max_absolute_coefficient_change=max(change))
  }))
 })
 write.csv(do.call(rbind,summaries),file.path(output,'leave_event_out_summary.csv'),row.names=FALSE)
 write.csv(samples,file.path(output,'sample_summary.csv'),row.names=FALSE)
 write.csv(do.call(rbind,omitted),file.path(output,'omitted_dominant_events.csv'),row.names=FALSE)
 write.csv(checks,file.path(output,'numerical_checks.csv'),row.names=FALSE)
 write.csv(data.frame(date=dates,qcode=qc,quarter=kanzig_qlabel(qc),deadline=exposure$deadline[idx],
  proxy_raw=raw,proxy_standardized=shock,used_as_origin=seq_along(qc)%in%origins,
  used_pre_covid=seq_along(qc)%in%pre,macro),file.path(output,'regression_calendar.csv'),row.names=FALSE)
 stopifnot(identical(hashes,tools::md5sum(files)))
 write.csv(data.frame(path=files,md5=c(hashes)),file.path(output,'input_checksums.csv'),row.names=FALSE)
 saveRDS(list(fit_file=fit_file,fit_md5=hashes[fit_file],filtered_cumulants=file.path(base,'filtered_cumulants.csv'),
  proxy='Piffer--Podstawski baseline selected-event gold returns; reduced form, not LP-IV',
  normalization=list(sd=scale,center=center,fixed_across_samples=TRUE),
  timing='After previous SPF deadline through current deadline inclusive; post-event quote must be observed',
  outcome='Four-quarter growth ending at horizons 4 and 8 from state quarter Q-1',
  inference='Pointwise normal 68/90/95, calendar Bartlett HAC8, n/(n-k); conditional on fixed reconstructed cumulants',
  influence='Drop event origin, or origin plus four shock-lag observations; fixed scale and control rows',
  sample=samples,checks=checks),file.path(output,'experiment.rds'))
 print(samples);print(head(origin_events[,c('event','assigned_survey','gold_return','event_energy_share')],6));print(checks)
 invisible(output)
}
if(sys.nframe()==0L)run_piffer_cumulant_lp()
