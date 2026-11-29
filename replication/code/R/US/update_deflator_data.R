# Append new SPF surveys to the audited cache; never overwrite replication data.
source("code/R/JEDC/estimation/setup.R")
source("code/R/US/deflator_calendar_data.R")
source("code/R/US/horizon_config.R")
suppressPackageStartupMessages({library(dplyr);library(readxl)})

update_deflator_data <- function(update_folder="data/US/updates/20261126",
    start_file="estimates/5q_8q_continuation_10min_20261126/fit.rds") {
  previous<-readRDS(start_file)
  ctx<-estimation_context(previous$reference_file)
  raw_folder<-file.path(update_folder,"raw")
  filenames<-c("Individual_PRPGDP.xlsx","Individual_PRGDP.xlsx",
    "Individual_PGDP.xlsx","Individual_RGDP.xlsx","PQvQd.xlsx","ROUTPUTQvQd.xlsx")
  paths<-file.path(raw_folder,filenames)
  original_paths<-file.path("data/US/raw",filenames)
  frozen<-tools::md5sum(c(original_paths,"data/processed/survey.DATA.US.with.param.xlsx",start_file))
  read_numeric<-function(path) {
    columns<-names(read_excel(path,n_max=0))
    types<-rep("numeric",length(columns));types[columns=="INDUSTRY"]<-"guess"
    as.data.frame(read_excel(path,na=c("#N/A","NA","#VALUE!"),col_types=types))
  }
  raw<-lapply(paths[1:4],read_numeric)
  key<-function(a)paste(a$YEAR,a$QUARTER,a$ID,sep="|")
  audits<-list()
  # Reuse cached moments only when EVERY shared individual response is identical.
  # An upstream correction must be handled before an append can be accepted.
  for(j in 1:4) {
    old<-read_numeric(original_paths[j]);new<-raw[[j]]
    stopifnot(!anyDuplicated(key(old)),!anyDuplicated(key(new)),all(names(old)%in%names(new)))
    ix<-match(key(old),key(new))
    stopifnot(!anyNA(ix))
    values<-as.matrix(old);other<-as.matrix(new[ix,names(old)])
    changes<-is.na(values)!=is.na(other)
    both<-is.finite(values)&is.finite(other)
    changes[both]<-abs(values[both]-other[both])>1e-12
    n_changes<-sum(changes)
    audits[[j]]<-data.frame(file=filenames[j],old_rows=nrow(old),new_rows=nrow(new),
      old_response_cells_changed=n_changes)
    if(n_changes)stop("Historical individual responses changed in ",filenames[j],"; cannot reuse cached moments.")
  }
  old_dates<-previous$calendar_data$dates
  date_of<-function(a)as.Date(sprintf("%04d-%02d-15",a$YEAR,3L*a$QUARTER-2L))
  dates_available<-Reduce(intersect,lapply(raw,function(a)as.character(date_of(a))))
  new_dates<-sort(as.Date(dates_available[as.Date(dates_available)>max(old_dates)]))
  stopifnot(length(new_dates)>0)
  dates<-c(old_dates,new_dates)
  indices<-quarter_index(as.integer(format(dates,"%Y")),(as.integer(format(dates,"%m"))-1L)%/%3L+1L)
  stopifnot(all(diff(indices)==1L))
  price_path<-paths[5];growth_path<-paths[6]
  series<-list(published_calendar_series(price_path,"P",dates),
    published_calendar_series(growth_path,"ROUTPUT",dates))
  vintage_audit<-lapply(1:2,function(j) {
    a<-previous$calendar_data$series[[j]]$published
    b<-series[[j]]$published[seq_along(old_dates),,drop=FALSE]
    stopifnot(identical(is.na(a),is.na(b)))
    error<-max(abs(a-b),na.rm=TRUE)
    stopifnot(error<1e-12)
    stopifnot(!any(series[[j]]$audit$status[match(new_dates,dates)]=="missing_vintage"))
    data.frame(variable=c("deflator","real_output")[j],old_max_growth_difference=error,
      complete_new_vintages=sum(series[[j]]$audit$status[match(new_dates,dates)]=="complete"),
      incomplete_new_vintages=sum(series[[j]]$audit$status[match(new_dates,dates)]=="incomplete_history"))
  })
  # Import the existing bin specification and the EXACT row-level smoothing
  # bodies. The full legacy loaders are not executed (they use positional dates).
  defs<-parse("code/R/US/audit_short_variances.R")
  bin_def<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name("<-"))&&
    identical(x[[2]],as.name("audit_bin_spec")),as.list(defs))
  stopifnot(length(bin_def)==1L);eval(bin_def[[1]],envir=ctx)
  bodies<-lapply(c("code/R/US/mixture-distribution_estimate_US.R",
    "code/R/US/mixture-distribution_estimate_US_G.R"),function(path) {
      parsed<-as.list(parse(path))
      outer<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name("for"))&&identical(x[[2]],as.name("survey")),parsed)
      stopifnot(length(outer)==1L)
      inner<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name("for"))&&identical(x[[2]],as.name("i")),as.list(outer[[1]][[4]]))
      stopifnot(length(inner)==1L);inner[[1]][[4]]
    })
  cached<-lapply(1:2,function(j)as.data.frame(read_excel("data/processed/survey.DATA.US.with.param.xlsx",sheet=j)))
  for(j in 1:2)cached[[j]]$date<-as.Date(cached[[j]]$date)
  # Annual point estimates used ONLY for the existing open-tail adjustment.
  # Match historical levels by quarter and vintage explicitly, never by row.
  point_estimates<-function(j,date) {
    individual<-raw[[j+2L]];yr<-as.integer(format(date,"%Y"));q<-(as.integer(format(date,"%m"))-1L)%/%3L+1L
    a<-individual[individual$YEAR==yr&individual$QUARTER==q,,drop=FALSE]
    p<-c("PGDP","RGDP")[j]
    mean_level<-function(s)mean(a[[paste0(p,s)]],na.rm=TRUE)
    forecast<-vapply(as.character(1:6),mean_level,numeric(1))
    ann<-vapply(c("A","B"),mean_level,numeric(1))
    vintage<-as.data.frame(read_excel(c(price_path,growth_path)[j],na=c("#N/A","NA","#VALUE!")))
    ix<-quarter_index(substr(vintage$DATE,1,4),sub(".*Q","",vintage$DATE))
    col<-paste0(c("P","ROUTPUT")[j],sprintf("%02d",yr%%100L),"Q",q)
    history<-as.numeric(vintage[[col]][match(quarter_index(yr,q)+(-7:-1),ix)])
    check_A<-switch(q,mean(forecast[2:5]),mean(forecast[1:4]),
      mean(c(history[6],forecast[1:3])),mean(c(history[5:6],forecast[1:2])))
    last_year<-mean(history[(5L-q):(8L-q)])
    points<-c(100*log(ann[1]/last_year),100*log(ann[2]/ann[1]))
    gap<-abs(ann[1]-check_A)
    if(!is.finite(gap)||gap>c(1,20)[j])points[]<-NA_real_
    data.frame(date=date,Forecast_Horizon=1:2,value=points,annual_check_gap=gap)
  }
  fit_records<-bin_records<-point_records<-anchor_records<-list()
  for(j in 1:2) {
    variable<-c("deflator","real_output")[j];prefix<-c("SPF.US.","SPF.US.G.")[j]
    sheet<-cached[[j]]
    append<-sheet[rep(NA_integer_,length(new_dates)),,drop=FALSE];append$date<-new_dates
    sheet<-rbind(sheet,append);rownames(sheet)<-NULL
    for(date_text in as.character(c(max(old_dates),new_dates))) {
      date<-as.Date(date_text);q<-(as.integer(format(date,"%m"))-1L)%/%3L+1L
      points<-point_estimates(j,date);points$variable<-variable
      if(date>max(old_dates))point_records[[length(point_records)+1L]]<-points
      specification<-ctx$audit_bin_spec(variable,date)
      n<-length(specification$lower)
      # Recreate precisely the historical bin labels, including 0.1 endpoints
      # rounded to half points by the smoothing code.
      labels<-if(j==1L)c("F4_0_T4_9","F3_5T3_9","F3_0T3_4","F2_5T2_9","F2_0T2_4", "F1_5T1_9","F1_0T1_4","F0_5T0_9","F0_0T0_4","FN1_0TN0_1") else
        c("F16_0T18_9","F10_0T15_9","F7_0T9_9","F4_0T6_9","F2_5T3_9","F1_5T2_4","F0_0T1_4","FN3_0TN0_1","FN6_0TN3_1","FN12_0TN6_1","FN15_0TN12_1")
      stopifnot(length(labels)==n,date>=as.Date("2020-04-15"))
      for(year_ahead in 1:2) {
        h<-4L*year_ahead-q+1L
        columns<-paste0(c("PRPGDP","PRGDP")[j],(year_ahead-1L)*n+seq_len(n))
        a<-raw[[j]][date_of(raw[[j]])==date,columns,drop=FALSE]
        a<-a[is.finite(a[[1]]),,drop=FALSE]
        stopifnot(nrow(a)>0,all(is.finite(as.matrix(a))))
        probabilities<-colMeans(a)/100
        stopifnot(all(probabilities>=0),abs(sum(probabilities)-1)<1e-5)
        row<-data.frame(date=date);row[labels]<-as.list(probabilities)
        env<-new.env(parent=ctx)
        list2env(list(i=1L,survey="SPF",survey.bins.distri=row,count.survey=1L,
          horizon=paste0(h,"Q"),indic.US.SPF=1L,indic.US.G.SPF=1L,
          SPF_US_PE_1_2y_aggregate_reshape=points,SPF_US_G_PE_aggregate_reshape=points,
          matrix.res=matrix(NA_real_,1,7),matrix.param=matrix(NA_real_,1,5),
          matrix.max.min.bin=matrix(NA_real_,1,2)),env)
        capture.output(eval(bodies[[j]],envir=env))
        stopifnot(all(is.finite(env$matrix.res)),env$matrix.res[1,3]>0,
          abs(env$matrix.res[1,2]^2-env$matrix.res[1,3])<1e-10)
        if(date==max(old_dates)) {
          old_row<-match(date,cached[[j]]$date)
          original<-as.numeric(cached[[j]][old_row,paste0(prefix,h,"Q.beta.",c("pe","var","k3rd"))])
          error<-max(abs(original-env$matrix.res[1,c(1,3,5)]))
          stopifnot(is.finite(error),error<1e-6)
          anchor_records[[length(anchor_records)+1L]]<-data.frame(variable=variable,date=date,horizon=h,max_moment_error=error)
          message(variable," ",date," ",h,"Q historical cache replay: ",signif(error,4))
          next
        }
        row_index<-match(date,sheet$date);stopifnot(!is.na(row_index))
        for(k in seq_along(c("pe","stdev","var","skew","k3rd","kurtosis","k4th")))
          sheet[row_index,paste0(prefix,h,"Q.beta.",c("pe","stdev","var","skew","k3rd","kurtosis","k4th")[k])]<-env$matrix.res[1,k]
        for(k in 1:5)sheet[row_index,paste0(prefix,h,"Q.beta.param",k)]<-env$matrix.param[1,k]
        stopifnot(identical(sheet[row_index,paste0(prefix,h,"Q.beta.pe")],env$matrix.res[1,1]))
        fit_records[[length(fit_records)+1L]]<-data.frame(variable=variable,date=date,horizon=h,
          respondents=nrow(a),probability_sum=sum(probabilities),point_estimate=points$value[year_ahead],
          min_bin=env$min.bin.fit,max_bin=env$max.bin.fit,min_sigma=env$min.sigma,
          cdf_squared_error=env$res.fit$error.squared,
          mean=env$matrix.res[1,1],variance=env$matrix.res[1,3],k3rd=env$matrix.res[1,5])
        bin_records[[length(bin_records)+1L]]<-data.frame(variable=variable,date=date,horizon=h,
          bin=seq_len(n),probability_descending=probabilities)
        message(variable," ",date," ",h,"Q reconstructed")
      }
    }
    stopifnot(isTRUE(all.equal(sheet[seq_len(nrow(cached[[j]])),names(cached[[j]])],cached[[j]],check.attributes=FALSE)))
    cached[[j]]<-sheet
  }
  data<-build_deflator_calendar_data(dates,price_path,growth_path,cached)
  old_rows<-seq_along(old_dates)
  stopifnot(isTRUE(all.equal(data$observables[old_rows,],previous$calendar_data$observables,
    tolerance=1e-12,check.attributes=FALSE)))
  stopifnot(sum(is.finite(data$observables[-old_rows,]))>length(new_dates)*2L)
  data$source_files<-c(paths,"data/processed/survey.DATA.US.with.param.xlsx")
  data$update<-list(retrieved="2026-11-26",previous_sample_end=max(old_dates),
    new_sample_end=max(dates),new_quarters=length(new_dates),start_file=start_file)
  saveRDS(cached,file.path(update_folder,"survey_moments.rds"))
  saveRDS(data,file.path(update_folder,"calendar_data.rds"))
  write.csv(do.call(rbind,audits),file.path(update_folder,"individual_history_audit.csv"),row.names=FALSE)
  write.csv(do.call(rbind,vintage_audit),file.path(update_folder,"vintage_history_audit.csv"),row.names=FALSE)
  write.csv(do.call(rbind,anchor_records),file.path(update_folder,"cache_replay_audit.csv"),row.names=FALSE)
  for(j in 1:2)write.csv(series[[j]]$audit,file.path(update_folder,paste0(c("deflator","real_output")[j],"_vintage_audit.csv")),row.names=FALSE)
  write.csv(do.call(rbind,fit_records),file.path(update_folder,"new_density_fits.csv"),row.names=FALSE)
  write.csv(do.call(rbind,bin_records),file.path(update_folder,"new_histograms.csv"),row.names=FALSE)
  write.csv(do.call(rbind,point_records),file.path(update_folder,"new_point_estimates.csv"),row.names=FALSE)
  survey_base<-"https://www.philadelphiafed.org/-/media/FRBP/Assets/Surveys-And-Data/survey-of-professional-forecasters/data-files/files/"
  vintage_base<-"https://www.philadelphiafed.org/-/media/FRBP/Assets/Surveys-And-Data/real-time-data/data-files/xlsx/"
  write.csv(data.frame(file=paths,url=paste0(c(rep(survey_base,4),rep(vintage_base,2)),filenames),
    retrieved="2026-11-26",md5=unname(tools::md5sum(paths))),file.path(update_folder,"sources.csv"),row.names=FALSE)
  stopifnot(identical(frozen,tools::md5sum(names(frozen))))
  message("Updated sample: ",min(dates)," to ",max(dates),"; ",length(new_dates)," new quarters.")
  invisible(data)
}

if(sys.nframe()==0L)update_deflator_data()
