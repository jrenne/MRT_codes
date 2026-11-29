# Data-quality weights for distributions whose cached outer class boundaries
# were actually extended. This does not infer flags from model residuals.
deflator_bin_adjustment_audit <- function(fit,cache_file="data/US/updates/20261126/survey_moments.rds",
    new_fits_file="data/US/updates/20261126/new_density_fits.csv") {
  env<-new.env(parent=globalenv())
  defs<-as.list(parse("code/R/US/audit_short_variances.R"))
  definition<-Filter(function(x)is.call(x)&&identical(x[[1]],as.name("<-"))&&
    identical(x[[2]],as.name("audit_bin_spec")),defs)
  stopifnot(length(definition)==1L);eval(definition[[1]],envir=env)
  if(file.exists(cache_file))sheets<-readRDS(cache_file) else
    sheets<-lapply(1:2,function(j)as.data.frame(readxl::read_excel("data/processed/survey.DATA.US.with.param.xlsx",sheet=j)))
  new<-if(file.exists(new_fits_file))read.csv(new_fits_file) else data.frame()
  raw_files<-fit$calendar_data$source_files[1:2]
  raw<-lapply(raw_files,function(path)as.data.frame(readxl::read_excel(path,
    na=c("#N/A","NA","#VALUE!"),col_types="numeric")))
  dates<-fit$calendar_data$dates;y<-fit$calendar_data$observables;rows<-list()
  for(j in 1:2)for(i in seq_along(dates)) {
    date<-dates[i];variable<-c("deflator","real_output")[j]
    prefix<-c("SPF.US.","SPF.US.G.")[j]
    quarter<-(as.integer(format(date,"%m"))-1L)%/%3L+1L
    year<-as.integer(format(date,"%Y"));spec<-env$audit_bin_spec(variable,date)
    row<-match(date,as.Date(sheets[[j]]$date))
    for(h in c(5L-quarter,9L-quarter)) {
      name<-paste0(prefix,h,"Q.beta.")
      columns<-paste0(name,c("pe","var","k3rd"))
      active<-any(is.finite(y[i,columns]))
      lo<-sheets[[j]][[paste0(name,"min.bin")]][row]
      hi<-sheets[[j]][[paste0(name,"max.bin")]][row]
      origin<-"cached outer bounds"
      if(!is.finite(lo+hi)) {
        at<-if(nrow(new))which(new$variable==variable&as.Date(new$date)==date&new$horizon==h) else integer()
        if(length(at)==1L){lo<-new$min_bin[at];hi<-new$max_bin[at];origin<-"updated effective fit bounds"}
      }
      known<-is.finite(lo+hi)
      if(active&&!known)stop("No class-boundary provenance for an observed density: ",variable," ",date," ",h,"Q")
      extended_lower<-known&&lo<min(spec$edges)-1e-8
      extended_upper<-known&&hi>max(spec$edges)+1e-8
      nb<-length(spec$lower);offset<-if(h>4L)nb else 0L
      cols<-paste0(c("PRPGDP","PRGDP")[j],offset+seq_len(nb))
      a<-as.matrix(raw[[j]][raw[[j]]$YEAR==year&raw[[j]]$QUARTER==quarter,cols])
      a<-a[is.finite(a[,1]),,drop=FALSE]
      tail_mass<-if(nrow(a))max(colMeans(a,na.rm=TRUE)[c(1,nb)])/100 else NA_real_
      rows[[length(rows)+1L]]<-data.frame(date=as.character(date),variable=variable,horizon=h,
        original_lower=min(spec$edges),original_upper=max(spec$edges),cached_lower=lo,cached_upper=hi,
        boundary_provenance=origin,bounds_known=known,lower_extended=extended_lower,
        upper_extended=extended_upper,adjusted=extended_lower||extended_upper,
        largest_open_bin_probability=tail_mass,tail_mass_above_10pct=is.finite(tail_mass)&&tail_mass>.1,
        has_observed_moments=active,in_estimation=active&&h%in%fit$configuration$horizons)
    }
  }
  out<-do.call(rbind,rows)
  stopifnot(!anyDuplicated(out[c("date","variable","horizon")]))
  out
}

deflator_bin_sd_multipliers <- function(data,audit,factor=3,moments=c("var","k3rd")) {
  stopifnot(length(factor)==1L,is.finite(factor),factor>=1,
    all(moments%in%c("pe","var","k3rd","k4th")))
  out<-matrix(1,length(data$dates),ncol(data$observables),
    dimnames=list(as.character(data$dates),colnames(data$observables)))
  for(i in which(audit$adjusted)) {
    row<-match(audit$date[i],rownames(out));stopifnot(!is.na(row))
    prefix<-switch(audit$variable[i],deflator="SPF.US.",real_output="SPF.US.G.")
    columns<-paste0(prefix,audit$horizon[i],"Q.beta.",moments)
    stopifnot(all(columns%in%colnames(out)));out[row,columns]<-factor
  }
  out
}

deflator_apply_bin_sd_multipliers <- function(kf,data) {
  multipliers<-data$survey_sd_multipliers
  if(is.null(multipliers))return(kf)
  stopifnot(is.matrix(multipliers),nrow(multipliers)==nrow(kf$Y),
    identical(rownames(multipliers),as.character(data$dates)),
    !anyDuplicated(colnames(multipliers)),all(is.finite(multipliers)),all(multipliers>=1),
    all(colnames(kf$Y)%in%colnames(multipliers)))
  multiplier<-multipliers[,colnames(kf$Y),drop=FALSE]
  allowed<-grepl("^SPF[.]US[.](G[.])?[1-8]Q[.]beta[.](pe|var|k3rd|k4th)$",colnames(kf$Y))
  stopifnot(all(multiplier[,!allowed,drop=FALSE]==1))
  stopifnot(identical(dim(multiplier),dim(kf$all.parameters$delta)))
  kf$all.parameters$delta<-kf$all.parameters$delta*multiplier
  kf$survey_sd_multipliers<-multiplier
  kf
}
