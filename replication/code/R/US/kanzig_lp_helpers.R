# Pure data alignment and LP calculations; no model estimation or smoothing.
source('code/R/JEDC/estimation/inference_helpers.R')
kanzig_qcode <- function(d)4L*as.integer(format(as.Date(d),'%Y'))+(as.integer(format(as.Date(d),'%m'))-1L)%/%3L
kanzig_qlabel <- function(q)paste0(q%/%4L,'Q',q%%4L+1L)
kanzig_lag <- function(x,k)c(rep(NA_real_,k),head(x,-k))
kanzig_lead <- function(x,k)if(k==0L)x else c(tail(x,-k),rep(NA_real_,k))

read_kanzig_spf_deadlines <- function(file) {
 lines<-readLines(file,warn=FALSE);year<-NA_integer_;rows<-list()
 for(line in lines) {
  m<-regexec('^\\s*(?:(\\d{4})\\s+)?Q([1-4])\\s+(\\d{1,2}/\\d{1,2}/\\d{2})(?:\\*+)?\\s+(\\d{1,2}/\\d{1,2}/\\d{2})',line,perl=TRUE)
  a<-regmatches(line,m)[[1]];if(!length(a))next
  if(nzchar(a[2]))year<-as.integer(a[2]);stopifnot(is.finite(year))
  rows[[length(rows)+1L]]<-data.frame(quarter=paste0(year,'Q',a[3]),qcode=4L*year+as.integer(a[3])-1L,
   deadline=as.Date(a[4],'%m/%d/%y'),release=as.Date(a[5],'%m/%d/%y'))
 }
 d<-do.call(rbind,rows);d<-d[d$qcode>=4L*1990+2L,];d<-d[order(d$qcode),]
 stopifnot(!anyDuplicated(d$qcode),all(diff(d$qcode)==1L),all(diff(d$deadline)>0),
  all(d$deadline<=d$release),d$deadline[d$quarter=='2019Q1']==as.Date('2019-03-12'))
 d
}

read_kanzig_events <- function(file) {
 suppressPackageStartupMessages(library(readxl))
 daily<-suppressMessages(read_excel(file,sheet='Daily',col_names=FALSE))
 monthly<-suppressMessages(read_excel(file,sheet='Monthly',col_names=FALSE))
 stopifnot(as.character(daily[1,15])=='PC',as.character(monthly[1,2])=='Oil supply surprise series')
 d<-data.frame(date=as.Date(suppressWarnings(as.numeric(daily[[1]])),origin='1899-12-30'),
  surprise=suppressWarnings(as.numeric(daily[[15]])),front=suppressWarnings(as.numeric(daily[[2]])))
 d<-d[!is.na(d$date)&is.finite(d$surprise),];d<-d[order(d$date),]
 m<-data.frame(date=as.Date(suppressWarnings(as.numeric(monthly[[1]])),origin='1899-12-30'),
  surprise=suppressWarnings(as.numeric(monthly[[2]])))
 m<-m[!is.na(m$date)&is.finite(m$surprise),]
 sums<-tapply(d$surprise,format(d$date,'%Y-%m'),sum)
 error<-max(abs(sums-m$surprise[match(names(sums),format(m$date,'%Y-%m'))]))
 stopifnot(!anyDuplicated(d$date),error<1e-10,cor(d$surprise,d$front)>0)
 list(events=d,vintage_end=as.Date('2023-12-31'),monthly_identity_error=error,
  front_correlation=cor(d$surprise,d$front))
}

kanzig_survey_exposures <- function(calendar,events,vintage_end,cutoff_days=0L) {
 out<-calendar;out$cutoff<-out$deadline-cutoff_days
 out$previous_cutoff<-c(as.Date(NA),head(out$cutoff,-1))
 out$surprise<-NA_real_;out$events<-NA_integer_
 for(i in seq_len(nrow(out))) {
  if(is.na(out$previous_cutoff[i])||out$cutoff[i]>vintage_end)next
  take<-events$date>out$previous_cutoff[i]&events$date<=out$cutoff[i]
  out$surprise[i]<-sum(events$surprise[take]);out$events[i]<-sum(take)
 }
 out$cutoff_days<-cutoff_days;out
}

# FWL coefficient and calendar-preserving Bartlett HAC, with finite sample
# n/(n-k) adjustment and pointwise normal intervals conditional on the reconstructed outcomes.
kanzig_local_projection <- function(y,shock,controls,origins,qcode,lag=8L) {
 Z<-cbind(intercept=1,controls[origins,,drop=FALSE]);Y<-y[origins];S<-shock[origins]
 stopifnot(all(is.finite(c(Y,S,Z))),!anyDuplicated(qcode[origins]))
 zscale<-apply(Z,2,sd);zscale[1]<-1;stopifnot(all(is.finite(zscale)),all(zscale>0))
 Z<-sweep(Z,2,zscale,'/');qrZ<-qr(Z,tol=1e-9)
 stopifnot(qrZ$rank==ncol(Z))
 s<-qr.resid(qrZ,S);v<-qr.resid(qrZ,Y);ss<-sum(s^2)
 stopifnot(ss>1e-8)
 beta<-sum(s*v)/ss;residual<-v-beta*s
 X<-cbind(Z,shock=S);full<-qr.coef(qr(X,tol=1e-9),Y)
 stopifnot(abs(tail(full,1)-beta)<1e-8*max(1,abs(beta)))
 n<-length(Y);k<-ncol(X);df<-n-k;stopifnot(df>30L)
 influence<-s*residual/ss;grid<-seq.int(min(qcode[origins]),max(qcode[origins]))
 score<-numeric(length(grid));score[match(qcode[origins],grid)]<-influence
 covariance<-hac_sum_covariance(matrix(score,ncol=1),lag)[1,1]
 # Direct pair weighting provides an independent calendar alignment check.
 distance<-abs(outer(qcode[origins],qcode[origins],'-'))
 # hac_sum_covariance centers the scores; OLS score sums vanish up to rounding.
 stopifnot(abs(sum(influence))<1e-8)
 direct<-c(t(influence)%*%pmax(1-distance/(lag+1),0)%*%influence)
 stopifnot(abs(covariance-direct)<1e-8*max(1,abs(direct)))
 se<-sqrt(max(0,covariance)*n/df)
 critical68<-qnorm(.84);critical90<-qnorm(.95);critical95<-qnorm(.975)
 data.frame(estimate=beta,se=se,lower68=beta-critical68*se,upper68=beta+critical68*se,
  lower95=beta-critical95*se,upper95=beta+critical95*se,n=n,regressors=k,df=df,hac_lag=lag,
  shock_partial_sd=sqrt(mean(s^2)),residual_sd=sqrt(mean(residual^2)),
  fwl_error=abs(tail(full,1)-beta),calendar_hac_error=abs(covariance-direct),
  lower90=beta-critical90*se,upper90=beta+critical90*se)
}
