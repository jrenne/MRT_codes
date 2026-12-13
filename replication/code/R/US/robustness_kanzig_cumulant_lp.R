source('code/R/US/kanzig_lp_helpers.R')
robustness_kanzig_cumulant_lp <- function(folder='estimates/oil_news') {
 experiment<-readRDS(file.path(folder,'experiment.rds'));c<-read.csv(file.path(folder,'filtered_cumulants.csv'))
 d<-read.csv(file.path(folder,'regression_calendar_0days.csv'));qc<-d$qcode;shock<-d$shock_standardized
 common<-which(d$used_as_origin);pre<-common[qc[common]+8L<=2019L*4L+3L]
 stopifnot(length(pre)>90L)
 macro<-as.matrix(d[c('US.infl','US.growth')]);controls<-model.matrix(~factor(qc%%4L+1L))[, -1,drop=FALSE]
 for(lag in 1:4)controls<-cbind(controls,kanzig_lag(shock,lag),apply(macro,2,kanzig_lag,k=lag))
 records<-list();bandwidth_checks<-list()
 for(variable in c('deflator','real_output'))for(horizon in c(4L,8L)) {
  take<-function(r)subset(c,variable==variable & horizon==horizon) # explicit indexing below avoids data-mask name ambiguity.
  block<-c[c$variable==variable&c$horizon==horizon,]
  ys<-lapply(1:3,function(r)block$value[block$cumulant==r]);stopifnot(all(vapply(1:3,function(r)identical(block$qcode[block$cumulant==r],qc),logical(1))))
  ys[[4]]<-ys[[3]]/ys[[2]]^1.5
  for(r in 1:4) {
   y<-ys[[r]];Z<-cbind(controls,sapply(1:4,function(lag)kanzig_lag(y,lag)))
   # Full-sample responses at the first two surveys, holding the LP design fixed.
   if(variable=='real_output' && r %in% 3:4) {
    for(lead in 0:1) for(L in c(4L,8L,12L,16L)) {
     a<-kanzig_local_projection(kanzig_lead(y,lead),shock,Z,common,qc,L)
     bandwidth_checks[[length(bandwidth_checks)+1L]]<-data.frame(
      horizon=horizon,lp_lead=lead,outcome=if(r==3)'cumulant_3' else 'standardized_skewness',
      hac_lag=L,estimate=a$estimate,se=a$se,lower90=a$lower90,upper90=a$upper90)
    }
   }
   for(sample in if(r<4)'pre_covid' else c('full','pre_covid'))for(lead in 0:8) {
    at<-if(sample=='pre_covid')pre else common
    ans<-kanzig_local_projection(kanzig_lead(y,lead),shock,Z,at,qc,8L)
    records[[length(records)+1L]]<-data.frame(sample=sample,variable=variable,horizon=horizon,
     outcome=if(r<4)paste0('cumulant_',r) else 'standardized_skewness',lp_lead=lead,ans)
   }
  }
 }
 out<-do.call(rbind,records);write.csv(out,file.path(folder,'robustness_responses_68_90.csv'),row.names=FALSE)
 sensitivity<-do.call(rbind,bandwidth_checks)
 stopifnot(nrow(sensitivity)==32L,all(is.finite(sensitivity$se)),
  all(sensitivity$lower90<=sensitivity$estimate),all(sensitivity$estimate<=sensitivity$upper90))
 write.csv(sensitivity,file.path(folder,'hac_sensitivity.csv'),row.names=FALSE)
 write.csv(d[pre,],file.path(folder,'pre_covid_origins.csv'),row.names=FALSE)
 saveRDS(list(common_shock_scale=experiment$sample$shock_sd[1],sample='LP origins and all responses before 2020; same full-sample model parameters',
  n=length(pre),first=kanzig_qlabel(min(qc[pre])),last=kanzig_qlabel(max(qc[pre])),last_response=kanzig_qlabel(max(qc[pre])+8L)),file.path(folder,'pre_covid_metadata.rds'))
 print(subset(out,sample=='pre_covid'&outcome%in%c('cumulant_1','cumulant_3')&lp_lead%in%c(0,1))[,c('variable','horizon','outcome','lp_lead','estimate','lower95','upper95','n')],row.names=FALSE)
 invisible(out)
}
if(sys.nframe()==0L)robustness_kanzig_cumulant_lp()
