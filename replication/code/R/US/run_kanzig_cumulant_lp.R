source('code/R/US/stabilize_fixed_y4.R')
source('code/R/US/kanzig_lp_helpers.R')

run_kanzig_cumulant_lp <- function(output='estimates/oil_news',
 fit_file='estimates/retained/fit.rds') {
 if(dir.exists(output))stop('Choose a fresh output directory')
 event_file<-'data/external/oilSupplyNewsShocks_2023M12.xlsx'
 deadline_file<-'data/external/kanzig_lp_20261128/spf-release-dates.txt'
 inputs<-c(fit_file,event_file,deadline_file,'code/R/US/run_kanzig_cumulant_lp.R','code/R/US/kanzig_lp_helpers.R',
  'code/R/US/deflator_calendar_context.R','code/R/helpers/function_loadings.cpp','code/R/helpers/kalman_cpp.cpp')
 hash<-tools::md5sum(inputs);f<-readRDS(fit_file)
 stopifnot(unname(tools::md5sum(fit_file))=='bcefbc9ed535067dd46807950fabafb2',
  length(f$estimated_parameters)==22L,f$model$q==4L,identical(f$configuration$horizons,5:8))
 ctx<-deflator_context_from_fit(f);m<-ctx$make_model(f$u)
 stopifnot(!any(grepl('[.]4Q[.]',colnames(ctx$observables))))
 k<-ctx$prepare.KF.model(m,ctx$observables);p<-k$all.parameters
 ss<-list(nu_t=k$X%*%t(p$mu),H=p$F,N=p$sigma,mu_t=k$X%*%p$A,G=t(p$H),M=p$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
 z<-ctx$KF_filter_cpp(k$Y,ss,k$indic_pos);X<-z$W.updated
 stopifnot(abs(-z$loglik+f$final$sign_penalty+f$final$cycle_penalty-f$final$original)<1e-6)
 dates<-f$calendar_data$dates;T<-length(dates);qc<-kanzig_qcode(dates)
 stopifnot(all(diff(qc)==1L))
 prefix<-which(qc==4L*2015+3L);short_ss<-ss
 for(name in c('nu_t','mu_t','M'))short_ss[[name]]<-ss[[name]][seq_len(prefix),,drop=FALSE]
 short<-ctx$KF_filter_cpp(k$Y[seq_len(prefix),,drop=FALSE],short_ss,k$indic_pos)
 prefix_error<-max(abs(short$W.updated-X[,seq_len(prefix)]));stopifnot(prefix_error<1e-10)
 rows<-list();loads<-list();identity_error<-variance_error<-cgf_error<-0
 for(j in 1:2)for(h in c(4L,8L)) {
  gamma<-c(m$delta.q[,j],rep(0,m$q));weights<-numeric(h);weights[(h-3L):h]<-1
  l<-ctx$calendar_cumulant_loadings(m,gamma,weights,ctx$make.S.p(m$n),ctx$make.S.p(m$q))
  # Independent representation: the terminal annual-growth state loading.
  g4<-c(m$delta[,j],rep(0,m$q));terminal<-ctx$calendar_cumulant_loadings(m,g4,c(rep(0,h-1L),1),ctx$make.S.p(m$n),ctx$make.S.p(m$q))
  identity_error<-max(identity_error,abs(l$intercepts-terminal$intercepts),abs(l$loadings-terminal$loadings))
  values<-t(X)%*%l$loadings+matrix(rep(l$intercepts,each=T),T,3);values[,1]<-values[,1]+4*m$pi.bar[j]
  stopifnot(all(is.finite(values)),all(values[,2]>0))
  for(r in 1:3)rows[[length(rows)+1L]]<-data.frame(date=dates,qcode=qc,quarter=kanzig_qlabel(qc),
   variable=c('deflator','real_output')[j],horizon=h,cumulant=r,value=values[,r])
  loads[[paste(j,h,sep='_')]]<-l
  for(i in c(which.min(abs(qc-4L*1995)),which.min(abs(qc-4L*2008)),which.min(abs(qc-4L*2020)))) {
   mean<-X[,i];V<-matrix(0,nrow(X),nrow(X))
   for(s in seq_len(h)){V<-m$Phi.X%*%V%*%t(m$Phi.X)+ctx$Qfunction(m,mean);mean<-c(m$mu.X+m$Phi.X%*%mean)}
   variance_error<-max(variance_error,abs(c(t(g4)%*%V%*%g4)-values[i,2]))
   # Independent derivatives of the existing exact affine CGF, not of the
   # cumulant recursion. Deterministic mean is omitted on both sides.
   cgf<-function(u){a<-0;b<-numeric(nrow(X));for(s in rev(seq_len(h))){g<-u*weights[s]*gamma+b;a<-a+c(ctx$A_1(m,matrix(g[seq_len(m$n)],ncol=1),matrix(g[m$n+seq_len(m$q)],ncol=1)));b<-c(ctx$B_1(m,matrix(g[seq_len(m$n)],ncol=1),matrix(g[m$n+seq_len(m$q)],ncol=1)))};a+sum(b*X[,i])}
   grid<-seq(-4,4);step<-.002;coef<-qr.solve(outer(grid,0:8,'^'),vapply(grid*step,cgf,numeric(1)))
   numeric<-coef[2:4]*factorial(1:3)/step^(1:3);expected<-c(l$intercepts+crossprod(X[,i],l$loadings))
   cgf_error<-max(cgf_error,abs(numeric-expected)/pmax(1,abs(expected)))
  }
 }
 stopifnot(identity_error<1e-8,variance_error<1e-8,cgf_error<1e-5)
 cumulants<-do.call(rbind,rows);calendar<-read_kanzig_spf_deadlines(deadline_file);events<-read_kanzig_events(event_file)
 dir.create(output,recursive=TRUE)
 write.csv(cumulants,file.path(output,'filtered_cumulants.csv'),row.names=FALSE)
 write.csv(calendar,file.path(output,'spf_deadlines.csv'),row.names=FALSE)
 write.csv(events$events,file.path(output,'kanzig_daily_events.csv'),row.names=FALSE)
 saveRDS(list(dates=dates,filtered_states=X,filtered_covariances=z$P.updated,loadings=loads,fit_file=fit_file,fit_md5=hash[fit_file]),file.path(output,'filtered_reconstruction.rds'))
 responses<-list();data_sets<-list();alignments<-list();sample_rows<-list()
 macro<-f$calendar_data$observables[,c('US.infl','US.growth')]
 for(cut in c(0L,14L)) {
  exposure<-kanzig_survey_exposures(calendar,events$events,events$vintage_end,cut)
  ix<-match(qc,exposure$qcode);raw<-exposure$surprise[ix]
  at_deadline<-calendar$deadline[match(qc,calendar$qcode)]
  outcomes<-list()
  for(j in c('deflator','real_output'))for(h in c(4L,8L))for(r in 1:3) {
   a<-subset(cumulants,variable==j&horizon==h&cumulant==r);stopifnot(identical(a$qcode,qc));outcomes[[paste(j,h,r,sep='_')]]<-a$value
  }
  # One common set of shock origins for all maturities, cumulants and LP leads.
  common<-is.finite(raw)
  for(lag in 1:4)common<-common&is.finite(kanzig_lag(raw,lag))&rowSums(is.finite(apply(macro,2,kanzig_lag,k=lag)))==2L
  for(y in outcomes) {
   for(lag in 1:4)common<-common&is.finite(kanzig_lag(y,lag))
   for(lead in 0:8)common<-common&is.finite(kanzig_lead(y,lead))
  }
  origins<-which(common);stopifnot(length(origins)>100,all(is.finite(at_deadline[origins])))
  shock_sd<-sd(raw[origins]);shock_mean<-mean(raw[origins]);shock<-(raw-shock_mean)/shock_sd
  season<-model.matrix(~factor(qc%%4L+1L))[, -1,drop=FALSE]
  common_controls<-season
  for(lag in 1:4)common_controls<-cbind(common_controls,setNames(data.frame(kanzig_lag(shock,lag)),paste0('shock_l',lag)),
   setNames(data.frame(apply(macro,2,kanzig_lag,k=lag)),paste0(c('infl','growth'),'_l',lag)))
  common_controls<-as.matrix(common_controls)
  for(name in names(outcomes)) {
   parts<-strsplit(name,'_',fixed=TRUE)[[1]]; # real_output contains an underscore; parse from the end.
   variable<-sub('_[48]_[123]$','',name);h<-as.integer(sub('.*_([48])_[123]$','\\1',name));r<-as.integer(sub('.*_','',name))
   y<-outcomes[[name]];controls<-cbind(common_controls,sapply(1:4,function(lag)kanzig_lag(y,lag)))
   colnames(controls)[(ncol(controls)-3):ncol(controls)]<-paste0('cumulant_l',1:4)
   for(lead in 0:8) {
    ans<-kanzig_local_projection(kanzig_lead(y,lead),shock,controls,origins,qc,8L)
    responses[[length(responses)+1L]]<-data.frame(timing=if(cut==0)'deadline' else 'deadline_minus_14days',
     variable=variable,horizon=h,cumulant=r,lp_lead=lead,ans)
   }
  }
  sample_rows[[length(sample_rows)+1L]]<-data.frame(timing=if(cut==0)'deadline' else 'deadline_minus_14days',n=length(origins),
   first=kanzig_qlabel(qc[min(origins)]),last=kanzig_qlabel(qc[max(origins)]),shock_sd=shock_sd,
   shock_mean=shock_mean,announcement_events=sum(exposure$events[ix[origins]]))
  data_sets[[as.character(cut)]]<-data.frame(date=dates,quarter=kanzig_qlabel(qc),qcode=qc,deadline=at_deadline,
   shock_raw=raw,shock_standardized=shock,used_as_origin=common,macro)
  alignments[[as.character(cut)]]<-exposure
 }
 responses<-do.call(rbind,responses);samples<-do.call(rbind,sample_rows)
 write.csv(responses,file.path(output,'lp_responses_68_90.csv'),row.names=FALSE)
 write.csv(samples,file.path(output,'sample_summary.csv'),row.names=FALSE)
 for(name in names(data_sets))write.csv(data_sets[[name]],file.path(output,paste0('regression_calendar_',name,'days.csv')),row.names=FALSE)
 for(name in names(alignments))write.csv(alignments[[name]],file.path(output,paste0('shock_exposure_',name,'days.csv')),row.names=FALSE)
 checks<-data.frame(check=c('filter_prefix_invariance','annual_growth_representation','variance_forward_recursion','independent_cgf_derivatives','daily_monthly_Kanzig_identity','OLS_FWL_identity','HAC_calendar_identity'),
  error=c(prefix_error,identity_error,variance_error,cgf_error,events$monthly_identity_error,max(responses$fwl_error),max(responses$calendar_hac_error)))
 write.csv(checks,file.path(output,'numerical_checks.csv'),row.names=FALSE)
 stopifnot(identical(hash,tools::md5sum(inputs)))
 write.csv(data.frame(path=inputs,md5=c(hash)),file.path(output,'input_checksums.csv'),row.names=FALSE)
 saveRDS(list(fit_file=fit_file,fit_md5=hash[fit_file],source_files=inputs,timing='daily PC surprises between consecutive SPF deadlines',
  primary_horizons=c(4L,8L),lp_leads=0:8,lag_controls=4L,HAC_lag=8L,
  outcome='annual four-quarter growth ending at horizons 4 and 8 from state quarter Q-1',
  cumulants='affine conditional cumulants evaluated at filtered means; economic-signal moments',
  shock='one standard deviation of OPEC oil-supply surprise exposure; reduced-form LP, not a 1% oil-price-normalized LP-IV',
  inference='pointwise normal 68/90/95 intervals, calendar HAC8, n/(n-k) adjustment; conditional on reconstructed outcomes and fixed model',
  sample=samples,responses=responses,checks=checks),file.path(output,'experiment.rds'))
 print(samples);print(checks)
 invisible(output)
}
if(sys.nframe()==0L)run_kanzig_cumulant_lp()
