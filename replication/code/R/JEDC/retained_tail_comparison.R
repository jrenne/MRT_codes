# Survey-tail fit with the same retained architecture and calendar targets.
source('code/R/US/stabilize_fixed_y4.R')
source('code/R/US/deflator_rts_gain.R')
source('code/R/make_figures/make_figure_distributions_deflator.R')
orders<-as.integer(Sys.getenv('MRT_SURVEY_MOMENTS','3'))
base_file<-'estimates/retained/fit.rds'
root<-'estimates/moment_variants'
fit_file<-if(orders==3L)base_file else file.path(root,paste0('moments',orders),'fit/fit.rds')
out<-file.path('output/moment_variants',paste0('tails',orders));if(dir.exists(out))stop('Tail output already exists')
dir.create(out,recursive=TRUE)
f<-readRDS(fit_file);f$reference_file='estimates/templates/reference.rds';hash<-tools::md5sum(fit_file);ctx<-deflator_context_from_fit(f);m<-f$model
stopifnot(m$q==4L,length(f$estimated_parameters)==22L,identical(f$configuration$horizons,5:8))
k<-ctx$prepare.KF.model(m,ctx$observables);p<-k$all.parameters
ss<-list(nu_t=k$X%*%t(p$mu),H=p$F,N=p$sigma,mu_t=k$X%*%p$A,
 G=t(p$H),M=p$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
z<-ctx$KF_filter_cpp(k$Y,ss,k$indic_pos);X<-z$W.updated;support<-deflator_rts_support(m)
for(i in seq.int(ncol(X)-1L,1L)) {
 J<-deflator_rts_gain(z$P.updated[[i]],p$F,z$P.predicted[[i+1L]],support)
 X[,i]<-X[,i]+c(J%*%(X[,i+1L]-z$W.predicted[,i+1L]))
 X[k$indic_pos==1L,i]<-ctx$project_positive(X[k$indic_pos==1L,i],which(k$indic_pos==1L))
}
if(orders==3L)stopifnot(max(abs(X-readRDS(file.path(dirname(base_file),'fitted_states.rds'))$states))<1e-10)
surveys_file<-'data/US/updates/20261126/survey_moments.rds';surveys<-readRDS(surveys_file)
# Cached mixture parameters are fixed. Recover their support scaling algebraically
# from cached mean and variance; verify the cached third and fourth cumulants.
# This handles the historical adjusted-bin dates without refitting or dropping them.
recover_mixture<-function(param,target) {
 p<-c(.999*plogis(min(param[1],700)),0);p[2]<-1-p[1]
 l<-plogis(param[2:3]);u<-plogis(param[4:5]);ub<-sum(p*u);du<-u-ub
 A<-sum(p*((l/6)^2+du^2));B<-2*sum(p*l/6*(1-l))-4*sum(p*du^2)
 C<-sum(p*((1-l)^2+4*du^2));best<-NULL;besterr<-Inf
 for(ms in c(.25,.5,1,1.5,2)) {
  disc<-(B*ms)^2-4*A*(C*ms^2-target[2]);if(disc<0)next
  width<-(-B*ms+sqrt(disc))/(2*A);lo<-target[1]-width*ub-ms*(1-2*ub)
  means<-lo+ms+(width-2*ms)*u;sd<-ms+(width/6-ms)*l
  central<-means-target[1]
  got<-c(sum(p*means),sum(p*(sd^2+central^2)),
   sum(p*(central^3+3*central*sd^2)),sum(p*(central^4+6*central^2*sd^2+3*sd^4))-3*target[2]^2)
  error<-max(abs(got-target)/pmax(1,abs(target)))
  if(all(sd>0)&&error<besterr){besterr<-error;best<-list(p=p,mean=means,sd=sd,error=error,lo=lo,hi=lo+width,min_sigma=ms)}
 }
 if(is.null(best)||besterr>1e-6)stop('Cached mixture could not be reconstructed: ',besterr)
 best
}
quantile_grid<-function(a) {
 cdf<-c(0,cumsum((head(a$density,-1)+tail(a$density,-1))/2*a$dx));cdf<-cdf/tail(cdf,1)
 good<-!duplicated(cdf)
 approx(cdf[good],a$x[good],xout=c(.05,.95),ties='ordered')$y
}
records<-checks<-list();count<-0L
for(j in 1:2)for(h in 5:8)for(i in seq_along(f$calendar_data$dates)) {
 date<-f$calendar_data$dates[i];prefix<-paste0(c('SPF.US.','SPF.US.G.')[j],h,'Q.beta.')
 target<-f$calendar_data$observables[i,paste0(prefix,c('pe','var','k3rd'))]
 if(any(!is.finite(target)))next
 row<-match(date,as.Date(surveys[[j]]$date));stopifnot(!is.na(row))
 fourth<-surveys[[j]][[paste0(prefix,'k4th')]][row];stopifnot(is.finite(fourth))
 parameters<-as.numeric(surveys[[j]][row,paste0(prefix,'param',1:5)])
 mix<-recover_mixture(parameters,c(target,fourth))
 mixcdf<-function(x)sum(mix$p*pnorm((x-mix$mean)/mix$sd))
 bounds<-c(min(mix$mean)-10*max(mix$sd),max(mix$mean)+10*max(mix$sd))
 surveyq<-vapply(c(.05,.95),function(prob)uniroot(function(x)mixcdf(x)-prob,bounds,tol=1e-11)$root,numeric(1))
 known<-f$calendar_data$offsets[[paste0(prefix,'pe')]][i]
 cf<-function(omega)deflator_calendar_cf(ctx,m,X[,i],j,h,known,omega)
 # Verify cumulants from the terminal affine transform, including calendar weights.
 w<-ctx$calendar_growth_weights(h);future<-numeric(h);pos<-w$relative_quarter>0;future[w$relative_quarter[pos]]<-w$weight[pos]
 l<-ctx$calendar_cumulant_loadings(m,c(m$delta.q[,j],rep(0,m$q)),future,ctx$make.S.p(m$n),ctx$make.S.p(m$q))
 modelmean<-l$intercepts[1]+sum(X[,i]*l$loadings[,1])+known+sum(future)*m$pi.bar[j]
 width<-128;n<-8192L
 repeat {
  main<-deflator_fft_density(cf,width=width,n=n)
  fine<-deflator_fft_density(cf,width=width,n=2L*n)
  exact<-sum(fine$x*fine$density)*fine$dx
  if(abs(exact-modelmean)<1e-6)break
  if(width>=1024)stop('Fourier mean did not stabilize: ',date,' ',j,' ',h,' error ',exact-modelmean)
  width<-2*width;n<-2L*n
 }
 modelq<-quantile_grid(fine);difference<-max(abs(modelq-quantile_grid(main)))
 stopifnot(difference<.002,abs(sum(fine$density)*fine$dx-1)<1e-8)
 count<-count+1L
 records[[count]]<-data.frame(moments=orders,date=date,variable=c('deflator','real_output')[j],horizon=h,
  percentile=c(5L,95L),model_quantile=modelq,survey_quantile=surveyq,absolute_error=abs(modelq-surveyq))
 checks[[count]]<-data.frame(date=date,variable=j,horizon=h,mixture_error=mix$error,
  quantile_step_error=difference,model_mass=sum(fine$density)*fine$dx,
  model_mean_error=abs(exact-modelmean),min_sigma=mix$min_sigma,fourier_width=width)
 if(count%%40L==0L)message(orders,' moments: ',count,' conditional densities checked')
}
records<-do.call(rbind,records);checks<-do.call(rbind,checks)
write.csv(records,file.path(out,'quantiles.csv'),row.names=FALSE)
write.csv(checks,file.path(out,'numerical_checks.csv'),row.names=FALSE)
saveRDS(list(states=X,fit_file=fit_file,fit_md5=hash,orders=orders),file.path(out,'reconstruction.rds'))
write.csv(data.frame(path=c(fit_file,surveys_file),md5=unname(tools::md5sum(c(fit_file,surveys_file)))),
 file.path(out,'input_checksums.csv'),row.names=FALSE)
stopifnot(identical(hash,tools::md5sum(fit_file)))
cat('Updated tail comparison:',orders,'moments;',count,'conditional densities.\n')
