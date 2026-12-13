# Reconstruct descriptive outputs at the frozen, retained 22-parameter fit.
# Run from MRT_codes; no optimization and no ggplot calls.
source('code/R/US/stabilize_fixed_y4.R')
source('code/R/US/deflator_rts_gain.R')
source('code/R/make_figures/make_figure_distributions_deflator.R')
folder <- 'estimates/retained'
out <- Sys.getenv('MRT_REPLICATION_OUTPUT',unset='output/recomputed/descriptives')
if(dir.exists(out))stop('Choose a fresh export folder')
dir.create(out,recursive=TRUE)
paths <- c(file.path(folder,'fit.rds'),file.path(folder,'fitted_states.rds'),
 'code/R/JEDC/export_retained_descriptives.R','code/R/US/deflator_rts_gain.R')
hash <- tools::md5sum(paths)
f <- readRDS(paths[1]); saved <- readRDS(paths[2]); m <- f$model
stopifnot(unname(hash[1])=='bcefbc9ed535067dd46807950fabafb2',m$q==4L,
 length(f$estimated_parameters)==22L,identical(f$configuration$horizons,5:8))
ctx <- deflator_context_from_fit(f);k <- ctx$prepare.KF.model(m,ctx$observables);p <- k$all.parameters
ss <- list(nu_t=k$X%*%t(p$mu),H=p$F,N=p$sigma,mu_t=k$X%*%p$A,
 G=t(p$H),M=p$delta,Sigma_0=k$P.00,rho_0=k$xi.00)
z <- ctx$KF_filter_cpp(k$Y,ss,k$indic_pos)
stopifnot(abs(-z$loglik+f$final$sign_penalty+f$final$cycle_penalty-f$final$original)<1e-7)
X <- z$W.updated;V <- z$P.updated;support <- deflator_rts_support(m)
for(i in seq.int(ncol(X)-1L,1L)) {
 J <- deflator_rts_gain(z$P.updated[[i]],p$F,z$P.predicted[[i+1L]],support)
 X[,i] <- X[,i]+c(J%*%(X[,i+1L]-z$W.predicted[,i+1L]))
 X[k$indic_pos==1L,i] <- ctx$project_positive(X[k$indic_pos==1L,i],which(k$indic_pos==1L))
 V[[i]] <- z$P.updated[[i]]+J%*%(V[[i+1L]]-z$P.predicted[[i+1L]])%*%t(J)
 V[[i]] <- (V[[i]]+t(V[[i]]))/2
}
stopifnot(max(abs(X-saved$states))<1e-10)
state_dates <- as.Date(zoo::as.yearqtr(saved$dates)-1/4)+14L
indices <- c(1:4,m$n+1:4);labels <- c(paste0('Y',1:4),paste0('z',1:4))
states <- do.call(rbind,lapply(seq_along(indices),function(j) {
 i<-indices[j];variance<-vapply(V,function(a)a[i,i],numeric(1))
 stopifnot(min(variance)> -1e-9)
 data.frame(date=state_dates,survey_date=saved$dates,factor=labels[j],
  estimate=X[i,],se=sqrt(pmax(0,variance)),
  filtered_estimate=z$W.updated[i,],filtered_se=sqrt(vapply(z$P.updated,function(a)a[i,i],numeric(1))))
}))
core <- t(X[1:4,,drop=FALSE]);cycle <- core%*%m$delta.c
increment <- sweep(core%*%m$delta.t,2,c(m$pi.bar),'+')
trend <- apply(increment,2,cumsum);level <- trend+cycle;constant <- level[1,]
trend <- sweep(trend,2,constant,'-');level <- sweep(level,2,constant,'-')
growth <- sweep(t(X[seq_len(m$n),,drop=FALSE])%*%m$delta.q,2,c(m$pi.bar),'+')
checks <- c(smoother_match=max(abs(X-saved$states)),
 lag_identity=max(abs(X[m$m+1:4,-1]-X[1:4,-ncol(X)])),
 level_identity=max(abs(level-trend-cycle)),growth_identity=max(abs(diff(level)-growth[-1,])))
print(checks)
stopifnot(checks['smoother_match']<1e-10,checks['level_identity']<1e-10,
 checks['lag_identity']<1e-5,checks['growth_identity']<1e-5)
decomp <- do.call(rbind,lapply(1:2,function(j)data.frame(date=state_dates,survey_date=saved$dates,
 variable=c('deflator','real_output')[j],level_log_points=level[,j],
 trend_log_points=trend[,j],cycle_log_points=cycle[,j])))
write.csv(states,file.path(out,'states.csv'),row.names=FALSE)
write.csv(decomp,file.path(out,'trend_cycle.csv'),row.names=FALSE)
write.csv(data.frame(check=names(checks),error=checks),file.path(out,'checks.csv'),row.names=FALSE)
saveRDS(list(states=X,covariances=V,filtered=z,fit_md5=hash[1]),file.path(out,'kalman_states.rds'))
density_export<-plot_deflator_distribution_fit(paths[1],file.path(out,'densities'),render=FALSE)
write.csv(data.frame(path=paths,md5=unname(hash)),file.path(out,'input_checksums.csv'),row.names=FALSE)
stopifnot(identical(hash,tools::md5sum(paths)))
cat('Retained states, Kalman-RTS bands, trend/cycle, and',nrow(density_export$verification),'unique densities exported.\n')
