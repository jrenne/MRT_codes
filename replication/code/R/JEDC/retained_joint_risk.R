# Run from MRT_codes. Recompute descriptive joint risks at the retained fit.
# No optimization or state estimation; saved smoothed states are held fixed.
source('code/R/US/stabilize_fixed_y4.R')
out <- Sys.getenv('MRT_REPLICATION_OUTPUT',unset='../data/derived/joint_risk')
if(dir.exists(out))stop('Choose a fresh output directory')
dir.create(out,recursive=TRUE)
folder <- 'estimates/retained'
fit_file <- file.path(folder,'fit.rds'); state_file <- file.path(folder,'fitted_states.rds')
inputs <- c(fit_file,state_file,'code/R/JEDC/retained_joint_risk.R')
hash <- tools::md5sum(inputs)
f <- readRDS(fit_file); s <- readRDS(state_file); m <- f$model
stopifnot(unname(hash[fit_file])=='bcefbc9ed535067dd46807950fabafb2',
 m$q==4L,m$m==4L,length(f$estimated_parameters)==22L,
 identical(f$configuration$horizons,5:8),identical(s$estimation_horizons,5:8),
 identical(s$dates,f$calendar_data$dates),max(abs(m$Gamma.Y1))==0,
 all(m$Gamma.Y0>=0),all(m$Gamma.Y0[-seq_len(m$m)]==0),
 all(is.finite(s$states)),all(s$states[m$n+seq_len(m$q),]>=0))
ctx <- deflator_context_from_fit(f)
stopifnot(isTRUE(all.equal(ctx$make_model(f$u),m,tolerance=1e-12)),
 !any(grepl('[.]4Q[.]',colnames(ctx$observables))))
Tn <- ncol(s$states); d <- m$n+m$q; dates <- s$dates
gamma <- rbind(m$delta,matrix(0,m$q,2L))
qgamma <- rbind(m$delta.q,matrix(0,m$q,2L))
horizons <- c(1L,4L,6L,8L)
records <- list(); cg_error <- 0; min_eigen <- Inf
for(h in horizons) {
 values <- matrix(NA_real_,Tn,5L)
 for(i in seq_len(Tn)) {
  mean <- s$states[,i]; V <- matrix(0,d,d)
  for(k in seq_len(h)) {
   Q <- ctx$Qfunction(m,mean)
   stopifnot(max(abs(Q-matrix(m$Lambda.0+m$Lambda.1%*%mean,d,d)))<1e-9)
   V <- m$Phi.X%*%V%*%t(m$Phi.X)+Q
   mean <- c(m$mu.X+m$Phi.X%*%mean)
  }
  A <- t(gamma)%*%V%*%gamma
  min_eigen <- min(min_eigen,eigen(A,symmetric=TRUE,only.values=TRUE)$values)
  values[i,] <- c(4*m$pi.bar+c(crossprod(gamma,mean)),diag(A),A[1,2])
 }
 # Independent CGF recursion: four-quarter terminal rate versus rolling sum.
 weights <- c(rep(0,h-1L),1)
 loads <- lapply(list(gamma[,1],gamma[,2],rowSums(gamma)),function(g)
  ctx$calendar_cumulant_loadings(m,g,weights,ctx$make.S.p(m$n),ctx$make.S.p(m$q)))
 cf <- sapply(loads,function(l)c(l$intercepts[2]+t(s$states)%*%l$loadings[,2]))
 cg_error <- max(cg_error,abs(cf[,1:2]-values[,3:4]),
  abs((cf[,3]-cf[,1]-cf[,2])/2-values[,5]))
 if(h>=4L)for(j in 1:2) {
  l <- ctx$calendar_cumulant_loadings(m,qgamma[,j],c(rep(0,h-4L),rep(1,4L)),
   ctx$make.S.p(m$n),ctx$make.S.p(m$q))
  alternative <- c(l$intercepts[2]+t(s$states)%*%l$loadings[,2])
  cg_error <- max(cg_error,abs(alternative-values[,2+j]))
 }
 stopifnot(all(values[,3:4]>0))
 corr <- values[,5]/sqrt(values[,3]*values[,4])
 stopifnot(all(abs(corr)<=1+1e-10))
 records[[as.character(h)]] <- data.frame(date=dates,horizon=h,
  mean_deflator=values[,1],mean_gdp=values[,2],variance_deflator=values[,3],
  variance_gdp=values[,4],covariance=values[,5],correlation=corr)
}
stopifnot(cg_error<1e-8,min_eigen>0)
correlations <- do.call(rbind,records)
joined <- correlations
joined$term_premium_bps <- NA_real_
stats <- do.call(rbind,lapply(split(joined,joined$horizon),function(a){
 ok <- is.finite(a$term_premium_bps)
 data.frame(horizon=a$horizon[1],minimum=min(a$correlation),maximum=max(a$correlation),
  mean=mean(a$correlation),last=tail(a$correlation,1),
  correlation_with_tp=if(sum(ok)>1)cor(a$correlation[ok],a$term_premium_bps[ok]) else NA_real_,n_with_tp=sum(ok))
}))
write.csv(joined,file.path(out,'conditional_correlations.csv'),row.names=FALSE)

write.csv(stats,file.path(out,'correlation_summary.csv'),row.names=FALSE)
print(stats,row.names=FALSE)

# Exact noncentral-gamma draws and Gaussian factor innovations. Only the
# retained four gamma drivers are simulated; parameters and starting states stay fixed.
N <- 10000L; batch_size <- 250L; H <- c(4L,6L,8L); thresholds <- c(3,4,5)
seed <- 20260704L; set.seed(seed)
zbar <- c(solve(diag(m$q)-m$Phi.z,m$mu.z))
stopifnot(max(abs(solve(diag(d)-m$Phi.X,m$mu.X)[1:m$m]))<1e-10)
dims <- c(Tn,length(H),length(thresholds)); A <- B <- AB <- array(0,dims)
moment_sum <- array(0,c(Tn,length(H),6L))
moment_sq <- array(0,c(Tn,length(H),5L))
rolling_error <- 0; started <- Sys.time()
for(first in seq.int(1L,N,by=batch_size)) {
 nb <- min(batch_size,N-first+1L);ix <- rep(seq_len(Tn),each=nb);nn <- length(ix)
 Y <- t(s$states[seq_len(m$n),ix,drop=FALSE]); Z <- t(s$states[m$n+seq_len(m$q),ix,drop=FALSE])
 growth <- array(0,c(nn,2L,max(H)))
 for(k in seq_len(max(H))) {
  Zn <- matrix(0,nn,m$q)
  for(j in seq_len(m$q)) {
   lambda <- c(Z%*%m$phi[,j]);stopifnot(all(lambda>=0))
   Zn[,j] <- rgamma(nn,shape=m$nu[j]+rpois(nn,lambda),scale=m$mu[j])
  }
  Y <- Y%*%t(m$Phi.Y)+sweep(Zn,2,zbar,'-')%*%t(m$Theta)
  Y[,seq_len(m$m)] <- Y[,seq_len(m$m)]+sweep(matrix(rnorm(nn*m$m),nn,m$m),2,sqrt(m$Gamma.Y0[seq_len(m$m)]),'*')
  Z <- Zn
  growth[,,k] <- sweep(Y%*%m$delta.q,2,c(m$pi.bar),'+')
  if(k%in%H) {
   hi <- match(k,H);annual <- sweep(Y%*%m$delta,2,c(4*m$pi.bar),'+')
   rolling <- apply(growth[,,seq.int(k-3L,k),drop=FALSE],c(1,2),sum)
   rolling_error <- max(rolling_error,abs(rolling-annual))
   stopifnot(all(is.finite(annual)),all(is.finite(Z)))
   below <- annual[,2]<0
   for(ti in seq_along(thresholds)) {
    above <- annual[,1]>thresholds[ti]
    A[,hi,ti] <- A[,hi,ti]+colSums(matrix(above,nrow=nb))
    B[,hi,ti] <- B[,hi,ti]+colSums(matrix(below,nrow=nb))
    AB[,hi,ti] <- AB[,hi,ti]+colSums(matrix(above&below,nrow=nb))
   }
   truth <- records[[as.character(k)]]
   e1 <- annual[,1]-truth$mean_deflator[ix];e2 <- annual[,2]-truth$mean_gdp[ix]
   v <- cbind(annual,e1^2,e2^2,e1*e2,annual[,1]*annual[,2])
   for(j in 1:6)moment_sum[,hi,j] <- moment_sum[,hi,j]+colSums(matrix(v[,j],nrow=nb))
   for(j in 1:5)moment_sq[,hi,j] <- moment_sq[,hi,j]+colSums(matrix(v[,j]^2,nrow=nb))
  }
 }
 if((first+nb-1L)%%1250L==0L)message('Retained model: ',first+nb-1L,'/',N,
  ' paths per date; ',round(as.numeric(difftime(Sys.time(),started,units='secs')),1),' s')
}
stopifnot(rolling_error<1e-9)
a <- A/N;b <- B/N;joint <- AB/N
result <- expand.grid(date_index=seq_len(Tn),horizon=H,inflation_threshold=thresholds)
result$date <- dates[result$date_index]
result$p_inflation <- c(a);result$p_negative_growth <- c(b)
result$joint <- c(joint);result$independent <- c(a*b)
result$dependence_gap <- result$joint-result$independent
result$frechet_lower <- c(pmax(0,a+b-1));result$frechet_upper <- c(pmin(a,b))
result$joint_mc_se <- sqrt(result$joint*(1-result$joint)/N)
e2 <- joint+b*b*a+a*a*b-2*b*joint-2*a*joint+2*a*b*joint
result$gap_mc_se <- c(sqrt(pmax(0,e2-(joint-2*a*b)^2)/N))
stopifnot(all(result$joint>=result$frechet_lower-1e-12),all(result$joint<=result$frechet_upper+1e-12))
for(h in H)for(k in 1:2)stopifnot(all(subset(result,horizon==h&inflation_threshold==thresholds[k])$joint>=
 subset(result,horizon==h&inflation_threshold==thresholds[k+1L])$joint))
summary <- do.call(rbind,lapply(split(result,list(result$horizon,result$inflation_threshold)),function(a){
 p <- subset(a,format(date,'%Y')=='2022');peak <- p[which.max(p$joint),]
 data.frame(horizon=a$horizon[1],threshold=a$inflation_threshold[1],peak2022_date=peak$date,
  peak2022_joint=peak$joint,independent_at_peak=peak$independent,gap_at_peak=peak$dependence_gap,
  gap_mc_se=peak$gap_mc_se,joint_mc_se=peak$joint_mc_se,mean_abs_gap=mean(abs(a$dependence_gap)),
  max_abs_gap=max(abs(a$dependence_gap)),cor_joint_independent=cor(a$joint,a$independent),
  sample_peak=max(a$joint),sample_peak_date=a$date[which.max(a$joint)])
}))
validation <- do.call(rbind,lapply(seq_along(H),function(j){
 truth <- records[[as.character(H[j])]];true <- as.matrix(truth[,c('mean_deflator','mean_gdp','variance_deflator','variance_gdp','covariance')])
 values <- moment_sum[,j,1:5]/N
 se <- sqrt(pmax(0,moment_sq[,j,]/N-values^2)/N)
 data.frame(date=rep(dates,5),horizon=H[j],moment=rep(colnames(true),each=Tn),
  exact=c(true),simulated=c(values),mc_se=c(se),standardized_error=c((values-true)/se))
}))
write.csv(result,file.path(out,'stagflation_diagnostics.csv'),row.names=FALSE)
write.csv(summary,file.path(out,'stagflation_summary.csv'),row.names=FALSE)
write.csv(validation,file.path(out,'simulation_moment_validation.csv'),row.names=FALSE)
saveRDS(list(result=result,counts=list(A=A,B=B,AB=AB),N=N,seed=seed,fit_file=fit_file,
 fit_md5=hash[fit_file],states_md5=hash[state_file],state='saved full-sample smoothed states; plug-in conditioning'),
 file.path(out,'stagflation_diagnostics.rds'))
write.csv(data.frame(path=inputs,md5=unname(hash)),file.path(out,'input_checksums.csv'),row.names=FALSE)
write.csv(data.frame(check=c('gamma_drivers','estimated_coordinates','cgf_variance_error','minimum_covariance_eigenvalue',
 'annual_rolling_identity_error','simulation_paths_per_date'),value=c(m$q,length(f$estimated_parameters),cg_error,min_eigen,rolling_error,N)),
 file.path(out,'numerical_checks.csv'),row.names=FALSE)
writeLines(c('Retained 22-parameter model, no z5; fixed saved parameters and full-sample smoothed states.',
 'Dates are survey quarters Q; the state and latest published macroeconomic quarter are Q-1.',
 'Horizon h is the endpoint relative to Q-1; annual windows contain the last four quarters through h.',
 'No macroeconomic measurement noise or posterior parameter/state uncertainty is added.',
 'Stagflation thresholds are annual log growth in percentage points; joint and marginal events use identical paired draws.',
 'Noncentral gamma transitions are drawn by a Poisson mixture, followed by conditionally Gaussian Y innovations.',
 'Correlation uses the exact affine transition covariance recursion; the historical elementwise matrix-power code is not used.',
 'Term premium is the frozen 2026-11-26 FRED THREEFYTP10 vintage, averaged within survey quarter and converted to basis points.',
 'This is a descriptive comparison using smoothed states and full-quarter term-premium observations, not a real-time forecast.',
 paste('Runtime seconds:',round(as.numeric(difftime(Sys.time(),started,units='secs')),2))),file.path(out,'method.txt'))
stopifnot(identical(hash,tools::md5sum(inputs)))
print(summary,row.names=FALSE)
cat('Joint risks recalculated without reestimation.\n')