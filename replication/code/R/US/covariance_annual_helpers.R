source('code/R/US/run_covariance_dcc_oos.R')
fit_covariance_var1 <- function(Y,train) {
  X<-cbind(1,rbind(c(NA,NA),head(Y,-1)));good<-train&rowSums(is.finite(Y))==2L&rowSums(is.finite(X))==3L
  coefficients<-qr.solve(X[good,],Y[good,]);A<-t(coefficients[-1,,drop=FALSE]);intercept<-coefficients[1,]
  mean<-X%*%coefficients;errors<-Y-mean
  list(A=A,intercept=intercept,errors=errors,coefficients=coefficients,n=sum(good),roots=eigen(A)$values)
}
var_aggregate_weights <- function(A,h) {
  out<-vector('list',h);power<-diag(2);accumulate<-diag(2)
  out[[h]]<-accumulate
  if(h>1)for(j in 1:(h-1L)){power<-power%*%A;accumulate<-accumulate+power;out[[h-j]]<-accumulate}
  out
}
# Rao-Blackwellized conditional covariance simulation: average H_k, then
# aggregate with the VAR impulse responses. Cross-time innovations are orthogonal.
dcc_var_annual_covariance <- function(fit,hstart,Qstart,A,h,normal_draws) {
  N<-dim(normal_draws)[1];batches<-10L;stopifnot(N%%batches==0)
  group<-rep(seq_len(batches),each=N/batches);weights<-var_aggregate_weights(A,h)
  H<-matrix(0,2,2);HB<-array(0,c(2,2,batches))
  hv1<-rep(hstart[1],N);hv2<-rep(hstart[2],N)
  expected_h<-hstart
  q11<-rep(Qstart[1,1],N);q22<-rep(Qstart[2,2],N);q12<-rep(Qstart[1,2],N)
  pars<-lapply(fit$margins,function(x)x$par);a<-fit$par[1];b<-fit$par[2]
  for(k in seq_len(h)) {
    rho<-q12/sqrt(q11*q22);stopifnot(all(abs(rho)<1),all(hv1>0),all(hv2>0))
    c12<-rho*sqrt(hv1*hv2)
    S<-matrix(c(expected_h[1],mean(c12),mean(c12),expected_h[2]),2)
    B<-weights[[k]];H<-H+B%*%S%*%t(B)
    batch_values<-cbind(rowsum(hv1,group),rowsum(hv2,group),rowsum(c12,group))/(N/batches)
    batch_values[,1]<-expected_h[1];batch_values[,2]<-expected_h[2]
    for(j in seq_len(batches)) {
      S<-matrix(c(batch_values[j,1],batch_values[j,3],batch_values[j,3],batch_values[j,2]),2)
      HB[,,j]<-HB[,,j]+B%*%S%*%t(B)
    }
    if(k==h)break
    z1<-normal_draws[,1,k];z2<-rho*z1+sqrt(1-rho^2)*normal_draws[,2,k]
    hv1<-pars[[1]]['omega']+pars[[1]]['a']*hv1*z1^2+pars[[1]]['b']*hv1
    hv2<-pars[[2]]['omega']+pars[[2]]['a']*hv2*z2^2+pars[[2]]['b']*hv2
    expected_h<-vapply(1:2,function(j)pars[[j]]['omega']+
      (pars[[j]]['a']+pars[[j]]['b'])*expected_h[j],numeric(1))
    q11<-(1-a-b)*fit$qbar[1,1]+a*z1^2+b*q11
    q22<-(1-a-b)*fit$qbar[2,2]+a*z2^2+b*q22
    q12<-(1-a-b)*fit$qbar[1,2]+a*z1*z2+b*q12
  }
  list(H=H,mc_se_covariance=sd(HB[1,2,])/sqrt(batches))
}

mrt_annual_forecast <- function(fit,full_data,horizons=c(1L,4L)) {
  path<-covariance_oos_mrt_path(fit,full_data);ctx<-deflator_context_from_fit(fit);m<-ctx$make_model(fit$u)
  F<-m$Phi.X;d<-nrow(F);G<-t(rbind(m$delta.q,matrix(0,m$q,2)));R<-diag(ctx$reference$observation_variance,2)
  A<-rbind(cbind(F,matrix(0,d,2)),cbind(G%*%F,diag(2)))
  mu<-c(m$mu.X,c(m$pi.bar)+c(G%*%m$mu.X));T<-length(full_data$dates);out<-list();error<-0
  for(h in horizons) {
    means<-matrix(NA_real_,T,2);covariances<-array(NA_real_,c(2,2,T))
    for(i in seq_len(T-h)) {
      x<-path$filtered$W.updated[,i];mean<-c(x,0,0)
      V<-matrix(0,d+2,d+2);V[1:d,1:d]<-path$filtered$P.updated[[i]]
      for(k in seq_len(h)) {
        Q<-ctx$Qfunction(m,mean[1:d])
        noise<-rbind(cbind(Q,Q%*%t(G)),cbind(G%*%Q,G%*%Q%*%t(G)+R))
        V<-A%*%V%*%t(A)+noise;mean<-mu+c(A%*%mean)
      }
      means[i,]<-tail(mean,2);covariances[,,i]<-V[d+1:2,d+1:2]
      if(h==1L)error<-max(error,abs(means[i,]-path$mean[i+1,]),abs(covariances[,,i]-path$H[,,i+1]))
      if(h==4L) {
        xt<-x;P<-path$filtered$P.updated[[i]]
        for(k in 1:4){P<-F%*%P%*%t(F)+ctx$Qfunction(m,xt);xt<-c(m$mu.X+F%*%xt)}
        G4<-t(rbind(m$delta,matrix(0,m$q,2)))
        error<-max(error,abs(covariances[,,i]-(G4%*%P%*%t(G4)+4*R)),
          abs(means[i,]-(4*c(m$pi.bar)+c(G4%*%xt))))
      }
    }
    out[[as.character(h)]]<-list(mean=means,H=covariances)
  }
  stopifnot(error<1e-7)
  list(forecasts=out,quarterly_path=path,aggregation_identity_error=error)
}
