# At Gamma.Y0.r1=0 in the AR1 no-z5 model, the exact covariance constraint is
# Y1[t] - rho1*Y1[t-1] - Theta[1,]*z[t] = constant. Remove that known null
# direction before solving the RTS covariance system. No jitter or rank cap.
deflator_rts_support <- function(model) {
  if(!identical(model$volatility_mode,"no_z5")||model$Gamma.Y0.r[1]!=0)return(NULL)
  dimension<-model$n+model$q
  constraint<-numeric(dimension);constraint[1]<-1
  constraint[model$m+1L]<- -model$Phi.Y.r[1,1]
  constraint[model$n+seq_len(model$q)]<- -model$Theta[1,]
  basis<-qr.Q(qr(matrix(constraint,ncol=1)),complete=TRUE)[,-1,drop=FALSE]
  stopifnot(max(abs(crossprod(constraint,basis)))<1e-12)
  list(basis=basis,constraint=constraint)
}

deflator_rts_gain <- function(P_updated,F,P_predicted,support=NULL) {
  if(is.null(support))return(P_updated%*%t(F)%*%MASS::ginv(P_predicted,tol=1e-30))
  Q<-support$basis;P<-(P_predicted+t(P_predicted))/2
  stopifnot(max(abs(P%*%support$constraint))/max(1,max(abs(P)))<1e-10)
  reduced<-crossprod(Q,P%*%Q);scale<-sqrt(diag(reduced))
  stopifnot(all(scale>0))
  correlation<-reduced/outer(scale,scale)
  inverse<-chol2inv(chol((correlation+t(correlation))/2))/outer(scale,scale)
  P_updated%*%t(F)%*%Q%*%inverse%*%t(Q)
}
