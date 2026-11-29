# Bivariate Gaussian two-step QML DCC(1,1), with explicit CCC/ARCH boundary
# candidates. Common zero-mean innovations are supplied externally.
# Missing calendar observations are integrated in the moment recursion.
dcc_ab <- function(x) {
  persistence<-plogis(x[1]);share<-plogis(x[2])
  c(a=persistence*share,b=persistence*(1-share))
}
dcc_ab_inverse <- function(a,b)c(qlogis(a+b),qlogis(a/(a+b)))

garch11_path <- function(e,omega,a,b,initial_variance=NULL) {
  ewma<-omega==0 && abs(a+b-1)<1e-14 && !is.null(initial_variance)
  if(!is.finite(omega)||omega<0||a<0||b<0||(!ewma&&(omega==0||a+b>=1)))return(NULL)
  h<-numeric(length(e));current<-if(ewma)initial_variance else omega/(1-a-b)
  for(t in seq_along(e)) {
    if(!is.finite(current)||current<=0)return(NULL)
    h[t]<-current
    square<-if(is.finite(e[t]))e[t]^2 else current
    current<-omega+a*square+b*current
  }
  list(variance=h,next_variance=current)
}

fit_garch11 <- function(e) {
  scale<-sqrt(mean(e^2,na.rm=TRUE));stopifnot(is.finite(scale),scale>0)
  x<-e/scale;valid<-is.finite(x)
  score<-function(par,initial_variance=NULL) {
    p<-garch11_path(x,par[1],par[2],par[3],initial_variance);if(is.null(p))return(1e12)
    .5*sum(log(p$variance[valid])+x[valid]^2/p$variance[valid])
  }
  fits<-list();append<-function(par,kind,answer=NULL,initial_variance=NULL) {
    fits[[length(fits)+1L]]<<-list(par=par,value=score(par,initial_variance),kind=kind,
      answer=answer,initial_variance=initial_variance)
  }
  decode<-function(z)c(omega=exp(z[1]),dcc_ab(z[2:3]))
  fn<-function(z)score(decode(z))
  for(ab in list(c(.05,.9),c(.15,.7),c(.3,.4),c(.01,.3))) {
    initial<-c(log(1-sum(ab)),dcc_ab_inverse(ab[1],ab[2]))
    ans<-nlminb(initial,fn,control=list(iter.max=600,eval.max=3000,rel.tol=1e-11,x.tol=1e-9))
    append(decode(ans$par),'GARCH11',ans)
  }
  arch_fn<-function(z)score(c(exp(z[1]),plogis(z[2]),0))
  for(a in c(.05,.3)) {
    ans<-nlminb(c(log(1-a),qlogis(a)),arch_fn,control=list(iter.max=500,eval.max=2000,rel.tol=1e-11))
    append(c(exp(ans$par[1]),plogis(ans$par[2]),0),'ARCH1',ans)
  }
  # An estimated unit-persistence / zero-intercept limit is represented exactly,
  # rather than imposing a numerical stationarity cap on a+b.
  for(a in c(.05,.2)) {
    fn_ewma<-function(z)score(c(0,plogis(z[2]),1-plogis(z[2])),exp(z[1]))
    ans<-nlminb(c(0,qlogis(a)),fn_ewma,control=list(iter.max=600,eval.max=3000,rel.tol=1e-12))
    append(c(0,plogis(ans$par[2]),1-plogis(ans$par[2])),'IGARCH_EWMA',ans,exp(ans$par[1]))
  }
  append(c(mean(x[valid]^2),0,0),'constant')
  values<-vapply(fits,function(x)x$value,numeric(1));best<-fits[[which.min(values)]]
  # Prefer the simpler exact boundary if numerically tied.
  for(i in seq_along(fits))if(fits[[i]]$value<=min(values)+1e-8)best<-fits[[i]]
  best$par[1]<-best$par[1]*scale^2;names(best$par)<-c('omega','a','b')
  if(!is.null(best$initial_variance))best$initial_variance<-best$initial_variance*scale^2
  best$scale<-scale;best$path<-do.call(garch11_path,c(list(e=e),as.list(best$par),
    list(initial_variance=best$initial_variance)))
  best$starts<-data.frame(kind=vapply(fits,function(x)x$kind,''),value=values,
    convergence=vapply(fits,function(x)if(is.null(x$answer))0L else x$answer$convergence,integer(1)))
  best
}

dcc11_path <- function(z,qbar,a,b) {
  if(a<0||b<0||a+b>=1||any(!is.finite(qbar)))return(NULL)
  T<-nrow(z);rho<-numeric(T);Q<-qbar;value<-0;Q_predicted<-array(NA_real_,c(2,2,T))
  for(t in seq_len(T)) {
    Q_predicted[,,t]<-Q
    r<-Q[1,2]/sqrt(Q[1,1]*Q[2,2])
    if(!is.finite(r)||abs(r)>=1)return(NULL)
    rho[t]<-r;R<-matrix(c(1,r,r,1),2)
    observed<-is.finite(z[t,])
    if(all(observed)) {
      v<-z[t,];quad<-(sum(v^2)-2*r*prod(v))/(1-r^2)
      value<-value+.5*(log1p(-r^2)+quad)
      shock<-tcrossprod(v)
    } else if(!any(observed))shock<-R else {
      j<-which(observed);k<-3L-j;v<-z[t,j]
      shock<-matrix(0,2,2);shock[j,j]<-v^2
      shock[j,k]<-shock[k,j]<-r*v^2
      shock[k,k]<-1-r^2+r^2*v^2
    }
    Q<-(1-a-b)*qbar+a*shock+b*Q
  }
  list(correlation=rho,next_Q=Q,value=value,Q_predicted=Q_predicted)
}

fit_dcc11 <- function(e) {
  stopifnot(ncol(e)==2L)
  margins<-lapply(1:2,function(j)fit_garch11(e[,j]))
  h<-sapply(margins,function(x)x$path$variance);z<-e/sqrt(h)
  ok<-rowSums(is.finite(z))==2L;qbar<-crossprod(z[ok,,drop=FALSE])/sum(ok)
  stopifnot(min(eigen(qbar,symmetric=TRUE)$values)>0)
  score<-function(par) {
    out<-dcc11_path(z,qbar,par[1],par[2]);if(is.null(out))1e12 else out$value
  }
  fits<-list()
  for(ab in list(c(.03,.94),c(.1,.7),c(.3,.4),c(.01,.3))) {
    ans<-nlminb(dcc_ab_inverse(ab[1],ab[2]),function(x)score(dcc_ab(x)),
      control=list(iter.max=600,eval.max=3000,rel.tol=1e-12,x.tol=1e-10))
    fits[[length(fits)+1L]]<-list(par=dcc_ab(ans$par),value=ans$objective,kind='DCC11',answer=ans)
  }
  ans<-optimize(function(a)score(c(a,0)),c(0,1),tol=1e-9)
  fits[[length(fits)+1L]]<-list(par=c(a=ans$minimum,b=0),value=ans$objective,kind='DCC_ARCH',answer=NULL)
  fits[[length(fits)+1L]]<-list(par=c(a=0,b=0),value=score(c(0,0)),kind='CCC',answer=NULL)
  values<-vapply(fits,function(x)x$value,numeric(1));best<-fits[[which.min(values)]]
  for(i in seq_along(fits))if(fits[[i]]$value<=min(values)+1e-8)best<-fits[[i]]
  best$qbar<-qbar;best$margins<-margins;best$training_residuals<-e
  best$starts<-data.frame(kind=vapply(fits,function(x)x$kind,''),value=values,
    convergence=vapply(fits,function(x)if(is.null(x$answer))0L else x$answer$convergence,integer(1)))
  best
}

predict_dcc11_path <- function(fit,e) {
  h<-sapply(1:2,function(j)do.call(garch11_path,c(list(e=e[,j]),as.list(fit$margins[[j]]$par),
    list(initial_variance=fit$margins[[j]]$initial_variance)))$variance)
  z<-e/sqrt(h);path<-dcc11_path(z,fit$qbar,fit$par[1],fit$par[2])
  stopifnot(!is.null(path),all(h>0))
  data.frame(variance_inflation=h[,1],variance_growth=h[,2],correlation=path$correlation,
    covariance=path$correlation*sqrt(h[,1]*h[,2]))
}
