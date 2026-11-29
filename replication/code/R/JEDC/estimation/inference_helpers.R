# Fixed-point inference only. No guard, optimizer metric or re-estimation.

# Variance targets use var() (denominator n-1); kurtosis uses central moments
# with denominator n. Missing GDP observations stay aligned with the filter.
# Each column averages to zero and its sample average represents target error.
empirical_target_influence <- function(Y) {
  T <- nrow(Y);out <- matrix(0,T,3L)
  for(j in 1:2) {
    x <- Y[,c('US.infl','US.growth')[j]];ok <- is.finite(x)
    d <- x[ok]-mean(x[ok]);N <- sum(ok);v <- mean(d^2)
    out[ok,j] <- (T/N)*(d^2-v)/v # influence of log empirical variance
    if(j==1L) {
      m3 <- mean(d^3);m4 <- mean(d^4);k <- m4/v^2
      out[ok,3] <- (T/N)*((d^4-m4-4*m3*d)/v^2-2*k*(d^2-v)/v)/k
    }
  }
  colnames(out) <- c('log_variance_inflation','log_variance_growth','log_kurtosis_inflation')
  stopifnot(max(abs(colMeans(out)))<1e-12)
  out
}

# Covariance of a SUM, using Bartlett HAC weights. Thus no extra division by T
# is needed when H is the Hessian of the summed criterion.
hac_sum_covariance <- function(influence,lag) {
  X <- sweep(influence,2,colMeans(influence),'-');T <- nrow(X)
  stopifnot(lag>=0,lag<T)
  V <- crossprod(X)
  if(lag>0L)for(k in seq_len(lag)) {
    C <- crossprod(X[(k+1):T,,drop=FALSE],X[1:(T-k),,drop=FALSE])
    V <- V+(1-k/(lag+1))*(C+t(C))
  }
  (V+t(V))/2
}

# Tensor-product finite differences. At a near-bound parameter only inward
# points are used. Third-order points give an O(h^2) one-sided second derivative.
# Cache vectors as well as scalar criteria so scores and output Jacobians use
# exactly the same model evaluations as the Hessian.
inference_derivatives <- function(evaluate,p,scale,one_sided,h,progress=TRUE) {
  cache <- new.env(parent=emptyenv());calls <- 0L
  at_point <- function(offset) {
    key <- paste(offset,collapse=',')
    if(!exists(key,cache,inherits=FALSE)) {
      calls <<- calls+1L
      assign(key,evaluate(h*scale*offset),cache)
    }
    get(key,envir=cache,inherits=FALSE)
  }
  zero <- numeric(p);base <- at_point(zero)
  H <- matrix(0,p,p);D <- matrix(0,length(base$contributions),p)
  J <- matrix(0,length(base$reported),p);g <- numeric(p)
  for(i in seq_len(p)) {
    if(one_sided[i]) {
      a <- b <- c <- zero;a[i]<-1;b[i]<-2;c[i]<-3
      fa<-at_point(a);fb<-at_point(b);fc<-at_point(c)
      D[,i]<-(-3*base$contributions+4*fa$contributions-fb$contributions)/(2*h)
      J[,i]<-(-3*base$reported+4*fa$reported-fb$reported)/(2*h)
      H[i,i]<-sum(-5*(fa$contributions-base$contributions)+
        4*(fb$contributions-base$contributions)-(fc$contributions-base$contributions))/h^2
    } else {
      a<-b<-zero;a[i]<-1;b[i]<- -1;fa<-at_point(a);fb<-at_point(b)
      D[,i]<-(fa$contributions-fb$contributions)/(2*h)
      J[,i]<-(fa$reported-fb$reported)/(2*h)
      H[i,i]<-sum((fa$contributions-base$contributions)+(fb$contributions-base$contributions))/h^2
    }
    g[i]<-sum(D[,i])
    if(i<p)for(j in (i+1L):p) {
      ai<-if(one_sided[i])0:2 else c(-1,1)
      aj<-if(one_sided[j])0:2 else c(-1,1)
      wi<-if(one_sided[i])c(-3,4,-1)/2 else c(-1,1)/2
      wj<-if(one_sided[j])c(-3,4,-1)/2 else c(-1,1)/2
      value<-0
      for(ki in seq_along(ai))for(kj in seq_along(aj)) {
        at<-zero;at[i]<-ai[ki];at[j]<-aj[kj]
        value<-value+wi[ki]*wj[kj]*sum(at_point(at)$contributions-base$contributions)
      }
      H[i,j]<-H[j,i]<-value/h^2
    }
    if(progress&&i%%4L==0L)message('Inference derivatives: row ',i,'/',p,'; ',calls,' evaluations')
  }
  colnames(D)<-colnames(J)<-rownames(H)<-colnames(H)<-names(scale)
  rownames(J)<-names(base$reported)
  list(H=H,contribution_derivatives=D,output_jacobian=J,gradient=g,
    step=h,scale=scale,evaluations=calls,base=base)
}
