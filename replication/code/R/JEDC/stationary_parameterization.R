# Stationary variance coordinates for the persistent, conditionally symmetric factors.
# This is a bijective change of coordinates, not an extra penalty or moment target.
stationary_z_mean <- function(model) {
  q <- length(model$nu)
  mu <- c(model$mu)
  phi_z <- (mu %o% rep(1,q)) * t(model$phi)
  c(solve(diag(q)-phi_z, mu*c(model$nu)))
}
check_persistent_structure <- function(model, factors=c(3L,4L), volatility=5L) {
  stopifnot(length(factors)>0L,volatility<=length(model$nu))
  for(j in factors) {
    if(any(abs(model$Theta[j,])>1e-14) ||
       any(abs(model$Phi.Y.r[j,-j])>1e-14) ||
       any(abs(model$Gamma.Y1.r[-volatility,j])>1e-14))
      stop('Variance coordinates require an autonomous AR(1), zero Theta row, and one volatility driver.')
    if(abs(model$Phi.Y.r[j,j])>=1)stop('Persistent factor must be stationary.')
  }
  invisible(TRUE)
}
encode_persistent_stationary <- function(model,factors=c(3L,4L),volatility=5L) {
  check_persistent_structure(model,factors,volatility)
  zbar<-stationary_z_mean(model)[volatility]
  stopifnot(is.finite(zbar),zbar>0)
  rho<-diag(model$Phi.Y.r)[factors]
  c0<-c(model$Gamma.Y0.r[factors]);c1<-c(model$Gamma.Y1.r[volatility,factors])*zbar
  stopifnot(all(c0>0),all(c1>0))
  data.frame(factor=factors,variance=(c0+c1)/((1-rho)*(1+rho)),share=c1/(c0+c1),rho=rho)
}
decode_persistent_stationary <- function(model,coordinates,factors=c(3L,4L),volatility=5L,
                                        allow_boundary=FALSE) {
  check_persistent_structure(model,factors,volatility)
  stopifnot(identical(as.integer(coordinates$factor),as.integer(factors)),
            all(is.finite(coordinates$variance)),all(coordinates$variance>0),
            all(is.finite(coordinates$share)))
  if(allow_boundary)stopifnot(all(coordinates$share>=0),all(coordinates$share<=1)) else
    stopifnot(all(coordinates$share>0),all(coordinates$share<1))
  zbar<-stationary_z_mean(model)[volatility]
  if(!is.finite(zbar)||zbar<=0)stop('Invalid stationary mean for the volatility factor.')
  rho<-diag(model$Phi.Y.r)[factors]
  innovation_variance<-((1-rho)*(1+rho))*coordinates$variance
  model$Gamma.Y0.r[factors]<-innovation_variance*(1-coordinates$share)
  model$Gamma.Y1.r[volatility,factors]<-innovation_variance*coordinates$share/zbar
  model
}
# The ordering of the estimator's existing free vector is preserved. Only the
# two constant-variance slots and two volatility-loading slots change meaning.
stationary_coordinate_slots <- function(parameter_names) {
  s<-match(c('Gamma.Y0.r3','Gamma.Y0.r4','Gamma.Y1.r15','Gamma.Y1.r20'),parameter_names)
  if(anyNA(s))stop('The baseline variance-coordinate slots were not found.')
  s
}
encode_stationary_free <- function(x,model) {
  s<-stationary_coordinate_slots(names(x));c<-encode_persistent_stationary(model)
  x[s]<-c(c$variance,c$share)
  names(x)[s]<-c('Var.Y3','Var.Y4','Share.Y3','Share.Y4')
  x
}
decode_stationary_free <- function(u,E,free,n,m,q,r,nbr.horizon.max,var.type,all_mat) {
  ee<-E;ee[free,1]<-unname(u)
  raw<-Retrieve.initial.par.trend.cycle.model(ee,n,m,q,r,nbr.horizon.max)
  raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
  slots<-stationary_coordinate_slots(rownames(E)[free])
  coords<-data.frame(factor=c(3L,4L),variance=unname(u[slots[1:2]]),share=unname(u[slots[3:4]]))
  raw<-decode_persistent_stationary(raw,coords)
  make.parameters.model(raw,var.type,all_mat)
}

# Observable units are those of the stored US model (percentage points for
# growth rates; percent log-level deviations for the cyclical components).
# These are economic-signal moments. Add observation-error variances when
# comparing the measured quarterly series to their empirical variances.
stationary_observable_moments <- function(Model) {
  moment<-unc.moments.X(Model);mu<-moment$X.mom.1;V<-moment$X.mom.2
  n<-Model$n;q<-Model$q;m<-Model$m
  loading<-cbind(c(Model$delta.q[,1],rep(0,q)),
                 c(Model$delta.q[,2],rep(0,q)),
                 c(Model$delta[,1],rep(0,q)),
                 c(Model$delta[,2],rep(0,q)),
                 c(Model$delta.c[,1],rep(0,n+q-m)),
                 c(Model$delta.c[,2],rep(0,n+q-m)))
  intercept<-c(Model$pi.bar[1],Model$pi.bar[2],4*Model$pi.bar[1],4*Model$pi.bar[2],0,0)
  variance<-diag(t(loading)%*%V%*%loading)
  data.frame(variable=c('Inflation qoq','GDP growth qoq','Inflation yoy','GDP growth yoy','Price cycle','GDP cycle'),
             mean=intercept+c(t(loading)%*%mu),variance=variance,sd=sqrt(variance))
}
