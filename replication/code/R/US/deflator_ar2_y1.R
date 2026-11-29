# AR2 in Y1, with a2 fixed at a profile point and a1=(1-a2)*pacf1.
# The existing lag Y1 state is reused; all four z and original Theta retained.
install_deflator_ar2_y1 <- function(ctx,prototype,a2,gaussian_y1_direct=FALSE) {
  source("code/R/US/deflator_no_z5.R",local=TRUE)
  stopifnot(is.finite(a2),abs(a2)<1,ctx$loading_sign_mode=="unrestricted")
  install_deflator_no_z5(ctx,prototype,"inflation_cycle")
  legacy<-setdiff(names(prototype),no_z5_removed_parameters())
  legacy[legacy=="delta.c3"]<-"delta.c7"
  names_new<-legacy;names_new[names_new=="Phi.Y.r1"]<-"Y1.pacf1"
  base_map<-ctx$parameter_map(legacy);at<-match("Y1.pacf1",names_new)
  at_variance<-match("Gamma.Y0.r1",names_new)
  ctx$parameter_map<-function(parameter_names) {
    stopifnot(identical(parameter_names,names_new))
    table<-base_map$table;table$parameter<-names_new;table$transform[at]<-"tanh"
    table$inverse[at]<-"tanh(eta)"
    if(gaussian_y1_direct) {
      table$transform[at_variance]<-"identity; variance >= 0"
      table$inverse[at_variance]<-"eta"
    }
    list(table=table,to_primitive=function(u) {
      stopifnot(identical(names(u),names_new),abs(u[at])<1)
      old<-setNames(u,legacy);old[at]<-.5
      if(gaussian_y1_direct) {stopifnot(u[at_variance]>=0);old[at_variance]<-1}
      e<-base_map$to_primitive(old);e[at]<-atanh(u[at])
      if(gaussian_y1_direct)e[at_variance]<-u[at_variance]
      setNames(e,names_new)
    },to_natural=function(e) {
      stopifnot(identical(names(e),names_new))
      old<-setNames(e,legacy);old[at]<-0
      if(gaussian_y1_direct)old[at_variance]<-0
      u<-base_map$to_natural(old)
      u[at]<-tanh(e[at]);if(abs(u[at])>=1)stop("Numerical loss of strict AR2 stationarity")
      if(gaussian_y1_direct) {
        if(e[at_variance]<0)stop("A Gaussian variance cannot be negative")
        u[at_variance]<-e[at_variance]
      }
      setNames(u,names_new)
    })
  }
  if(gaussian_y1_direct) {
    old_guard<-ctx$coordinate_guard
    ctx$coordinate_guard<-function(eta) {
      at<-eta;at["Gamma.Y0.r1"]<-0;out<-old_guard(at);out$gradient["Gamma.Y0.r1"]<-0;out
    }
    ctx$natural_lower_bounds<-c(Gamma.Y0.r1=0)
  }
  Rcpp::sourceCpp("code/R/US/ar2_gamma_cumulants.cpp",cacheDir=file.path(tempdir(),'mrt_cpp'),showOutput=FALSE,env=ctx)
  fourth<-function(raw) {
    stopifnot(all(raw$Gamma.Y1.r==0),all(raw$Theta[3:4,]==0),all(c(raw$mu)[1:4]==1))
    out<-matrix(0,2,4)
    for(j in 1:4) {
      y<-if(j<=2)1L else 2L
      unit<-ctx$ar2_gamma_increment_cumulants_cpp(raw$Phi.Y.r[y,y],if(y==1)a2 else 0,raw$phi[j,j])[3]
      out[,j]<-unit*raw$nu[j]*(raw$Theta[y,j]*raw$delta.c[y,])^4
    }
    dimnames(out)<-list(c("Inflation qoq","GDP growth qoq"),paste0("z",1:4));out
  }
  ref<-ctx$reference
  ctx$make_model<-function(u) {
    stopifnot(identical(names(u),names_new),all(is.finite(u)),abs(u["Y1.pacf1"])<1,
      u["Gamma.Y0.r1"]>=0,
      abs(u["Phi.Y.r16"]-ctx$fixed_parameters[[1]])<1e-14,u["Phi.Y.r11"]<=ctx$fixed_parameters[[1]]+1e-12)
    a1<-(1-a2)*unname(u["Y1.pacf1"])
    natural<-u[!names(u)%in%c("delta.c7","Y1.pacf1")]
    names(natural)[match(c("Amplitude.z1","Amplitude.z2"),names(natural))]<-c("nu1","nu2")
    template<-ref$template;template[names(natural)]<-natural;template["Phi.Y.r1"]<-a1;template["Theta1"]<-1
    ee<-ref$E;ee[ref$free,1]<-unname(template)
    raw<-ctx$Retrieve.initial.par.trend.cycle.model(ee,ctx$saved$n,ctx$saved$m,5L,ctx$saved$r,5L)
    raw$Phi.Y.r[4,4]<-ctx$fixed_parameters[[1]]
    raw$delta.c[3,1]<-1;raw$delta.c[3,2]<-unname(u["delta.c7"])
    raw$Theta[1,1:2]<-c(1,-1);raw$Theta[2,4]<- -raw$Theta[2,3]
    raw$Theta[3:4,]<-0;raw$Theta[,5]<-0;raw$Gamma.Y1.r[,]<-0
    raw$nu[5]<-1;raw$mu[5]<-1;raw$phi[5,]<-0;raw$phi[,5]<-0
    units<-lapply(1:4,function(j)ctx$ar2_gamma_increment_cumulants_cpp(
      if(j<=2)a1 else raw$Phi.Y.r[2,2],if(j<=2)a2 else 0,raw$phi[j,j]))
    cyc<-c(2*raw$Gamma.Y0.r[1]/((1+a2)*(1+a1-a2)),2*raw$Gamma.Y0.r[2]/(1+raw$Phi.Y.r[2,2]))
    for(j in 1:4) {
      y<-if(j<=2)1L else 2L
      cyc[y]<-cyc[y]+units[[j]][1]*raw$nu[j]*raw$Theta[y,j]^2
    }
    rho<-diag(raw$Phi.Y.r)[3:4]
    A<-t(vapply(1:2,function(j)raw$delta.t[3:4,j]^2+
      2*(1-rho)*raw$delta.c[3:4,j]*(raw$delta.t[3:4,j]+raw$delta.c[3:4,j]),numeric(2)))
    b<-c(t(raw$delta.c[1:2,,drop=FALSE]^2)%*%cyc)+ref$observation_variance
    if(rcond(A)<1e-12)stop("Singular variance mapping")
    variance<-c(solve(A,ref$target-b))
    if(any(!is.finite(variance))||any(variance<=0))stop("Nonpositive Gaussian variance")
    raw$Gamma.Y0.r[3:4]<-variance*(1-rho)*(1+rho)
    k4<-matrix(0,2,4)
    for(j in 1:4) {
      y<-if(j<=2)1L else 2L
      k4[,j]<-units[[j]][3]*raw$nu[j]*(raw$Theta[y,j]*raw$delta.c[y,])^4
    }
    theta2<-((ref$kurtosis_target-3)*ref$target[1]^2-sum(k4[1,3:4]))/sum(k4[1,1:2])
    if(!is.finite(theta2)||theta2<=0)stop("Infeasible inflation kurtosis")
    raw$Theta[1,1:2]<-c(1,-1)*sqrt(theta2)
    raw$nu[1:2]<-c(u[c("Amplitude.z1","Amplitude.z2")])/theta2
    m<-prune_disconnected_z5(ctx$make.parameters.model(raw,"infl.gdp",ctx$all_mat))
    m$Phi.Y[1,5]<-m$Phi.X[1,5]<-a2
    m$ar2_y1<-list(a1=a1,a2=a2,pacf1=unname(u["Y1.pacf1"]),
      roots=polyroot(c(-a2,-a1,1)))
    m$volatility_mode<-"ar2_y1_profile"
    m$empirical_variance_constraint<-list(target=ref$target,observation_variance=ref$observation_variance,
      coordinates=data.frame(factor=3:4,variance=variance),mapping=list(A=A,b=b))
    m$empirical_kurtosis_constraint<-list(target=ref$kurtosis_target,theta_squared=theta2)
    for(sigma in names(ctx$calendar_data$noise))m[[sigma]]<-ctx$calendar_data$noise[[sigma]][5:8,,,drop=FALSE]
    m$horizon_config<-ctx$horizon_config;m
  }
  ctx$quarterly_fourth_contributions<-fourth
  ctx$criterion_spec$volatility_mode<-"ar2_y1_profile"
  ctx$criterion_spec$ar2_y1<-list(a2=a2,first_coefficient="a1=(1-a2)*Y1.pacf1",stationarity="abs(pacf1)<1, abs(a2)<1")
  ctx$criterion_spec$gaussian_y1_coordinate<-if(gaussian_y1_direct)"nonnegative variance including zero; no upper cap" else "log variance"
  ctx$volatility_mode<-"ar2_y1_profile"
  # Include the existing Y1 lag in the autonomous covariance block (9 states).
  generic<-ctx$unc.moments.X
  ctx$unc.moments.X<-function(Model,S.n.input=NaN,S.q.input=NaN) {
    n<-Model$n;q<-Model$q;m<-Model$m
    core<-c(seq_len(m),m+1L,n+seq_len(q));lag<-setdiff(seq_len(n+q),core)
    F<-Model$Phi.X;mean<-c(solve(diag(n+q)-F,Model$mu.X));Q<-ctx$Qfunction(Model,mean)
    if(any(F[core,lag,drop=FALSE]!=0)||any(Q[lag,,drop=FALSE]!=0)||any(Q[,lag,drop=FALSE]!=0))
      return(generic(Model,S.n.input,S.q.input))
    A<-F[core,core,drop=FALSE];B<-F[lag,core,drop=FALSE];D<-F[lag,lag,drop=FALSE]
    powers<-list(diag(length(lag)));power<-D
    for(i in seq_along(lag)) {
      if(all(power==0))break
      powers[[length(powers)+1L]]<-power;power<-power%*%D
    }
    if(any(power!=0))return(generic(Model,S.n.input,S.q.input))
    d<-length(core);V<-matrix(solve(diag(d*d)-kronecker(A,A),c(Q[core,core,drop=FALSE])),d,d)
    filters<-lapply(powers,function(p)p%*%B);k<-length(filters)
    AP<-vector("list",k+1L);AP[[1]]<-diag(d)
    for(i in seq_len(k))AP[[i+1L]]<-AP[[i]]%*%A
    cross<-matrix(0,d,length(lag));lags<-matrix(0,length(lag),length(lag))
    for(i in seq_len(k)) {
      cross<-cross+AP[[i+1L]]%*%V%*%t(filters[[i]])
      for(j in seq_len(k)) {
        cov<-if(i<=j)AP[[j-i+1L]]%*%V else V%*%t(AP[[i-j+1L]])
        lags<-lags+filters[[i]]%*%cov%*%t(filters[[j]])
      }
    }
    full<-matrix(0,n+q,n+q);full[core,core]<-V;full[core,lag]<-cross
    full[lag,core]<-t(cross);full[lag,lag]<-lags
    list(X.mom.1=mean,X.mom.2=full)
  }
  invisible(ctx)
}
