# Two quarterly variances and two Pearson kurtoses, solved algebraically.
# Same Gaussian measurement variances as the three-moment specification.
empirical_deflator_kurtoses <- function(observables) {
  vapply(c("US.infl","US.growth"),function(name) {
    x<-observables[,name];x<-x[is.finite(x)];x<-x-mean(x)
    if(length(x)<4L||mean(x^2)<=0)stop("Invalid empirical kurtosis sample.")
    mean(x^4)/mean(x^2)^2
  },numeric(1))
}

encode_deflator_four_moments <- function(u) {
  if(!all(c("Theta30","nu3","nu4")%in%names(u)))stop("Expected three-moment coordinates.")
  u[c("nu3","nu4")]<-u[c("nu3","nu4")]*u["Theta30"]^2
  names(u)[match(c("nu3","nu4"),names(u))]<-c("Amplitude.z3","Amplitude.z4")
  u[names(u)!="Theta30"]
}

decode_deflator_four_moments <- function(u,template,E,free,n,m,q,r,nbr.horizon.max,
    var.type,all_mat,target,observation_variance,kurtosis_target,allow_boundary=FALSE) {
  stopifnot(length(kurtosis_target)==2L,all(is.finite(kurtosis_target)),all(kurtosis_target>3))
  amplitudes<-unname(u[paste0("Amplitude.z",1:4)])
  if(any(!is.finite(amplitudes))||any(amplitudes<=0))stop("Invalid gamma variance amplitudes.")
  natural<-u
  names(natural)[match(paste0("Amplitude.z",1:4),names(natural))]<-paste0("nu",1:4)
  template[names(natural)]<-natural;template[c("Theta1","Theta30")]<-1
  ee<-E;ee[free,1]<-unname(template)
  raw<-Retrieve.initial.par.trend.cycle.model(ee,n,m,q,r,nbr.horizon.max)
  raw$Theta[1,1:2]<-c(1,-1);raw$Theta[2,3:4]<-c(1,-1)
  slots<-stationary_coordinate_slots(rownames(E)[free])
  variance<-impose_quarterly_variances(raw,target,template[slots[3:4]],observation_variance,
    allow_boundary=allow_boundary)
  raw<-variance$raw
  reference<-quarterly_fourth_contributions(raw)
  A<-cbind(rowSums(reference[,1:2,drop=FALSE]),rowSums(reference[,3:4,drop=FALSE]))
  rhs<-(kurtosis_target-3)*c(target)^2-reference[,5]
  if(!is.finite(rcond(A))||rcond(A)<1e-12)stop("Singular two-kurtosis mapping.")
  squared_scales<-c(solve(A,rhs))
  if(any(!is.finite(squared_scales))||any(squared_scales<=0))
    stop("Two kurtosis equalities have no positive solution at these coordinates.")
  raw$Theta[1,1:2]<-c(1,-1)*sqrt(squared_scales[1])
  raw$Theta[2,3:4]<-c(1,-1)*sqrt(squared_scales[2])
  raw$nu[1:4]<-amplitudes/rep(squared_scales,each=2)
  contributions<-reference
  contributions[,1:4]<-sweep(reference[,1:4,drop=FALSE],2,rep(squared_scales,each=2),"*")
  implied<-3+rowSums(contributions)/c(target)^2
  stopifnot(max(abs(implied-kurtosis_target))<1e-8)
  model<-make.parameters.model(raw,var.type,all_mat)
  model$empirical_variance_constraint<-list(target=target,observation_variance=observation_variance,
    coordinates=variance$coordinates,mapping=variance$system)
  model$empirical_kurtosis_constraint<-list(target=kurtosis_target,amplitudes=amplitudes,
    squared_scales=squared_scales,fourth_contributions=contributions,implied_kurtosis=implied,
    mapping=list(A=A,rhs=rhs,rcond=rcond(A)))
  model
}
