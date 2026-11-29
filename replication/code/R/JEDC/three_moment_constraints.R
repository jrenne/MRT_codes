# Two empirical quarterly variances and inflation kurtosis, imposed exactly.
# Requires empirical_variance_constraints.R and stationary_cumulants.cpp exports.
empirical_inflation_kurtosis <- function(observables) {
  x<-observables[,'US.infl'];x<-x[is.finite(x)];centered<-x-mean(x)
  v<-mean(centered^2)
  if(length(x)<4L||!is.finite(v)||v<=0)stop('Invalid empirical inflation sample.')
  mean(centered^4)/v^2
}

check_quarterly_fourth_structure <- function(raw) {
  check_persistent_structure(raw)
  if(length(raw$nu)!=5L||nrow(raw$Phi.Y.r)!=4L||
     max(abs(raw$phi-diag(diag(raw$phi))))>1e-14||
     max(abs(raw$Phi.Y.r-diag(diag(raw$Phi.Y.r))))>1e-14||
     max(abs(raw$delta.t[1:2,]))>1e-14)
    stop('The exact fourth-cumulant formula requires the diagonal four-factor baseline architecture.')
  allowed<-matrix(FALSE,nrow(raw$Theta),ncol(raw$Theta))
  allowed[1,1:2]<-TRUE;allowed[2,3:4]<-TRUE
  allowed_g<-matrix(FALSE,nrow(raw$Gamma.Y1.r),ncol(raw$Gamma.Y1.r))
  allowed_g[5,3:4]<-TRUE
  if(any(abs(raw$Theta[!allowed])>1e-14)||any(abs(raw$Gamma.Y1.r[!allowed_g])>1e-14))
    stop('Unexpected dependence in the cyclical or common-volatility blocks.')
  invisible(TRUE)
}

quarterly_fourth_contributions <- function(raw) {
  check_quarterly_fourth_structure(raw)
  p<-c(raw$mu)*diag(raw$phi)
  if(any(p<0)||any(p>=1)||any(raw$nu<=0)||any(raw$mu<=0))
    stop('Invalid stationary gamma parameters.')
  out<-quarterly_fourth_contributions_cpp(diag(raw$Phi.Y.r),raw$Theta,
    raw$delta.t,raw$delta.c,raw$Gamma.Y1.r,c(raw$nu),c(raw$mu),p)
  if(any(!is.finite(out))||any(out<0))stop('Invalid fourth-cumulant contributions.')
  dimnames(out)<-list(c('Inflation qoq','GDP growth qoq'),paste0('z',1:5))
  out
}

encode_three_moment_free <- function(u) {
  stopifnot(all(c('Theta1','nu1','nu2')%in%names(u)))
  if(!is.finite(u['Theta1'])||u['Theta1']<=0)stop('A positive inflation Theta normalization is required.')
  u[c('nu1','nu2')]<-u[c('nu1','nu2')]*u['Theta1']^2
  names(u)[match(c('nu1','nu2'),names(u))]<-c('Amplitude.z1','Amplitude.z2')
  u[names(u)!='Theta1']
}

decode_three_moment_free <- function(u,template,E,free,n,m,q,r,nbr.horizon.max,
                                    var.type,all_mat,target,observation_variance,kurtosis_target,
                                    allow_boundary=FALSE) {
  if(!is.finite(kurtosis_target)||kurtosis_target<=3)
    stop('Inflation target must exceed the Gaussian kurtosis in this architecture.')
  amplitudes<-unname(u[c('Amplitude.z1','Amplitude.z2')])
  if(any(!is.finite(amplitudes))||any(amplitudes<=0))stop('Nonpositive gamma variance amplitudes.')
  natural<-u
  names(natural)[match(c('Amplitude.z1','Amplitude.z2'),names(natural))]<-c('nu1','nu2')
  template[names(natural)]<-natural;template['Theta1']<-1
  ee<-E;ee[free,1]<-unname(template)
  raw<-Retrieve.initial.par.trend.cycle.model(ee,n,m,q,r,nbr.horizon.max)
  raw$Theta[1,2]<- -raw$Theta[1,1];raw$Theta[2,4]<- -raw$Theta[2,3]
  # Amplitude_k=Theta1^2*nu_k. At Theta1=1 the amplitudes are the
  # gamma shapes, giving exactly the same economic second moments.
  slots<-stationary_coordinate_slots(rownames(E)[free])
  variance<-impose_quarterly_variances(raw,target,template[slots[3:4]],observation_variance,
    allow_boundary=allow_boundary)
  raw<-variance$raw
  reference<-quarterly_fourth_contributions(raw)
  unit_fourth<-sum(reference[1,1:2]);remaining_fourth<-sum(reference[1,3:5])
  target_fourth<-(kurtosis_target-3)*target[1]^2
  theta_squared<-(target_fourth-remaining_fourth)/unit_fourth
  if(!is.finite(theta_squared)||theta_squared<=0||unit_fourth<=0)
    stop('Inflation kurtosis equality has no positive solution at these coordinates.')
  raw$Theta[1,1:2]<-c(1,-1)*sqrt(theta_squared)
  raw$nu[1:2]<-amplitudes/theta_squared
  if(any(!is.finite(raw$nu))||any(raw$nu<=0))stop('Invalid implied gamma shapes.')
  final_contributions<-reference
  final_contributions[,1:2]<-reference[,1:2]*theta_squared
  implied_kurtosis<-3+rowSums(final_contributions)/c(target)^2
  if(abs(implied_kurtosis[1]-kurtosis_target)>1e-9)
    stop('Inflation kurtosis equality was not solved accurately.')
  model<-make.parameters.model(raw,var.type,all_mat)
  model$empirical_variance_constraint<-list(target=target,observation_variance=observation_variance,
    coordinates=variance$coordinates,mapping=variance$system)
  model$empirical_kurtosis_constraint<-list(target=kurtosis_target,
    inflation_amplitudes=amplitudes,theta_squared=theta_squared,
    fourth_contributions=final_contributions,implied_kurtosis=implied_kurtosis,
    unit_fourth=unit_fourth,remaining_fourth=remaining_fourth)
  model
}
