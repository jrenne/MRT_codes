# Bijective search coordinates: stationary variance of the two scaled z
# components instead of innovation amplitude. No parameter is fixed or capped.
install_stationary_amplitude_coordinates <- function(ctx,parameter_names) {
  original<-ctx$parameter_map(parameter_names);phi_names<-c('phi1','phi7');a_names<-c('Amplitude.z1','Amplitude.z2')
  stopifnot(all(original$table$multiplier[match(phi_names,original$table$parameter)]==1))
  ctx$parameter_map<-function(names_input) {
    stopifnot(identical(names_input,parameter_names));tab<-original$table
    tab$transform[tab$parameter%in%a_names]<-'log_stationary_scaled_variance'
    tab$inverse[tab$parameter%in%a_names]<-'exp(eta_A) * (1-phi)^2'
    list(table=tab,to_primitive=function(u) {
      e<-original$to_primitive(u)
      e[a_names]<-e[a_names]-2*log1p(-u[phi_names]);e
    },to_natural=function(e) {
      old<-e;p<-plogis(e[phi_names]);old[a_names]<-e[a_names]+2*log1p(-p)
      u<-original$to_natural(old);u[names(ctx$fixed_parameters)]<-ctx$fixed_parameters;u
    })
  }
  ctx$criterion_spec$amplitude_coordinates<-'log stationary variance of Theta1*z1 and Theta1*z2; bijective'
  invisible(ctx)
}
