# One source of truth for the three- or four-moment free parameter coordinates.
# Flow: optimizer coordinates y -> primitive coordinates eta -> natural u.
# The three exact moment equalities are applied later, when building the model.

parameter_transforms <- function(parameter_names, mu, loading_sign_mode="legacy") {
  loading_sign_mode<-match.arg(loading_sign_mode,c("legacy","unrestricted"))
  positive <- c('delta.t3','delta.t7','delta.t8','delta.c2','delta.c3','delta.c5',
    'Theta30','Gamma.Y0.r1','Gamma.Y0.r2','Amplitude.z1','Amplitude.z2','nu3','nu4','nu5')
  if(all(c('Amplitude.z3','Amplitude.z4')%in%parameter_names))
    positive<-c(setdiff(positive,c('Theta30','nu3','nu4')),'Amplitude.z3','Amplitude.z4')
  negative <- c('delta.t4','delta.c4')
  probability <- c('Phi.Y.r1','Phi.Y.r6','Phi.Y.r11','Phi.Y.r16',
    'Share.Y3','Share.Y4','phi1','phi7','phi13','phi19','phi25')
  known <- c(positive,negative,probability)
  stopifnot(length(parameter_names)==length(known),setequal(parameter_names,known))
  type <- ifelse(parameter_names%in%positive,'log',
    ifelse(parameter_names%in%negative,'negative_log','logit'))
  if(loading_sign_mode=="unrestricted")type[grepl("^delta[.][tc]",parameter_names)]<-"identity"
  multiplier <- rep(1,length(parameter_names))
  for(i in which(grepl('^phi',parameter_names))) {
    element <- as.integer(sub('phi','',parameter_names[i]))
    multiplier[i] <- mu[(element-1L)%%length(mu)+1L]
  }
  table <- data.frame(parameter=parameter_names,transform=type,multiplier=multiplier,
    inverse=ifelse(type=='identity','eta',ifelse(type=='log','exp(eta)',
      ifelse(type=='negative_log','-exp(eta)','plogis(eta) / multiplier'))))

  to_primitive <- function(u) {
    stopifnot(identical(names(u),parameter_names),all(is.finite(u)))
    if(any(u[type=='log']<=0)||any(u[type=='negative_log']>=0))
      stop('Natural parameters do not have their required signs.')
    eta <- u
    eta[type=='log'] <- log(u[type=='log'])
    eta[type=='negative_log'] <- log(-u[type=='negative_log'])
    eta[type=='logit'] <- qlogis(u[type=='logit']*multiplier[type=='logit'])
    if(any(!is.finite(eta)))stop('Starting parameters are outside the strict transform domain.')
    eta
  }
  to_natural <- function(eta) {
    stopifnot(length(eta)==length(parameter_names),all(is.finite(eta)))
    u <- eta
    u[type=='log'] <- exp(eta[type=='log'])
    u[type=='negative_log'] <- -exp(eta[type=='negative_log'])
    u[type=='logit'] <- plogis(eta[type=='logit'])/multiplier[type=='logit']
    names(u) <- parameter_names
    probability_value <- u[type=='logit']*multiplier[type=='logit']
    if(any(!is.finite(u))||any(u[type=='log']<=0)||any(u[type=='negative_log']>=0)||
       any(probability_value<=0|probability_value>=1))
      stop('Nonfinite parameters or numerical loss of strict stationarity.')
    u
  }
  list(table=table,to_primitive=to_primitive,to_natural=to_natural)
}

# Only the starting point is moved away from a numerical zero. During the fit
# the map remains unconstrained and the guard below is soft, not a hard clip.
interior_start <- function(u,table,limit=20) {
  if(any(u[table$transform=='log']<0)||any(u[table$transform=='negative_log']>0))
    stop('Starting parameters violate the required signs.')
  adjusted <- u
  for(i in seq_along(u)) {
    if(table$transform[i]=='log'&&u[i]<exp(-limit))adjusted[i]<-exp(-limit)
    if(table$transform[i]=='negative_log'&&-u[i]<exp(-limit))adjusted[i]<- -exp(-limit)
  }
  changes <- data.frame(parameter=names(u),before=c(u),after=c(adjusted))
  list(u=adjusted,changes=changes[changes$before!=changes$after,,drop=FALSE])
}

# This is a numerical guard in PRIMITIVE log/logit coordinates, before rotation.
# Its value and derivatives are kept separate from the original criterion.
coordinate_guard <- function(eta,limit=20,weight=1) {
  excess <- pmax(abs(eta)-limit,0)
  list(value=weight*sum(excess^2),gradient=2*weight*sign(eta)*excess)
}
