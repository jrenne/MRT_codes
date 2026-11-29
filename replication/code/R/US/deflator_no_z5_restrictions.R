# Optional zero/equality restrictions on existing parameters. No new state,
# noise weighting, empirical-target assumption or persistence cap is added.
install_no_z5_restrictions <- function(ctx,parameter_names,restrictions) {
  zero<-restrictions$zero;equalities<-restrictions$equalities
  if(is.null(zero))zero<-character();if(is.null(equalities))equalities<-character()
  removed<-c(zero,names(equalities))
  stopifnot(!anyDuplicated(removed),all(c(removed,unname(equalities))%in%parameter_names),
    !any(unname(equalities)%in%removed),!"Phi.Y.r16"%in%removed,
    !"Gamma.Y0.r1"%in%removed,all(grepl("^delta[.]",zero)))
  old_map<-ctx$parameter_map(parameter_names)
  for(name in names(equalities)) {
    at<-match(c(name,equalities[[name]]),old_map$table$parameter)
    stopifnot(length(unique(old_map$table$transform[at]))==1L,
      length(unique(old_map$table$multiplier[at]))==1L)
  }
  impose<-function(u) {
    u[zero]<-0
    for(name in names(equalities))u[name]<-u[equalities[[name]]]
    u
  }
  ctx$parameter_map<-function(names_input) {
    stopifnot(identical(names_input,parameter_names))
    tab<-old_map$table;tab$restriction<-"free"
    tab$restriction[tab$parameter%in%zero]<-"fixed zero"
    for(name in names(equalities))tab$restriction[tab$parameter==name]<-paste("equal to",equalities[[name]])
    list(table=tab,to_primitive=function(u) {
      stopifnot(max(abs(impose(u)-u))<1e-12);old_map$to_primitive(impose(u))
    },to_natural=function(e)impose(old_map$to_natural(e)))
  }
  old_guard<-ctx$coordinate_guard
  ctx$coordinate_guard<-function(e) {
    at<-e;at[removed]<-0;out<-old_guard(at);out$gradient[removed]<-0;out
  }
  original<-ctx$make_model
  ctx$make_model<-function(u) {
    if(max(abs(impose(u)-u))>1e-12)stop("Identification restriction violated")
    original(impose(u))
  }
  ctx$impose_parameter_restrictions<-impose
  ctx$criterion_spec$parameter_restrictions<-list(zero=zero,equalities=equalities)
  invisible(ctx)
}
