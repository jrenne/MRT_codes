# Optional coordinate closure for an independent Gaussian variance. The model
# constructor already supports zero; this map does not add a variance floor.
install_no_z5_natural_variance <- function(ctx,parameter_names,q="Gamma.Y0.r1") {
  original_map<-ctx$parameter_map(parameter_names)
  stopifnot(q%in%parameter_names)
  ctx$parameter_map<-function(names_input) {
    stopifnot(identical(names_input,parameter_names))
    tab<-original_map$table;tab$transform[tab$parameter==q]<-"identity; variance >= 0"
    tab$inverse[tab$parameter==q]<-"eta"
    list(table=tab,to_primitive=function(u) {
      stopifnot(u[q]>=0);v<-u;v[q]<-1;e<-original_map$to_primitive(v);e[q]<-u[q];e
    },to_natural=function(e) {
      if(e[q]<0)stop("A Gaussian variance cannot be negative")
      v<-e;v[q]<-0;u<-original_map$to_natural(v);u[q]<-e[q];u
    })
  }
  old_guard<-ctx$coordinate_guard
  ctx$coordinate_guard<-function(e) {
    v<-e;v[q]<-0;out<-old_guard(v);out$gradient[q]<-0;out
  }
  old_model<-ctx$make_model
  ctx$make_model<-function(u) {
    if(u[q]<0)stop("A Gaussian variance cannot be negative")
    old_model(u)
  }
  ctx$natural_lower_bounds<-c(ctx$natural_lower_bounds,setNames(0,q))
  field<-if(q=="Gamma.Y0.r1")"gaussian_y1_coordinate" else "gaussian_y2_coordinate"
  ctx$criterion_spec[[field]]<-"nonnegative variance including zero; no upper cap"
  invisible(ctx)
}
