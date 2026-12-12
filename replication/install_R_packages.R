packages<-c('Matrix','zoo','stringr','RCurl','Rcpp','RcppEigen','RcppArmadillo','readxl','dplyr','nloptr')
missing<-packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))install.packages(missing,repos='https://cloud.r-project.org')
print(data.frame(package=packages,version=vapply(packages,function(p)as.character(packageVersion(p)),character(1))))
