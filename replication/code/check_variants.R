# Run from the package root. All generated files stay in output/.
for(order in c(2L,4L)){
  Sys.setenv(MRT_SURVEY_MOMENTS=order)
  source('code/R/JEDC/retained_tail_comparison.R')
  saved=read.csv(file.path(root,paste0('tails',order),'quantiles.csv'))
  records$date=as.character(records$date)
  stopifnot(nrow(saved)==712,identical(saved[,1:5],records[,1:5]) || isTRUE(all.equal(saved[,1:5],records[,1:5],check.attributes=FALSE)),
    max(abs(saved$model_quantile-records$model_quantile))<1e-6,
    max(abs(saved$survey_quantile-records$survey_quantile))<1e-6)
  source('code/R/JEDC/check_moment_regions.R')
}
