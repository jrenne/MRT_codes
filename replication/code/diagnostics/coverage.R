# Which survey targets survive the merge with vintage-specific data?
s <- readRDS("data/US/updates/20261126/survey_moments.rds")
d <- readRDS("estimates/retained/fit.rds")$calendar_data
out <- list()
for (j in 1:2) for (h in 4:8) {
  key <- paste0(c("SPF.US.", "SPF.US.G.")[j], h, "Q.beta.", c("pe", "var", "k3rd"))
  before <- complete.cases(s[[j]][match(d$dates,as.Date(s[[j]]$date)), key])
  after <- complete.cases(d$observables[,key])
  stopifnot(!any(after & !before))
  out[[length(out)+1]] <- data.frame(variable=c("inflation","growth")[j], horizon=h,
      smoothed=sum(before), usable=sum(after),
      omitted=paste(as.character(d$dates[before & !after]),collapse=" | "))
}
tab <- do.call(rbind, out)
print(tab)
stopifnot(all(tab$usable==rep(c(40,45,46,45,42),2)))
write.csv(tab,"coverage.csv",row.names=FALSE)
