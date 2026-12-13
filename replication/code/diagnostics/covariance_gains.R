# Run from a fresh copy of the replication directory with this script and means.R.
# The supporting script checks the forecast timing and reconstructs the mean forecasts.
source("means.R")
comparisons <- list(
  overall = c("DCC", "MRT"),
  correlation_D = c("DCC", "DCC_variances_MRT_correlation"),
  correlation_S = c("MRT_variances_DCC_correlation", "MRT"),
  variances_D = c("DCC", "MRT_variances_DCC_correlation"),
  variances_S = c("DCC_variances_MRT_correlation", "MRT")
)
collect <- list()
for (common in names(means)) {
  errors <- ys - means[[common]]
  proxy <- errors[,1] * errors[,2]
  losses <- (C - proxy)^2
  for (period in c("all", "excluding_2020")) {
    idx <- if(period == "all") seq_along(i) else which(d$origin < "2019-04" | d$origin >= "2021")
    for (component in names(comparisons)) {
      if (period == "all" && component != "overall") next
      keys <- comparisons[[component]]
      gain <- losses[idx,keys[1]] - losses[idx,keys[2]]
      centered <- matrix(0, nrow=max(i)-min(i)+1L, ncol=1)
      centered[i[idx]-min(i)+1L,1] <- gain - mean(gain)
      se <- sqrt(hac_sum_covariance(centered,8)[1,1])/length(idx)
      collect[[length(collect)+1L]] <- data.frame(
        common=common, period=period, component=component, n=length(gain),
        gain=mean(gain), lower=mean(gain)-qnorm(.975)*se, upper=mean(gain)+qnorm(.975)*se)
    }
  }
}
ans <- do.call(rbind,collect)
stopifnot(nrow(ans)==18, all(ans$n==ifelse(ans$period=="all",71,64)),
          max(abs(ans[ans$component=="overall","gain"]-z$gain))<1e-10,
          max(abs(ans[ans$component=="overall","lower"]-z$lo))<1e-10)
write.csv(ans,"covariance_gains.csv",row.names=FALSE)
print(ans,digits=4)
