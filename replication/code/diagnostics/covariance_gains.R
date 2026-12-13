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

# Table J.3. Evaluate each diagonal on its own and then replace one or both
# diagonals while retaining the benchmark correlation in the covariance forecast.
D <- qs[["DCC"]]
S <- qs[["MRT"]]
stopifnot(max(abs(S$variance_inflation - F$H[1,1,i])) < 1e-8,
          max(abs(S$variance_growth - F$H[2,2,i])) < 1e-8)
diagonals <- c("variance_inflation", "variance_growth")
vD <- as.matrix(D[diagonals])
vS <- as.matrix(S[diagonals])
stopifnot(all(is.finite(c(vD,vS))), min(vD,vS) > 0)
cross <- function(inflation, growth) {
  D$correlation * sqrt(inflation$variance_inflation * growth$variance_growth)
}
stopifnot(max(abs(cross(D,D) - C[,"DCC"])) < 1e-8,
          max(abs(cross(S,S) - C[,"MRT_variances_DCC_correlation"])) < 1e-8)
hybrids <- cbind(inflation=cross(S,D), growth=cross(D,S), both=cross(S,S))
samples <- list(all=seq_along(i),
                excluding_2020=which(D$origin < "2019-04" | D$origin >= "2021"),
                before_2020=which(D$origin < "2019-04"))
stopifnot(all(lengths(samples)==c(71,64,49)))
in_2021 <- substr(D$origin,1,4) == "2021"
stopifnot(sum(in_2021)==4)
paired_losses <- function(common, metric, component, benchmark, alternative) {
  do.call(rbind, lapply(names(samples), function(period) {
    idx <- samples[[period]]
    diff <- benchmark[idx] - alternative[idx]
    # The positions of excluded quarters are retained for the Bartlett weights.
    centered <- matrix(0, nrow=max(i)-min(i)+1L, ncol=1)
    centered[i[idx]-min(i)+1L,1] <- diff - mean(diff)
    se <- sqrt(hac_sum_covariance(centered,8)[1,1])/length(idx)
    base <- mean(benchmark[idx])
    data.frame(common=common, period=period, metric=metric, component=component,
               n=length(idx), benchmark=base, alternative=mean(alternative[idx]),
               gain=mean(diff), lower=mean(diff)-qnorm(.975)*se, upper=mean(diff)+qnorm(.975)*se,
               gain_pct=if (metric!="variance_qlike" && base>0) 100*mean(diff)/base else NA_real_,
               share_2021_pct=if (any(in_2021[idx]) && sum(diff)!=0)
                 100*sum(diff[in_2021[idx]])/sum(diff) else NA_real_)
  }))
}
rows <- list()
for (common in names(means)) {
  errors <- ys - means[[common]]
  for (j in 1:2) {
    component <- c("inflation","growth")[j]
    proxy <- errors[,j]^2
    rows[[length(rows)+1L]] <- paired_losses(common, "variance_mse", component,
                  (proxy-vD[,j])^2, (proxy-vS[,j])^2)
    rows[[length(rows)+1L]] <- paired_losses(common, "variance_qlike", component,
                  log(vD[,j])+proxy/vD[,j], log(vS[,j])+proxy/vS[,j])
  }
  proxy <- errors[,1]*errors[,2]
  for (component in colnames(hybrids)) {
    rows[[length(rows)+1L]] <- paired_losses(common, "covariance_mse", component,
                  (proxy-C[,"DCC"])^2, (proxy-hybrids[,component])^2)
  }
}
variance_scores <- do.call(rbind,rows)
joint <- subset(variance_scores, component=="both" & period=="excluding_2020")
check <- subset(ans, component=="variances_D")
stopifnot(nrow(variance_scores)==63, identical(joint$common,check$common),
          max(abs(joint$gain - check$gain)) < 1e-8)
write.csv(variance_scores, "variance_scores.csv", row.names=FALSE)
