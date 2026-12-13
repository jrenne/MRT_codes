# Verify numerical agreement without requiring byte-identical CSV formatting.
old <- read.csv("inputs/est3.csv")
new <- read.csv("output/moment_variants/tails3/quantiles.csv")
stopifnot(nrow(new)==712,identical(old[1:5],new[1:5]))
tailerr <- max(abs(as.matrix(old[6:8])-as.matrix(new[6:8])))
stopifnot(tailerr<1e-7)
print(c(baseline_max_error=tailerr))
for (nm in c("audit_sensitivity","audit_loadings","coverage","heldout","means","covariance_gains","variance_scores","paired","projections","rolling")){
 path <- paste0(nm,".csv")
 ref <- read.csv(file.path("expected",path))
 val <- read.csv(path)
 check <- all.equal(ref,val,tolerance=1e-6,check.attributes=FALSE)
 if (!isTRUE(check)) stop(paste(nm,paste(check,collapse=" / ")))
 message(nm, " verified")
}
