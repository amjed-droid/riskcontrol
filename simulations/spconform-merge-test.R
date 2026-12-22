suppressMessages({library(riskcontrol); library(spconform)})
set.seed(11)
# 1) kernel weights identical to spconform 0.2.0 from CRAN
coords <- cbind(runif(200), runif(200)); target <- c(0.7, 0.3)
for (h in c(0.05, 0.15, 0.4)) {
  ours <- spatial_weights(coords, target, bandwidth = h)
  theirs <- as.numeric(spatial_kernel_weights(target, coords, bandwidth = h))
  cat(sprintf("h=%.2f max|ours-spconform| = %.3g\n", h, max(abs(ours - theirs))))
}
# 2) equal weights = plain CRC; ESS identities
lam <- seq(0.3, 1, by = 0.02)
losses <- outer(runif(500), lam, function(s,l) as.numeric(s>l))
cat("equal-weights lambda matches CRC:",
    crc_calibrate_weighted(losses, lam, rep(1,500), alpha=0.1)$lambda_hat ==
    crc_calibrate(losses, lam, alpha=0.1)$lambda_hat, "\n")
cat("ESS uniform:", effective_sample_size(rep(1,500)),
    " ESS single:", effective_sample_size(c(1,rep(0,499))), "\n")
# 3) local risk across bandwidths, hard east target, alpha=0.1
sim <- function(h, reps=300) {
  mean(replicate(reps, { n<-1000; x<-runif(n); co<-cbind(x,runif(n))
    sc<-ifelse(x>0.7,runif(n,0.3,1),runif(n,0,0.7))
    lo<-outer(sc,lam,function(s,l) as.numeric(s>l))
    w<-spatial_weights(co,c(0.95,0.5),bandwidth=h)
    lh<-crc_calibrate_weighted(lo,lam,weights=w,alpha=0.1)$lambda_hat
    max(0,(1-lh)/0.7) }))
}
for (h in c(0.05,0.1,0.2,0.5,5)) cat(sprintf("h=%.2f mean local risk=%.3f\n",h,sim(h)))
# 4) homogeneous field: weighted should not lose much vs global
res <- replicate(300,{ n<-1000; co<-cbind(runif(n),runif(n)); sc<-runif(n)
  lo<-outer(sc,lam,function(s,l) as.numeric(s>l))
  g<-crc_calibrate(lo,lam,alpha=0.1)$lambda_hat
  w<-spatial_weights(co,c(0.5,0.5),bandwidth=0.2)
  lh<-crc_calibrate_weighted(lo,lam,weights=w,alpha=0.1)$lambda_hat
  c(global=max(0,1-g), weighted=max(0,1-lh)) })
cat("homogeneous risk global:",round(mean(res[1,]),3),
    " weighted:",round(mean(res[2,]),3),"\n")
# 5) guards
errs <- c(
  tryCatch({spatial_weights(coords,target,0);FALSE},error=function(e)TRUE),
  tryCatch({crc_calibrate_weighted(losses,lam,rep(-1,500),0.1);FALSE},error=function(e)TRUE),
  tryCatch({crc_calibrate_weighted(losses,lam,rep(1,10),0.1);FALSE},error=function(e)TRUE))
cat("guards fire:", all(errs), "\n")
