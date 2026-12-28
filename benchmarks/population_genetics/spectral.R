# A fast automatic Gaussian rank choice on the same PCA scale.
arg <- commandArgs(trailingOnly=TRUE)
src <- arg[1]; out <- arg[2]; kmax <- as.integer(arg[3]); threads <- as.integer(arg[4])
suppressPackageStartupMessages(library(autoGMF))
set.seed(20261228L)
dir.create(dirname(out),showWarnings=FALSE,recursive=TRUE)
meta <- read.csv(paste0(src,".csv"))
fold <- read.csv(paste0(src,".people"),colClasses=c(fold="integer"))$fold
n <- length(fold); p <- sum(meta$panel)
elapsed <- function() unname(proc.time()[['elapsed']])
wide <- !all(meta$panel==meta$panel[1L])
masked <- length(arg)>4L && arg[5]=="masked"
if (wide && masked) stop("Run the missing-entry fit on the balanced panel.")
if(wide) {
  args <- commandArgs(trailingOnly=FALSE)
  here <- dirname(normalizePath(sub("--file=","",args[grepl("^--file=",args)])))
  dir.create("transfer/cpp",recursive=TRUE,showWarnings=FALSE)
  Rcpp::sourceCpp(file.path(here,"scale.cpp"),cacheDir="transfer/cpp")
}
t0 <- elapsed()
if (wide) {
  z <- standardise_calls(readBin(paste0(src,".train"),"raw",n=n*p),n,as.integer(p))
  Z <- z$Z; mu <- z$mean; s <- z$sd
  rm(z)
  invisible(gc())
} else {
  G <- matrix(readBin(paste0(src,".train"),"integer",n=n*p,size=1,signed=FALSE),n,p)
  G[G==3] <- NA_integer_
  mu <- colMeans(G,na.rm=TRUE)
  s <- sqrt(mu*(1-mu/2))
  Z <- sweep(sweep(G,2,mu,"-"),2,s,"/")
  if (!masked) Z[is.na(Z)] <- 0
  rm(G)
}
t1 <- elapsed()
fit <- gmf(Z, family=gaussian(), column_intercept=!wide, ic="prediction",
           max_rank=kmax, materialize=FALSE,ncores=threads)
t2 <- elapsed()
stopifnot(isTRUE(fit$has_na)==masked)
if (masked) stopifnot(fit$solver=="EM-SVD")
f <- file(paste0(out,".bin"),"wb")
for(i in 1:22){
  take <- which(fold==(i-1L)%%11L)
  variant <- sum(meta$panel[seq_len(i-1L)])+seq_len(meta$panel[i])
  z <- predict(fit,rows=take,cols=variant,type="response")
  z <- sweep(sweep(z,2,s[variant],"*"),2,mu[variant],"+")/2
  stopifnot(length(z)==meta$hidden[i],all(is.finite(z)))
  writeBin(as.double(z),f,size=8,endian="little")
}
close(f)
t3 <- elapsed()
write.csv(fit$trace,paste0(out,"-trace.csv"),row.names=FALSE)
write.csv(fit$U,paste0(out,".scores"),row.names=FALSE)
rec <- data.frame(engine=if(masked)"masked"else"spectral",rank=fit$k,cap_reached=fit$k==kmax,read_s=t1-t0,fit_s=t2-t1,predict_s=t3-t2,total_s=t3-t0)
print(rec)
write.csv(rec,paste0(out,".time"),row.names=FALSE)
