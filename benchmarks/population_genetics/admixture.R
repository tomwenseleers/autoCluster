# A direct genotype-specific alternative with automatic K, distinct from a GMF rank.
arg <- commandArgs(trailingOnly=TRUE)
src <- arg[1]; out <- arg[2]; kmax <- as.integer(arg[3]); threads <- as.integer(arg[4])
suppressPackageStartupMessages(library(autoCluster))
set.seed(20261228L)
dir.create(dirname(out),showWarnings=FALSE,recursive=TRUE)
meta <- read.csv(paste0(src,".csv"))
fold <- read.csv(paste0(src,".people"),colClasses=c(fold="integer"))$fold
elapsed <- function() unname(proc.time()[['elapsed']])
t0 <- elapsed()
fixed <- length(arg)>4L && arg[5]=="fixed"
fit <- gcluster(paste0(src, ".bed"), mode="admixture", K=if(fixed) kmax else NULL,
                K_max=kmax,ncores=threads,
                seed=20261228L, ic="prediction")
t1 <- elapsed()
stopifnot(nrow(fit$Q)==length(fold),nrow(fit$mu)==sum(meta$panel),
          all(is.finite(fit$Q)), all(is.finite(fit$mu)),max(abs(rowSums(fit$Q)-1))<1e-5,
          max(fit$mu)<=1,min(fit$mu)>=0,all(fit$Q>=-1e-8),
          ncol(fit$mu)==fit$K,ncol(fit$Q)==fit$K, !fixed||fit$K==kmax)
f <- file(paste0(out,".bin"),"wb")
for(i in 1:22){
  take <- which(fold==(i-1L+as.integer(endsWith(src,"_cv")))%%11L)
  variant <- sum(meta$panel[seq_len(i-1L)])+seq_len(meta$panel[i])
  z <- tcrossprod(fit$Q[take,,drop=FALSE],fit$mu[variant,,drop=FALSE])
  stopifnot(length(z)==meta$hidden[i])
  writeBin(as.double(z),f,size=8,endian="little")
}
close(f)
t2 <- elapsed()
write.csv(fit$ic_table,paste0(out,"-trace.csv"),row.names=FALSE)
write.csv(fit$Q,paste0(out,".scores"),row.names=FALSE)
rec <- data.frame(engine="autoCluster",rank=fit$K,cap_reached=!fixed&&fit$K==kmax,fit_s=t1-t0,predict_s=t2-t1,total_s=t2-t0)
print(rec)
write.csv(rec,paste0(out,".time"),row.names=FALSE)
