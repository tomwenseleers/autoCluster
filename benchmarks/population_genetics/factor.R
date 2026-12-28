# Usage: Rscript --vanilla factor.R panels/1000/1kg runs/1kg/auto auto 32 16
# Inputs to fitting are training calls and the fold vector. No evaluation targets.
argv <- commandArgs(trailingOnly = TRUE)
stopifnot(length(argv)>=5L)
src <- argv[1]; out <- argv[2]; engine <- argv[3]
k <- as.integer(argv[4]); threads <- as.integer(argv[5])
dir.create(dirname(out),showWarnings=FALSE,recursive=TRUE)
set.seed(20261228L)
elapsed <- function() unname(proc.time()[["elapsed"]])
messagef <- function(...) { cat(sprintf(...), "\n"); flush.console() }
if(engine=="lfa") {
  suppressPackageStartupMessages(library(lfa))
} else {
  suppressPackageStartupMessages(library(autoGMF))
}
messagef("R %s %s %s, threads requested %d, dimension or cap %d",getRversion(),
  engine,packageVersion(if(engine=="lfa")"lfa" else "autoGMF"),threads,k)
if (Sys.getenv("TRACE_BIRTH")=="1" && engine=="auto") {
  trace(".birth", where=asNamespace("autoGMF"),print=FALSE,
        tracer=quote(cat("Proposing dimension",z$k+1L,"at",proc.time()[3],"\n")))
}
start <- elapsed()
meta <- read.csv(paste0(src,".csv"))
fold <- read.csv(paste0(src,".people"),colClasses=c(fold="integer"))$fold
n <- length(fold); p <- sum(meta$panel)
G <- matrix(readBin(paste0(src,".train"),"integer",n=n*p,size=1,signed=FALSE),n,p)
stopifnot(n==meta$n,nrow(meta)==22L,length(unique(meta$panel))==1L,max(G)<=3)
G[G==3] <- NA_integer_
stopifnot(sum(!is.na(G))==sum(meta$train))
if(engine=="lfa") X <- t(G) else X <- G/2
rm(G)
invisible(gc())
fit0 <- elapsed()
if(engine=="lfa"){
  # d includes the intercept. Fit k nonconstant logistic factors.
  U <- lfa::lfa(X, d=k+1L, rspectra=TRUE, ploidy=2L, safety=TRUE)
  decomp <- elapsed()-fit0
  stopifnot(ncol(U)==k+1L,all(U[,k+1L]==1))
  messagef("LFA factors took %.3f s",decomp)
  P <- lfa::af(X, U)
  stopifnot(all(is.finite(P)))
  decomp2 <- elapsed()-fit0
  axes <- U[,seq_len(k),drop=FALSE]
  caphit <- NA
} else {
  fam <- switch(engine,auto=binomial("logit"),gaussian=gaussian(),support=binomial("logit"))
  count <- engine!="gaussian"
  stopifnot(!is.null(fam))
  fit <- gmf(X, family=fam, trials=if(count)2L else 1L, column_intercept=TRUE,
             ic=if(engine=="support")"support" else "prediction",max_rank=k,ncores=threads,
             materialize=FALSE)
  decomp <- decomp2 <- elapsed()-fit0
  k <- fit$k
  caphit <- isTRUE(fit$cap_reached)
  messagef("k=%d, cap reached %s, fit %.3f s",k,caphit,decomp)
}
# Write just masked probabilities, in the same variant-major order as the targets.
save_probs <- function(tag,shrink=FALSE){
  f <- file(paste0(out,tag,".bin"),"wb")
  on.exit(close(f))
  for(i in 1:22){
    take <- which(fold==(i-1L+as.integer(endsWith(src,"_cv")))%%11L)
    variant <- (i-1L)*meta$panel[i]+seq_len(meta$panel[i])
    z <- if(engine=="lfa") t(P[variant,take,drop=FALSE]) else
      predict(fit,rows=take,cols=variant,type="response",shrink=shrink)
    stopifnot(all(is.finite(z)),length(z)==meta$hidden[i])
    writeBin(as.double(z),f,size=8,endian="little")
  }
}
save_probs("")
end <- elapsed()
if(engine!="lfa"){
  if(engine=="auto" && k>0L && !is.null(fit$shrunken)) save_probs("-shrink",TRUE)
  if(!is.null(fit$trace))write.csv(fit$trace,paste0(out,"-trace.csv"),row.names=FALSE)
  # Rotate the low-rank interaction via a small SVD. No cohort labels enter.
  axes <- matrix(numeric(),nrow=n,ncol=0L)
  if(k>0L){
    q <- qr(fit$U); r <- qr(fit$V)
    sv <- svd(tcrossprod(qr.R(q),qr.R(r)))
    axes <- sweep(qr.Q(q)%*%sv$u,2,sv$d,"*")
  }
}
if(k>0L) write.csv(axes,paste0(out,".scores"),row.names=FALSE)
rec <- data.frame(engine=engine,rank=k,cap_reached=caphit,read_s=fit0-start,
                  factors_s=decomp,fit_s=decomp2,predict_s=end-fit0-decomp2,total_s=end-start)
write.csv(rec,paste0(out,".time"),row.names=FALSE)
print(rec)
