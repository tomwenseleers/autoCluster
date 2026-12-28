# Freeze score spaces learned on the initial panel and compare their predictive
# content at new loci. No held-out call is used as an input to the decoder.
# Rscript --vanilla transfer.R 1000 hgdp 16 main auto48 plink10
opts <- commandArgs(trailingOnly=TRUE)
per <- opts[1]; co <- opts[2]; threads <- as.integer(opts[3]); top <- opts[4]
methods <- opts[-seq_len(4L)]
src <- file.path("panels",per,co)
in_dir <- file.path("transfer",per,co)
basis_dir <- file.path(top,per,co)
cache <- file.path("transfer","cpp")
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
args <- commandArgs(trailingOnly=FALSE)
here <- dirname(normalizePath(sub("--file=","",args[grepl("^--file=",args)])))
Rcpp::sourceCpp(file.path(here,"transfer.cpp"),cacheDir=cache)
fold <- read.csv(paste0(src,".people"),colClasses=c(fold="integer"))$fold
n <- length(fold)
meta <- read.csv(paste0(src,".csv"))
load_basis <- function(tag) {
  file <- file.path(basis_dir,tag)
  M <- if (file.exists(paste0(file, ".scores"))) {
    as.matrix(read.csv(paste0(file, ".scores")))
  } else if (file.exists(paste0(file, ".eigvecs"))) {
    as.matrix(read.table(paste0(file, ".eigvecs"), header = FALSE))
  } else {
    as.matrix(read.table(paste0(file, ".eigenvec"), header = FALSE, skip = 1L)[, -(1:2)])
  }
  stopifnot(nrow(M)==n,all(is.finite(M)))
  # Q lies on the simplex. Drop its last column explicitly for printed Q matrices.
  if (grepl("^(admixture|fixed|fm2_|fastmixture)",tag)) {
    stopifnot(max(abs(rowSums(M)-1))<0.001)
    M <- M[,-ncol(M),drop=FALSE]
  }
  A <- qr(cbind(1,M),tol=1e-6)
  M <- sqrt(n)*qr.Q(A)[,seq_len(A$rank),drop=FALSE]
  if (M[1,1]<0) M[,1] <- -M[,1]
  stopifnot(max(abs(M[,1]-1))<1e-10, max(abs(crossprod(M)/n-diag(ncol(M))))<1e-8)
  M[,1] <- 1
  M
}
design <- setNames(lapply(methods,load_basis),methods)

# Independent numerical check of the first five fitted SNPs against optim().
check_decoder <- function(M,g,take,fit){
  for(j in seq_len(min(ncol(g),5L))){
    y <- as.numeric(g[,j])
    idx <- which(y<3)
    X <- M[idx,,drop=FALSE]
    obj <- function(b) {
      z <- drop(X%*%b)
      sum(2*(pmax(0,z)+log1p(exp(-abs(z))))-z*y[idx])+sum(b[-1]^2)/2
    }
    gr <- function(b)drop(crossprod(X,2*plogis(X%*%b)-y[idx]))+c(0,b[-1])
    ref <- optim(rep(0,ncol(M)),obj,gr,method="BFGS",control=list(reltol=1e-13,maxit=500))
    bp <- fit$coefs[,j]
    stopifnot(ref$convergence==0L,
              max(abs(gr(bp)))<2e-6,
              abs(ref$value-obj(bp))<1.e-6,
              max(abs(fit$prob[,j]-plogis(M[take,,drop=FALSE]%*%ref$par)))<1.e-4)
  }
}
score <- function(prob,Y) {
  idx <- Y!=3L
  y <- Y[idx]
  p <- pmax(1e-6,pmin(1-1e-6,prob[idx]))
  c(sse=sum((y-2*prob[idx])^2),nll=-sum(dbinom(y,2,p,log=TRUE)),
    called=sum((as.integer(p>=1/3)+as.integer(p>2/3))==y))
}
t <- proc.time()[3L]
res <- list()
for(ch in 1:22){
  take <- which(fold==(ch-1L)%%11L)
  p <- meta$pruned[ch]-meta$panel[ch]
  path <- file.path(in_dir,ch)
  g <- matrix(readBin(paste0(path,".train"),"raw",n=n*p),n,p)
  stopifnot(all(g[take,]==as.raw(3L)))
  y <- matrix(readBin(paste0(path,".truth"),"integer",n=length(take)*p,size=1,signed=FALSE),length(take),p)
  x <- matrix(as.integer(g),n,p);x[x==3L] <- NA_integer_
  mu <- colMeans(x,na.rm=TRUE)/2
  rm(x)
  add <- function(tag,z,rank,sec){
    data.frame(cohort=co,chr=ch,p=p,method=tag,n=sum(y!=3L),rank=rank,
               sse=z[[1]],nll=z[[2]],called=z[[3]],seconds=as.numeric(sec))
  }
  res[[length(res)+1L]] <- add("mean",score(matrix(rep(mu,each=length(take)),length(take),p),y),0,0)
  for(tag in methods) {
    M <- design[[tag]]
    t0 <- proc.time()[3L]
    ans <- transfer_panel(M,g,take,threads)
    secs <- proc.time()[3L]-t0
    stopifnot(all(is.finite(ans$prob)),max(ans$error)<2.e-6)
    if(ch==1L) check_decoder(M,g,take,ans)
    res[[length(res)+1L]] <- add(tag,score(ans$prob,y),ncol(M)-1L,secs)
  }
  write.csv(do.call(rbind,res),file.path(basis_dir,Sys.getenv("GMF_TRANSFER_OUTPUT","new_markers.csv")),row.names=FALSE)
  cat(co,ch,p,sum(y!=3L),"elapsed",proc.time()[3L]-t,"\n")
  flush.console()
}
