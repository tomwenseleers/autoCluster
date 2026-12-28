# Audit the aggregate release. Run from benchmarks/population_genetics.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "results"
get_csv <- function(name) read.csv(file.path(path, paste0(name, ".csv")))
direct <- get_csv("performance")
by_chr <- get_csv("chromosomes")
transfer <- get_csv("transfer")
by_locus <- get_csv("transfer_by_chromosome")
ranks <- get_csv("rank_path")
screen <- get_csv("screen")
validation <- get_csv("validation")
keep <- get_csv("restricted")
file_arg <- grep("^--file=",commandArgs(),value=TRUE)
scripts <- if (length(file_arg)) dirname(normalizePath(sub("^--file=","",file_arg[1]))) else "."
counts <- read.csv(file.path(scripts, "filtering.csv"))
tol <- 1e-8
check <- function(x,y) stopifnot(all(is.finite(c(x,y))), all(abs(x-y) < tol))
for (id in c("1kg","hgdp")) {
    data <- subset(direct, cohort == id)
    scores <- subset(data, panel == "balanced")
    a <- subset(ranks,cohort == id)
    n_panel <- if (id=="1kg") 5008000L else 1851267L
    n_full <- if (id=="1kg") 66413267L else 17975252L
    stopifnot(nrow(scores)>0L, all(scores$n==n_panel), all(scores$loci==22000L),
              all(data$seconds>=0), all(data$seconds+tol>=data$fit_s),
              all(scores$rmse>0),all(scores$nll_nat>0),
              !anyDuplicated(data.frame(data$method,data$panel)))
    # The trace was written with 15 significant decimal digits.
    stopifnot(all(abs(a$Q-a$loss-a$penalty) < 1e-13*abs(a$Q)))
    stopifnot(all(a$accept[-nrow(a)]), !tail(a$accept,1),
              all(diff(a$Q[a$accept])<0), max(a$k[a$accept])==scores$dimension[scores$method=="auto48"])
    for (i in seq_len(nrow(data))) {
        z <- data[i,]
        b <- subset(by_chr, cohort==id & method==z$method & panel==z$panel)
        stopifnot(identical(b$chr,1:22),sum(b$n)==z$n,
                  z$n==if(z$panel=="balanced") n_panel else n_full)
        check(z$rmse,sqrt(sum(b$sse)/z$n))
        check(z$improvement_pct,100*(1-sum(b$sse)/sum(b$sse0)))
        check(z$nll_nat,weighted.mean(b$nll_nat,b$n))
        check(z$modal_acc,weighted.mean(b$modal_acc,b$n))
        if(startsWith(z$method,"admixture")) {
            bound <- as.integer(sub("admixture","",z$method))
            s <- subset(screen, cohort==id & panel==z$panel & cap==bound)
            stopifnot(all(s$K<=bound), nrow(s)>0)
            stopifnot(z$dimension==s$K[which.min(s$score)])
            # Reconstruct the prediction price from the observed fraction.
            totals <- subset(counts, dataset==id & dataset_type==z$panel)
            n <- unique(totals$n)
            p <- sum(totals$panel)
            stopifnot(length(n)==1L, p==z$loci, sum(totals$train+totals$test+totals$no_call)==n*p)
            omega <- sum(totals$train)/(n*p)
            penalty <- 2*omega*(s$K-1)*(sqrt(n)+sqrt(p))^2
            stopifnot(all(abs(-2*s$loglik+penalty-s$score) < 1e-12*s$score))
        }
    }
    if(any(data$panel=="full")){
        stopifnot(all(subset(data,panel=="full")$loci==if(id=="1kg")291658L else 213431L))
    }
    # Each panel has one row per method and the identical test set for all.
    stopifnot(all(c("mean","admixture16","auto48","lfa10","plink10","exact10")%in%scores$method))
    pc <- subset(validation,cohort==id & engine=="plink" & selected==1)$dimension
    auto <- subset(by_chr,cohort==id & panel=="balanced" & method=="auto48")
    cmp <- subset(by_chr,cohort==id & panel=="balanced" & method==paste0("plink",pc))
    stopifnot(identical(auto$n,cmp$n),identical(auto$chr,cmp$chr))
    check(auto$sse0,cmp$sse0)
    cat(id, sum(auto$sse<cmp$sse), "of 22 autosomes with lower MSE for binomial autoGMF than validation-selected PLINK PCA\n")
    for(engine_id in c("fixed","fastmixture2","plink","exact")){
        cv <- subset(validation,cohort==id & engine==engine_id)
        stopifnot(sum(cv$selected)==1L, cv$selected[which.min(cv$rmse)]==1L,
                  length(unique(cv$n))==1L, nrow(cv)%in%c(16L,49L))
    }
    emu <- subset(validation,cohort==id & engine=="emu")
    if (nrow(emu)) {
        stopifnot(identical(emu$dimension,c(0:16,20L,24L)),sum(emu$selected)==1L,
                  emu$selected[which.min(emu$rmse)]==1L,
                  length(unique(emu$n))==1L,all(emu$n==cv$n[1]),
                  all(emu$seconds>=0))
        check(emu$rmse[1],cv$rmse[1])
        check(emu$improvement_pct,100*(1-(emu$rmse/emu$rmse[1])^2))
        d <- emu$dimension[which.min(emu$rmse)]
        stopifnot(d==0L || paste0("emu",d) %in% scores$method)
        if ("retry_rmse" %in% names(emu) && any(!is.na(emu$retry_rmse))) {
            k <- !is.na(emu$retry_rmse)
            stopifnot(all(emu$status[k]=="Iteration limit"),all(emu$retry_seconds[k]>0),
                      all(is.finite(emu$retry_rmse[k])), all(emu$retry_rmse[k]>0))
            new_rmse <- emu$rmse
            new_rmse[k] <- emu$retry_rmse[k]
            cat(id,"EMU selected PCs before and after extending the EM iterations",
                d, emu$dimension[which.min(new_rmse)],"\n")
        }
    }
    trx <- subset(transfer,cohort==id)
    stopifnot(nrow(trx)>0,all(trx$n+n_panel==n_full))
    ref <- subset(by_locus,cohort==id & method=="mean")
    for(i in seq_len(nrow(trx))){
        z <- trx[i,]
        t <- subset(by_locus,cohort==id & method==z$method)
        stopifnot(identical(t$chr,1:22),sum(t$n)==z$n,sum(t$p)==z$loci)
        check(z$rmse,sqrt(sum(t$sse)/z$n))
        check(z$nll_nat,sum(t$nll)/z$n)
        check(z$improvement_pct,100*(1-sum(t$sse)/sum(ref$sse)))
    }
    if(id=="1kg")stopifnot(all(subset(keep,panel=="balanced")$n==4980000))
    cat(id, nrow(data), "direct results and", nrow(trx), "transfer results verified\n")
}
if(file.exists(file.path(path, "sensitivity.csv"))){
    sens <- get_csv("sensitivity")
    stopifnot(all(sens$cohort=="hgdp"),all(sens$n>0),all(sens$matrix_rank<=sens$K),
              !anyDuplicated(sens[c("cohort","panel","K")]))
    for (x in split(sens, sens$panel)) {
        stopifnot(length(unique(x$n))==1L,all(x$seconds>=0))
        check(x$rmse^2/(1-x$improvement_pct/100),x$rmse[1]^2/(1-x$improvement_pct[1]/100))
        if (x$panel[1]=="balanced") {
            ref <- subset(validation,cohort=="hgdp" & engine=="fixed" & dimension==16)
            check(x$rmse[x$K==16],ref$rmse)
        }
    }
}

# Each diagnostic comes from a training score matrix and the mask, without target genotypes.
if (file.exists(file.path(path, "mask_overlap.csv"))) {
    overlap <- get_csv("mask_overlap")
    stopifnot(all(overlap$overlap_pct >= 0 & overlap$overlap_pct <= 100),
              all(overlap$shuffle_mean_pct >= 0), all(overlap$shuffle_sd_pct >= 0),
              all(overlap$contrasts == 10L), all(overlap$shuffles == 200L),
              !anyDuplicated(overlap[c("cohort","panel","method")]))
    j <- merge(overlap,direct,by=c("cohort","panel","method"))
    stopifnot(nrow(j)==nrow(overlap),
              all(j$dimension.x == j$dimension.y - as.integer(startsWith(j$method, "admixture"))))
    cat(nrow(j),"overlap diagnostics checked against model dimensions\n")
}
