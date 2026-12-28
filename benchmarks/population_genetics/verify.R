# An independent conversion check against the package's sparse BED reader.
args <- commandArgs(trailingOnly=TRUE)
for (src in args) {
    meta <- read.csv(paste0(src,".csv"))
    bed <- autoCluster::read_plink(paste0(src, ".bed"),sparse=TRUE)
    stopifnot(nrow(bed)==meta$n[1],ncol(bed)==sum(meta$panel))
    stream <- file(paste0(src,".train"),open="rb")
    for(j in seq_len(nrow(meta))){
        ind <- sum(meta$panel[seq_len(j-1L)])+seq_len(meta$panel[j])
        A <- as.matrix(bed[,ind])
        ref <- matrix(readBin(stream,"integer",size=1L,signed=FALSE,n=length(A)),nrow(A))
        ref[ref==3L] <- NA_integer_
        stopifnot(identical(is.na(as.vector(A)),is.na(as.vector(ref))),
                  all(A==ref,na.rm=TRUE))
    }
    close(stream)
    cat(src,format(length(bed),scientific=FALSE),"cells verified\n")
    rm(bed)
    invisible(gc())
}
