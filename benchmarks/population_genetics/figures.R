# Rebuild the website and manuscript figures from aggregate tables alone.
# Rscript --vanilla figures.R results out
arg <- commandArgs(trailingOnly = TRUE)
source_dir <- if (length(arg)) arg[1L] else "results"
out <- if (length(arg) > 1L) arg[2L] else "out"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
get_csv <- function(name) read.csv(file.path(source_dir, paste0(name, ".csv")))
trace <- get_csv("rank_path")
scores <- get_csv("performance")
chr <- get_csv("chromosomes")
cv <- get_csv("validation")
ink <- "#132F45"
slate <- "#465F71"
grid <- "#DCE6EA"
green <- "#00766B"
orange <- "#BF500C"
blue <- "#435EAD"
cohorts <- c("1kg", "hgdp")
titles <- c("1000 Genomes Phase 3", "Human Genome Diversity Project")
people <- c("2,504", "929")
axis_x <- function(x, labels = x) axis(1, x, labels, lwd = 0, lwd.ticks = .7, col.ticks = slate, padj = -.35)
axis_y <- function(x, labels = x) {
  abline(h = x, col = grid, lwd = .65)
  axis(2, x, labels, lwd = 0)
}
side <- function(txt, i) {
  if (i == 1) mtext(txt, 2, line = 2.45, las = 0, cex = .9, col = ink)
}
column_title <- function(i, sub) {
  mtext(titles[i], 3, line = 1.86, adj = 0, font = 2, cex = 1.12)
  mtext(sub, 3, line = .52, adj = 0, cex = .86, col = slate)
}
base_plot <- function(xlim, ylim) {
  plot.new()
  plot.window(xlim, ylim, xaxs = "i", yaxs = "i")
}
legend_row <- function(labels, symbols, cols, fills) {
  par(fig = c(0, 1, 0, .068), new = TRUE, mai = rep(0, 4))
  base_plot(c(0, 1), c(0, 1))
  legend(.5, .5, xjust = .5, yjust = .5, legend = labels, horiz = TRUE, text.width = strwidth(labels, cex = .89) + .022,
         col = cols, pch = symbols, pt.bg = fills, bty = "n", text.col = ink,
         cex = .89, pt.cex = 1.03, x.intersp = .95)
}
panel <- function(i, top) {
  l <- if (i == 1L) .084 else .571
  b <- if (top) .603 else .153
  par(fig = c(l, l + .399, b, b + .276), new = TRUE, mai = rep(0, 4), xpd = FALSE)
}
gains <- function(data, method) {
  d <- data[data$method == method, ]
  stopifnot(identical(d$chr, 1:22))
  d$improvement_pct
}
plot_gmf <- function() {
  for (i in seq_along(cohorts)) {
    co <- cohorts[i]
    r <- subset(trace, cohort == co)
    z <- -diff(r$loss) / diff(r$penalty)
    k <- max(r$k[r$accept])
    stopifnot(length(z) == k + 1L, all(z[1:k] > 1), z[k + 1L] <= 1)
    panel(i, TRUE)
    base_plot(c(.6, 15.6), log10(c(.47, 150)))
    y <- c(1, 2, 5, 10, 25, 50, 100)
    axis_y(log10(y), y)
    abline(h = 0, col = slate, lty = 2, lwd = 1.1)
    axis_x(c(1, 3, 5, 7, 9, 11, 13, 15))
    lines(seq_along(z), log10(z), lwd = 1.25, col = green)
    points(1:k, log10(z[1:k]), pch = 16, col = green, cex = .88)
    points(k + 1, log10(tail(z, 1)), pch = 4, lwd = 1.8, col = orange, cex = .94)
    text(15.27, log10(71), sprintf("Rank %s", k), adj = 1, col = green, cex = 1.18, font = 2)
    text(15.27, log10(15.7), sprintf("Next factor   %.4f", tail(z, 1)), adj = 1, cex = .83, col = slate)
    side("Deviance drop / added penalty", i)
    mtext("Proposed factor", 1, line = 1.4, cex = .86)
    column_title(i, paste0(people[i], " people, 22,000 SNPs"))
    data <- subset(chr, cohort == co & panel == "balanced")
    pc <- subset(cv, cohort == co & engine == "plink" & selected == 1)$dimension
    a <- gains(data, "auto48")
    b <- gains(data, paste0("plink", pc))
    panel(i, FALSE)
    base_plot(c(.4, 22.6), c(9, 17.1))
    axis_y(c(10,12,14,16))
    axis_x(c(1,4,7,10,13,16,19,22))
    segments(1:22, b, 1:22, a, lwd = 1.4, col = "#92A7B2")
    points(1:22, b, pch = 21, bg = "white", col = blue, lwd = 1.1, cex = .91)
    points(1:22, a, pch = 16, col = green, cex = .72)
    side("Test MSE reduction (%)", i)
    mtext("Chromosome", 1, line = 1.43, cex = .86)
    mtext(sprintf("Lower MSE than %d PCs on %d of 22 chromosomes", pc, sum(a > b)),
          3, line = .54, adj = 0, cex = .88, font = 2)
  }
  legend_row(c("Binomial autoGMF","PLINK PCA by validation","Rejected factor"),
             c(16,21,4),c(green,blue,orange),c(green,"white",orange))
}
plot_cluster <- function() {
  for (i in seq_along(cohorts)) {
    co <- cohorts[i]
    a <- subset(cv, cohort == co & engine == "fixed")
    b <- subset(cv, cohort == co & engine == "fastmixture2")
    stopifnot(identical(a$dimension,1:16),identical(b$dimension,1:16))
    ka <- a$dimension[a$selected == 1]
    kb <- b$dimension[b$selected == 1]
    stopifnot(ka == kb)
    panel(i, TRUE)
    base_plot(c(3.55,16.48),c(10.98,14.24))
    axis_y(11:14)
    axis_x(seq(4,16,2))
    segments(ka,11.77,ka,14.24,col=slate,lwd=.9,lty=3)
    for (z in list(b,a)) {
      ac <- z$engine[1] == "fixed"
      colour <- if (ac) green else blue
      lines(4:16,z$improvement_pct[4:16],col=colour,lwd=1.1)
      points(4:16,z$improvement_pct[4:16],pch=if (ac) 16 else 21, bg="white",
             col=colour,lwd=1.2,cex=if (ac) .76 else 1.13)
    }
    text(15.50,11.40,sprintf("Validation   K = %d",ka),adj=1,cex=1.02,font=2,
         col=ink)
    side("Validation MSE reduction (%)", i)
    mtext("Number of components (K)", 1, line = 1.4, cex = .86)
    column_title(i,paste0(people[i], " people, 22,000 SNPs"))
    data <- subset(chr,cohort==co & panel=="balanced")
    auto <- gains(data,"admixture16")
    chosen <- subset(scores, cohort == co & panel == "balanced" & method == "admixture16")$dimension
    fm <- gains(data,paste0("fm2_k",kb))
    diff <- auto-fm
    panel(i, FALSE)
    bound <- .3
    base_plot(c(.4,22.6),c(-bound,bound))
    axis_y(seq(-.3,.3,.1),sprintf("%.1f",seq(-3,3)/10))
    axis_x(c(1,4,7,10,13,16,19,22))
    abline(h=0,lwd=.88,col=ink)
    rect(1:22-.34,0,1:22+.34,diff,border=NA,col=ifelse(diff>0,green,blue))
    side("Test difference (pp)", i)
    mtext("Chromosome",1,line=1.43,cex=.86)
    mtext(sprintf("Automatic K = %d vs fastmixture2 at K = %d",chosen,kb),3,
          line=.54,adj=0,cex=.87,font=2)
  }
  legend_row(c("autoCluster","fastmixture2"),c(16,21),c(green,blue),c(green,"white"))
}
render <- function(stem,fn) {
  for (extension in c("pdf","png")) {
    dest <- file.path(out,paste0(stem,".",extension))
    if (extension=="png") {
      png(dest,width=7.1,height=4.34,units="in",res=240,pointsize=9,
          bg="white",type=if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
    } else {
      pdf(dest,width=7.1,height=4.34,pointsize=9,family="Helvetica",useDingbats=FALSE,
          bg="white",title=stem)
    }
    par(mai=rep(0,4),col=ink,fg=ink,col.axis=slate,cex.axis=.82,
        tck=-.022,las=1,mgp=c(1.7,.35,0),lend=1,bty="n")
    plot.new()
    fn()
    dev.off()
  }
}
render("genomes_gmf",plot_gmf)
render("genomes_admixture",plot_cluster)
