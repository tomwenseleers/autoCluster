# Run from the repository root with this version of autoCluster installed.
# Rscript --vanilla tools/build_site.R
pkg <- "autoCluster"
stopifnot(file.exists(file.path(pkg, "DESCRIPTION")),
          requireNamespace(pkg, quietly = TRUE),
          packageVersion(pkg) == read.dcf(file.path(pkg, "DESCRIPTION"))[1, "Version"])
options(width = 82, repos = c(CRAN = "https://cloud.r-project.org"))
if (!"--finish-only" %in% commandArgs(TRUE)) {
  pkgdown::build_site(pkg, preview = FALSE, install = FALSE, new_process = FALSE,
                      examples = TRUE)
}
stopifnot(file.exists("docs/index.html"), file.exists("docs/articles/benchmarks.html"))
if (!file.exists("docs/.nojekyll")) stopifnot(file.create("docs/.nojekyll"))

for (page in list.files("docs/articles", pattern = "\\.html$", full.names = TRUE)) {
  html <- readLines(page, encoding = "UTF-8", warn = FALSE)
  blank <- grepl("^[ \t]+$", html)
  if (any(blank)) {
    html[blank] <- ""
    writeBin(charToRaw(paste0(paste(enc2utf8(html), collapse = "\n"), "\n")), page)
  }
}
cat("autoCluster pkgdown site built cleanly in docs/.\n")
