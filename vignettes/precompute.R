# Pre-knit vignettes that can't run reliably on CI (large raster downloads,
# Stan model fits). Each <name>.Rmd.orig holds the live code; the knitted
# <name>.Rmd holds static output + figures and is what R CMD check and pkgdown
# render. Each .orig sets its own fig.path (the folder given below).
#
# Run from the package root after installing the current package version:
#   Rscript vignettes/precompute.R              # all
#   Rscript vignettes/precompute.R PredictiveProvenance   # just one

vignettes <- c(
  BayesianApproaches   = "bayes-figs",
  PredictiveProvenance = "provenance-figs"
)

only <- commandArgs(trailingOnly = TRUE)
if (length(only)) vignettes <- vignettes[only]

old <- setwd("vignettes")
on.exit(setwd(old))

for (name in names(vignettes)) {
  fig_dir <- vignettes[[name]]
  out <- paste0(name, ".Rmd")
  unlink(fig_dir, recursive = TRUE)
  knitr::knit(paste0(name, ".Rmd.orig"), out, envir = new.env())

  # chunk labels contain spaces/punctuation; make figure file names URL-safe
  figs <- list.files(fig_dir)
  safe <- gsub("[^A-Za-z0-9._-]+", "-", figs)
  invisible(file.rename(file.path(fig_dir, figs), file.path(fig_dir, safe)))
  md <- readLines(out)
  for (i in seq_along(figs)) {
    md <- gsub(paste0(fig_dir, "/", figs[i]), paste0(fig_dir, "/", safe[i]),
               md, fixed = TRUE)
  }
  writeLines(md, out)
}
