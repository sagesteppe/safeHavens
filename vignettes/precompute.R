# Pre-knit vignettes that can't run reliably on CI (large raster downloads,
# Stan model fits). The .Rmd.orig holds the live code; the knitted .Rmd holds
# static output + figures and is what R CMD check and pkgdown render.
#
# Run from the package root after installing the current package version:
#   Rscript vignettes/precompute.R

old <- setwd("vignettes")
on.exit(setwd(old))

unlink("bayes-figs", recursive = TRUE)
knitr::knit("BayesianApproaches.Rmd.orig", "BayesianApproaches.Rmd")

# chunk labels contain spaces/punctuation; make figure file names URL-safe
figs <- list.files("bayes-figs")
safe <- gsub("[^A-Za-z0-9._-]+", "-", figs)
file.rename(file.path("bayes-figs", figs), file.path("bayes-figs", safe))
md <- readLines("BayesianApproaches.Rmd")
for (i in seq_along(figs)) {
  md <- gsub(paste0("bayes-figs/", figs[i]), paste0("bayes-figs/", safe[i]),
             md, fixed = TRUE)
}
writeLines(md, "BayesianApproaches.Rmd")
