# Regenerates baseline.csv from the INSTALLED version of FLRef.
# Only run this when a change in results is intended:
#   cd tests/testthat && Rscript _make_baseline.R
# The values in git were made with the versions listed in baseline-versions.txt.

suppressMessages(library(FLRef))
source("helper-baseline.R")

res <- do.call(rbind, lapply(names(baseline_cases), function(i)
  data.frame(case = i, flatten_case(baseline_cases[[i]]()))))
write.csv(res, "baseline.csv", row.names = FALSE, quote = FALSE)

pkgs <- c("FLCore", "FLBRP", "FLSRTMB", "FLRef", "TMB")
pkgs <- pkgs[pkgs %in% loadedNamespaces()]
writeLines(c(R.version.string,
  paste(pkgs, vapply(pkgs, function(i) as.character(packageVersion(i)), ""))),
  "baseline-versions.txt")
