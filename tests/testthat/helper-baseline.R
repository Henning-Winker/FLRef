# Cases for the computeFbrp() and computeFbrps() baseline.
# Stock-recruit parameters are fixed numbers, close to the srrTMB() fits to
# ple4, so that these tests do not change when FLSRTMB does.

data(ple4, package = "FLCore")

srs <- list(
  bh = FLSR(params = FLPar(a = 1153187, b = 55030.9), model = bevholt),
  ri = FLSR(params = FLPar(a = 3.921456, b = 1.267263e-6), model = ricker),
  hs = FLSR(params = FLPar(a = 4.982736, b = 198907.9), model = segreg),
  gm = FLSR(params = FLPar(a = 991110), model = geomean))

# The option lets test-computeFbrp-FLBRP2.R run the same cases with FLBRP2
solver <- function() getOption("FLRef.test.solver", "auto")
fbrp <- function(...) computeFbrp(ple4, ..., verbose = FALSE, solver = solver())
fbrps <- function(...) computeFbrps(ple4, ..., verbose = FALSE, solver = solver())

baseline_cases <- list(
  perrecruit = function() fbrp(),
  bh_default = function() fbrp(srs$bh),
  bh_sprx_f01 = function() fbrp(srs$bh, proxy = c("sprx", "f0.1")),
  bh_bx35 = function() fbrp(srs$bh, proxy = "bx", x = 35),
  bh_blim_btgt = function() fbrp(srs$bh, proxy = "sprx", blim = 0.25, type = "btgt"),
  bh_blim_value = function() fbrp(srs$bh, proxy = "sprx", blim = 3e5, type = "value"),
  bh_blim_fmax = function() fbrp(srs$bh, proxy = "sprx", blim = 0.01, fmax = 3),
  bh_triggers = function() fbrp(srs$bh, proxy = "sprx", btri = 9e5, bpa = 6e5, bthresh = 5e5),
  bh_numeric = function() fbrp(srs$bh, proxy = 0.2),
  ri_default = function() fbrp(srs$ri),
  hs_blim_b0 = function() fbrp(srs$hs, proxy = "sprx"),
  hs_blim_breakpoint = function() fbrp(srs$hs, proxy = "sprx", blim = 0.1, type = "btgt"),
  hs_msy = function() fbrp(srs$hs, proxy = "msy"),
  gm_sprx_msy = function() fbrp(srs$gm, proxy = c("sprx", "msy")),
  fbrps_sprx = function() fbrps(srs$bh, proxy = "sprx", fmsy = TRUE),
  fbrps_bx = function() fbrps(srs$bh, proxy = "bx", fmsy = TRUE),
  fbrps_all = function() fbrps(srs$bh, proxy = "all", fmsy = TRUE))

# Reference points as one row per value, plus the top of the F range.
# The crash row is left out: SSB is zero there and FLBRP returns solver noise.
# Fcrash itself has its own test in test-crash.R.
flatten_case <- function(x) {
  r <- refpts(x)[, c("harvest", "yield", "rec", "ssb", "biomass")]@.Data[, , 1]
  r <- r[rownames(r) != "crash", ]
  data.frame(
    name = c(paste(rownames(r)[row(r)], colnames(r)[col(r)], sep = "."), "maxfbar"),
    value = c(r, max(fbar(x))))
}

# Compares value by value. expect_equal() on a whole vector uses the mean
# difference, so an error in F would be hidden by the size of SSB.
expect_close <- function(now, old, name, tol = 1e-5) {
  bad <- is.na(now) != is.na(old) |
    (!is.na(now) & !is.na(old) & abs(now - old) > tol * pmax(abs(old), 1e-6))
  testthat::expect(!any(bad), paste0(name[bad], ": ", signif(now[bad], 8),
    ", saved ", signif(old[bad], 8), collapse = "\n"))
}
