fcrash <- function(sr) c(refpts(computeFbrp(ple4, sr, proxy = "sprx",
  verbose = FALSE))["crash", "harvest"])

test_that("Fcrash is unchanged for Beverton-Holt and Ricker", {
  expect_equal(fcrash(srs$bh), 0.977212710012, tolerance = 1e-5)
  expect_equal(fcrash(srs$ri), 0.460725932396, tolerance = 1e-5)
})
