# What computeFbrp() does now and should NOT keep doing. When a bug is fixed,
# its test fails: replace it with one for the right result.

test_that("LIMIT: a stock with iterations stops", {
  expect_error(suppressWarnings(computeFbrp(propagate(ple4, 2), srs$bh,
    proxy = "sprx", verbose = FALSE)))
})

test_that("BUG: nyears and other FLBRP() arguments are not used for Fspr", {
  # the per-recruit object is made without them: FLBRP(stock)
  f <- function(n) c(refpts(computeFbrp(ple4, srs$bh, proxy = "sprx", verbose = FALSE,
    nyears = n))["Fspr40", "harvest"])
  expect_equal(f(20), f(3))
  spr30 <- function(n) c(refpts(FLBRP::brp(FLBRP(ple4, nyears = n)))["spr.30", "harvest"])
  expect_gt(abs(spr30(20) / spr30(3) - 1), 0.05)
})
