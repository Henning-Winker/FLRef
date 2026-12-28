# What computeFbrp() does now and should NOT keep doing. When a bug is fixed,
# its test fails: replace it with one for the right result.

test_that("BUG: three or more proxies can come back in the wrong order", {
  # match(rownames(Fbrp), ord) should be match(ord, rownames(Fbrp))
  brp <- computeFbrp(ple4, srs$ri, proxy = c("msy", "sprx", "f0.1"), verbose = FALSE)
  got <- intersect(rownames(refpts(brp)), c("Fmsy", "Fspr40", "F0.1"))
  expect_identical(got, c("F0.1", "Fmsy", "Fspr40"))
  # so Fbrp() returns F0.1 although "msy" was asked for first
  expect_identical(rownames(Fbrp(brp))[1], "F0.1")
})

test_that("BUG: segreg with an absolute blim below the breakpoint stops", {
  # Blim is raised to the breakpoint, then overwritten by the input value
  expect_error(computeFbrp(ple4, srs$hs, proxy = "sprx", blim = 1e5,
    type = "value", verbose = FALSE), "missing value where TRUE/FALSE needed")
})

test_that("LIMIT: a stock with iterations stops", {
  expect_error(suppressWarnings(computeFbrp(propagate(ple4, 2), srs$bh,
    proxy = "sprx", verbose = FALSE)))
})
