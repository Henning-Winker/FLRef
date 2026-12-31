# Fbrp() and type = "btgt" use the first proxy, so the order must be kept.

rows <- c(sprx = "Fspr40", bx = "Fb40", f0.1 = "F0.1", fe40 = "Fe40", msy = "Fmsy")

test_that("reference points come back in the order of proxy", {
  p <- names(rows)
  sets <- as.matrix(expand.grid(p, p, p, stringsAsFactors = FALSE))
  sets <- sets[apply(sets, 1, function(i) !anyDuplicated(i)), ]
  sets <- c(asplit(unname(sets), 1), list(p, rev(p), p[c(3, 5, 1, 2, 4)]))
  for (i in sets) {
    i <- c(i)
    brp <- computeFbrp(ple4, srs$ri, proxy = i, x = 40, verbose = FALSE)
    expect_identical(intersect(rownames(refpts(brp)), rows), unname(rows[i]))
  }
})

test_that("Fbrp() and Blim use the first of three proxies", {
  brp <- computeFbrp(ple4, srs$ri, proxy = c("msy", "sprx", "f0.1"),
    blim = 0.25, type = "btgt", verbose = FALSE)
  expect_identical(rownames(Fbrp(brp))[1], "Fmsy")
  expect_equal(c(Fbrp(brp)["Fmsy"]), c(refpts(brp)["msy", "harvest"]), tolerance = 1e-5)
  expect_equal(c(refpts(brp)["Blim", "ssb"]), 0.25 * c(refpts(brp)["msy", "ssb"]),
    tolerance = 1e-5)
})
