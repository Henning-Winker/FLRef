srs2 <- srs[c("bh", "ri", "hs")]

test_that("ordinary models give the FLBRP reference points", {
  rows <- c("virgin", "msy", "f0.1", "fmax", "spr.30")
  cols <- c("harvest", "yield", "rec", "ssb", "biomass")
  for (i in names(srs2)) {
    x <- brp(FLBRP2(ple4, srs2[[i]]))
    y <- brp(as(x, "FLBRP"))
    expect_s4_class(x, "FLBRP2")
    expect_identical(dimnames(refpts(x)), dimnames(refpts(y)))
    now <- refpts(x)@.Data[rows, cols, 1]
    old <- refpts(y)@.Data[rows, cols, 1]
    expect_close(now, old, paste(i, outer(rows, cols, paste)))
    if (i != "hs") expect_equal(c(refpts(x)["crash", "harvest"]),
      c(refpts(y)["crash", "harvest"]), tolerance = 1e-6)
  }
})

test_that("ordinary models give the FLBRP metrics for each F", {
  for (i in names(srs2)) {
    x <- FLBRP2(ple4, srs2[[i]], fbar = seq(0, 0.45, length.out = 20))
    y <- as(x, "FLBRP")
    for (f in c("ssb", "rec", "landings", "discards", "catch", "ypr", "spr", "spr0",
      "stock", "stock.n", "landings.n", "discards.n", "catch.n", "harvest"))
      expect_equal(c(do.call(f, list(x))), c(do.call(f, list(y))),
        tolerance = 1e-10, info = paste(i, f))
  }
})

test_that("the Da models equal the ordinary ones for d = 1", {
  for (i in list(c("bh", "bevholtDa"), c("hs", "segregDa"))) {
    p <- c(params(srs[[i[1]]]))
    x <- brp(FLBRP2(ple4, mksr(get(i[2]), a = p[1], b = p[2], d = 1)))
    y <- brp(FLBRP2(ple4, srs[[i[1]]]))
    expect_equal(c(refpts(x)), c(refpts(y)), tolerance = 1e-8)
  }
})

test_that("bevholtDa gives the values of the depensation review", {
  # F grid of 0.0005 in the review. MSY, Bmsy and B0 in thousand t.
  ref <- read.table(header = TRUE, text = "
    hold s   d   fmsy   msy   bmsy   b0     fcrash
    0    0.7 1   0.1400 58.54 1171   3418   0.3845
    0    0.7 1.5 0.1470 67.87 1284   3691   0.2630
    0    0.7 2   0.1580 74.02 1288   3784   0.2530
    0    0.9 1   0.1835 69.99 1023   3418   0.7170
    0    0.9 1.5 0.1955 74.82 1014   3499   0.5420
    0    0.9 2   0.2025 76.42 993.2  3513   0.5285
    1    0.7 1.5 0.1405 61.12 1218   3418   0.2440
    1    0.7 2   0.1435 63.53 1235   3418   0.2155
    1    0.9 1.5 0.1820 70.67 1043   3418   0.4145
    1    0.9 2   0.1820 71.33 1052   3418   0.3380")
  R0 <- 1e6; v <- R0 * 3.418049
  for (i in seq_len(nrow(ref))) with(ref[i, ], {
    # a and b for d = 1, or with s and R0 kept for each d
    z <- (1 - s) / ((if (hold) 5^d else 5) * s - 1)
    b <- if (hold) v * z^(1 / d) else v * z
    r <- refpts(brp(FLBRP2(ple4, mksr(bevholtDa, a = R0 * (1 + z), b = b, d = d))))
    expect_lt(abs(c(r["msy", "harvest"]) - fmsy), 0.0005)
    expect_lt(abs(c(r["crash", "harvest"]) - fcrash), 0.0005)
    expect_equal(c(r["msy", "yield"]) / 1000, msy, tolerance = 2e-4)
    expect_equal(c(r["msy", "ssb"]) / 1000, bmsy, tolerance = 3e-3)
    expect_equal(c(r["virgin", "ssb"]) / 1000, b0, tolerance = 2e-4)
  })
})

test_that("equilibria are where a long projection ends", {
  B <- 198907.9; R0 <- 991105
  cases <- list(
    srs$bh, srs$ri, srs$hs,
    mksr(bevholtDa, a = 1.12e6, b = 4.1e5, d = 1.5),
    mksr(bevholtDa, a = 1.12e6, b = 4.1e5, d = 2.5),
    mksr(bevholtDa, a = 1.5e6, b = 9e4, d = 0.6),
    mksr(segregDa, a = R0 / B^1.5, b = B^1.5, d = 1.5),
    mksr(segregDa, a = R0 / B^0.6, b = B^0.6, d = 0.6))
  for (i in seq_along(cases)) {
    x <- brp(FLBRP2(ple4, cases[[i]]))
    b0 <- c(refpts(x)["virgin", "ssb"])
    for (row in c("virgin", "msy", "f0.1")) {
      r <- refpts(x)@.Data[row, , 1]
      end <- project(x, r["harvest"], b0)
      expect_equal(unname(end), unname(r[c("ssb", "rec", "yield")]),
        tolerance = 1e-6, info = paste(i, row))
    }
    # no other F gives more
    f <- c(refpts(x)["msy", "harvest"]) * c(0.98, 1.02)
    y <- vapply(f, function(j) project(x, j, b0)[["yield"]], 0)
    expect_true(all(y <= c(refpts(x)["msy", "yield"])), info = paste(i))
  }
})

test_that("with depensation the stock is lost just above Fcrash, not below", {
  x <- brp(FLBRP2(ple4, mksr(bevholtDa, a = 1.12e6, b = 4.1e5, d = 2)))
  fc <- c(refpts(x)["crash", "harvest"])
  b0 <- c(refpts(x)["virgin", "ssb"])
  # S* = b (d - 1)^(1/d)
  expect_gt(project(x, fc * 0.99, b0)[["ssb"]], 4.1e5)
  expect_lt(project(x, fc * 1.01, b0)[["ssb"]], 1)
  fbar(x) <- FLQuant(fc * c(0.99, 1.01), quant = "age")
  expect_gt(c(ssb(x))[1], 4.1e5)
  expect_equal(c(ssb(x))[2], 0)
})

test_that("Fmsy of segreg can be at the breakpoint", {
  # breakpoint reached at F = 0.15, below Fmax. FLBRP does not find this.
  phi <- c(spr(FLBRP2(ple4, srs$hs, fbar = 0.15)))
  x <- brp(FLBRP2(ple4, mksr(segreg, a = 1 / phi, b = 1e6)))
  r <- refpts(x)
  expect_equal(c(r["msy", "harvest"]), 0.15, tolerance = 1e-8)
  expect_equal(c(r["msy", "ssb"]), 1e6, tolerance = 1e-6)
  expect_gt(c(r["msy", "yield"]), 0)
})

test_that("each iteration gives the result it has alone", {
  n <- 7
  set.seed(1)
  p <- FLPar(rbind(1.12e6 * exp(rnorm(n, 0, 0.2)), 3e5 * exp(rnorm(n, 0, 0.3)),
    seq(0.7, 2.5, length.out = n)),
    dimnames = list(params = c("a", "b", "d"), iter = seq(n)))
  stk <- propagate(ple4, n)
  m(stk) <- m(stk) %*% FLQuant(exp(rnorm(n, 0, 0.1)), dim = c(1, 1, 1, 1, 1, n))
  sr <- list(model = bevholtDa()$model, params = p)
  one <- function(s, i) refpts(brp(FLBRP2(s, list(model = sr$model, params = iter(p, i)))))
  all2 <- refpts(brp(FLBRP2(stk, sr)))    # iterations in both
  allp <- refpts(brp(FLBRP2(ple4, sr)))   # only in the parameters
  for (i in seq(n)) {
    expect_equal(c(all2[, , i]), c(one(iter(stk, i), i)), tolerance = 1e-7)
    expect_equal(c(allp[, , i]), c(one(ple4, i)), tolerance = 1e-7)
  }
  x <- FLBRP2(stk, sr)
  expect_identical(dim(ssb(x)), c(1L, 101L, 1L, 1L, 1L, as.integer(n)))
})

test_that("extra reference points can be given as F or SSB", {
  x <- brp(FLBRP2(ple4, mksr(bevholtDa, a = 1.12e6, b = 4.1e5, d = 2)))
  y <- x + FLPar(Fref = 0.2, Btgt = 1e6)
  expect_equal(c(refpts(y)["Fref", "harvest"]), 0.2)
  expect_equal(c(refpts(y)["Btgt", "ssb"]), 1e6, tolerance = 1e-8)
  # below S* = 410000 there is no stable equilibrium
  expect_warning(z <- x + FLPar(Blim = 3e5), "not a stable equilibrium")
  expect_true(is.na(c(refpts(z)["Blim", "harvest"])))
})

test_that("srrTMB fits can be used, also segregDa", {
  spry <- spr0y(ple4)
  bh <- srrTMB(as.FLSR(ple4, model = bevholtDa), spr0 = spry, d = 1.5, d.est = FALSE)
  expect_gt(c(refpts(brp(FLBRP2(ple4, bh)))["msy", "harvest"]), 0)
  # breakpoint and plateau must be those of the fit
  hs <- srrTMB(as.FLSR(ple4, model = segregDa), spr0 = spry, d = 1.5, d.est = FALSE)
  p <- params(FLBRP2(ple4, hs))
  B <- c(p["b"])^(1 / c(p["d"]))
  expect_equal(c(p["a"]) * c(p["b"]), hs@SV$R0, tolerance = 1e-6)
  expect_equal(B, 198907.9, tolerance = 1e-3)
})

test_that("anything not implemented stops", {
  expect_error(FLBRP2(ple4, srs$gm), "not available in FLBRP2")
  expect_error(FLBRP2(ple4, mksr(shepherd, a = 1, b = 1e5, c = 1)), "not available")
  expect_error(FLBRP2(ple4), "'sr' is needed")
  expect_error(FLBRP2(ple4, mksr(bevholt, a = 1e6, b = 5e4, d = 1.5)), "no depensation")
  data(ple4sex, package = "FLCore")
  expect_error(FLBRP2(ple4sex, srs$bh), "one year, unit, season")
})

test_that("no unfished equilibrium gives NA with a warning", {
  x <- FLBRP2(ple4, mksr(bevholtDa, a = 1e6, b = 3e6, d = 2))
  expect_warning(x <- brp(x), "no unfished equilibrium")
  expect_true(all(is.na(c(refpts(x)[c("virgin", "msy", "crash"), "harvest"]))))
})

test_that("objects of class FLBRP still use the FLBRP solver", {
  expect_identical(environmentName(environment(
    selectMethod("brp", "FLBRP")@.Data)), "FLBRP")
})
