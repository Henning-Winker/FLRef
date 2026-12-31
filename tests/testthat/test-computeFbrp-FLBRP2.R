baseline <- read.csv(test_path("baseline.csv"), stringsAsFactors = FALSE)
dep <- mksr(bevholtDa, a = 1.12e6, b = 4.1e5, d = 2)
crp <- function(...) computeFbrp(ple4, ..., verbose = FALSE)

test_that("computeFbrp() with FLBRP2 gives the saved FLBRP results", {
  old <- options(FLRef.test.solver = "FLBRP2")
  on.exit(options(old))
  for (i in names(baseline_cases)) {
    x <- baseline_cases[[i]]()
    expect_s4_class(x, "FLBRP2")
    now <- flatten_case(x)
    was <- baseline[baseline$case == i, ]
    expect_identical(now$name, was$name)
    # FLBRP stops 0.05% away from 30% of B0, FLBRP2 does not
    if (any(now$name == "Fb30.ssb")) {
      v <- setNames(now$value, now$name)
      expect_equal(v[["Fb30.ssb"]], 0.3 * v[["virgin.ssb"]], tolerance = 1e-8)
      keep <- !grepl("^Fb30", now$name)
      now <- now[keep, ]
      was <- was[keep, ]
    }
    expect_close(now$value, was$value, paste(i, was$name))
  }
})

test_that("the class is chosen from the model", {
  expect_false(is(crp(srs$bh, proxy = "msy"), "FLBRP2"))
  expect_s4_class(crp(dep, proxy = "msy"), "FLBRP2")
  expect_s4_class(computeFbrps(ple4, dep, verbose = FALSE), "FLBRP2")
  expect_error(crp(dep, proxy = "msy", solver = "FLBRP"), "cannot use depensation")
})

test_that("proxies are right with depensation", {
  x <- crp(dep, proxy = c("msy", "sprx", "bx", "f0.1"))
  r <- refpts(x)
  y <- refpts(brp(FLBRP2(ple4, dep)))
  expect_equal(c(r["Fmsy", ]), c(y["msy", ]))
  expect_equal(c(r["Fb40", "ssb"] / r["virgin", "ssb"]), 0.4, tolerance = 1e-8)
  # SPR does not depend on the stock-recruit model
  expect_equal(c(r["Fspr40", "harvest"]),
    c(refpts(crp(srs$bh, proxy = "sprx"))["Fspr40", "harvest"]), tolerance = 1e-5)
  expect_identical(rownames(Fbrp(x))[1], "Fmsy")
})

test_that("Blim is raised to the lowest SSB that can be sustained", {
  # bevholtDa, S* = b (d - 1)^(1/d) = 410000, above 10% of B0
  for (r in list(refpts(crp(dep, proxy = "msy")),
    refpts(crp(dep, proxy = "msy", blim = 1e5, type = "value")))) {
    expect_equal(c(r["Blim", "ssb"]), 4.1e5, tolerance = 1e-6)
    expect_equal(c(r["Blim", "harvest"]), c(r["crash", "harvest"]), tolerance = 1e-6)
  }
  # not if it is above
  r <- refpts(crp(dep, proxy = "msy", blim = 6e5, type = "value"))
  expect_equal(c(r["Blim", "ssb"]), 6e5, tolerance = 1e-6)
  # segreg with an absolute blim, this used to stop with an error
  for (i in c("FLBRP", "FLBRP2")) {
    r <- refpts(crp(srs$hs, proxy = "sprx", blim = 1e5, type = "value", solver = i))
    expect_equal(c(r["Blim", "ssb"]), 198907.9, tolerance = 1e-5)
  }
})

test_that("a segregDa fit from srrTMB can be used", {
  hs <- srrTMB(as.FLSR(ple4, model = segregDa), spr0 = spr0y(ple4), d = 1.5, d.est = FALSE)
  r <- refpts(crp(hs, proxy = "msy", blim = 0.01))
  expect_equal(c(r["virgin", "rec"]), hs@SV$R0, tolerance = 1e-6)
  expect_equal(c(r["Blim", "ssb"]), 198907.9, tolerance = 1e-3)
})

test_that("plots and getF() accept the result", {
  x <- crp(dep, proxy = "msy")
  y <- crp(srs$bh, proxy = "msy")
  expect_equal(getF(x), c(refpts(x)["Fmsy", "harvest"]))
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(suppressWarnings({
    print(ploteq(x, obs = TRUE))
    print(ploteq(x, rel = TRUE))
    print(ploteq(FLBRPs(dep = x, bh = y)))
    print(plotAR(x))
  }))
})

test_that("iterations stop with a clear message", {
  expect_error(computeFbrp(propagate(ple4, 2), dep, verbose = FALSE), "only use one iteration")
})
