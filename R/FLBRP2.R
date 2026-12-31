# FLBRP2.R - Equilibrium reference points with RTMB derivatives
# FLRef/R/FLBRP2.R
#
# Distributed under the terms of the EUPL-1.2

# The calculation has two separate parts:
#  1. per recruit: SSB, biomass, landings and discards per recruit as functions
#     of F (.pr2). These do not know about the stock-recruit model.
#  2. stock-recruit: the equilibrium SSB for a given SSB per recruit (.srr2),
#     one entry for each model. Adding a model means adding an entry.

# class {{{

#' FLBRP2: reference points with depensation
#'
#' `FLBRP2` extends the class [FLBRP::FLBRP]. It has the same slots, but
#' `brp()`, `ssb()`, `rec()`, `landings()`, `catch()`, `ypr()`, `spr()`, `spr0()`
#' and the numbers at age are calculated in R, with derivatives from RTMB. Objects of class `FLBRP` are not
#' affected. Use `as(x, "FLBRP")` to go back to the original solver.
#'
#' Prototype: one unit, one season and one area, with any number of iterations
#' in the stock, in the stock-recruit parameters, or in both. The models are
#' `bevholt`, `ricker`, `segreg`, `bevholtDa`, `segregDa` and constant recruitment
#' (`geomean`), with parameters as in FLCore. Anything else stops with an error.
#'
#' @section Reference points:
#' `msy` is the maximum of landings, as in FLBRP. For `segreg` it can lie at the
#' breakpoint. `crash` is the F above which no equilibrium exists, `NA` if there
#' is none. With `segreg`, and with depensation (d > 1), SSB drops to zero there
#' from a positive value. `mey` and the economic columns are not calculated yet.
#'
#' Extra rows can be given by F or by SSB, e.g. `brp + FLPar(Blim = 1e5)`. An SSB
#' that is not a stable equilibrium returns `NA` with a warning.
#'
#' @param object An `FLStock`, `FLStockR` or `FLBRP`.
#' @param sr Stock-recruit model: an `FLSR`, a `predictModel`, or a list with
#'   elements `model` and `params`. If left out, the one in `object` is used, or
#'   one recruit if there is none (per-recruit).
#' @param ... Passed on to `FLBRP()`, for example `nyears` or `fbar`.
#' @return An object of class `FLBRP2`. Call `brp()` to calculate `refpts`.
#' @name FLBRP2
#' @aliases FLBRP2-class
#' @examples
#' data(ple4)
#' sr <- FLSR(params = FLPar(a = 1.15e6, b = 55000, d = 1.5), model = bevholtDa)
#' x <- brp(FLBRP2(ple4, sr))
#' refpts(x)
#' ssb(x)
NULL

setClass("FLBRP2", contains = "FLBRP")
# }}}

# constructor {{{

#' @rdname FLBRP2
#' @export
FLBRP2 <- function(object, sr, ...) {

  args <- list(...)

  if (missing(sr)) {
    if (is(object, "FLStockR"))
      sr <- object@sr
    else if (is(object, "FLBRP"))
      sr <- list(model = object@model, params = object@params)
    else
      sr <- list(model = formula(rec ~ a), params = FLPar(1, params = "a"))
  }

  if (is(sr, "list")) {
    if (!all(c("model", "params") %in% names(sr)))
      stop("'sr' must have elements 'model' and 'params'")
    model <- sr$model
    params <- sr$params
    if (is.character(model)) model <- do.call(model, list())$model
  } else {
    model <- sr@model
    params <- sr@params
    params <- .srrTMBpars(sr, params)
  }

  if (is(object, "FLBRP")) {
    res <- as(object, "FLBRP")
    for (i in names(args))
      slot(res, i) <- if (i == "fbar") FLQuant(args[[i]], quant = "age") else args[[i]]
    newf <- FALSE
  } else {
    # fbar is always given, or FLBRP() would call its own solver for Fcrash
    newf <- is.null(args$fbar)
    if (newf) args$fbar <- seq(0, 4, length.out = 101)
    if (is(object, "FLStockR")) object <- as(object, "FLStock")
    res <- do.call(FLBRP, c(list(object = object), args))
  }

  res <- new("FLBRP2", res)
  res@model <- model
  res@params <- params

  inp <- .input2(res)

  # F from 0 to Fcrash, as in FLBRP
  if (newf) {
    fcrash <- .fcrash2(inp)
    if (any(!is.na(fcrash)))
      res@fbar[] <- seq(0, max(fcrash, na.rm = TRUE), length.out = 101)
  }
  res
}

# srrTMB() (FLSRTMB 1.1.7) returns b = B and a = R0 / B for segregDa, while the
# FLCore formula needs b = B^d and a = R0 / B^d. B, the breakpoint, is
# recalculated here from the other output, so this is right for both forms.
.srrTMBpars <- function(sr, params) {
  set <- attr(sr, "settings")
  sv <- attr(sr, "SV")
  if (is.null(set) || is.null(sv) || !identical(SRModelName(sr@model), "segregDa"))
    return(params)
  b <- c(params["b"]); d <- c(params["d"])
  B <- set$lplim * sv$B0 / sv$s
  if (!isTRUE(min(abs(c(b, b^(1 / d)) / B - 1)) < 1e-3))
    stop("cannot tell how 'a' and 'b' of this segregDa fit are defined")
  params["b"] <- B^d
  params["a"] <- sv$R0 / B^d
  params
}
# }}}

# input {{{

# Biology and selectivity as [age, iter] matrices, SR parameters as vectors
.input2 <- function(x) {

  model <- SRModelName(x@model)
  if (is.null(model) || !model %in% names(.srr2))
    stop("stock-recruit model '", if (is.null(model)) "unknown" else model,
      "' is not available in FLBRP2, use one of: ",
      paste(names(.srr2), collapse = ", "))

  slots <- c(m = "m", mat = "mat", sw = "stock.wt", lw = "landings.wt",
    dw = "discards.wt", ls = "landings.sel", ds = "discards.sel",
    hs = "harvest.spwn", ms = "m.spwn", by = "bycatch.harvest",
    av = "availability")

  dm <- vapply(slots, function(i) dim(slot(x, i)), numeric(6))
  if (any(dm[2:5, ] > 1) || any(dim(x@fbar)[3:5] > 1))
    stop("FLBRP2 can only use one year, unit, season and area for now")

  # parameters
  pn <- dimnames(x@params)$params
  need <- c("a", if (model != "mean") "b", if (model %in% c("bevholtDa", "segregDa")) "d")
  if (length(dim(x@params)) != 2 || !all(need %in% pn))
    stop(model, " needs parameters named ", paste(need, collapse = ", "))
  par <- lapply(setNames(need, need), function(i) c(x@params[i, ]))
  if (any(!is.finite(unlist(par))) || any(unlist(par) <= 0))
    stop("stock-recruit parameters must be larger than 0")
  if (!"d" %in% need && "d" %in% pn && any(c(x@params["d", ]) != 1))
    stop("d is not 1, but model '", model, "' has no depensation")

  # iterations
  its <- unique(c(dm[6, ], dim(x@params)[2], dim(x@fbar)[6]))
  n <- max(its)
  if (any(!its %in% c(1, n)))
    stop("iterations do not match: ", paste(sort(its), collapse = ", "))

  par <- lapply(par, rep_len, n)
  bio <- lapply(slots, function(i) {
    v <- c(slot(x, i))
    if (anyNA(v)) stop("missing values in slot ", i)
    matrix(v, nrow = dm[1, 1], ncol = n)
  })
  if (any(bio$av != 1))
    stop("availability other than 1 is not used by FLBRP2 yet")
  if (any(bio$ms == 0 & bio$hs > 0))
    stop("harvest.spwn > 0 while m.spwn = 0, set m.spwn to a small value")
  if (identical(units(x@fbar), "hr"))
    stop("FLBRP2 needs F, not harvest rates")

  pg <- x@range["plusgroup"]
  if (!is.na(pg) && pg != x@range["max"])
    stop("the plusgroup must be the last age")

  list(model = model, par = par, bio = bio, n = n, plus = !is.na(pg))
}
# }}}

# per recruit {{{

# F is a vector, i gives the iteration for each value of F.
# Also runs on RTMB variables.
.pr2 <- function(F, inp, i = seq_len(inp$n)) {

  b <- inp$bio
  na <- nrow(b$m)
  N <- 1
  spr <- bpr <- ypr <- dpr <- 0

  for (a in seq_len(na)) {
    Fa <- F * (b$ls[a, i] + b$ds[a, i])
    Z <- Fa + b$m[a, i] + b$by[a, i]
    surv <- exp(-Z)
    if (a == na && inp$plus) N <- N / (1 - surv)
    B <- N * exp(-b$m[a, i] * b$ms[a, i] - Fa * b$hs[a, i]) * b$sw[a, i]
    C <- N * F * (1 - surv) / Z
    spr <- spr + B * b$mat[a, i]
    bpr <- bpr + B
    ypr <- ypr + C * b$ls[a, i] * b$lw[a, i]
    dpr <- dpr + C * b$ds[a, i] * b$dw[a, i]
    N <- N * surv
  }
  list(spr = spr, bpr = bpr, ypr = ypr, dpr = dpr)
}

# d/dF of SSB and landings per recruit, one F for each iteration. Iterations
# are independent, so the gradient of the sum has all the derivatives.
.dpr2 <- function(inp) {
  F0 <- rep(0.2, inp$n)
  tape <- function(what)
    RTMB::MakeTape(function(F) sum(.pr2(F, inp)[[what]]), F0)$jacfun()
  spr <- tape("spr")
  ypr <- tape("ypr")
  list(spr = function(F) c(spr(F)), ypr = function(F) c(ypr(F)))
}
# }}}

# stock-recruit {{{

# For each model, with p the parameters and phi the SSB per recruit:
#  crit: lowest phi with an equilibrium
#  ssb:  largest (stable) equilibrium SSB, only called for phi >= crit
#  dssb: d log(ssb) / d phi
#  spr:  phi at which ssb is the equilibrium, S / R(S)
#  smin: lowest stable equilibrium SSB
.srr2 <- list(

  # constant recruitment, there is always an equilibrium
  mean = list(
    crit = function(p) 0 * p$a,
    ssb = function(phi, p) p$a * phi,
    dssb = function(phi, S, p) 1 / phi,
    spr = function(S, p) S / p$a,
    smin = function(p) 0 * p$a),

  bevholt = list(
    crit = function(p) p$b / p$a,
    ssb = function(phi, p) p$a * phi - p$b,
    dssb = function(phi, S, p) p$a / S,
    spr = function(S, p) (p$b + S) / p$a,
    smin = function(p) 0 * p$b),

  ricker = list(
    crit = function(p) 1 / p$a,
    ssb = function(phi, p) log(p$a * phi) / p$b,
    dssb = function(phi, S, p) 1 / (phi * p$b * S),
    spr = function(S, p) exp(p$b * S) / p$a,
    smin = function(p) 0 * p$b),

  segreg = list(
    crit = function(p) 1 / p$a,
    ssb = function(phi, p) p$a * p$b * phi,
    dssb = function(phi, S, p) 1 / phi,
    spr = function(S, p) S / (p$a * p$b),
    smin = function(p) p$b),

  # R = a / (1 + (b/S)^d)
  # For d > 1, S/R has a minimum at S* = b (d-1)^(1/d). Equilibria below S* are
  # unstable. For d < 1 recruits per spawner has no limit: no crash.
  bevholtDa = list(
    crit = function(p) {
      r <- p$b / p$a
      up <- p$d > 1
      r[up] <- (p$d * (p$d - 1)^(1 / p$d - 1) * p$b / p$a)[up]
      r[p$d < 1] <- 0
      r
    },
    # Newton for log(S/R) = log(phi) in log(S). This is convex, so starting from
    # above, S = a * phi, it goes down to the largest root and cannot pass it.
    ssb = function(phi, p) {
      u <- top <- log(p$a * phi)
      for (k in 1:100) {
        x <- exp(p$d * (log(p$b) - u))
        step <- (u + log1p(x) - top) / (1 - p$d * x / (1 + x))
        step[!is.finite(step) | step < 0] <- 0
        u <- u - step
        if (max(step) < 1e-13) break
      }
      pmax(exp(u), .srr2$bevholtDa$smin(p))
    },
    dssb = function(phi, S, p) {
      x <- (p$b / S)^p$d
      1 / (phi * pmax(1 - p$d * x / (1 + x), 0))
    },
    spr = function(S, p) S * (1 + (p$b / S)^p$d) / p$a,
    smin = function(p) p$b * pmax(p$d - 1, 0)^(1 / p$d)),

  # R = a S^d up to S^d = b, then a b. Breakpoint B = b^(1/d).
  segregDa = list(
    crit = function(p) ifelse(p$d >= 1, p$b^(1 / p$d) / (p$a * p$b), 0),
    ssb = function(phi, p) ifelse(p$d >= 1 | phi >= p$b^(1 / p$d) / (p$a * p$b),
      p$a * p$b * phi, (p$a * phi)^(1 / (1 - p$d))),
    dssb = function(phi, S, p)
      ifelse(p$d >= 1 | S^p$d >= p$b, 1, 1 / (1 - p$d)) / phi,
    spr = function(S, p) ifelse(S^p$d >= p$b, S / (p$a * p$b), S^(1 - p$d) / p$a),
    smin = function(p) ifelse(p$d >= 1, p$b^(1 / p$d), 0)))

# Equilibrium SSB and recruitment for phi, zero if there is none. The tolerance
# keeps the equilibrium at the edge, phi = crit.
.eq2 <- function(phi, inp, i = seq_len(inp$n)) {
  p <- lapply(inp$par, "[", i)
  sr <- .srr2[[inp$model]]
  crit <- sr$crit(p)
  ok <- phi >= crit * (1 - 1e-8)
  S <- sr$ssb(pmax(phi, crit), p)
  S[!ok | S < 0] <- 0
  list(ssb = S, rec = S / phi)
}
# }}}

# solver {{{

.FMAX2 <- 100

# Root of g between lo and hi, by element, with g(lo) > 0 and g(hi) <= 0. False
# position (Illinois), with a bisection every third step or if that fails.
.root2 <- function(g, lo, hi) {
  glo <- g(lo)
  ghi <- g(hi)
  side <- 0 * lo
  for (k in 1:200) {
    x <- (lo * ghi - hi * glo) / (ghi - glo)
    bad <- !is.finite(x) | x <= lo | x >= hi | k %% 3 == 0
    x[bad] <- ((lo + hi) / 2)[bad]
    gx <- g(x)
    up <- gx > 0
    up[is.na(up)] <- FALSE
    ghi[up & side == 1] <- ghi[up & side == 1] / 2
    glo[!up & side == -1] <- glo[!up & side == -1] / 2
    lo[up] <- x[up]; glo[up] <- gx[up]
    hi[!up] <- x[!up]; ghi[!up] <- gx[!up]
    side <- ifelse(up, 1, -1)
    if (max(hi - lo) < 1e-11) break
  }
  (lo + hi) / 2
}

# F at which SSB per recruit is phi, NA if not between F = 0 and .FMAX2
.fspr2 <- function(phi, inp) {
  zero <- rep(0, inp$n)
  phi0 <- .pr2(zero, inp)$spr
  phi <- ifelse(abs(phi / phi0 - 1) < 1e-10, phi0, phi)
  low <- .pr2(zero + .FMAX2, inp)$spr
  ok <- !is.na(phi) & phi <= phi0 & phi > low
  tgt <- ifelse(ok, phi, phi0)
  res <- .root2(function(F) .pr2(F, inp)$spr - tgt, zero, zero + .FMAX2)
  res[tgt == phi0] <- 0
  res[!ok] <- NA
  res
}

# NA if the stock has no unfished equilibrium, or cannot be fished out
.fcrash2 <- function(inp)
  .fspr2(.srr2[[inp$model]]$crit(inp$par), inp)

# Maximum of f (>= 0) between 0 and top. df is a function with the sign of its
# derivative. A grid finds the highest point, then df is solved next to it.
.max2 <- function(f, df, top, n) {
  u <- (seq(0, 40) / 40)^3
  k <- length(u)
  val <- matrix(f(rep(top, each = k) * u, rep(seq_len(n), each = k)), k, n)
  val[!is.finite(val)] <- 0
  best <- max.col(t(val), ties.method = "first")
  none <- val[cbind(best, seq_len(n))] <= 0
  up <- df(top * u[best]) > 0
  up[is.na(up)] <- FALSE
  # still going up at the end of the range
  edge <- best == k & up
  lo <- top * u[ifelse(up, pmin(best, k - 1), pmax(best - 1, 1))]
  hi <- top * u[ifelse(up, pmin(best + 1, k), pmax(best, 2))]
  res <- .root2(df, lo, hi)
  res[edge] <- top[edge]
  res[none] <- NA
  list(F = res, edge = edge)
}

# All values for a vector of F, NA stays NA
.values2 <- function(F, inp, i = seq_len(inp$n)) {
  pr <- .pr2(F, inp, i)
  eq <- .eq2(ifelse(is.na(pr$spr), Inf, pr$spr), inp, i)
  na <- ifelse(is.na(F), NA_real_, 1)
  R <- eq$rec * na
  list(harvest = F, yield = R * pr$ypr, rec = R, ssb = eq$ssb * na,
    biomass = R * pr$bpr, discards = R * pr$dpr)
}
# }}}

# brp {{{

#' @rdname FLBRP2
#' @export
setMethod("brp", signature(object = "FLBRP2"), function(object) {

  inp <- .input2(object)
  n <- inp$n
  sr <- .srr2[[inp$model]]
  d <- .dpr2(inp)
  zero <- rep(0, n)
  pr0 <- .pr2(zero, inp)

  # without an unfished equilibrium there are no stock reference points
  alive <- pr0$spr > sr$crit(inp$par)
  if (any(!alive))
    warning(sum(!alive), " of ", n, " iterations have no unfished equilibrium",
      call. = FALSE)

  fcrash <- .fcrash2(inp)

  fmsy <- function() {
    top <- ifelse(is.na(fcrash) | fcrash == 0, .FMAX2, fcrash)
    # sign of d log(yield) / dF
    dy <- function(F) {
      pr <- .pr2(F, inp)
      S <- .eq2(pr$spr, inp)$ssb
      (sr$dssb(pr$spr, S, inp$par) - 1 / pr$spr) * d$spr(F) + d$ypr(F) / pr$ypr
    }
    res <- .max2(function(F, i) .values2(F, inp, i)$yield, dy, top, n)
    # at Fcrash is fine (the breakpoint of segreg), at the F limit is not
    ifelse(alive & !(res$edge & is.na(fcrash)), res$F, NA)
  }

  fmax <- function() {
    res <- .max2(function(F, i) .pr2(F, inp, i)$ypr, d$ypr, rep(.FMAX2, n), n)
    ifelse(res$edge, NA, res$F)
  }

  f01 <- function() {
    tgt <- 0.1 * d$ypr(zero)
    .root2(function(F) d$ypr(F) - tgt, zero, zero + .FMAX2)
  }

  # F for a given SSB
  fssb <- function(S, name) {
    set <- !is.na(S)
    smin <- sr$smin(inp$par) * (1 - 1e-8)
    phi <- ifelse(set & S > 0 & S >= smin, sr$spr(S, inp$par), NA)
    res <- .fspr2(phi, inp)
    if (any(set & is.na(res)))
      warning(name, ": SSB is not a stable equilibrium in ",
        sum(set & is.na(res)), " of ", n, " iterations", call. = FALSE)
    res
  }

  # rows to fill
  rps <- object@refpts
  if (!dim(rps)[3] %in% c(1, n))
    stop("iterations in refpts and object do not match")
  rows <- dimnames(rps)$refpt
  cols <- c("harvest", "yield", "rec", "ssb", "biomass", "revenue", "cost", "profit")
  old <- rps@.Data
  out <- array(NA_real_, dim = c(length(rows), length(cols), n),
    dimnames = list(refpt = rows, quant = cols, iter = seq_len(n)))

  for (i in seq_along(rows)) {
    name <- toupper(rows[i])
    given <- function(col) rep_len(old[i, match(col, dimnames(old)[[2]]), ], n)

    F <- if (name %in% c("VIRGIN", "SPR0")) ifelse(alive, 0, NA)
      else if (name == "MSY") fmsy()
      else if (name == "CRASH") ifelse(alive, fcrash, NA)
      else if (name == "F0.1") f01()
      else if (name == "FMAX") fmax()
      else if (name == "MEY") rep(NA_real_, n)
      else if (grepl("^SPR\\.[0-9.]+$", name))
        .fspr2(pr0$spr * as.numeric(sub("^SPR\\.", "", name)) / 100, inp)
      else {
        # names starting with B are SSB, all others F, unless only one is given
        useB <- substr(name, 1, 1) == "B"
        if (all(is.na(given(if (useB) "ssb" else "harvest")))) useB <- !useB
        val <- given(if (useB) "ssb" else "harvest")
        if (all(is.na(val)) && any(!is.na(old[i, , ])))
          stop("refpt '", rows[i], "' must be given as harvest or ssb")
        if (useB) fssb(val, rows[i]) else val
      }

    val <- .values2(F, inp)
    # at Fcrash the stock is gone
    if (name == "CRASH") val[-1] <- lapply(val[-1], "*", 0)
    for (j in cols[1:5]) out[i, j, ] <- val[[j]]
  }
  out[is.nan(out)] <- NA

  object@refpts <- FLPar(out, units = rps@units)
  object
})
# }}}

# metrics {{{

# One value for each F in fbar and iteration
.metric2 <- function(object, what) {
  inp <- .input2(object)
  nf <- dim(object@fbar)[2]
  i <- rep(seq_len(inp$n), each = nf)
  F <- matrix(c(object@fbar), nf, inp$n)
  val <- what(c(F), inp, i)
  dmn <- dimnames(object@fbar)
  dmn[[1]] <- "all"
  dmn$iter <- seq_len(inp$n)
  FLQuant(val, dimnames = dmn)
}

#' @rdname FLBRP2
#' @export
setMethod("ssb", signature(object = "FLBRP2"), function(object)
  .metric2(object, function(...) .values2(...)$ssb))

#' @rdname FLBRP2
#' @export
setMethod("rec", signature(object = "FLBRP2"), function(object)
  stock.n(object)[1, ])

#' @rdname FLBRP2
#' @export
setMethod("landings", signature(object = "FLBRP2"), function(object)
  .metric2(object, function(...) .values2(...)$yield))

#' @rdname FLBRP2
#' @export
setMethod("catch", signature(object = "FLBRP2"), function(object)
  .metric2(object, function(...) { v <- .values2(...); v$yield + v$discards }))

#' @rdname FLBRP2
#' @export
setMethod("ypr", signature(object = "FLBRP2"), function(object)
  .metric2(object, function(...) .pr2(...)$ypr))

#' @rdname FLBRP2
#' @param ssb,rec,fbar For `spr0()`: an `FLBRP2` object as `ssb`, the others are
#'   not used.
#' @export
setMethod("spr0", signature(ssb = "FLBRP2", rec = "missing", fbar = "missing"),
  function(ssb) {
    ssb@fbar <- FLQuant(0, quant = "age")
    .metric2(ssb, function(...) .pr2(...)$spr)
  })

#' @rdname FLBRP2
#' @export
setMethod("spr", signature(object = "FLBRP2"), function(object)
  .metric2(object, function(...) .pr2(...)$spr))

# Numbers at age. The FLBRP methods must not be reached with an FLBRP2: their
# C++ code never returns on a subclass. stock(), discards() and catch.n() are
# inherited and use these.
.atage2 <- function(object, what) {
  inp <- .input2(object)
  b <- inp$bio
  na <- nrow(b$m)
  nf <- dim(object@fbar)[2]
  i <- rep(seq_len(inp$n), each = nf)
  F <- c(matrix(c(object@fbar), nf, inp$n))
  N <- .values2(F, inp, i)$rec
  out <- matrix(NA_real_, na, length(F))
  for (a in seq_len(na)) {
    Z <- F * (b$ls[a, i] + b$ds[a, i]) + b$m[a, i] + b$by[a, i]
    if (a == na && inp$plus) N <- N / (1 - exp(-Z))
    out[a, ] <- N * switch(what, stock = 1,
      landings = F * b$ls[a, i] / Z * (1 - exp(-Z)),
      discards = F * b$ds[a, i] / Z * (1 - exp(-Z)))
    N <- N * exp(-Z)
  }
  dmn <- dimnames(object@fbar)
  dmn[[1]] <- dimnames(object@m)[[1]]
  dmn$iter <- seq_len(inp$n)
  FLQuant(c(out), dimnames = dmn)
}

#' @rdname FLBRP2
#' @export
setMethod("stock.n", signature(object = "FLBRP2"), function(object)
  .atage2(object, "stock"))

#' @rdname FLBRP2
#' @export
setMethod("landings.n", signature(object = "FLBRP2"), function(object)
  .atage2(object, "landings"))

#' @rdname FLBRP2
#' @export
setMethod("discards.n", signature(object = "FLBRP2"), function(object)
  .atage2(object, "discards"))
# }}}
