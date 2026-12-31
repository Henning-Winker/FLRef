mksr <- function(model, ...) FLSR(params = FLPar(...), model = model)

# SSB, recruits and landings after a long projection at a constant F. Shares no
# code with FLBRP2: plain age-structured dynamics from the slots of the object,
# with the stock-recruit formula stored in it. ssb0 is the starting SSB.
project <- function(x, F, ssb0, years = 2000) {
  g <- function(s) c(slot(x, s))
  sel <- g("landings.sel") + g("discards.sel")
  Z <- F * sel + g("m")
  na <- length(Z)
  srf <- as.list(x@model)[[3]]
  env <- as.list(setNames(c(x@params), dimnames(x@params)$params))
  spawn <- exp(-g("m") * g("m.spwn") - F * sel * g("harvest.spwn")) *
    g("stock.wt") * g("mat")
  N <- exp(-cumsum(c(0, Z[-na])))
  N[na] <- N[na] / (1 - exp(-Z[na]))
  N <- N * ssb0 / sum(N * spawn)
  for (y in seq_len(years)) {
    S <- sum(N * spawn)
    R <- eval(srf, c(env, ssb = S))
    # recruits enter at the first age in the next year
    surv <- N * exp(-Z)
    N <- c(R, surv[-na])
    N[na] <- N[na] + surv[na]
  }
  C <- N * F * g("landings.sel") / Z * (1 - exp(-Z))
  c(ssb = sum(N * spawn), rec = N[1], yield = sum(C * g("landings.wt")))
}
