## A custom stock-recruitment function must also be used after the fit.
## Beverton-Holt is fitted twice to NEA saithe: built-in (code 2) and as a custom
## logSRfun. The two columns in each table should be the same.
## The code is 1 (Ricker) in the custom fit, where it should be ignored.
## res.EXP has the built-in results in both columns.
suppressPackageStartupMessages(library(samjr))

sf <- readRDS("saithe.rds")
data <- sf$data
conf <- sf$conf

bh <- function(S, pv) pv[1] + log(S) - log(1 + exp(pv[2]) * S)

conf$stockRecruitmentModelCode <- 2
fitB <- sam.fit(data, conf, defpar(data, conf), silent = TRUE)

conf$stockRecruitmentModelCode <- 1
fitC <- sam.fit(data, conf, defpar(data, conf), silent = TRUE,
                logSRfun = bh, logSRinit = c(1, 1))

nll <- function(fits) sapply(fits, function(f) f$opt$objective)

out <- function(name, builtin, custom){
  cat("\n", name, "\n", file = "res.out", append = TRUE, sep = "")
  cat("builtin custom\n", file = "res.out", append = TRUE)
  cat(sprintf("%.2f %.2f\n", builtin, custom), file = "res.out", append = TRUE, sep = "")
}

cat("Custom stock-recruitment function\n", file = "res.out")

out("fit, nll", nll(list(fitB)), nll(list(fitC)))

out("recPars", recPars(fitB), recPars(fitC))

out("retro, nll", nll(retro(fitB, year = 1)), nll(retro(fitC, year = 1)))

out("leaveout fleet 2, nll", nll(list(runwithout(fitB, fleet = 2))),
    nll(list(runwithout(fitC, fleet = 2))))

set.seed(1); jB <- jit(fitB, nojit = 1, sd = 0.1)
set.seed(1); jC <- jit(fitC, nojit = 1, sd = 0.1)
out("jit, nll", nll(jB), nll(jC))

set.seed(1); sB <- simstudy(fitB, nsim = 1, ncores = 1)
set.seed(1); sC <- simstudy(fitC, nsim = 1, ncores = 1)
out("simstudy, nll", nll(sB), nll(sC))

refF <- function(fit) referencepoints(fit, c("0.1dYPR", "0.35SPR"))$tables$F[, "Estimate"]
out("F at 0.1dYPR and 0.35SPR", refF(fitB), refF(fitC))

fmsy <- function(fit) referencepoints(fit, "MSY")$tables$F["Fmsy", ]
out("Fmsy, low, high", fmsy(fitB), fmsy(fitC))

hcrSSB <- function(fit) hcr(fit, nYears = 3, Ftarget = 0.3, Btrigger = 150000,
                            nosim = 20, seed = 1)$projection$SSB["Estimate", ] / 1000
out("hcr, SSB in 1000 t", hcrSSB(fitB), hcrSSB(fitC))

## Functions that can be fitted, but not used for MSY (and hcr)
regime <- rep(1:2, c(30, length(data$years) - 31))
byYear <- function(S, pv) pv[regime] + log(S) - log(1 + exp(pv[3]) * S)
depens <- function(S, pv) pv[1] + 2 * log(S) - log(1 + exp(pv[2]) * S^2)

par <- defpar(data, conf)
fitY <- sam.fit(data, conf, par, silent = TRUE, logSRfun = byYear, logSRinit = c(1.8, 1.8, -10.3))
fitD <- sam.fit(data, conf, par, silent = TRUE, logSRfun = depens, logSRinit = c(-8, -20))

msg <- function(x) tryCatch({x; "runs"}, error = function(e) conditionMessage(e))
cat("\nby year, MSY: ", msg(fmsy(fitY)), "\nby year, hcr: ", msg(hcrSSB(fitY)),
    "\ndepensation, MSY: ", msg(fmsy(fitD)), "\ndepensation, hcr: ", msg(hcrSSB(fitD)),
    "\n", file = "res.out", append = TRUE, sep = "")
