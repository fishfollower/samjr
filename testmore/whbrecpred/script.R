#setwd( R'(C:\Users\jtuth\Documents\GitHub\fishfollower\samjr2\samjr\testmore\whbrecpred)' )
library(samjr)

## Models: "sr<code>" fits that SR code, the names in dsemSpecs fit that dsem
## (SR code 3), following the dsem versions of SR codes 0, 62 and 102 in s.R.
## Defaults for the test run; plotscript.R overrides these before sourcing.
if(!exists("modelNames")) modelNames <- c("sr0", "dsem0", "sr62", "dsem62", "sr102", "dsem102")
if(!exists("nPeel")) nPeel <- 10
if(!exists("resFile")) resFile <- "res.out"
nStep <- 2
stepName <- c("one", "two")
nSim <- 1000
seedBase <- 2026
wscScale <- 1e6
dsemSpecs <- c(
  dsem0 = "
    logN1 -> logN1, 1, NA, 1
  ",
  dsem62 = "
    logN1 -> logN1, 1, rho, 0.5   # provide starting value
  ",
  dsem102 = "
    logN1 -> logN1, 1, rho, 0.5   # provide starting value
    wsc -> logN1, 1, slope
  "
)

dat <- read.data.files(".")
dat$wsc <- dat$wsc * wscScale
wscTs <- data.frame(Year = as.integer(rownames(dat$wsc)), wsc = dat$wsc[, 1])
dat$dsem_timeseries <- merge(data.frame(Year = dat$years), wscTs, all.x = TRUE)
conf <- loadConf(dat, "model.cfg")

fitModel <- function(m){
  cat("Fitting", m, "\n")
  cf <- conf
  if(m %in% names(dsemSpecs)){
    cf$stockRecruitmentModelCode <- 3
    cf$dsem_specification <- dsemSpecs[[m]]
  }else{
    cf$stockRecruitmentModelCode <- as.integer(sub("^sr", "", m))
  }
  if( m == "dsem0" ){
    randomVars = c("logN", "logF", "x_tj", "missing", "mu_j")
    dsem_variance = "conditional"
  }else{
    randomVars = NULL
    dsem_variance = "marginal"
  }
  sam.fit(dat, cf, defpar(dat, cf), silent = TRUE, dsem_variance = dsem_variance, randomVars = randomVars )
}

## Forecasting further ahead does not change the one-step predictive
## distribution, so one forecast gives every horizon. The dsem gets the
## observed wsc for the forecast years, as SR code 102 does.
predictRec <- function(f, seed){
  lastYear <- max(f$data$years)
  set.seed(seed)
  fc <- forecast(f, fscale = rep(1, nStep + 1), year.base = lastYear, processNoiseF = FALSE,
                 useRproc = TRUE, nosim = nSim, dsemFuture = wscTs)
  t(sapply(seq_len(nStep), function(h){
    q <- quantile(fc[[h + 1]]$rec, c(0.5, 0.025, 0.975), names = FALSE)
    c(step = h, year = lastYear + h, pred = q[1], low = q[2], high = q[3])
  }))
}

fits <- lapply(modelNames, fitModel)
names(fits) <- modelNames
lapply( fits, \(x) x$opt$par )

recPred <- lapply(names(fits), function(m){
  cat("Running", nPeel, "peels for", m, "\n")
  if( m == "dsem0" ){
    randomVars = c("logN", "logF", "x_tj", "missing", "mu_j")
    dsem_variance = "conditional"
  }else{
    randomVars = NULL
    dsem_variance = "marginal"
  }
  peels <- retro(fits[[m]], year = nPeel, dsem_variance = dsem_variance, randomVars = randomVars)
  #
  res <- as.data.frame(do.call(rbind, lapply(seq_len(nPeel), function(k) predictRec(peels[[k]], seedBase + k))))
  res <- res[res$year %in% fits[[m]]$data$years, ]
  res <- res[order(res$step, res$year), ]
  full <- rectable(fits[[m]])[as.character(res$year), , drop = FALSE]
  res$full <- full[, "Estimate"]
  res$fullLow <- full[, "Low"]
  res$fullHigh <- full[, "High"]
  res$logErr <- log(res$pred) - log(res$full)
  res
})
names(recPred) <- names(fits)

predYears <- tapply(recPred[[1]]$year, recPred[[1]]$step, range, simplify = FALSE)
rmse <- sapply(recPred, function(r) tapply(r$logErr, r$step, function(e) sqrt(mean(e^2))))
out <- unlist(lapply(seq_len(nStep), function(h)
  sprintf("%-11s RMSE log(R) %s-year-ahead %d-%d: %.3f", sub("^sr", "SR code ", modelNames),
          stepName[h], predYears[[h]][1], predYears[[h]][2], rmse[h, ])))
writeLines(out, resFile)
