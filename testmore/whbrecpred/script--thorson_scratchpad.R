# devtools::install_github( "fishfollower/samjr/samjr@dsem_fixes", force = TRUE )
devtools::install_local( R'(C:\Users\jtuth\Documents\GitHub\fishfollower\samjr2\samjr\samjr)', force = TRUE )
setwd( R'(C:\Users\jtuth\Documents\GitHub\fishfollower\samjr2\samjr\testmore\whbrecpred)' )
library(samjr)

## Models: "sr<code>" fits that SR code, the names in dsemSpecs fit that dsem
## (SR code 3), following the dsem versions of SR codes 0, 62 and 102 in s.R.
## Defaults for the test run; plotscript.R overrides these before sourcing.
if(!exists("modelNames")) modelNames <- c("sr62", "dsem62", "sr102", "dsem102")
if(!exists("nPeel")) nPeel <- 10
if(!exists("resFile")) resFile <- "res.out"
nStep <- 2
stepName <- c("one", "two")
nSim <- 10000
seedBase <- 2026
wscScale <- 1e6
dsemSpecs <- c(
  dsem0 = "
    logN1 -> logN1, 1, NA, 1
    wsc -> logN1, 0, slope
  ",
  dsem62 = "
    logN1 -> logN1, 1, rho, 0.5
  ",
  dsem102 = "
    logN1 -> logN1, 1, rho, 0.5
    wsc -> logN1, 1, slope
  "
)
randomVarsDsem <- c("logN", "logF", "x_tj", "missing")

dat <- read.data.files(".")
dat$wsc <- dat$wsc * wscScale
wscTs <- data.frame(Year = as.integer(rownames(dat$wsc)), wsc = dat$wsc[, 1])
dat$dsem_timeseries <- merge(data.frame(Year = dat$years), wscTs, all.x = TRUE)
#dat$dsem_timeseries <- data.frame(Year = dat$years)
conf <- loadConf(dat, "model.cfg")

fitModel <- function(m){
  cat("Fitting", m, "\n")
  cf <- conf
  if(m %in% names(dsemSpecs)){
    cf$stockRecruitmentModelCode <- 3
    cf$dsem_specification <- dsemSpecs[[m]]
    randomVars = randomVarsDsem
  }else{
    cf$stockRecruitmentModelCode <- as.integer(sub("^sr", "", m))
    randomVars = NULL
  }
  sam.fit(dat, cf, defpar(dat, cf), silent = TRUE, randomVars = randomVars )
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

#
#fits = vector("list", length = length(modelNames))
#fits[[1]] = fitModel(modelNames[1])
#fits[[2]] = fitModel(modelNames[2])
fits = lapply( modelNames, fitModel )
names(fits) <- modelNames
#table(names(fits[[1]]$opt$par))
#table(names(fits[[2]]$opt$par))
#fits[[1]]$opt$par
#fits[[2]]$opt$par

# m = names(fits)[2]
# peels[[1]] is the same for m %in% c(1,2) ... seems right
# but predictRec seems wrong
recPred <- lapply(names(fits), function(m){
  cat("Running", nPeel, "peels for", m, "\n")
  #if(m %in% names(dsemSpecs)){
  #  randomVars = randomVarsDsem
  #}else{
  #  randomVars = NULL
  #}
  peels <- retro(fits[[m]], year = nPeel= # , randomVars = randomVars)
  #
  res <- as.data.frame(do.call(rbind, lapply(seq_len(nPeel), function(k) predictRec(peels[[k]], seedBase + k))))
  res <- res[res$year %in% fits[[m]]$data$years, ]
  res <- res[order(res$step, res$year), ]
  full <- rectable(fits[[m]])[as.character(res$year), , drop = FALSE]
  res$full <- full[, "Estimate"]
  res$fullLow <- full[, "Low"]
  res$fullHigh <- full[, "High"]
  res$logErr <- log(res$pred) - log(res$full)
  # EDITING OUTPUT FOR TESTING
  res
  #peels
})
names(recPred) <- names(fits)

# THESE MATCH AS EXPECTED
recPred[[1]][[10]]$opt$par
recPred[[2]][[10]]$opt$par

if( FALSE ){
  # Forecast does NOT match ... some bug here
  lastYear <- max(recPred[[1]][[1]]$data$years)
  set.seed(123)
  forecast(recPred[[1]][[1]], fscale = rep(1, nStep + 1), year.base = lastYear, processNoiseF = FALSE,
                   useRproc = TRUE, nosim = 3, dsemFuture = wscTs)
  set.seed(123)
  forecast(recPred[[2]][[1]], fscale = rep(1, nStep + 1), year.base = lastYear, processNoiseF = FALSE,
                   useRproc = TRUE, nosim = 3, dsemFuture = wscTs)

  # Test locally
  # One problem is that mu is determinstic, but it has absorbed logR0
  source( R'(C:\Users\jtuth\Documents\GitHub\fishfollower\samjr\samjr\R\forecast.R)')
  source( R'(C:\Users\jtuth\Documents\GitHub\fishfollower\samjr\samjr\R\dsem.R)')
  library(Matrix)
  lastYear <- max(recPred[[2]][[10]]$data$years)
  forecast.sam(recPred[[2]][[10]], fscale = rep(1, nStep + 9), year.base = lastYear, processNoiseF = FALSE,
                   useRproc = TRUE, nosim = 2, dsemFuture = wscTs)
}

predYears <- tapply(recPred[[1]]$year, recPred[[1]]$step, range, simplify = FALSE)
rmse <- sapply(recPred, function(r) tapply(r$logErr, r$step, function(e) sqrt(mean(e^2))))
out <- unlist(lapply(seq_len(nStep), function(h)
  sprintf("%-11s RMSE log(R) %s-year-ahead %d-%d: %.3f", sub("^sr", "SR code ", modelNames),
          stepName[h], predYears[[h]][1], predYears[[h]][2], rmse[h, ])))
writeLines(out, resFile)
