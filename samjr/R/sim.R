##' Simulate observations from a samjr fit
##'
##' With \code{conditional = TRUE} (default), simulates new observation
##' vectors holding every latent state (\code{logN}, \code{logF}, the
##' missing-observation fills, and the biology processes
##' \code{logSW}/\code{logCW}/\code{logitMO}/\code{logNM}) fixed at its
##' estimated value. Only the observation distributions are redrawn.
##'
##' With \code{conditional = FALSE}, simulates from the full model:
##' \code{logF}, \code{logN}, the missing-observation fills and the
##' observations are all redrawn, with the initial states (flat priors) held
##' at their estimates. Not available with the biology process models, dsem
##' recruitment or tag fleets.
##'
##' @param object a fitted \code{sam} object from \code{\link{sam.fit}}.
##' @param nsim number of simulated data sets.
##' @param seed optional random seed.
##' @param full.data if \code{TRUE} (default), each element is a full
##' data list with simulated \code{logobs} replacing the original; if
##' \code{FALSE}, only the raw RTMB simulate output is returned (with
##' \code{conditional = FALSE} this includes the simulated \code{logN} and
##' \code{logF}).
##' @param conditional if \code{TRUE} (default), simulate observations
##' conditional on the estimated states; if \code{FALSE}, simulate states
##' and observations from the full model.
##' @param ... unused.
##' @return a list of length \code{nsim}.
##' @method simulate sam
##' @importFrom stats simulate
##' @export
simulate.sam <- function(object, nsim = 1, seed = NULL, full.data = TRUE, conditional = TRUE, ...){
  if(!is.null(seed)) set.seed(seed)
  data2 <- object$data
  if(conditional){
    if(length(object$pl$missing) > 0){
      naIdx <- which(is.na(data2$logobs))
      data2$logobs[naIdx] <- object$pl$missing
    }
    dat <- toJrDat(data2, object$conf, spinoutYears(object$pl, data2))
    f   <- makeJrLikelihood(dat, object$conf, object$logSRfun)
    parameters <- object$pl
    parameters$missing <- numeric(0)
    objnew <- MakeADFun(f, parameters, random = NULL, silent = TRUE)
    est <- objnew$par
  }else{
    objnew <- object$obj
    est <- objnew$env$last.par.best
  }
  replicate(nsim, {
    sval <- objnew$simulate(est)
    if(full.data){
      out <- c(data2[names(data2) != "logobs"], sval["logobs"])
      attr(out, "fleetNames") <- attr(object$data, "fleetNames")
      out
    }else{
      sval
    }
  }, simplify = FALSE)
}

##' Conditional simulation study for a samjr fit
##'
##' Draws \code{nsim} simulated data sets from a fitted model with
##' \code{\link{simulate.sam}} (latent states held at their estimates)
##' and re-fits the model to each. Returns a \code{samset} with the
##' original fit attached as the reference.
##'
##' @param fit a fitted \code{sam} object.
##' @param nsim number of simulations.
##' @param ncores number of parallel workers; defaults to
##' \code{parallel::detectCores()}.
##' @return a list of length \code{nsim} with class \code{samset}.
##' @importFrom parallel detectCores makeCluster stopCluster clusterEvalQ clusterExport parLapply
##' @export
simstudy <- function(fit, nsim, ncores = parallel::detectCores()){
  simdata <- simulate(fit, nsim = nsim, full.data = TRUE)
  refit <- function(x){
    par0 <- defpar(x, fit$conf, spinoutYears(fit$pl, fit$data))
    for(nm in names(par0)){
      if(nm %in% names(fit$pl) &&
         length(par0[[nm]]) == length(fit$pl[[nm]])){
        par0[[nm]][] <- fit$pl[[nm]]
      }
    }
    sam.fit(x, fit$conf, par0, map = fit$map, silent = TRUE,
            logSRfun = fit$logSRfun, logSRinit = fit$pl$logSRpar)
  }
  if(ncores > 1){
    cl <- parallel::makeCluster(ncores)
    on.exit(parallel::stopCluster(cl))
    libVer <- dirname(path.package("samjr"))
    parallel::clusterExport(cl, varlist = "libVer", envir = environment())
    parallel::clusterEvalQ(cl, library(samjr, lib.loc = libVer))
    runs <- parallel::parLapply(cl, simdata, refit)
  }else{
    runs <- lapply(simdata, refit)
  }
  attr(runs, "fit") <- fit
  class(runs) <- "samset"
  runs
}

##' Consistency check of the Laplace approximation for a samjr fit
##'
##' Runs \code{\link[RTMB]{checkConsistency}} on the fitted model object.
##' Each replicate simulates \code{logF}, \code{logN}, the missing-value
##' fills and the observations from the full model (initial states with flat
##' priors held at their estimates), and evaluates the gradient of the joint
##' and Laplace-approximated marginal likelihood at the true parameters.
##' Not available with the biology process models, dsem recruitment or tag
##' fleets.
##' @param fit a fitted \code{sam} object.
##' @param n number of simulations.
##' @param ... passed to \code{\link[RTMB]{checkConsistency}}.
##' @return a \code{checkConsistency} object; use \code{summary()} for the
##' joint and marginal p-values and the estimated bias.
##' @importFrom RTMB checkConsistency
##' @export
consistency <- function(fit, n = 100, ...){
  checkConsistency(fit$obj, n = n, ...)
}
