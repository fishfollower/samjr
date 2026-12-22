##' Internal: GMRF process negative log-density on a year-by-age latent matrix.
##' @keywords internal
##' @noRd
gmrfProcNll <- function(latent, mean, keyMean, logPhi, logSdProc,
                        Wc, Wd, Wp, mode){
  phi   <- exp(logPhi)
  nA    <- ncol(latent); nFull <- nrow(latent)
  Q <- Matrix::Diagonal(nFull * nA) - phi[1] * Wc - phi[2] * Wd
  if(mode == 2) Q <- Q - phi[3] * Wp
  mP <- tcrossprod(rep(1, nFull), mean[keyMean])
  -dgmrf(as.vector(latent - mP), mu = 0, Q = Q, log = TRUE, scale = exp(logSdProc))
}

##' Internal: per-cell log-normal observation negative log-likelihood
##' for a positive observation matrix \code{Wobs} against the first
##' \code{nObs} rows of a log-scale latent matrix \code{logW}.
##' @keywords internal
##' @noRd
logNormalObsNll <- function(logW, Wobs, nObs, logSdObs, keyObsVar){
  logWobs <- logW[1:nObs, , drop = FALSE]
  sdMat <- matrix(exp(logSdObs[keyObsVar]), nObs, ncol(Wobs), byrow = TRUE)
  ok <- !is.na(Wobs)
  -sum(dnorm(log(Wobs[ok]), logWobs[ok], sdMat[ok], log = TRUE))
}

##' Internal: per-cell beta observation negative log-likelihood for a
##' proportion observation matrix \code{Pobs} (values in [0,1]) against
##' the first \code{nObs} rows of a logit-scale latent matrix
##' \code{logitP}. Uses the standard mean / precision parameterisation
##' with \code{prec = plogis(logSdP) * 1000} and SAM's "squash" trick to
##' keep observations strictly inside (0, 1).
##' @keywords internal
##' @noRd
betaObsNll <- function(logitP, Pobs, nObs, logSdP){
  squash <- function(u) (1 - 1e-6) * (u - 0.5) + 0.5
  logitObs <- logitP[1:nObs, , drop = FALSE]
  m    <- plogis(logitObs)
  prec <- plogis(logSdP[1]) * 1000
  a    <- m * prec
  b    <- (1 - m) * prec
  P0   <- ifelse(is.na(Pobs), 0.5, Pobs)
  hi   <- P0 > 0.5
  contrib <- ifelse(hi, dbeta(squash(1 - P0), b, a, log = TRUE), dbeta(squash(P0), a, b, log = TRUE))
  maskNum <- as.numeric(!is.na(Pobs))
  -sum(contrib * maskNum)
}

##' Internal: GMRF + log-normal weight-process contribution.
##' Used for stockWeightModel, catchWeightModel, mortalityModel.
##' @keywords internal
##' @noRd
gmrfWeightContrib <- function(logW, Wobs, nObs, mean, keyMean, logPhi, logSdProc, logSdObs, keyObsVar, Wc, Wd, Wp, mode){
  nll <- gmrfProcNll(logW, mean, keyMean, logPhi, logSdProc, Wc, Wd, Wp, mode) + logNormalObsNll(logW, Wobs, nObs, logSdObs, keyObsVar)
  list(nll = nll, smoothed = exp(logW[1:nObs, , drop = FALSE]))
}

##' Internal: GMRF + beta proportion-process contribution.
##' Used for matureModel.
##' @keywords internal
##' @noRd
gmrfMatureContrib <- function(logitP, Pobs, nObs, mean, keyMean, logPhi, logSdProc, logSdP, Wc, Wd, Wp, mode){
  nll <- gmrfProcNll(logitP, mean, keyMean, logPhi, logSdProc, Wc, Wd, Wp, mode) + betaObsNll(logitP, Pobs, nObs, logSdP)
  list(nll = nll, smoothed = plogis(logitP[1:nObs, , drop = FALSE]))
}

##' Internal: spawning stock biomass per year
##'
##' Vectorised SSB computation. Given N, F, M, SW, MO, PF, PM as year-by-age
##' matrices, returns the per-year SSB on the natural scale.
##' @keywords internal
##' @noRd
ssbFun <- function(N, FF, M, SW, MO, PF, PM){
  X <- SW * MO * N * exp(-PF * FF - PM * M)
  as.vector(X %*% rep(1, ncol(X)))
}

##' Internal: build the samjr RTMB likelihood closure
##'
##' Returns a function of the parameter list that computes the negative
##' joint log likelihood (jnll), reports the per-fleet observation covariance
##' matrices and predicted observations, and ADREPORTs \code{logssb},
##' \code{logfbar}, \code{logR}, \code{logCatch}.
##' @param dat the flattened \code{dat} list from \code{toJrDat}.
##' @param logSRfun optional custom stock-recruitment function of \code{(S, pv)}
##'   returning predicted log-recruitment. When supplied it overrides the
##'   \code{srmode} recruitment and is evaluated as \code{logSRfun(ssbLag,
##'   logSRpar)} inside the AD tape.
##' @keywords internal
##' @noRd
makeJrLikelihood <- function(dat, conf, logSRfun = NULL){
  naObs <- is.na(dat$logobs)
  # placeholder so OBS() sees a complete data vector; the values come from 'missing'
  dat$logobs[naObs] <- 0
  function(par){
    # RTMB's checkConsistency passes logobs as a parameter; OBS() picks it up from its own store
    getAll(par[names(par) != "logobs"], dat)
    resFlag <- if(is.null(dat$resFlag)) 0L else as.integer(dat$resFlag)
    logobs <- OBS(logobs)
    osaMode <- inherits(logobs, "osa")
    simMode <- inherits(logN, "simref")
    if(length(missing) > 0 && !osaMode && !simMode){
      logobs <- AD(logobs)
      logobs[naObs] <- missing
    }
    nobs <- length(logobs)
    nrow <- nrow(M)
    ncol <- ncol(M)
    sdR <- exp(logSdLogN[1])
    sdS <- exp(logSdLogN[2])
    sdF <- exp(logsdF[keyVarFperState])
    sdO <- exp(logSdLogObs)
    nF <- ncol(logF)
    eyeF <- diag(nF)
    if(fcormode == 0){
      corMatF <- eyeF
    }
    if(fcormode == 1){
      rhoF <- 2 * plogis(itrans_rho[1]) - 1
      onesF <- matrix(1, nF, nF)
      corMatF <- onesF * rhoF + eyeF * (1 - rhoF)
    }
    if(fcormode == 2){
      rhoF <- 2 * plogis(itrans_rho[1]) - 1
      distF <- abs(outer(seq_len(nF), seq_len(nF), "-"))
      corMatF <- rhoF^distF
    }
    SigmaF <- tcrossprod(sdF, sdF) * corMatF
    if(simMode){
      if(stockWeightModel + catchWeightModel + matureModel + mortalityModel > 0 || srmode == 3 || any(isTag))
        stop("Full simulation not implemented for biology process models, dsem or tag fleets")
      simF <- logF$orig
      for(y in 2:nrow) simF[y, ] <- samRmvnorm(1, simF[y - 1, ], SigmaF)
      logF[] <- simF
      logF <- simF
    }
    hasF  <- keyF > 0
    logFF <- AD(matrix(0, nrow = nrow(logF), ncol = length(keyF)))
    logFF[, hasF] <- logF[, keyF[hasF]]
    F <- exp(logFF)
    F[, !hasF] <- 0

    jnll <- 0
    if(osaMode){
      # wide priors (as in SAM) keep these identifiable while no data term is switched on
      jnll <- jnll - sum(dnorm(logN[1, ], 0, 10, log = TRUE))
      jnll <- jnll - sum(dnorm(logF[1, ], 0, 10, log = TRUE))
      jnll <- jnll - sum(dnorm(missing, 0, 10, log = TRUE))
    }

    if(stockWeightModel >= 1){
      sw <- gmrfWeightContrib(logSW, SW, swNobs, meanLogSW, keyStockWeightMean, logPhiSW, logSdProcLogSW, logSdLogSW, keyStockWeightObsVar, Wc, Wd, Wp, stockWeightModel)
      jnll <- jnll + sw$nll
      SW <- sw$smoothed
      ADREPORT(logSW)
    }
    if(catchWeightModel >= 1){
      cw <- gmrfWeightContrib(logCW, CW, cwNobs, meanLogCW, keyCatchWeightMean, logPhiCW, logSdProcLogCW, logSdLogCW, keyCatchWeightObsVar, Wc, Wd, Wp, catchWeightModel)
      jnll <- jnll + cw$nll
      CW <- cw$smoothed
      ADREPORT(logCW)
    }
    if(matureModel >= 1){
      mo <- gmrfMatureContrib(logitMO, MO, moNobs, meanLogitMO, keyMatureMean, logPhiMO, logSdProcLogitMO, logSdMO, Wc, Wd, Wp, matureModel)
      jnll <- jnll + mo$nll
      MO <- mo$smoothed
      ADREPORT(logitMO)
    }
    if(mortalityModel >= 1){
      nmRes <- gmrfWeightContrib(logNM, M, nmNobs, meanLogNM, keyMortalityMean, logPhiNM, logSdProcLogNM, logSdLogNM, keyMortalityObsVar, Wc, Wd, Wp, mortalityModel)
      jnll <- jnll + nmRes$nll
      M <- nmRes$smoothed
      ADREPORT(logNM)
    }

    if(simMode){
      simN <- logN$orig
      rho <- if(srmode %in% c(62, 102)) 2 * plogis(ar1par[2]) - 1 else 0
      if(srmode %in% c(62, 102)) simN[1, 1] <- rnorm(1, ar1par[1], sdR / sqrt(1 - rho^2))
      for(y in 2:nrow){
        z <- simN[y - 1, ] - F[y - 1, ] - M[y - 1, ]
        predS <- z[-ncol]
        predS[ncol - 1] <- log(exp(predS[ncol - 1]) + exp(z[ncol]))
        simN[y, -1] <- rnorm(ncol - 1, predS, sdS)
        ssbL <- ssbFun(exp(simN), exp(logFF), M, SW, MO, PF, PM)[max(y - minAge, 1)]
        prevR <- simN[y - 1, 1]
        predR <- if(!is.null(logSRfun)) logSRfun(ssbL, logSRpar) else switch(as.character(srmode),
          "0"   = prevR,
          "1"   = rickerpar[1] + log(ssbL) - exp(rickerpar[2]) * ssbL,
          "2"   = bhpar[1] + log(ssbL) - log(1.0 + exp(bhpar[2]) * ssbL),
          "62"  = ar1par[1] + rho * (prevR - ar1par[1]),
          "102" = (1 - rho) * (ar1par[1] + ar1par[3] * wsc[y - 1]) + rho * prevR,
          stop("srmode not supported in simulation"))
        simN[y, 1] <- rnorm(1, predR, sdR)
      }
      logN[] <- simN
      logN <- simN
    }

    ssb <- ssbFun(exp(logN), exp(logFF), M, SW, MO, PF, PM)

    yIdx <- 2:nrow
    ssbLag <- ssb[pmax(yIdx - minAge, 1)]
    if(!is.null(logSRfun)){
      pred <- logSRfun(ssbLag, logSRpar)
      jnll <- jnll - sum(dnorm(logN[yIdx, 1], pred, sdR, log = TRUE))
    }else if(srmode == 0){
      pred <- logN[yIdx - 1, 1]
      jnll <- jnll - sum(dnorm(logN[yIdx, 1], pred, sdR, log = TRUE))
    }else if(srmode == 1){
      pred <- rickerpar[1] + log(ssbLag) - exp(rickerpar[2]) * ssbLag
      jnll <- jnll - sum(dnorm(logN[yIdx, 1], pred, sdR, log = TRUE))
    }else if(srmode == 2){
      pred <- bhpar[1] + log(ssbLag) - log(1.0 + exp(bhpar[2]) * ssbLag)
      jnll <- jnll - sum(dnorm(logN[yIdx, 1], pred, sdR, log = TRUE))
    }else if(srmode == 3){
      # Put into matrix
      "[<-" <- ADoverload("[<-")
      #browser()
      x_tj[,'logN1'] = logN[,1]
      #
      xhat_tj = tcrossprod( rep(1,nrow(x_tj)), mu_j )
      model = read_model(
        sem = conf$dsem_specification,
        times = seq_len(nrow(x_tj)),
        variables = colnames(dsem_timeseries),
        covs = colnames(x_tj),
        quiet = TRUE
      )
      ram = dsem_make_matrices(
        beta_p = beta_z,
        model = model,
        times = seq_len(nrow(x_tj)),
        variables = colnames(x_tj)
      )
      Rho_kk = AD(ram$P_kk)
      IminusRho_kk = Matrix::Diagonal(prod(dim(x_tj))) - Rho_kk
      # Assemble variance
      Gamma_kk = AD(ram$G_kk)
      if(getDsemVariance(conf) == "marginal"){
        # Copied from dsem::dsemRTMB
        n_k = nrow(ram$G_kk)
        invIminusRho_kk = solve(IminusRho_kk)
        squared_invIminusRho_kk = invIminusRho_kk
        squared_invIminusRho_kk@x = squared_invIminusRho_kk@x^2
        ones_k1 = matrix(1, nrow=n_k, ncol=1)
        # Calculate diag( t(Gamma) * Gamma )
        squared_Gamma_kk = Gamma_kk
        squared_Gamma_kk@x = squared_Gamma_kk@x^2
        sigma2_k1 = t(squared_Gamma_kk) %*% ones_k1;
        # Rowsums
        margvar_k1 = solve(squared_invIminusRho_kk, sigma2_k1)
        # Rescale IminusRho_kk and Gamma
        invmargsd_kk = invsigma_kk = AD(Diagonal(n_k))
        invmargsd_kk@x = 1 / sqrt(margvar_k1[,1])
        invsigma_kk@x = 1 / sqrt(sigma2_k1[,1])
        IminusRho_kk = invmargsd_kk %*% IminusRho_kk;
        Gamma_kk = invsigma_kk %*% Gamma_kk;
      }
      V_kk = Matrix::t(Gamma_kk) %*% Gamma_kk
      invV_kk = Matrix::solve( V_kk )
      Q_kk = Matrix::t(IminusRho_kk) %*% invV_kk %*% IminusRho_kk
      # Fine from here
      jnll = jnll - dgmrf( as.vector(x_tj), mu = as.vector(xhat_tj), Q = Q_kk, log = TRUE )
      if(resFlag == 1L){
        eps <- solve(Matrix::t(Gamma_kk), IminusRho_kk %*% (as.vector(x_tj) - as.vector(xhat_tj)))
        resR <- eps[(match("logN1", colnames(x_tj)) - 1) * nrow(x_tj) + yIdx]
      }
    }else if(srmode == 62){
      ar1Mu <- ar1par[1]
      ar1Rho <- 2 * plogis(ar1par[2]) - 1
      pred <- ar1Mu + ar1Rho * (logN[yIdx - 1, 1] - ar1Mu)
      jnll <- jnll - dnorm(logN[1, 1], ar1Mu, sdR / sqrt(1 - ar1Rho^2), TRUE)
      jnll <- jnll - sum(dnorm(logN[yIdx, 1], pred, sdR, log = TRUE))
    }else if(srmode == 102){
      ar1Mu <- ar1par[1]
      ar1Rho <- 2 * plogis(ar1par[2]) - 1
      ar1Alpha <- ar1par[3]
      pred <- (1 - ar1Rho) * (ar1Mu + ar1Alpha * wsc[yIdx - 1]) + ar1Rho * logN[yIdx - 1, 1]
      jnll <- jnll - dnorm(logN[1, 1], ar1Mu, sdR / sqrt(1 - ar1Rho^2), TRUE)
      jnll <- jnll - sum(dnorm(logN[yIdx, 1], pred, sdR, log = TRUE))
    }else{
      stop(paste("srmode", srmode, "not implemented"))
    }
    if(resFlag == 1L){
      resN <- AD(matrix(0, nrow = ncol, ncol = nrow - 1L))
      resN[1, yIdx - 1L] <- if(is.null(logSRfun) && srmode == 3) resR else (logN[yIdx, 1] - pred) / sdR
    }

    for(y in 2:nrow){
      for(a in 2:ncol){
        pred <- logN[y - 1, a - 1] - F[y - 1, a - 1] - M[y - 1, a - 1]
        if(a == ncol){
          pred <- log(exp(pred) + exp(logN[y - 1, a] - F[y - 1, a] - M[y - 1, a]))
        }
        jnll <- jnll - dnorm(logN[y, a], pred, sdS, log = TRUE)
        if(resFlag == 1L){
          resN[a, y - 1L] <- (logN[y, a] - pred) / sdS
        }
      }
    }

    if(resFlag == 1L){
      resF <- AD(matrix(0, nrow = nF, ncol = nrow - 1L))
      Lf <- t(chol(SigmaF))
    }
    for(y in 2:nrow){
      jnll <- jnll - dmvnorm(logF[y, ], logF[y - 1, ], SigmaF, log = TRUE)
      if(resFlag == 1L){
        resF[, y - 1L] <- solve(Lf, logF[y, ] - logF[y - 1, ])
      }
    }

    logPred <- AD(numeric(nobs))
    for(i in 1:nobs){
      ff <- aux[i, 2]
      if(fleetTypes[ff] == 5) next
      y <- aux[i, 1] - minYear + 1
      if(fleetTypes[ff] == 3){
        logPred[i] <- log(ssb[y]) + logQ[keyQ[ff, 1]]
        next
      }
      a <- aux[i, 3] - minAge + 1
      Z <- F[y, a] + M[y, a]
      pg <- aux[i, 3] == maxAgePerFleet[ff]
      if(fleetTypes[ff] == 0){
        if(!(pg & maxAgePlusGroup[ff])){
          logPred[i] <- logN[y, a] - log(Z) + log(-expm1(-Z)) + logFF[y, a]
        }else{
          logPred[i] <- -Inf
          for(aa in a: dim(M)[2]){
            ZZ <- F[y, aa] + M[y, aa]
            logPred[i] <- logspace_add(logPred[i],  logN[y, aa] - log(ZZ) + log(-expm1(-ZZ)) + logFF[y, aa])
          }
        }
        if(!is.na(scaleIdxByObs[i])){
          logPred[i] <- logPred[i] - logScale[scaleIdxByObs[i]]
        }
      }else if(fleetTypes[ff] == 2){
        if(!(pg & maxAgePlusGroup[ff])){
          survPred <- logN[y, a] - Z * sampleTimes[ff]
        }else{
          survPred <- -Inf
          for(aa in a: dim(M)[2]){
            survPred <- logspace_add(survPred, logN[y, aa] - (F[y, aa] + M[y, aa]) * sampleTimes[ff])
          } 
        }
        if(!is.null(keyQpow) && !is.na(keyQpow[ff, a]) && keyQpow[ff, a] >= 1){
          survPred <- survPred * exp(logQpow[keyQpow[ff, a]])
        }
        logPred[i] <- logQ[keyQ[ff, a]] + survPred
      }else if(fleetTypes[ff] == 4){
        survPred <- logN[y, a] - Z * sampleTimes[ff]
        if(!is.null(keyQpow) && !is.na(keyQpow[ff, a]) && keyQpow[ff, a] >= 1){
          survPred <- survPred * exp(logQpow[keyQpow[ff, a]])
        }
        logPred[i] <- logQ[keyQ[ff, a]] + log(MO[y, a]) + survPred
      }else{
        stop("Fleet type not implemented")
      }
    }

    predObs <- logPred
    if(osaMode && length(missing) > 0){
      # as in SAM, missing values enter like observations and are switched on by
      # keep; with data 0 the term equals dnorm(missing, logPred, sd)
      predObs[naObs] <- logPred[naObs] - missing
    }
    Slist <- list()
    for(ff in unique(aux[, 2])){
      if(fleetTypes[ff] == 5) next
      sdv <- sdO[na.omit(keySd[ff, ])]
      n <- length(sdv)
      eye <- diag(n)
      if(covType[ff] == 0){
        corMat <- eye
      }
      if(covType[ff] == 1){
        distExt <- exp(logIGARdist[na.omit(keyIGAR[ff, ])])
        dist <- cumsum(c(AD(0), distExt))
        corMat <- AD(diag(n))
        for(i in 2:n){
          for(j in 1:(i - 1)){
            v <- 0.5^(dist[i] - dist[j])
            corMat[i, j] <- v
            corMat[j, i] <- v
          }
        }
      }
      if(covType[ff] == 2){
        idx <- which(ff == unlist(sapply(seq_along(covType), function(g) if(covType[g] == 2) unstructured(fleetDim[g])$parms() + g)))
        corMat <- unstructured(n)$corr(parUS[idx])
      }
      if(!(covType[ff] %in% c(0, 1, 2))){
        stop("Covariance type not implemented")
      }
      S <- tcrossprod(sdv, sdv) * corMat
      Slist[[length(Slist) + 1]] <- S
      hasIdxCor <- any(!is.na(idxCor[ff, ]))
      for(y in unique(aux[, 1])){
        idx <- which((aux[, 2] == ff) & (aux[, 1] == y))
        if(length(idx) == 0) next
        thisCor <- NULL
        if(hasIdxCor){
          yIdx <- which(year == y)
          if(length(yIdx) > 0 && !is.na(idxCor[ff, yIdx]))
            thisCor <- corList[[idxCor[ff, yIdx]]]
        }
        R <- if(!is.null(thisCor)) thisCor
             else if(covType[ff] == 0) diag(length(idx)) else corMat
        effSd <- AD(numeric(length(idx)))
        for(j in seq_along(idx)){
          i <- idx[j]
          a <- if(fleetTypes[ff] == 3) 1L else aux[i, 3] - minAge + 1L
          base <- logSdLogObs[keySd[ff, a]]
          baseSd <- exp(base)
          xtraIdx <- xtraSdIdxByObs[i]
          link <- if(!is.null(predVarObsLink)) predVarObsLink[ff, a] else NA_integer_
          w <- weight[i]
          if(!is.na(w) && fixVarToWeight[ff] == 1){
            effSd[j] <- sqrt(w)
          }else if(!is.na(w)){
            effSd[j] <- baseSd / sqrt(w)
          }else if(!is.na(xtraIdx)){
            effSd[j] <- baseSd * exp(logXtraSd[xtraIdx])
          }else if(!is.na(link) && link >= 1){
            k <- base + (exp(predVarObs[link]) - 1) * logPred[i]
            effSd[j] <- sqrt(log(1 + exp(k)))
          }else{
            effSd[j] <- baseSd
          }
        }
        if(is.null(thisCor) && covType[ff] == 0){
          jnll <- jnll - sum(dnorm(logobs[idx], predObs[idx], effSd, log = TRUE))
        }else{
          Sigma <- tcrossprod(effSd, effSd) * R
          jnll <- jnll - dmvnorm(logobs[idx], predObs[idx], Sigma, log = TRUE)
        }
      }
    }
    if(simMode && length(missing) > 0) missing[] <- logobs[naObs]
    if(any(isTag) && length(logitReleaseSurvival) > 0){
      maxAgeIdx <- length(age)
      for(i in which(isTag & !(osaMode & naObs))){
        y     <- aux[i, 1] - minYear + 1
        a_raw <- aux[i, 3] - minAge + 1
        a     <- if(a_raw > maxAgeIdx) maxAgeIdx else a_raw
        ti    <- tagTypeIdx[i]
        log_pred <- log(tagR[i]) + log(tagNscan[i]) - logN[y, a] - log(1000) + log(plogis(logitReleaseSurvival[ti]))
        log_var_minus_mu <- log_pred - logitRecapturePhi[ti]
        jnll <- jnll - dnbinom_robust(logobs[i], log_pred, log_var_minus_mu, log = TRUE)
      }
    }

    N <- exp(logN)
    Z <- F + M
    cAA <- N * (F / Z) * (1 - exp(-Z))
    CW0 <- ifelse(is.na(CW), 0, CW)
    catchInWeight <- as.vector((cAA * CW0) %*% rep(1, ncol(CW0)))
    logCatch <- log(catchInWeight)
    logssb <- log(ssbFun(N, F, M, SW, MO, PF, PM))
    logR <- logN[, 1]
    fbarMat <- F[, fbarIdx, drop = FALSE]
    fbar <- as.vector(fbarMat %*% rep(1 / length(fbarIdx), length(fbarIdx)))
    logfbar <- log(fbar)
    SW0 <- ifelse(is.na(SW), 0, SW)
    tsbVec <- as.vector((N * SW0) %*% rep(1, ncol(SW0)))
    logtsb <- log(tsbVec)

    REPORT(Slist)
    REPORT(logPred)
    ADREPORT(logssb)
    ADREPORT(logfbar)
    ADREPORT(logR)
    ADREPORT(logCatch)
    ADREPORT(logtsb)
    if(resFlag == 1L){
      ADREPORT(resN)
      ADREPORT(resF)
    }
    jnll
  }
}
