# utilities_rtmb.R - SESAM model in RTMB
# SESAMfromSA_taf_template/utilities_rtmb.R
#
# Converted from sesam.cpp (Seasonal State-space assessment model,
# Copyright (c) 2015, Casper W. Berg and Anders Nielsen), line by line.
# The data indices (mapaux, keys, idx1, idx2, maplagF) are 0-based, as in the
# C++ code, so 1 is added when indexing.

# Array of zeros to fill with values: AD if `like` is AD (while taping), so
# values reported by obj$report() are numeric
zeros <- function(dim, like) {
  x <- if (length(dim) == 1) numeric(dim) else array(0, dim)
  if (inherits(like, "advector")) advector(x) else x
}

# Negative log likelihood of SESAM. Data are taken from the environment the
# function is created in, see sesam_rtmb().
sesam_nll <- function(parms) {
  getAll(data, parms, warn = FALSE)

  # observations, with the keep indicator used for OSA residuals. keep also
  # applies to censored observations, as in sesam.cpp, so it is applied here
  # rather than by RTMB's OSA methods.
  logobs <- OBS(logobs)
  if (inherits(logobs, "osa")) {
    keep <- logobs@keep[, 1]
    logobs <- logobs@x
  } else {
    keep <- rep(1, length(logobs))
  }

  timeSteps <- length(times)
  stateDimF <- nrow(logF)
  stateDimN <- nrow(logN)
  nobs <- length(obs)
  rho <- 2 / (1 + exp(-2 * trans_rho)) - 1
  sdLogFsta <- exp(logSdLogFsta)
  sdLogN <- exp(logSdLogN)
  sdLogR <- exp(logSdLogR)
  sdLogObs <- exp(logSdLogObs)
  timeEps <- 1e-6

  ans <- 0

  ## F process
  fcor <- diag(stateDimF) + 0 * rho
  for (i in seq_len(stateDimF)) {
    for (j in seq_len(i - 1)) {
      fcor[i, j] <- rho^abs(i - j)
      fcor[j, i] <- fcor[i, j]
    }
  }
  fsd <- sdLogFsta[keyVarLogF + 1]
  fvar <- outer(fsd, fsd) * fcor

  for (i in 2:timeSteps) {
    lag <- maplagF[2, i]
    if (!is.na(lag)) {
      sqrtStep <- sqrt(times[i] - times[lag + 1])
      if (auxbigjump[i] > 0) sqrtStep <- sqrtStep * jumpmult[auxbigjump[i] + 1]
      ans <- ans - dmvnorm((logF[, i] - logF[, lag + 1]) / sqrtStep, 0, fvar, log = TRUE) +
        stateDimF * log(sqrtStep)
    }
  }

  ## Fbar, quarterly and yearly
  fbarAges <- which(ages <= fbarrange[2] & ages >= fbarrange[1])
  fbar <- colSums(exp(logF[fbarAges, , drop = FALSE])) / (fbarrange[2] - fbarrange[1] + 1)
  logfbar <- log(fbar)

  newyear <- function(tt1, tt2) {
    (tt1 - floor(tt2) + timeEps) < bday && (tt2 - floor(tt2) + timeEps) > bday
  }
  logfbarY <- zeros(noYears, trans_rho)
  tmp <- fbar[1]
  idx <- 1
  tmpidx <- 1
  for (i in 2:timeSteps) {
    if (newyear(times[i - 1], times[i])) {
      logfbarY[idx] <- log(tmp / tmpidx)
      idx <- idx + 1
      tmpidx <- 0
      tmp <- 0
    }
    tmp <- tmp + fbar[i]
    tmpidx <- tmpidx + 1
  }

  ## SSB and TSB, from logN before age 0 is overwritten below
  mapaux1 <- mapaux + 1
  ssb <- colSums(exp(logN) * matrix(auxPM[mapaux1] * auxSW[mapaux1], nrow = stateDimN))
  logssb <- log(ssb)
  tsb <- colSums(exp(logN) * matrix(auxSW[mapaux1], nrow = stateDimN))
  logtsb <- log(tsb)

  ## Recruitment
  firstR <- which(recruitTimes == 1)[1]
  for (i in seq_len(firstR - 1)) {
    ans <- ans - dnorm(logR[i], -3, 0.1, log = TRUE)
  }
  lastR <- firstR
  for (i in (firstR + 1):timeSteps) {
    if (recruitTimes[i] == 1) {
      ans <- ans - dnorm(logR[i], logR[lastR], sdLogR, log = TRUE)
      lastR <- i
    } else {
      ans <- ans - dnorm(logR[i], -3, 0.1, log = TRUE)
    }
  }

  ## N process. Age 0 in time steps with recruitment gets a N(0, 1) prior and
  ## is then overwritten.
  nsd <- sdLogN[keyVarLogN + 1]
  ans <- ans - dnorm(logN[1, 1], 0, 1, log = TRUE)
  logN[1, 1] <- logR[1]
  residN <- zeros(c(timeSteps, stateDimN), trans_rho)
  for (i in 2:timeSteps) {
    tt1 <- times[i - 1]
    tt2 <- times[i]
    deltat <- tt2 - tt1
    sqrtdeltat <- sqrt(deltat)
    predN <- logN[, i - 1] -
      (exp(logF[keyLogFsta + 1, i - 1]) + auxM[mapaux1[, i - 1]]) * deltat
    if (newyear(tt1, tt2)) {
      ans <- ans - dnorm(logN[1, i], 0, 1, log = TRUE)
      logN[1, i] <- logR[i]
      predN[stateDimN] <- log(exp(predN[stateDimN]) + exp(predN[stateDimN - 1]))
      for (j in (stateDimN - 1):2) {
        predN[j] <- predN[j - 1]
      }
      for (j in 2:stateDimN) {
        ans <- ans - dnorm((logN[j, i] - predN[j]) / sqrtdeltat, 0, nsd[j], log = TRUE) +
          log(sqrtdeltat)
        residN[i, j] <- (logN[j, i] - predN[j]) / (sqrtdeltat * nsd[j])
      }
    } else {
      for (j in 2:stateDimN) {
        ans <- ans - dnorm((logN[j, i] - predN[j]) / sqrtdeltat, 0, nsd[j], log = TRUE) +
          log(sqrtdeltat)
        residN[i, j] <- (logN[j, i] - predN[j]) / (sqrtdeltat * nsd[j])
      }
      if (recruitTimes[i] == 1 || quarter[i] < 4) {
        ans <- ans - dnorm(logN[1, i], 0, 1, log = TRUE)
        logN[1, i] <- log(exp(logR[i]) + exp(predN[1]))
      } else if (quarter[i] == 4) {
        # quarter 4 has survival process error for age 0
        ans <- ans - dnorm((logN[1, i] - predN[1]) / sqrtdeltat, 0, nsd[1], log = TRUE) +
          log(sqrtdeltat)
        residN[i, 1] <- (logN[1, i] - predN[1]) / (sqrtdeltat * nsd[1])
      }
    }
  }

  ## Observations
  predObs <- zeros(nobs, trans_rho)
  predSd <- zeros(nobs, trans_rho)
  dt0 <- times[2] - times[1]
  for (i in seq_len(nobs)) {
    i1 <- idx1[i] + 1
    i2 <- idx2[i] + 1
    f <- fleet[i]
    a1 <- ageFrom[i] - ages[1] + 1
    a2 <- ageTo[i] - ages[1] + 1
    if (f == 1) {
      # catch: Baranov equation, summed over the time steps of the observation
      for (k in i1:(i2 - 1)) {
        dt <- times[k + 1] - times[k]
        for (a in a1:a2) {
          logFa <- logF[keyLogFsta[a] + 1, k]
          zz <- exp(logFa) + auxM[mapaux1[a, k]]
          predObs[i] <- predObs[i] +
            exp(logN[a, k] - log(zz) + log(1 - exp(-zz * dt)) + logFa)
        }
      }
    } else {
      # surveys
      for (a in a1:a2) {
        q <- keyLogQ[f, a]
        if (!is.na(q)) {
          zz <- exp(logF[keyLogFsta[a] + 1, i1]) + auxM[mapaux1[a, i1]]
          predObs[i] <- predObs[i] +
            exp(logN[a, i1] - zz * dt0 * quarterFrac[f] + logQ[q + 1])
        }
      }
    }

    if (!is.na(obs[i])) {
      predObs[i] <- log(predObs[i])
      if (!is.na(keyVarObs[f, a1])) {
        predSd[i] <- sdLogObs[keyVarObs[f, a1] + 1]
      }
      # observations below the detection limit (eps) are censored
      if (obs[i] > eps[f]) {
        ans <- ans - keep[i] * dnorm(logobs[i], predObs[i], predSd[i], log = TRUE)
      } else {
        ans <- ans - keep[i] * log(pnorm(log(eps[f]), predObs[i], predSd[i]))
      }
    }
  }

  ## Prior on F for optimization stability (a density, not a log density,
  ## as in sesam.cpp)
  ans <- ans - sum(dnorm(logF, 0, 20))

  REPORT(predObs)
  REPORT(predSd)
  ADREPORT(ssb)
  ADREPORT(tsb)
  ADREPORT(logssb)
  ADREPORT(logtsb)
  ADREPORT(logfbar)
  ADREPORT(logfbarY)
  ADREPORT(rho)
  ADREPORT(logN)
  ADREPORT(logF)
  ADREPORT(logR)
  ADREPORT(residN)
  ans
}

# Create the RTMB objective function for a SESAM setup
sesam_rtmb <- function(setup) {
  nll <- sesam_nll
  environment(nll) <- list2env(list(data = setup$data), parent = environment(sesam_nll))
  RTMB::MakeADFun(nll, setup$param, random = c("logF", "logN", "logR"),
                  map = setup$map, inner.control = list(maxit = 1000),
                  silent = TRUE)
}
