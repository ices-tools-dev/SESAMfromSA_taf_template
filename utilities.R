# utilities.R - functions to set up, fit and plot SESAM
# SESAMfromSA_taf_template/utilities.R
#
# Converted from src/sesam.R, src/plotscript.R, src/extraPlots.R and
# src/common.R of the run NP_Sep2025_bench_final on stockassessment.org.
# Model settings are in config.R.

## -- model --------------------------------------------------------------------

# Set up the TMB data, parameters and map for SESAM.
#   obs, aux: data tables from data.R
#   leaveout: fleet to leave out (leave-one-out run)
#   peel:     number of years to remove (retrospective run)
sesam_setup <- function(obs, aux, leaveout = NULL, peel = NULL) {
  qfrac <- quarter_frac
  keyVarObs <- key_var_obs
  keyLogQ <- key_log_q

  if (!is.null(leaveout)) {
    qfrac <- qfrac[-leaveout]
    obs <- subset(obs, fleet != leaveout)
    obs$fleet[obs$fleet > leaveout] <- obs$fleet[obs$fleet > leaveout] - 1
  }

  if (!is.null(peel)) {
    maxY <- max(obs$t1) - peel
    maxYs <- aggregate(t1 ~ fleet, data = obs, FUN = max)
    for (f in 1:max(obs$fleet)) {
      obs <- subset(obs, !(t1 > (maxYs[f, 2] - peel) & fleet == f))
    }
    aux <- aux[aux$t1 <= maxY, ]
  }

  names(aux) <- paste0("aux", names(aux))
  # SXSA multiplies M with DT, so M in SESAM must be 1/DT larger
  aux$auxM <- 4 * aux$auxM
  aux$auxM <- MMULT * aux$auxM

  # time steps with big jumps in total catch
  obsc <- subset(obs, fleet == 1)
  cn <- xtabs(obs ~ t1 + ageFrom, data = obsc)
  cw <- xtabs(auxCW ~ auxt1 + auxage, data = aux)
  tc <- rowSums(cn * cw)

  bigjump <- rep(0, length(tc) + 1)
  jump <- rep(0, length(tc) + 1)
  for (i in 5:length(tc)) {
    jump[i] <- abs(log(tc[i] + 1) - log(tc[i - 4] + 1))
    if (jump[i] > JUMPLIMIT) {
      bigjump[i] <- 1
    }
  }

  data <- c(as.list(obs), as.list(aux))

  data$auxbigjump <- bigjump
  data$times <- sort(unique(c(data$t1, data$t2, data$auxt1, data$auxt2)))

  data$ages <- sort(unique(c(data$ageFrom, data$ageTo)))
  data$bday <- 0.0
  data$jumpmult <- c(JUMPMULT, JUMPMULT) # only second value is used
  getidx <- function(a, t, eps = 0.0001) {
    which(((t > (data$auxt1 - eps)) & (t < (data$auxt2 - eps))) &
      (a == data$auxage)) - 1
  }

  data$mapaux <- outer(data$ages, data$times, Vectorize(getidx, c("a", "t")))
  # quarter 4 aux missing, copy from last year
  data$mapaux[, ncol(data$mapaux)] <- data$mapaux[, ncol(data$mapaux) - 4]
  data$mapaux <- matrix(unlist(data$mapaux), nrow = nrow(data$mapaux),
                        ncol = ncol(data$mapaux))

  # coupling of observation variances
  data$keyVarObs <- keyVarObs
  data$keyVarObs[] <- as.numeric(as.factor(data$keyVarObs)) - 1
  if (!is.null(leaveout)) {
    data$keyVarObs <- data$keyVarObs[-leaveout, ]
    data$keyVarObs[] <- as.numeric(as.factor(data$keyVarObs)) - 1
  }

  data$keyVarLogN <- key_var_log_n
  data$keyLogFsta <- key_log_fsta
  data$keyVarLogF <- key_var_log_f

  # coupling of catchabilities
  data$keyLogQ <- keyLogQ
  data$keyLogQ[] <- as.numeric(as.factor(data$keyLogQ)) - 1
  if (!is.null(leaveout)) {
    data$keyLogQ <- data$keyLogQ[-leaveout, ]
    data$keyLogQ[] <- as.numeric(as.factor(data$keyLogQ)) - 1
  }

  data$idx1 <- match(data$t1, data$times) - 1
  data$idx2 <- match(data$t2, data$times) - 1
  data$fbarrange <- fbar_range

  getlagback <- function(t, lag = 1.0, eps = 0.01) {
    ret <- which((t > (data$times + lag - eps)) & (t < (data$times + lag + eps)))
    ifelse(length(ret) == 0, NA, ret)
  }
  data$maplagR <- sapply(data$times, Vectorize(getlagback, c("t"))) - 1

  data$maplagF <- rbind(c(NA, 1:(length(data$times) - 1) - 1), data$maplagR)
  data$recruitTimes <- rep(c(0, 0, 1, 0), length.out = length(data$times))

  # detection limit by fleet: half of the smallest positive observation
  data$eps <- unlist(lapply(split(data$obs, data$fleet),
                            function(x) min(x[x > 0]))) / 2
  data$quarterFrac <- qfrac

  data$quarterObs <- (data$t1 - floor(data$t1)) * 4 + 1
  data$quarter <- (data$times - floor(data$times)) * 4 + 1

  param <- list()
  param$logSdLogFsta <- rep(0, max(data$keyVarLogF) + 1)
  param$logSdLogN <- rep(1, max(data$keyVarLogN) + 1)
  param$logSdLogObs <- rep(0, max(data$keyVarObs, na.rm = TRUE) + 1)
  param$logQ <- rep(0, max(data$keyLogQ, na.rm = TRUE) + 1)
  param$trans_rho <- .7
  param$logSdLogR <- 1
  param$logF <- matrix(0, ncol = length(data$times), nrow = max(data$keyLogFsta) + 1)
  param$logN <- matrix(0, ncol = length(data$times), nrow = length(data$ages))
  param$logR <- rep(5, length(data$times))

  data$logobs <- log(data$obs)
  for (i in 1:length(data$logobs)) {
    if (data$logobs[i] == -Inf) {
      data$logobs[i] <- log(data$eps[data$fleet[i]] - 1e-4)
    }
  }

  data$noYears <- floor(data$times[length(data$times)] - data$times[1])

  map <- list(logSdLogObs = factor(c(1, 2, NA, 4:length(param$logSdLogObs))))
  param$logSdLogObs[3] <- LSDLC3

  list(data = data, param = param, map = map, obs = obs, aux = aux,
       jump = jump, bigjump = bigjump)
}

# Fit SESAM, with the model engine set in config.R. For "TMB", the DLL
# "sesam" must be loaded.
#   setup: output from sesam_setup()
#   joint: also compute the joint precision, needed for the forecast
sesam_fit <- function(setup, joint = FALSE) {
  data <- setup$data

  if (model_engine == "RTMB") {
    obj <- sesam_rtmb(setup)
  } else {
    obj <- TMB::MakeADFun(data, setup$param, random = c("logF", "logN", "logR"),
                          DLL = "sesam", inner.control = list(maxit = 1000),
                          map = setup$map, silent = TRUE)
  }

  lower <- rep(-Inf, length(obj$par))
  upper <- rep(Inf, length(obj$par))
  lower[grep("^logSd", names(obj$par))] <- -4
  upper[grep("^logSd", names(obj$par))] <- 4
  upper[grep("^trans_rho", names(obj$par))] <- 5

  opt <- nlminb(obj$par, obj$fn, obj$gr,
                control = list(eval.max = 1200, iter.max = 900, rel.tol = 1e-10),
                lower = lower, upper = upper)

  if (opt$convergence != 0) warning("model did not converge")

  pl <- obj$env$parList()
  rep <- obj$report()
  jointrep <- NULL
  if (joint) {
    jointrep <- sdreport(obj, getJointPrecision = TRUE, bias.correct = TRUE)
  }
  sdrep <- sdreport(obj, bias.correct = TRUE)

  plsd <- pl
  sel <- which(names(sdrep$par.random) == "logN")
  plsd$logN[, ] <- sqrt(sdrep$diag.cov.random[sel])
  sel <- which(names(sdrep$par.random) == "logF")
  plsd$logF[, ] <- sqrt(sdrep$diag.cov.random[sel])
  sel <- which(names(sdrep$par.random) == "logR")
  plsd$logR <- sqrt(sdrep$diag.cov.random[sel])

  # recruits are in logR in the time steps where logN at age 0 is zero
  estN <- pl$logN
  sel2 <- pl$logN[1, ] == 0
  estN[1, sel2] <- pl$logR[sel2]
  pl$logN <- estN
  sdN <- plsd$logN
  sdN[1, sel2] <- plsd$logR[sel2]
  plsd$logN <- sdN

  sum <- summary(sdrep)
  ssb <- sum[rownames(sum) == "ssb", ]
  tsb <- sum[rownames(sum) == "tsb", ]
  logfbar <- sum[rownames(sum) == "logfbar", ]
  lssb <- sum[rownames(sum) == "logssb", ]
  ltsb <- sum[rownames(sum) == "logtsb", ]
  logfbar.y <- sum[rownames(sum) == "logfbarY", ]

  list(
    obj = obj, opt = opt, pl = pl, plsd = plsd, rep = rep, sdrep = sdrep,
    jointrep = jointrep, sum = sum,
    SSB = ssb[, 1],
    SSB.lo = exp(lssb[, 1] - 2 * lssb[, 2]),
    SSB.hi = exp(lssb[, 1] + 2 * lssb[, 2]),
    TSB = tsb[, 1],
    TSB.lo = exp(ltsb[, 1] - 2 * ltsb[, 2]),
    TSB.hi = exp(ltsb[, 1] + 2 * ltsb[, 2]),
    FBAR = exp(logfbar[, 1]),
    FBAR.lo = exp(logfbar[, 1] - 2 * logfbar[, 2]),
    FBAR.hi = exp(logfbar[, 1] + 2 * logfbar[, 2]),
    fbar.y = exp(logfbar.y[, 1]),
    fbar.y.lo = exp(logfbar.y[, 1] - 2 * logfbar.y[, 2]),
    fbar.y.hi = exp(logfbar.y[, 1] + 2 * logfbar.y[, 2])
  )
}

# One-step-ahead residuals, conditioning on the first 12 observations.
# Observations below the detection limit get randomized residuals.
sesam_osa <- function(fit, setup, mycond = 1:12) {
  data <- setup$data
  obs <- setup$obs
  epsfleet <- data$eps[data$fleet]

  set.seed(123)
  subset <- (max(mycond) + 1):length(data$obs)
  if (model_engine == "RTMB") {
    # RTMB finds the observations (OBS) and keep indicator itself
    OSA <- RTMB::oneStepPredict(fit$obj, discrete = FALSE, parallel = FALSE,
                                subset = subset, conditional = mycond)
  } else {
    OSA <- TMB::oneStepPredict(fit$obj, "logobs", "keep", discrete = FALSE,
                               parallel = FALSE, subset = subset,
                               conditional = mycond)
  }

  OSA$mnll <- diff(c(0, OSA$nll))
  OSA$Px <- exp(-OSA$mnll)
  OSA$isLTeps <- !is.na(data$obs[-mycond]) & data$obs[-mycond] < epsfleet[-mycond]
  OSA$Px[OSA$isLTeps][OSA$Px[OSA$isLTeps] > 1] <- 1
  nr <- sum(OSA$isLTeps)
  rand <- runif(nr, max = OSA$Px[OSA$isLTeps])
  OSA$residual[OSA$isLTeps] <- qnorm(rand)

  OSA$fleet <- obs$fleet[-mycond]
  OSA$year <- obs$t1[-mycond]
  OSA$age <- obs$ageFrom[-mycond]
  OSA$quarter <- ((OSA$year - floor(OSA$year)) * 4) + 1
  attr(OSA, "mycond") <- mycond
  OSA
}

rmvnorm <- function(n = 1, mu, Sigma) {
  p <- length(mu)
  if (!all(dim(Sigma) == c(p, p))) {
    stop("incompatible arguments")
  }
  idx <- diag(Sigma) > .Machine$double.xmin
  L <- matrix(0, p, p)
  if (any(idx)) {
    L[idx, idx] <- chol(Sigma[idx, idx])
  }
  X <- matrix(rnorm(p * n), n)
  X <- drop(mu) + t(X %*% L)
  if (n == 1) {
    drop(X)
  } else {
    t(X)
  }
}

# Survival process residuals: one draw from the distribution of residN, by
# time step (rows) and age (columns)
sesam_process_residuals <- function(fit, setup) {
  sdrep <- fit$sdrep
  idx <- which(names(sdrep$value) == "residN")
  residN <- rmvnorm(1, mu = sdrep$value[idx], Sigma = sdrep$cov[idx, idx])
  residNmat <- matrix(residN, ncol = 4)
  sel0 <- which(residNmat[, 1] == 0)
  residNmat[sel0, 1] <- NA
  residNmat <- residNmat[-1, ]
  rownames(residNmat) <- setup$data$times[-1]
  colnames(residNmat) <- 0:3
  residNmat
}

# AIC
AIC.sesam <- function(x) 2 * x$objective + 2 * length(x$par)

# Recruitment estimates in Q3, with approximate 95% intervals
sesam_recruitment <- function(fit) {
  sel <- seq(3, ncol(fit$pl$logN), by = 4)
  logrecr <- fit$pl$logN[1, sel]
  logrecr.sd <- fit$plsd$logN[1, sel]
  list(sel = sel, logrecr = logrecr,
       logrecr.lo = logrecr - 2 * logrecr.sd,
       logrecr.hi = logrecr + 2 * logrecr.sd)
}

# Mohn's rho of a quantity in one quarter.
#   base: estimate from the full run, peels: list of estimates from the peels
sesam_mohn <- function(base, peels, data, quarter = 3) {
  sel <- seq(quarter, length(data$times), by = 4)
  df <- data.frame(base = base[sel],
                   sapply(peels, function(x) x[sel]),
                   row.names = data$times[sel])
  names(df) <- c("base", paste0("peel", seq_along(peels)))
  icesAdvice::mohn(df)
}

## -- plots --------------------------------------------------------------------

uncertaintyPlot <- function(x, y, lower, upper, r = 0/256, g = 0/256, b = 128/256, ...) {
  plot(x, y, lwd = 3, col = rgb(r, g, b, 1),
       ylim = c(min(lower, na.rm = TRUE), max(upper, na.rm = TRUE)), ...)
  grid(col = "darkgray")
  fin <- which(is.finite(lower))
  polygon(c(x[fin], rev(x[fin])), c(lower[fin], rev(upper[fin])),
          col = rgb(r, g, b, 0.4), border = NA)
  lines(x, y, lwd = 3, lty = 1, col = rgb(r, g, b, 1))
}

# bubble plot, negative values filled red, positive values open blue
bp <- function(x, y, v, scale = 3, ...) {
  plot(x, y, cex = sqrt(abs(v)) * scale, col = ifelse(v < 0, "tomato2", "blue"),
       pch = ifelse(v < 0, 16, 1), ...)
  points(x[v > 0], y[v > 0], cex = sqrt(v[v > 0]) * scale, col = "blue", pch = 1, ...)
}

y2q <- function(x) (x - floor(x)) * 4 + 1
