# output.R - Extract results of interest, write TAF output tables
# SESAMfromSA_taf_template/output.R

# Before: model/fit.rds, model/retro.rds, model/leaveout.rds,
#         model/forecast.rds
# After:  output/*.csv

source("config.R")
source("utilities.R")

mkdir("output")

# LOAD model results
m <- readRDS("model/fit.rds")
setup <- m$setup
fit <- m$fit
data <- setup$data
retro <- readRDS("model/retro.rds")
fc <- readRDS("model/forecast.rds")

# table with the time step as first column
time_table <- function(x, times = data$times) {
  cbind(Time = times, as.data.frame(x, check.names = FALSE))
}

## -- summary ------------------------------------------------------------------

# recruitment in Q3 and yearly Fbar in Q1, NA in other quarters
rec <- sesam_recruitment(fit)
recruits <- recruits.lo <- recruits.hi <- rep(NA, length(data$times))
recruits[rec$sel] <- exp(rec$logrecr)
recruits.lo[rec$sel] <- exp(rec$logrecr.lo)
recruits.hi[rec$sel] <- exp(rec$logrecr.hi)

fbaryall <- fbaryall.lo <- fbaryall.hi <- rep(NA, length(fit$FBAR))
sel <- seq(1, length(data$times), by = 4)
fbaryall[sel] <- c(fit$fbar.y, NA)
fbaryall.lo[sel] <- c(fit$fbar.y.lo, NA)
fbaryall.hi[sel] <- c(fit$fbar.y.hi, NA)

summary_table <- time_table(data.frame(
  Recruits = recruits, Recruits_Low = recruits.lo, Recruits_High = recruits.hi,
  SSB = fit$SSB, SSB_Low = fit$SSB.lo, SSB_High = fit$SSB.hi,
  TSB = fit$TSB, TSB_Low = fit$TSB.lo, TSB_High = fit$TSB.hi,
  Fbar = fbaryall, Fbar_Low = fbaryall.lo, Fbar_High = fbaryall.hi
))

# means over the time series
qq <- factor(rep(1:4, length = length(fit$SSB)))
summary_means <- data.frame(
  Quantity = c("Avg. recruitment", "Geom. mean recruitment", "Median recruitment",
               paste("Avg SSB Q", 1:4), paste("Avg TSB Q", 1:4), "Avg. FBAR"),
  Value = c(mean(exp(rec$logrecr)), exp(mean(rec$logrecr)), median(exp(rec$logrecr)),
            tapply(fit$SSB, qq, mean), tapply(fit$TSB, qq, mean),
            mean(fbaryall, na.rm = TRUE))
)

## -- stock numbers, fishing mortality, catchability -------------------------

natage <- t(exp(fit$pl$logN))
natage[, 1][natage[, 1] < 1] <- 0
colnames(natage) <- data$ages
natage <- time_table(natage)

fatage <- t(exp(fit$pl$logF))
colnames(fatage) <- paste0(1:ncol(fatage) + min(data$ages) - 1,
                           c(rep("", ncol(fatage) - 1), "+"))
fatage <- time_table(fatage)

key <- data$keyLogQ
o <- order(key[is.finite(key)])
logQ <- fit$sum[grep("logQ", rownames(fit$sum)), 1:2]
mylogQ <- logQ[key[is.finite(key)][o] + 1, ]
catchability <- data.frame(
  Fleet = row(key)[is.finite(key)][o],
  Age = data$ages[col(key)[is.finite(key)][o]],
  Catchability = exp(mylogQ[, 1]),
  Low = exp(mylogQ[, 1] - 2 * mylogQ[, 2]),
  High = exp(mylogQ[, 1] + 2 * mylogQ[, 2])
)

## -- model fit ----------------------------------------------------------------

likelihood <- data.frame(
  NegLogLik = fit$opt$objective,
  Parameters = length(fit$opt$par),
  AIC = AIC.sesam(fit$opt)
)

parameters <- data.frame(
  Parameter = names(fit$sdrep$par.fixed),
  Estimate = fit$sdrep$par.fixed,
  StdErr = sqrt(diag(fit$sdrep$cov.fixed))
)

# observed and predicted total catch in weight, by quarter
times_obs <- unique(data$t1)
total_catch <- data.frame(Time = times_obs, Observed = NA, Predicted = NA)
for (i in seq_along(times_obs)) {
  sel <- which(data$fleet == 1 & data$t1 == times_obs[i])
  auxsel <- which(data$auxt1 == times_obs[i])
  total_catch$Predicted[i] <- sum(exp(fit$rep$predObs[sel]) * data$auxCW[auxsel])
  total_catch$Observed[i] <- sum(data$obs[sel] * data$auxCW[auxsel])
}

## -- diagnostics --------------------------------------------------------------

# Mohn's rho in Q3, as on stockassessment.org
mohns_rho <- data.frame(
  SSB = sesam_mohn(fit$SSB, lapply(retro, `[[`, "SSB"), data),
  Fbar = sesam_mohn(fit$FBAR, lapply(retro, `[[`, "FBAR"), data),
  Recruitment = sesam_mohn(exp(fit$pl$logN[1, ]),
                           lapply(retro, function(x) exp(x$pl$logR)), data)
)

# p-values of t-tests for bias in the survival process residuals, by quarter
residN <- m$residN
residQ <- y2q(as.numeric(rownames(residN)))
process_bias_p <- t(sapply(1:4, function(q) {
  apply(residN[residQ == q, ], 2, function(x) {
    ifelse(any(!is.na(x)), t.test(na.omit(x))$p.value, NA)
  })
}))
process_bias_p <- cbind(Quarter = 1:4, as.data.frame(process_bias_p, check.names = FALSE))

# p-values of tests for bias (t-test) and variance (chi-square test against
# variance 1) of the OSA residuals, by fleet and age
chisqtest <- function(x, testvar = 1) {
  n <- length(x)
  1 - pchisq((n - 1) * var(x) / testvar, n - 1)
}
OSA <- m$OSA
if (!is.null(OSA)) {
  restab <- xtabs(residual ~ year + age + fleet, data = OSA)
  restab[restab == 0] <- NA
  ages <- sort(unique(setup$obs$ageFrom))
  fleets <- sort(unique(setup$obs$fleet))
  osa_bias_p <- osa_variance_p <-
    matrix(NA, nrow = length(fleets), ncol = length(ages),
           dimnames = list(fleets, ages))
  for (fl in fleets) {
    for (a in ages) {
      x <- restab[, a + 1, fl]
      if (!all(is.na(x))) {
        osa_bias_p[fl, a + 1] <- t.test(x)$p.value
        osa_variance_p[fl, a + 1] <- chisqtest(na.omit(x))
      }
    }
  }
  osa_bias_p <- cbind(Fleet = fleets, as.data.frame(osa_bias_p, check.names = FALSE))
  osa_variance_p <- cbind(Fleet = fleets, as.data.frame(osa_variance_p, check.names = FALSE))
}

## -- forecast -----------------------------------------------------------------

reference_points <- fc$refpts

forecast_tables <- lapply(names(fc$forecasts), function(nm) {
  tab <- fc$forecasts[[nm]]$forecasttab
  cbind(Forecast = nm, Time = rownames(tab), tab, row.names = NULL)
})
forecast <- do.call(rbind, forecast_tables)
names(forecast) <- c("Forecast", "Time", "Fbar", "SSB", "SSB_5th_quantile", "Median_catch")

forecast_scaling <- data.frame(
  Forecast = names(fc$forecasts),
  F_scaling = sapply(fc$forecasts, function(x) x$scaling[1])
)

forecast_catch_weights <- as.data.frame.matrix(fc$forecasts$sq$CWpred$CW)
forecast_catch_weights <- cbind(Age = rownames(forecast_catch_weights), forecast_catch_weights)
names(forecast_catch_weights)[-1] <- paste0("Q", names(forecast_catch_weights)[-1])

forecast_M <- fc$avgM

## -- write --------------------------------------------------------------------

write.taf(
  c("summary_table", "summary_means", "natage", "fatage", "catchability",
    "likelihood", "parameters", "total_catch", "mohns_rho", "process_bias_p",
    "reference_points", "forecast", "forecast_scaling",
    "forecast_catch_weights", "forecast_M"),
  dir = "output"
)
if (!is.null(OSA)) {
  write.taf(c("osa_bias_p", "osa_variance_p"), dir = "output")
}
