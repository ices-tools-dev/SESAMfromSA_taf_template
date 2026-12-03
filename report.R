# report.R - Prepare plots for report
# SESAMfromSA_taf_template/report.R

# Before: model/fit.rds, model/retro.rds, model/leaveout.rds,
#         model/forecast.rds, output/mohns_rho.csv, output/total_catch.csv,
#         output/osa_bias_p.csv, output/osa_variance_p.csv,
#         output/process_bias_p.csv
# After:  report/*.png

source("config.R")
source("utilities.R")
source("utilities_forecast.R")
library(plot.matrix)
library(ellipse)

mkdir("report")

# LOAD model results
m <- readRDS("model/fit.rds")
setup <- m$setup
fit <- m$fit
OSA <- m$OSA
data <- setup$data
obs <- setup$obs
retro <- readRDS("model/retro.rds")
leaveout <- readRDS("model/leaveout.rds")
fc <- readRDS("model/forecast.rds")
pl <- fit$pl
plsd <- fit$plsd
time <- data$times
fleets <- sort(unique(obs$fleet))
epsfleet <- data$eps[data$fleet]
rec <- sesam_recruitment(fit)

## -- stock summary ------------------------------------------------------------

taf.png("ssb")
uncertaintyPlot(time, fit$SSB / 1000, fit$SSB.lo / 1000, fit$SSB.hi / 1000,
                xlab = "Time", ylab = "SSB", type = "b", cex = .5, las = 1)
dev.off()

taf.png("tsb")
uncertaintyPlot(time, fit$TSB / 1000, fit$TSB.lo / 1000, fit$TSB.hi / 1000,
                xlab = "Time", ylab = "TSB", type = "b", cex = .5, las = 1)
dev.off()

# quarterly Fbar, with yearly Fbar in cyan
taf.png("fbar")
uncertaintyPlot(time, fit$FBAR, fit$FBAR.lo, fit$FBAR.hi,
                xlab = "Time", ylab = "FBAR", type = "b", cex = .5, las = 1)
minY <- min(floor(time))
time.y <- seq(minY, minY + length(fit$fbar.y) - 1, by = 1)
lines(time.y, fit$fbar.y, col = "cyan", lwd = 2)
lines(time.y, fit$fbar.y.lo, col = "cyan", lwd = 2, lty = 2)
lines(time.y, fit$fbar.y.hi, col = "cyan", lwd = 2, lty = 2)
dev.off()

taf.png("recruitment")
uncertaintyPlot(time[rec$sel] - 0.5, exp(rec$logrecr), exp(rec$logrecr.lo),
                exp(rec$logrecr.hi), xlab = "Time", ylab = "Recruitment",
                type = "b", cex = .5, las = 1)
dev.off()

## -- residuals ----------------------------------------------------------------

if (!is.null(OSA)) {
  mycond <- attr(OSA, "mycond")

  # OSA residuals by fleet, residuals of obs below the detection limit as +
  taf.png("residuals_osa")
  par(mfrow = n2mfrow(max(obs$fleet) + 1))
  for (f in fleets) {
    sel <- setdiff(which(data$fleet == f), mycond)
    selOSA <- which(OSA$fleet == f)
    bp(data$t1[sel], data$ageFrom[sel],
       OSA$residual[selOSA] * (!is.na(data$obs[sel]) & (data$obs[sel] > epsfleet[sel])),
       scale = 3, main = paste0("OSA fleet ", f), ylim = c(-1, 4))
    v <- OSA$residual[selOSA] * (!is.na(data$obs[sel]) & (data$obs[sel] < epsfleet[sel]))
    points(data$t1[sel], data$ageFrom[sel], cex = sqrt(abs(v)) * 3, pch = 3,
           col = ifelse(v < 0, "tomato2", "blue"))
  }
  zscale <- 1:4
  plot(zscale, rep(1, 4), cex = sqrt(zscale) * 3, pch = 1, axes = FALSE,
       xlim = c(0, 5), xlab = "", ylab = "")
  text(zscale, rep(1, 4), labels = zscale)
  dev.off()

  # p-values of tests for bias and variance of the residuals
  p.breaks <- c(0, 0.001, 0.05, 0.1, 1)
  palette <- c("#273871", "#5087C1", "#ACCCE4", "#F4FAFE")
  as_pmatrix <- function(file, first) {
    x <- read.taf(file.path("output", file))
    rownames(x) <- x[[first]]
    as.matrix(x[-1])
  }
  bias.p <- as_pmatrix("osa_bias_p.csv", "Fleet")
  variance.p <- as_pmatrix("osa_variance_p.csv", "Fleet")
  process.bias.p <- as_pmatrix("process_bias_p.csv", "Quarter")

  taf.png("residuals_tests")
  op <- par(mfrow = n2mfrow(3), las = 1, mar = c(5, 8, 5, 5))
  plot(apply(t(bias.p), 2, rev), breaks = p.breaks, col = palette,
       fmt.cell = "%.4f", xlab = "Fleet", ylab = "Age", main = "Bias")
  plot(apply(t(variance.p), 2, rev), breaks = p.breaks, col = palette,
       fmt.cell = "%.4f", xlab = "Fleet", ylab = "Age", main = "Variance", key = NULL)
  plot(process.bias.p, breaks = p.breaks, col = palette, fmt.cell = "%.4f",
       xlab = "Age", ylab = "Quarter", main = "Survival process bias")
  par(op)
  dev.off()

  # correlation of OSA residuals between ages
  taf.png("residuals_correlation")
  par(mfrow = n2mfrow(max(obs$fleet)))
  ccolors <- c("#A50F15", "#DE2D26", "#FB6A4A", "#FCAE91", "#FEE5D9", "white",
               "#EFF3FF", "#BDD7E7", "#6BAED6", "#3182BD", "#08519C")
  for (f in fleets) {
    tab <- xtabs(residual ~ year + age, data = subset(OSA, fleet == f))
    tcor <- cor(tab, use = "pairwise.complete.obs")
    plotcorr(tcor, col = ccolors[5 * tcor + 6], main = paste("Fleet", f))
  }
  dev.off()
}

# full conditional residuals
taf.png("residuals_full_conditional")
par(mfrow = n2mfrow(max(obs$fleet)))
for (f in fleets) {
  sel <- which(obs$fleet == f)
  bp(data$t1[sel], data$ageFrom[sel],
     (!is.na(data$obs[sel]) & (data$obs[sel] > epsfleet[sel])) *
       (data$logobs[sel] - fit$rep$predObs[sel]) / fit$rep$predSd[sel],
     scale = 3, main = paste0("full cond resid f= ", f), ylim = c(-1, 4))
}
dev.off()

## -- fishing mortality --------------------------------------------------------

taf.png("f_by_quarter")
par(mfrow = c(4, 4))
for (aa in 1:4) {
  for (qq in 1:4) {
    if (!(aa == 1 && qq < 3)) {
      sel <- seq(qq, ncol(pl$logF), by = 4)
      myf <- pl$logF[aa, sel]
      sdmyf <- plsd$logF[aa, sel]
      plot(time[sel], myf, main = paste0("age ", aa - 1, " q", qq), type = "b",
           ylab = "logF", xlab = "time")
      lines(time[sel], myf - 2 * sdmyf, lty = 2)
      lines(time[sel], myf + 2 * sdmyf, lty = 2)
    } else {
      plot(1, 1, type = "n")
    }
  }
}
dev.off()

# time steps with large jumps in F
taf.png("f_jumps")
plot(time, setup$jump, col = setup$bigjump + 1, pch = 16, xlab = "Time", ylab = "Jump")
abline(h = JUMPLIMIT)
dev.off()

## -- stock and recruitment ----------------------------------------------------

ssb <- fit$SSB
logrecr <- rec$logrecr
cols <- colorRampPalette(c("blue", "red"))(length(rec$sel))

selq1 <- seq(1, ncol(pl$logN), by = 4)
selq1 <- selq1[selq1 < max(rec$sel)]
taf.png("stock_recruitment_q1")
plot(ssb[selq1], exp(logrecr), ylim = c(0, max(exp(logrecr))),
     xlim = c(0, max(ssb[selq1])), xlab = "SSB Q1", ylab = "recruitment",
     pch = 16, col = cols)
text(ssb[selq1] + 0.02 * max(ssb[selq1]), exp(logrecr) + 0.02 * max(exp(logrecr)),
     labels = substr(as.character(time[selq1]), 3, 4))
abline(h = median(exp(logrecr)), lty = 2)
dev.off()

selq3 <- seq(3, ncol(pl$logN), by = 4)
taf.png("stock_recruitment_q3")
plot(ssb[selq3], exp(logrecr), ylim = c(0, max(exp(logrecr))),
     xlim = c(0, max(ssb[selq3])), xlab = "SSB Q3", ylab = "recruitment",
     pch = 16, col = cols)
text(ssb[selq3] + 0.02 * max(ssb[selq3]), exp(logrecr) + 0.02 * max(exp(logrecr)),
     labels = substr(as.character(time[selq3]), 3, 4))
dev.off()

## -- fit to data --------------------------------------------------------------

taf.png("observed_predicted")
par(mfrow = c(3, 3))
for (f in fleets) {
  sel <- which(obs$fleet == f & data$obs > data$eps[f])
  plot(data$obs[sel], exp(fit$rep$predObs[sel]), main = paste0("fleet ", f),
       xlab = "observed", ylab = "predicted")
  abline(0, 1)
}
dev.off()

taf.png("fit_by_fleet_age", width = 1600, height = 2400)
par(mfrow = c(max(obs$fleet), 4))
for (f in fleets) {
  for (aa in sort(unique(obs$ageFrom))) {
    sel <- which(obs$fleet == f & data$obs > data$eps[f] & obs$ageFrom == aa)
    if (length(sel) > 0) {
      plot(obs$t1[sel], log(data$obs[sel]), main = paste0("fleet ", f, " age ", aa),
           xlab = "Time", ylab = "log obs")
      lines(obs$t1[sel], fit$rep$predObs[sel])
    } else {
      plot(1, 1, type = "n", axes = FALSE)
    }
  }
}
dev.off()

# total catch in weight, by quarter and by year
tc <- read.taf("output/total_catch.csv")
tcy <- aggregate(cbind(Observed, Predicted) ~ floor(Time), data = tc, FUN = sum)
names(tcy)[1] <- "Year"
taf.png("total_catch")
par(mfrow = c(2, 1))
plot(tc$Time, tc$Observed, ylim = range(tc[-1]), xlab = "time",
     ylab = "total catch in weight")
lines(tc$Time, tc$Predicted, pch = 3, type = "b")
legend("topright", pch = c(1, 3), legend = c("observed", "predicted"), lty = c(NA, 1))
plot(tcy$Year, tcy$Observed, ylim = range(tcy[-1]), xlab = "time",
     ylab = "total catch in weight")
lines(tcy$Year, tcy$Predicted, pch = 3, type = "b")
legend("topright", pch = c(1, 3), legend = c("observed", "predicted"), lty = c(NA, 1))
dev.off()

# catchability by fleet and age
taf.png("catchability")
sdrep <- fit$sdrep
qsel <- grep("logQ", names(sdrep$par.fixed))
qsds <- sqrt(diag(sdrep$cov.fixed)[qsel])
qs <- sdrep$par.fixed[qsel]
qlo <- qs - 2 * qsds
qhi <- qs + 2 * qsds
key <- data$keyLogQ
plot(which(!is.na(key[2, ])) - 1, qs[na.omit(key[2, ]) + 1], ylim = range(qlo, qhi),
     xlim = c(0, 3.5), xlab = "age", ylab = "logQ", cex = 1.5, pch = 16)
arrows(which(!is.na(key[2, ])) - 1, qlo[na.omit(key[2, ]) + 1],
       y1 = qhi[na.omit(key[2, ]) + 1], angle = 90, code = 3, length = 0.1, lwd = 1.5)
for (ff in 3:max(data$fleet)) {
  x <- which(!is.na(key[ff, ])) - 1 + 0.05 * (ff - 2)
  points(x, qs[na.omit(key[ff, ]) + 1], col = ff - 1, cex = 1.5, pch = 16)
  arrows(x, qlo[na.omit(key[ff, ]) + 1], y1 = qhi[na.omit(key[ff, ]) + 1], angle = 90,
         code = 3, length = 0.1, col = ff - 1, lwd = 1.5)
}
legend("bottomright", legend = paste("fleet", 2:max(data$fleet)),
       col = 1:(max(data$fleet) - 1), pch = 16)
dev.off()

## -- retrospective and leave-one-out ------------------------------------------

# SSB, Fbar and recruitment from the base run, with lines from other runs
compare_runs <- function(runs, cols, labels = NULL, rho = NULL) {
  par(mfrow = c(3, 1))
  uncertaintyPlot(time, fit$SSB / 1000, fit$SSB.lo / 1000, fit$SSB.hi / 1000,
                  xlab = "Time", ylab = "SSB", type = "b", cex = .5, las = 1)
  for (i in seq_along(runs)) {
    n <- length(runs[[i]]$SSB)
    lines(time[1:n], runs[[i]]$SSB / 1000, col = cols[i], lwd = 1.5)
  }
  if (!is.null(labels)) legend("topright", legend = labels, col = cols, lwd = 1.5)
  if (!is.null(rho)) legend("topright", legend = paste0("rho = ", round(rho$SSB * 100), "%"))

  uncertaintyPlot(time, fit$FBAR, fit$FBAR.lo, fit$FBAR.hi,
                  xlab = "Time", ylab = "FBAR", type = "b", cex = .5, las = 1)
  for (i in seq_along(runs)) {
    n <- length(runs[[i]]$SSB)
    lines(time[1:n], runs[[i]]$FBAR, col = cols[i], lwd = 1.5)
  }
  if (!is.null(labels)) legend("topright", legend = labels, col = cols, lwd = 1.5)
  if (!is.null(rho)) legend("topright", legend = paste0("rho = ", round(rho$Fbar * 100), "%"))

  rtime <- time[rec$sel] - 0.5
  uncertaintyPlot(rtime, exp(rec$logrecr), exp(rec$logrecr.lo), exp(rec$logrecr.hi),
                  xlab = "Time", ylab = "Recruitment", type = "b", cex = .5, las = 1)
  for (i in seq_along(runs)) {
    n <- length(runs[[i]]$SSB)
    lines(rtime[1:n], exp(runs[[i]]$pl$logR[rec$sel][1:n]), col = cols[i], lwd = 1.5)
  }
  if (!is.null(labels)) legend("topright", legend = labels, col = cols, lwd = 1.5)
  if (!is.null(rho)) legend("topright", legend = paste0("rho = ", round(rho$Recruitment * 100), "%"))
}

converged <- function(runs) {
  Filter(function(x) !is.null(x) && x$opt$convergence == 0, runs)
}

taf.png("retro", width = 1600, height = 2400)
compare_runs(converged(retro), cols = c("red", "magenta", "brown", "cyan", "orange"),
             rho = read.taf("output/mohns_rho.csv"))
dev.off()

lo_ok <- converged(leaveout)
taf.png("leaveout", width = 1600, height = 2400)
compare_runs(lo_ok, cols = c("green", "cyan", "orange", "deeppink", "darkorchid1")[seq_along(lo_ok)],
             labels = paste("w/o", sub("LOrun", "", names(lo_ok))))
dev.off()

## -- M profile ----------------------------------------------------------------

if (file.exists("model/mprof.rds")) {
  mprof <- readRDS("model/mprof.rds")
  taf.png("m_profile")
  plot(mprof$mult, mprof$nll, main = "M likelihood profile", xlab = "Multiplier",
       ylab = "NLL")
  dev.off()
}

## -- forecasts ----------------------------------------------------------------

setup$aux <- fc$aux
blim <- fc$refpts$Blim
bpa <- fc$refpts$Bpa
for (nm in names(fc$forecasts)) {
  taf.png(paste0("forecast_", nm), width = 1600, height = 2400)
  plot.forecast(fc$forecasts[[nm]], if (nm == "bpa") bpa else blim, fit, setup)
  dev.off()
}
