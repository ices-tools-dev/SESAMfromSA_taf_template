# model_check.R - Check the TAF fit against the run saved on stockassessment.org
# SESAMfromSA_taf_template/model_check.R

# Before: model/fit.rds, model/retro.rds, boot/data/sesam_online/sum.RData
# After:  model/check.csv

# LOAD the TAF fit and the online results (sesamsum)
m <- readRDS("model/fit.rds")
retro <- readRDS("model/retro.rds")
load(taf.data.path("sesam_online", "sum.RData"))

local <- m$fit
online <- sesamsum
data <- m$setup$data

# largest relative difference between two vectors
max_rel_diff <- function(x, y) max(abs(x / y - 1), na.rm = TRUE)

rec_local <- sesam_recruitment(local)$logrecr

mohn_local <- c(
  SSB = sesam_mohn(local$SSB, lapply(retro, `[[`, "SSB"), data),
  Fbar = sesam_mohn(local$FBAR, lapply(retro, `[[`, "FBAR"), data),
  Recruitment = sesam_mohn(exp(local$pl$logN[1, ]),
                           lapply(retro, function(x) exp(x$pl$logR)), data)
)
mohn_online <- unlist(online$mrho)

check <- data.frame(
  Quantity = c("Negative log likelihood", "Fixed parameters", "SSB",
               "Fbar", "Recruitment", "Mohn's rho SSB", "Mohn's rho Fbar",
               "Mohn's rho Recruitment"),
  Measure = c("absolute difference", "max absolute difference",
              rep("max relative difference", 3), rep("absolute difference", 3)),
  Difference = c(
    abs(local$opt$objective - online$opt$objective),
    max(abs(local$opt$par - online$opt$par)),
    max_rel_diff(local$SSB, online$SSB),
    max_rel_diff(local$FBAR, online$FBAR),
    max_rel_diff(exp(rec_local), exp(online$logrecr)),
    abs(mohn_local - mohn_online)
  ),
  Tolerance = c(1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3)
)
check$Pass <- check$Difference <= check$Tolerance

write.taf(check, dir = "model")

if (all(check$Pass)) {
  msg("TAF fit matches the run on stockassessment.org")
} else {
  warning("TAF fit differs from the run on stockassessment.org: ",
          paste(check$Quantity[!check$Pass], collapse = ", "))
}
