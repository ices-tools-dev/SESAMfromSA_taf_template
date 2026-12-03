# model_mprof.R - Profile likelihood of a multiplier on M
# SESAMfromSA_taf_template/model_mprof.R

# Before: setup, fit (from model_sesam.R)
# After:  model/mprof.rds

mults <- seq(0.5, 2, by = 0.05)

lls <- sapply(mults, function(mult) {
  msg("M multiplier ", mult)
  msetup <- setup
  msetup$data$auxM <- mult * msetup$data$auxM
  mfit <- sesam_fit(msetup)
  ifelse(mfit$opt$convergence == 0, mfit$opt$objective, NA)
})

msg("Best multiplier: ", mults[which.min(lls)])

saveRDS(data.frame(mult = mults, nll = lls), "model/mprof.rds")
