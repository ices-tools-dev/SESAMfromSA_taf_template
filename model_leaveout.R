# model_leaveout.R - Leave-one-out analysis
# SESAMfromSA_taf_template/model_leaveout.R

# Before: obs, aux (from model.R)
# After:  model/leaveout.rds, a list of fits each without one survey fleet

leaveout <- lapply(leaveout_fleets, function(fleet) {
  msg("Leave-one-out run, removing fleet ", fleet)
  lfit <- try(sesam_fit(sesam_setup(obs, aux, leaveout = fleet)))
  if (inherits(lfit, "try-error")) {
    return(NULL)
  }
  if (lfit$opt$convergence != 0) {
    warning("Leave-out fleet ", fleet, " did not converge")
  }
  lfit[c("SSB", "FBAR", "pl", "opt")]
})
names(leaveout) <- paste0("LOrun", leaveout_fleets)

saveRDS(leaveout, "model/leaveout.rds")
