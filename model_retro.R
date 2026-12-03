# model_retro.R - Retrospective analysis
# SESAMfromSA_taf_template/model_retro.R

# Before: obs, aux (from model.R)
# After:  model/retro.rds, a list of fits with 1 to 5 years removed

retro <- lapply(retro_peels, function(peel) {
  msg("Retrospective run, removing the last ", peel, " years")
  rfit <- sesam_fit(sesam_setup(obs, aux, peel = peel))
  rfit[c("SSB", "FBAR", "pl", "opt")]
})
names(retro) <- paste0("retrorun", retro_peels)

saveRDS(retro, "model/retro.rds")
