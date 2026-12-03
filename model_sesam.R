# model_sesam.R - Fit SESAM, compute residuals
# SESAMfromSA_taf_template/model_sesam.R

# Before: obs, aux (from model.R)
# After:  model/fit.rds
#   - setup: model data, parameters and map
#   - fit: model fit (without the TMB object)
#   - OSA: one-step-ahead residuals
#   - residN: survival process residuals

# same randomization as on stockassessment.org for OSA residuals of zero obs
set.seed(1)

setup <- sesam_setup(obs, aux)
fit <- sesam_fit(setup, joint = TRUE)

# CHECK convergence
fit$opt$convergence
fit$opt$message

# RESIDUALS
OSA <- if (do_osa) sesam_osa(fit, setup) else NULL
residN <- sesam_process_residuals(fit, setup)

# SAVE, without the TMB object, which cannot be reloaded, and without the
# large covariance matrices, which are only needed within model.R
fit_save <- fit[!names(fit) %in% c("obj", "jointrep")]
fit_save$sdrep$cov <- NULL
saveRDS(
  list(setup = setup, fit = fit_save, OSA = OSA, residN = residN),
  "model/fit.rds"
)
