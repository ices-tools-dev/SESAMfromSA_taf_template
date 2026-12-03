# model_forecast.R - Reference points and short-term forecasts
# SESAMfromSA_taf_template/model_forecast.R

# Before: setup, fit (from model_sesam.R)
# After:  model/forecast.rds
#   - refpts: reference year, Blim, Bpa
#   - forecasts: list of forecasts (sq, tac, zero, p50, bpa, Fcap_*)
#   - avgM: M used in the forecasts

setup$aux$quarter <- y2q(setup$aux$auxt1)
aux_fc <- setup$aux

# MEAN maturity, stock weights and M by age and quarter
PM <- xtabs(auxPM ~ auxage + quarter, data = aux_fc) / xtabs(~ auxage + quarter, data = aux_fc)
SW <- xtabs(auxSW ~ auxage + quarter, data = aux_fc) / xtabs(~ auxage + quarter, data = aux_fc)
NM <- xtabs(auxM ~ auxage + quarter, data = aux_fc) / xtabs(~ auxage + quarter, data = aux_fc)

# REFERENCE points: Blim is the Q4 SSB in ref_year, as the forecast ends in Q4
blim <- fit$SSB[which(setup$data$times == (ref_year + 0.75))]
bpa <- blim * exp(0.3 * 1.645)
last.yearly.fbar <- mean(tail(fit$FBAR, 4))

refpts <- data.frame(reference_year = ref_year, reference_quarter = 4,
                     Blim = blim, Bpa = bpa)

# FORECASTS
forecasts <- list()

# status quo F
forecasts$sq <- do.forecast(fit, setup, 4, 123, n_sims, PM, SW, NM, ssbmin = NULL,
                            Fscaling = 1, oldstyle = FALSE, Myearrange = M_year_range)

if (!fast_forecast) {
  # F such that P(SSB < Blim) = 0.05
  forecasts$tac <- do.forecast(fit, setup, 4, 123, n_sims, PM, SW, NM, ssbmin = blim,
                               oldstyle = FALSE, Myearrange = M_year_range)
  # zero F
  forecasts$zero <- do.forecast(fit, setup, 4, 123, n_sims, PM, SW, NM, ssbmin = NULL,
                                Fscaling = 0, oldstyle = FALSE, Myearrange = M_year_range)
  # F such that P(SSB < Blim) = 0.5
  forecasts$p50 <- do.forecast(fit, setup, 4, 123, n_sims, PM, SW, NM, ssbmin = blim,
                               oldstyle = FALSE, prob = 0.5, Myearrange = M_year_range)
  # F such that P(SSB < Bpa) = 0.5
  forecasts$bpa <- do.forecast(fit, setup, 4, 123, n_sims, PM, SW, NM, ssbmin = bpa,
                               oldstyle = FALSE, prob = 0.5, Myearrange = M_year_range)
  # F caps
  for (fcap in f_caps) {
    forecasts[[paste0("Fcap_", fcap)]] <-
      do.forecast(fit, setup, 4, 123, n_sims, PM, SW, NM, ssbmin = NULL,
                  Fscaling = fcap / last.yearly.fbar, oldstyle = FALSE,
                  Myearrange = M_year_range)
  }
}

# M used in the forecasts
avgM <- aggregate(auxM ~ auxage + quarter, FUN = mean,
                  data = subset(aux_fc, auxt1 >= M_year_range[1] & auxt1 <= M_year_range[2]))
colnames(avgM) <- gsub("aux", "", colnames(avgM))

saveRDS(list(refpts = refpts, forecasts = forecasts, avgM = avgM,
             aux = aux_fc, PM = PM, SW = SW, NM = NM),
        "model/forecast.rds")
