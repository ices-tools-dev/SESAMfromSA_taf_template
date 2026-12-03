# config.R - settings for the SESAM assessment, used by all TAF scripts
# SESAMfromSA_taf_template/config.R
#
# Settings are taken from src/sesam.R and src/plotscript.R of the run
# NP_Sep2025_bench_final on stockassessment.org (Norway pout).

library(TAF)

## -- model engine -------------------------------------------------------------

# "RTMB": the model in utilities_rtmb.R, no compilation needed
# "TMB":  the original sesam.cpp from stockassessment.org, compiled in model.R
model_engine <- "RTMB"

# Load only the package for the engine: once RTMB is loaded, models compiled
# from C++ can no longer be built in the same R session
if (model_engine == "RTMB") library(RTMB) else library(TMB)

## -- data ---------------------------------------------------------------------

# fleet with the commercial CPUE series, removed before fitting
cpue_fleet <- 2

# first year of the assessment
first_year <- 1984

# oldest age; observations at age 4 are added to age 3 (3+ group)
max_age <- 3

## -- model --------------------------------------------------------------------

# F jumps: in time steps where log total catch differs by more than JUMPLIMIT
# from the same quarter of the previous year, the standard deviation of the F
# process is multiplied by JUMPMULT
JUMPMULT <- 100
JUMPLIMIT <- 2.9

# multiplier on natural mortality
MMULT <- 1.0

# fixed log sd of the third observation variance parameter
LSDLC3 <- -0.3

# fraction into the quarter each fleet is observed
quarter_frac <- c(NA, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5)

# coupling of observation variances, rows are fleets, columns are ages 0-3
key_var_obs <- rbind(
  c(0, 1, 1, 2),
  c(NA, 3, 4, 5),
  c(6, 7, 8, 9),
  c(10, 11, 11, 12),
  c(13, 14, 15, NA),
  c(10, NA, NA, NA)
)

# coupling of catchabilities, rows are fleets, columns are ages 0-3
key_log_q <- rbind(
  c(NA, NA, NA, NA),
  c(NA, 0, 1, 2),
  c(3, 4, 5, 5),
  c(6, 7, 8, 8),
  c(9, 10, 11, NA),
  c(12, NA, NA, NA)
)

# coupling of process variances
key_var_log_n <- c(0, 0, 0, 1)
key_log_fsta <- c(0, 1, 2, 3)
key_var_log_f <- c(0, 0, 1, 1)

# ages in Fbar
fbar_range <- c(1, 2)

## -- diagnostics --------------------------------------------------------------

# compute one-step-ahead residuals
do_osa <- TRUE

# number of years removed in the retrospective analysis
retro_peels <- 1:5

# fleets removed one at a time in the leave-one-out analysis
leaveout_fleets <- 2:5

## -- forecast -----------------------------------------------------------------

# Blim is the Q4 SSB in this year: the lowest biomass that gave above-median
# recruitment
ref_year <- 2012

# number of simulations
n_sims <- 4000

# years to average M over in the forecast (both inclusive)
M_year_range <- c(2011, 2022.9)

# F values for the F cap forecasts
f_caps <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7)

# only run the status quo forecast
fast_forecast <- FALSE
