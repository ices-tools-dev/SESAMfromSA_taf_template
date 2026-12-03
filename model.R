# model.R - Run analysis, write model results
# SESAMfromSA_taf_template/model.R

# Before: data/obs.csv, data/aux.csv, boot/software/sesam.cpp (TMB only),
#         boot/data/sesam_online/sum.RData
# After:  model/fit.rds, model/retro.rds, model/leaveout.rds,
#         model/forecast.rds, model/check.csv

source("config.R")
source("utilities.R")
source("utilities_rtmb.R")
source("utilities_forecast.R")

mkdir("model")

# COMPILE sesam.cpp in model/, so compiled files stay out of boot/. Only
# needed for the original TMB model; the RTMB model is in utilities_rtmb.R.
if (model_engine == "TMB") {
  cp(file.path(taf.boot.path("software"), "sesam.cpp"), "model")
  TMB::compile("model/sesam.cpp")
  dyn.load(TMB::dynlib("model/sesam"))
}

# LOAD data
obs <- read.taf("data/obs.csv")
aux <- read.taf("data/aux.csv")

# RUN
source("model_sesam.R")
source("model_retro.R")
source("model_check.R")
source("model_leaveout.R")
source("model_forecast.R")

# Profile likelihood of the M multiplier, not run by default
# source("model_mprof.R")
