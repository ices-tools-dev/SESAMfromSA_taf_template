# data.R - Preprocess data, write TAF data tables
# SESAMfromSA_taf_template/data.R

# Before: boot/data/sesam_data/obs.dat, boot/data/sesam_data/aux.dat
# After:  data/obs.csv, data/aux.csv

source("config.R")

mkdir("data")

# READ observations (catch is fleet 1, surveys are the other fleets) and
# auxiliary data (M, maturity, weights), by quarter and age
obs <- read.table(taf.data.path("sesam_data", "obs.dat"))
aux <- read.table(taf.data.path("sesam_data", "aux.dat"))

obs <- obs[order(obs$t1, obs$fleet, obs$ageFrom), ]

# REMOVE commercial CPUE series and renumber the fleets after it
obs <- subset(obs, fleet != cpue_fleet)
obs$fleet[obs$fleet > cpue_fleet] <- obs$fleet[obs$fleet > cpue_fleet] - 1

# SPLIT Scottish survey age 0 after 2013 into its own fleet
obs$fleet[obs$fleet == 4 & obs$ageFrom == 0 & obs$t1 > 2013] <- 6

# REMOVE survey time steps where all ages are zero (not observed)
for (f in setdiff(unique(obs$fleet), 1)) {
  for (yy in unique(obs$t1)) {
    sel <- which(obs$fleet == f & obs$t1 == yy)
    if (length(sel) > 0 && sum(obs$obs[sel]) == 0) {
      obs <- obs[-sel, ]
    }
  }
}

# REMOVE fleet and age combinations where all years are zero (not observed)
for (f in unique(obs$fleet)) {
  for (aa in unique(obs$ageFrom)) {
    sel <- which(obs$fleet == f & obs$ageFrom == aa)
    if (length(sel) > 0 && sum(obs$obs[sel], na.rm = TRUE) == 0) {
      obs <- obs[-sel, ]
    }
  }
}

# REDUCE from 4+ to 3+
for (f in unique(obs$fleet)) {
  for (yy in unique(obs$t1)) {
    sel <- which(obs$fleet == f & obs$t1 == yy & obs$ageFrom %in% c(3, 4))
    if (length(sel) == 2) {
      obs$obs[sel[1]] <- sum(obs$obs[sel])
      obs <- obs[-sel[2], ]
    }
  }
}
aux <- aux[aux$age <= max_age, ]

# START in first_year
obs <- obs[obs$t1 >= first_year, ]
aux <- aux[aux$t1 >= first_year, ]

# WRITE
write.taf(obs, dir = "data")
write.taf(aux, dir = "data")
