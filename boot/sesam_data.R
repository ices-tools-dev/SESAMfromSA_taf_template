## Download SESAM input data from a run on stockassessment.org

## Before:
## After: obs.dat, aux.dat

library(TAF)

# name of the run on stockassessment.org, also used in sesam_online.R and
# SOFTWARE.bib
sesam_assessment <- "NP_Sep2025_bench_final"

sesam_dir <-
  paste0(
    "https://stockassessment.org/datadisk/stockassessment/userdirs/user3/",
    sesam_assessment,
    "/data/"
  )

# obs.dat: observations (catch and surveys) by quarter, age and fleet
# aux.dat: natural mortality, maturity and weights by quarter and age
files <- c("obs.dat", "aux.dat")

for (file in files) {
  download(paste0(sesam_dir, file))
}
