## Download the results of a SESAM run on stockassessment.org, to check the
## TAF fit against

## Before:
## After: sum.RData

library(TAF)

# name of the run on stockassessment.org, also used in sesam_data.R and
# SOFTWARE.bib
sesam_assessment <- "NP_Sep2025_bench_final"

download(
  paste0(
    "https://stockassessment.org/datadisk/stockassessment/userdirs/user3/",
    sesam_assessment,
    "/run/sum.RData"
  )
)
