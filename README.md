# SESAMfromSA_taf_template

TAF template for the SESAMfromSA method: a SESAM assessment run on
[stockassessment.org](https://stockassessment.org), converted to a TAF
analysis.

SESAM is a seasonal (quarterly) state-space assessment model, written in TMB
by Casper W. Berg and Anders Nielsen.
It is not an R package: each run on stockassessment.org compiles its own copy
of `sesam.cpp`, with the model settings in `src/sesam.R`.

The template runs SESAM in [RTMB](https://cran.r-project.org/package=RTMB),
converted from `sesam.cpp` (`utilities_rtmb.R`), so no compilation is
needed. The original `sesam.cpp` can still be used, by setting
`model_engine <- "TMB"` in `config.R`.

The example is Norway pout (benchmark 2025, WGNSSK), from the run
[NP_Sep2025_bench_final](https://stockassessment.org/datadisk/stockassessment/userdirs/user3/NP_Sep2025_bench_final/).

## Run the analysis

```r
library(TAF)
install.packages(c("RTMB", "mgcv", "icesAdvice", "plot.matrix", "ellipse"))
taf.boot()
source.all()
```

With `model_engine <- "TMB"`, the model step compiles `sesam.cpp`, which
needs the TMB package and a C++ compiler.

## Files

- `boot/`
  - `SOFTWARE.bib` downloads `sesam.cpp` from the run on stockassessment.org.
  - `DATA.bib` and `sesam_data.R` download `obs.dat` and `aux.dat` from the
    same run.
  - `DATA.bib` and `sesam_online.R` download the run's results
    (`run/sum.RData`), to check the TAF fit against.
- `config.R`: the model engine (RTMB or TMB), and all settings, taken from
  `src/sesam.R` and `src/plotscript.R` of the run. These are the data choices, the model configuration
  (catchability and variance couplings, F jumps, M multiplier), the
  diagnostics, and the forecast and reference point settings.
- `data.R`: data cleaning. It removes the commercial CPUE fleet, splits the
  Scottish survey age 0, removes unobserved time steps and ages, merges 4+
  into 3+, and starts in 1984.
- `model.R`: compiles `sesam.cpp` in `model/` (TMB only), then runs:
  - `model_sesam.R`: the fit, with one-step-ahead and process residuals.
  - `model_retro.R`: the retrospective analysis, removing 1 to 5 years.
  - `model_check.R`: compares the TAF fit with the run on
    stockassessment.org (likelihood, parameters, SSB, Fbar, recruitment and
    Mohn's rho), and writes `model/check.csv`. It gives a warning if any
    difference is above its tolerance.
  - `model_leaveout.R`: the leave-one-out analysis, removing fleets 2 to 5.
  - `model_forecast.R`: Blim and Bpa, and forecasts with status quo F, zero
    F, F such that P(SSB < Blim) = 0.05 and 0.5, F such that
    P(SSB < Bpa) = 0.5, and F caps.
  - `model_mprof.R`: the profile likelihood of an M multiplier. This is not
    run by default.
- `output.R`: CSV tables. These are the summary, stock numbers, F,
  catchabilities, parameters, likelihood, total catch, Mohn's rho, residual
  tests, reference points and forecasts.
- `report.R`: figures.
- `utilities.R` and `utilities_forecast.R`: functions converted from
  `src/sesam.R`, `src/plotscript.R`, `src/extraPlots.R` and `src/forecast.R`.
- `utilities_rtmb.R`: the SESAM model in RTMB, converted line by line from
  `sesam.cpp`.

## Use for another stock

1. Change the run name in `boot/sesam_data.R` and `boot/sesam_online.R`,
   and the URL in `boot/SOFTWARE.bib`.
2. Copy the settings from the run's `src/sesam.R` and `src/plotscript.R` into
   `config.R`, and the data steps into `data.R`.

Some choices are still specific to Norway pout and should be checked. These
include the fleet renumbering in `data.R`, ages 0 to 3 in the residual and
catchability plots, and the time steps used for recruitment (Q3) and SSB
(Q4).
