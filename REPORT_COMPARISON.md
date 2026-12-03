# Comparison of the SESAMfromSA template with the online run and the WGNSSK report

Comparison done 2026-12-03, on the branch `taf-structure`.

## 1. TAF fit against the run on stockassessment.org

The template reproduces the run
[NP_Sep2025_bench_final](https://stockassessment.org/datadisk/stockassessment/userdirs/user3/NP_Sep2025_bench_final/).
`model_check.R` compares the local fit with the online `run/sum.RData`, and
writes the comparison to `model/check.csv`:

| Quantity | Measure | Difference | Tolerance |
|---|---|---|---|
| Negative log likelihood (1547.746) | absolute difference | 1.0e-08 | 0.001 |
| Fixed parameters | max absolute difference | 4.7e-05 | 0.001 |
| SSB | max relative difference | 3.3e-05 | 0.001 |
| Fbar | max relative difference | 4.7e-05 | 0.001 |
| Recruitment | max relative difference | 3.6e-05 | 0.001 |
| Mohn's rho SSB (0.015) | absolute difference | 1.0e-05 | 0.001 |
| Mohn's rho Fbar (0.209) | absolute difference | 1.8e-05 | 0.001 |
| Mohn's rho recruitment (0.452) | absolute difference | 1.5e-05 | 0.001 |

The cleaned data (`data/obs.csv`, `data/aux.csv`) is identical to the model
data in the online run. The M and catch weights used in the forecast are
identical to Tables 9e and 9c of the online run, and so are the reference
points (Blim and Bpa, Table 9d), apart from rounding.

## 2. Forecast against the online tables

The forecast tables differ from the online tables (`res/*_tab6.html` to
`*_tab9a6.html`) by about 1%, for example:

| Forecast, 2026 Q1 | SSB in template | SSB online | Difference |
|---|---|---|---|
| Zero F | 64,167 | 64,721 | −0.9% |
| Status quo F | 62,331 | 62,777 | −0.7% |
| F cap 0.2 | 60,359 | 60,937 | −0.9% |

Fbar and the starting state (2025 Q4) match.

The difference does not come from the conversion. The original, unconverted
scripts (`src/sesam.R` and `src/plotscript.R`) were run locally. The only
change was to use the copy of `rmvnorm()` in `plotscript.R` instead of
`stockassessment::rmvnorm()`, which has the same code. They gave exactly the
same forecast as the template, for example zero F 2026 Q1 SSB 64,166.54 and
status quo 62,331.23, with the same trace from the forecast solver. The
difference is therefore between the software on stockassessment.org (R, TMB
and their versions) and the local software, or the online tables were made
with older code.

`model_check.R` therefore checks the fit and the retrospective, not the
forecast.

For this run, the forecasts solving for P(SSB < Blim) = 0.05, P(SSB < Blim) =
0.5 and P(SSB < Bpa) = 0.5 all reach the lower bound of the F scaling
(exp(−5), so F is close to zero). The target cannot be reached. The original
code does the same.

## 3. Template outputs against the WGNSSK 2026 report

The report section is chapter 10 (Norway pout in Subarea 4 and Division
3.a), in `wg-report-plots/pdf/WGNSSK/WGNSSK 2026_10 Norway pout text.pdf`.

The report is based on the September 2026 run `NP_Sep2026_v1`. The text also
names the spring 2026 benchmark run `NP_Sep2025_bench_final_fixfor`. Neither
run is in user3 on stockassessment.org, so the numbers in the report cannot
be compared with the template. The comparison below is of which figures and
tables the template produces.

### Figures

| Report | Content | Template (`report/`) |
|---|---|---|
| 10.3.1 | SSB, quarterly | `ssb.png` |
| 10.3.2 | TSB, quarterly | `tsb.png` |
| 10.3.3 | Fbar (F1–2), quarterly | `fbar.png` |
| 10.3.4 | Recruitment, yearly | `recruitment.png` |
| 10.3.5 | Total catch, quarterly and yearly | `total_catch.png` |
| 10.3.6 | Stock–recruitment, SSB Q1 | `stock_recruitment_q1.png` |
| 10.3.7 | Stock–recruitment, SSB Q3 | `stock_recruitment_q3.png` |
| 10.3.8 | Retrospective | `retro.png` |
| 10.3.9 | Leave-one-out | `leaveout.png` |
| 10.3.10 | One-step-ahead residuals | `residuals_osa.png` |
| 10.3.11 | Full conditional residuals | `residuals_full_conditional.png` |
| 10.3.12 | Fitted against observed | `observed_predicted.png` |
| 10.3.13 | Observed and fitted values over time | `fit_by_fleet_age.png` |
| 10.3.14 | Tests for bias and unit variance | `residuals_tests.png` |
| 10.3.15 | Survival process residuals, test for bias | `residuals_tests.png` (bias test only) |
| 10.3.16 | Consistency between ages within fleets | `residuals_correlation.png` |
| 10.3.17 | Catchabilities | `catchability.png` |
| 10.3.18 | log F by age and quarter | `f_by_quarter.png` |
| 10.3.19 | Big-jump factor by time | `f_jumps.png` |
| 10.6.1 | Forecast, P(SSB < Blim) = 0.05 | `forecast_tac.png` |
| 10.6.2 | Forecast, zero F | `forecast_zero.png` |
| 10.6.3 | Forecast, status quo F | `forecast_sq.png` |
| 10.6.4 | Forecast, median SSB = Blim | `forecast_p50.png` |
| 10.6.5 | Forecast, SSB = Bpa | `forecast_bpa.png` |
| 10.6.6–10.6.11 | Forecasts, F caps 0.2 to 0.7 | `forecast_Fcap_0.2.png` to `forecast_Fcap_0.7.png` |

### Tables

| Report | Content | Template (`output/`) |
|---|---|---|
| 10.2.3a | Observed and predicted total catch | `total_catch.csv` |
| 10.3.3 | Stock numbers | `natage.csv` (quarterly only) |
| 10.3.4 | Fishing mortality by quarter | `fatage.csv` |
| 10.3.5 | Catchabilities | `catchability.csv` |
| 10.3.6 | Stock summary | `summary_table.csv` (quarterly, with yearly Fbar in Q1 and recruitment in Q3) |
| 10.6.1 | M used in the forecast | `forecast_M.csv` |
| 10.6.2 | Catch weights used in the forecast | `forecast_catch_weights.csv` |
| 10.6.3 | Fixed effects parameters | `parameters.csv` |
| 10.6.4 | Reference points | `reference_points.csv` |
| 10.6.5–10.6.15 | Forecasts (the same 11 as the figures) | `forecast.csv` (column `Forecast`) |

### Not produced by the template

- Table 10.3.2: model settings and tuning fleets. The settings are in
  `config.R` but are not written as a table.
- Yearly values in Tables 10.3.3 and 10.3.6: the template has quarterly
  values only.
- Figure 10.3.15: the survival process residuals themselves. The template
  only plots the p-values of the bias test.
- Tables 10.2.1–10.2.10 and Figures 10.2.1–10.2.32: landings, catch at age,
  weights, effort, and survey trends, QQ plots, consistency plots and
  distribution maps. These are made from other sources, not from the SESAM
  run.
- Table 10.3.1: the history of tuning fleets used in earlier assessments.

## 4. RTMB model against the original C++ model

The template runs SESAM in RTMB (`utilities_rtmb.R`), converted from
`sesam.cpp`. The original can still be used with `model_engine <- "TMB"`
in `config.R`.

At the same parameter values, the RTMB and C++ objective functions are equal
(2075.337 at the starting values) and their gradients agree to 5e-12. With
RTMB, all checks in `model/check.csv` against the online run pass:

| Quantity | Difference |
|---|---|
| Negative log likelihood | 1.7e-08 |
| Fixed parameters | 2.0e-05 |
| SSB, Fbar, recruitment (max relative) | 2.0e-05 |
| Mohn's rho (SSB, Fbar, recruitment) | 3.1e-05 |

Compared with the outputs of the C++ model, all output tables agree to within
a relative difference of 3e-4, except the OSA residual tests.

The OSA residuals agree to within 1e-4 for 1,047 of the 1,080 observations,
and all survey fleets give the same test p-values. A few catch residuals
differ, mostly in 1984: these are the first predictions after the 12
conditioning observations, which are numerically unstable in both versions
(the C++ model predicts a mean of −478 on the log scale for one of them).
They change the bias and variance test p-values for the catch (fleet 1) at
ages 0 to 2 by up to 0.2.

Once RTMB is loaded, models compiled from C++ can no longer be built in the
same R session, so `config.R` loads only the package for the chosen engine.
