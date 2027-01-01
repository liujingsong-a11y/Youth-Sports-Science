# GSHS four-profile model: execution protocol

## Status (2027-01-02)
The four-profile and missingness-analysis script has been added at:
`src/gshs/four_profile_missingness.R`.

It has **not** been executed in this environment: the working container has no R installation and no GSHS `.dta` microdata were found in the mounted files. Consequently, this commit contains analysis code only, not new empirical results. Do not cite or report any four-profile coefficients until the script has run successfully on the authorized microdata.

## Input data
Place the authorized WHO country-level public-use Stata files in `data/raw/gshs/`. The script expects the core variables already used in the prior Python analysis:
- `q1` age, `q2` sex, `q6` hunger;
- `q49` days with at least 60 minutes of physical activity;
- `q50` active travel to/from school, `q51` PE days;
- `q22` loneliness, `q27` close-friend count, `q54` student kindness;
- `weight`, `stratum`, `psu`.

Before running, verify these names and numeric category coding against each country's questionnaire and codebook. The script applies the harmonization/cut points used by the existing project; country-specific deviations must be documented rather than silently coerced.

## Run
Install R packages `haven`, `survey`, `dplyr`, `readr`, `purrr`, `tibble`, and `stringr`, then run from the repository root:
```r
source("src/gshs/four_profile_missingness.R")
```

Outputs:
- `results/gshs_four_profile/country_estimates.csv`
- `results/gshs_four_profile/equal_survey_summary.csv`
- `results/gshs_four_profile/missingness_overall.csv`
- `results/gshs_four_profile/missingness_by_profile.csv`
- `results/gshs_four_profile/sample_audit.csv`

## Estimands
The four groups are both PE and active travel, PE only, active travel only, and neither. For each of three outcomes (3+ close friends, frequent loneliness, and the joint favorable outcome), the script estimates survey-weighted linear probability models with PE, active-travel, and PE×travel terms, adjusting for age, sex, hunger and overall MVPA days. The interaction coefficient is the additive interaction contrast. The model does not adjust for Q54 kindness because that variable may be a contextual construct and is not part of the primary confounder set; a separately pre-specified sensitivity can add it after harmonization checks.

The equal-survey summary gives each country/territory one vote and is not a pooled individual-level global prevalence estimate. Country-specific design-based standard errors are calculated using the supplied strata, PSU and weights. A statistician should independently compare at least two country outputs against Stata `svy: regress` or R `survey::svyglm` output before manuscript use.

## Important limitations
- Cross-sectional estimates are associations, not causal effects.
- PE days and active travel days are not equal-duration or equal-intensity exposures.
- Complete-case analysis may be biased; use the missingness outputs to diagnose patterns. The current script audits missingness but does not implement multiple imputation or inverse-probability weighting.
- The script reports risk-difference contrasts from linear probability models; inspect predictions and residuals and run a logistic-model sensitivity.
- No school/student identifiers are in public-use files; do not attempt re-identification.
- WHO access conditions must be checked for each study. WHO catalog records may require source acknowledgement, pre-publication sharing, and other stated conditions; comply with the exact terms attached to each dataset.

## Decision rule
Retain the four-profile research line only if the additive interaction and/or profile contrasts are stable across surveys, sex strata, exposure cut-points, complete-case/missingness sensitivity, and country influence checks—and provide a defensible increment beyond the existing 69-country GSHS literature. If not, stop this line rather than add post hoc outcomes or cut-points.
