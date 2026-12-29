# Four-cycle YRBS intake check

Official data and documentation: https://www.cdc.gov/yrbs/data/national-yrbs-datasets-documentation.html

The retained CDC national ASCII files and corresponding SAS input programs for 2019, 2021, 2023 and 2025 were re-opened and checked in December 2026. The earlier connectivity failure in this repository does not establish that the sources are unavailable. This check uses the earlier recovered copies, not a new download from this repository. Their SHA-256 digests are recorded in `metadata/yrbs_intake_audit.csv`; raw microdata remain outside Git.

| Cycle | Total records | Strata | Design PSUs | Complete on all five question fields |
|---|---:|---:|---:|---:|
| 2019 | 13,677 | 16 | 53 | 8,264 |
| 2021 | 17,232 | 16 | 57 | 8,946 |
| 2023 | 20,103 | 16 | 89 | 10,825 |
| 2025 | 10,710 | 14 | 55 | 6,435 |
| Total (repeated cross-sections) | 61,722 | | | 34,470 |

For each year, the five binary indicators reconstructed from original question codes agree exactly with the CDC-provided derived indicators: 242,122 valid question-level comparisons, zero disagreements. The five indicators are daily activity (60 minutes on all seven days), any PE attendance, at least one sports team, strengthening on three or more days, and sad/hopeless. The 2025 weighted sports-team prevalence reproduces 57.6% to one decimal place. These are single-variable intake checks rather than fitted associations or causal estimates.

The SAS files use pointer syntax such as `@17 Q1 $1.`; the initial scaffold's generic fixed-width parser expects a different layout. Use the validator below for these four retained files. It checks record counts, weights, strata, PSUs, derived codes and missingness, and exports only cycle-level/indicator-level summaries.

```bash
# supply the four data and SAS files in CDC naming convention
# or as data/raw/YEAR/national.dat and data/raw/YEAR/input.sas
python scripts/validate_yrbs.py data/raw > metadata/yrbs_intake_audit.csv
```

The complete-five count is not a final analysis sample: age, grade, sex, additional controls, questionnaire form selection, and school/PSU structure still matter. Use survey-design-aware uncertainty estimation, not independent-row standard errors. YRBS cycles are independent repeated cross-sections. GSHS and HBSC acquisition, exact item comparability and independent replication remain pending; do not treat dissimilar well-being measures as the same outcome.
