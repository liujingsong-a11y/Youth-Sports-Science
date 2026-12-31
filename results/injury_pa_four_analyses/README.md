# Youth injury and physical activity: four exploratory analyses

See this report before interpreting any table. No respondent-level data are included.

## Data and limits
HBSC 2021/22: 283,867 raw records; 244,566 complete on activity days, medically treated injury frequency, fighting and bullying; 43 survey areas. GSHS: 9 national surveys plus Rodrigues (subnational) with usable injury/activity items. YRBS: four national cycles with PA and sadness items, but no directly comparable general serious-injury frequency item.

## 1. LCA
A categorical latent class model (not continuous-indicator LPA) used PA days, injury frequency, fighting frequency and bullying frequency. Among 2–5 classes, four-class BIC was lowest (307,509), but entropy was only 0.518; one class was about 1.8%, and the fitting runs reached the iteration cap. This is not a stable confirmatory class solution. The class table is exploratory only.

## 2. Multinomial injury regression
HBSC outcome: no injury, one injury, recurrent injury (2+). Exploratory unweighted MNLogit on 50,000 complete cases, with age, sex, PA days, fighting, bullying and country fixed effects:
- One injury vs none: OR per additional PA day 1.062 (95% CI 1.050–1.074).
- Recurrent injury vs none: OR 1.124 (1.112–1.137).
- Recurrent injury: fighting frequency OR per category about 1.448; bullying frequency OR about 1.282.
Not survey-weighted; model-based standard errors; do not treat as final inference.

## 3. Mental health by tentative profile
Weighted descriptive means (not adjusted contrasts):
| Profile | N | PA days | Injury category | Fighting category | Bullying category | Life satisfaction | WHO-5 | Loneliness | Feeling low |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 49,850 | 4.32 | 2.73 | 2.62 | 2.07 | 7.18 | 58.20 | 2.65 | 3.36 |
| 2 | 173,236 | 3.92 | 1.52 | 1.23 | 1.25 | 7.64 | 61.90 | 2.32 | 3.72 |
| 3 | 4,376 | 5.80 | 3.69 | 1.16 | 1.00 | 7.77 | 64.13 | 2.25 | 3.81 |
| 4 | 17,104 | 5.36 | 3.68 | 3.80 | 2.22 | 7.12 | 58.53 | 2.66 | 3.30 |
Classes 3 and 4 are small; classification certainty is weak. These differences are descriptive only.

## 4. Independent evidence
GSHS: 9 national surveys, N=77,812 complete cases. Recurrent injury coded as 2+ serious injuries. Country-specific weighted logistic models adjusted for age, sex, fighting and loneliness, PSU-clustered covariance. Random-effects synthesis: OR per additional PA day 1.066 (95% CI 1.043–1.089), I²=64.7%; 7/9 country estimates positive at p<.05. This variance estimator does not fully reconstruct the complex stratified design; results are provisional. Rodrigues excluded from national synthesis.

YRBS: PA≥5 days compared with <5 days; persistent sadness/hopelessness outcome. Age/sex-adjusted weighted ORs:
2019 1.20 (1.05–1.38); 2021 1.13 (1.01–1.27); 2023 1.33 (1.08–1.62); 2025 1.52 (1.27–1.82). YRBS does not validate the injury profile; it is a separate PA–mental-health comparison. CIs are provisional because strata were not incorporated.

## Prior-work boundary
A 26-country, 87,269-person GSHS study already examined injury and psychosocial correlates and found no association between PA and any serious injury (OR 1.03, 95% CI 0.92–1.14). The present exploratory result concerns recurrent injury, later rounds and different samples; it is not a direct replication. Broad PA–injury novelty is therefore weak. See https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1003722

## Decision
Do not draft the manuscript yet. Stabilize the LCA, redo HBSC multinomial models with the full survey design, rerun GSHS using weight+stratum+PSU jointly, and keep YRBS as PA–sadness evidence only. Cross-sectional associations do not establish causality.