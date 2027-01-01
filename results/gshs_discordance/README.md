# GSHS activity profiles and discordance between friendship and loneliness
Exploratory analyses, 2027-01-02. Data are not redistributed.

Run at repo root with private locally authorized GSHS DTA files under data/raw/gshs:
```bash
OPENBLAS_NUM_THREADS=1 python src/gshs/social_discordance.py
python src/gshs/discordance_sensitivity.py
OPENBLAS_NUM_THREADS=1 python src/gshs/discordance_decomposition.py
OPENBLAS_NUM_THREADS=1 python src/gshs/discordance_exact_support.py
```

## Data and definitions
13 surveys, 2016–2023, 102,439 raw records, 85,589 complete records age 13–17 (complete on PA, PE, walking/bicycling to/from school, age, sex, hunger, friends, loneliness, student kindness, strata, PSU, weight). 14,975 complete cases report frequent loneliness (most of the time/always) and 8,237 of these report 3+ close friends (55.0% unweighted; 55.8% mean of survey-weighted fractions). This is not a global prevalence estimate. Main PE/travel profiles: at least one day of PE vs no PE, at least one day of active travel vs no active travel. Not organized sports or equal activity minutes. Regular threshold: >=3 PE days vs <3, >=5 travel days vs <5, so its "exclusive" profiles differ from main and allow subthreshold other activity. PE and loneliness reference periods differ; q49 MVPA days is a coarse quantity measure.

## Initial models (all profiles)
Weighted linear probability models, age and MVPA categories, sex and hunger categories; profile interaction allows direct PE-only vs travel-only contrast; within PSU FE sensitivity. Stratified PSU Taylor-type sandwich, centered PSU scores within strata; singleton uncentered. Country random-effects mHK and equal survey summaries; Holm all coefficients per mode. 12 eligible surveys, 85,009 observations; Wallis & Futuna below minimum joint profile/friend cells. Profile within-PSU PE-only vs travel-only difference in joint 3+ friends and nonfrequent loneliness +6.108 pp [3.390,8.827], Holm .0114. 11/12 positive; conditional loneliness in friend-rich individuals contrast -3.071 pp [-5.503,-0.639] but Holm .323; friend richness interaction null. The direct association with the joint favorable outcome is not uniquely loneliness-specific.

## Decomposition
Joint probability = P(3+ friends|profile, C) × P(nonfrequent loneliness|3+ friends, profile, C).
Average four possible combinations over the same covariate target; symmetric two-order Shapley algebra partitions joint contrast into friend-rich probability and conditional nonlonely probability components. No causal mediation or measured friendship quality. Both main analyses use exclusive observed PE-only vs travel-only participants.
* Parametric: weighted logistic fits, age, sex, hunger and exact MVPA categories; conditional nonlonely model fit to friend-rich, standardized over all eligible exclusive participants. Taylor-type PSU influence includes weighted target-distribution and coefficient uncertainty (conditional on sample/cutoffs; singleton uncentered). Requires 5+ observations in all 8 exposure×friend×loneliness cells and full-rank/convergent model, giving 8 surveys / 29,878. Equal-survey joint contrast +7.076 pp [2.627,11.525], Holm .0424. Friend component +5.384 pp, conditional +1.692 pp; components do not individually survive Holm. Mean survey-weighted proportion outside propensity .1–.9 = 27.2%; strict propensity trim only four estimable surveys, no pooled claim.
* Nonparametric common support (focus): exact covariate cells of sex, age 13–15/16–17, hunger never/rarely vs sometimes/often/always, MVPA 0–2/3–4/5–7 days. At least 5 per exposure and >=3 friend-rich per exposure in each cell. Weighted empirical within-cell probabilities, standardized to retained combined cell distribution. Stratum/PSU influence conditional on cell retention; equal-survey mean and t interval across surveys, Holm 4 contrasts. 12 surveys, 31,600 / 34,169 eligible exclusive participants, mean survey-weight retention 83.1% (range 40.1–100%).
  - total +5.292 pp [1.646,8.938], Holm .0341, 10/12 positive.
  - friend quantity +4.392 pp [1.284,7.499], Holm .0341.
  - nonloneliness conditional on 3+ friends +0.900 pp [-1.400,3.200], Holm .407.
  - direct component difference +3.492 pp [-0.583,7.566], Holm .172. No evidence that one component statistically dominates.
  - stricter support +7.265 pp [3.730,10.800], Holm .00405; exact 0–7 MVPA days +5.409 pp [1.071,9.748], Holm .0601; regular threshold +2.140 pp [-1.257,5.437], not significant. At least one friend +4.575 pp [1.871,7.280], Holm .0134, but relative decomposition changes.
  - exclude Argentina +5.099 pp [1.083,9.114]; later six surveys +5.496 pp [0.153,10.838], earlier six +5.088 pp [-2.062,12.238] (descriptive, different countries, not longitudinal replication).

Observational cross-sections, self-report, unmeasured confounding, conditional selection/collider risks (friend count and activity dose potentially downstream); frequent loneliness is not clinical diagnosis. Domain-specific PA intensity/duration, individual trajectories, team membership not measured. Missingness and sparse support exclude survey cases; not global representative.
## Literature and novelty
Dos Santos et al. (2021), DOI 10.1177/1359105320922298, compared PE, leisure PA, active commuting and loneliness/friend quantity in 102,072 Brazilian students; direction overlaps. 2024 harmonized GSHS 69-country study DOI 10.1016/j.mhpa.2024.100583 directly examines PE and social isolation in 266,156 adolescents. Exact direct profile decomposition potentially distinct but component dominance and higher attendance contrast not robust. Do not promote as a top-journal causal result; no exhaustive proof of novelty. Check original data-use conditions and institutional secondary analysis exemption before publication.
