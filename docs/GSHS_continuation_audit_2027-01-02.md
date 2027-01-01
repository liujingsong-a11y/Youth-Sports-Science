# GSHS continuation audit — corrected sample accounting and four-profile estimand

Date: 2027-01-02

## What was audited
Inspected the committed GSHS scripts and result files. This is a secondary audit of existing outputs, not a fresh run on microdata. The repository does not contain `data/raw/gshs`; the scripts expect locally held `.dta` files. No new four-profile coefficient is available.

## Correct sample accounting
The analysis README reports 13 surveys (2016–2023), 102,439 raw records, and 85,589 complete records on the analysis variables. Thus 16,850 records (16.45%) are excluded from complete-case analysis. The earlier 85,009 figure applies to 12 surveys eligible for a particular all-profile model, not the full complete-case inventory. Wallis & Futuna (2023) is excluded from some models by sparse exposure/friend/loneliness cells. The exact-support decomposition has 12 surveys and 31,600 retained exclusive-profile observations from 34,169 eligible exclusive-profile observations.

## Existing main estimand
The exact-support contrast is restricted to students with exactly one of:
- PE participation at least one day/week and no active travel; or
- active travel at least one day/week and no PE.

It is not a comparison of PE with active travel in the full student population, and it excludes both/neither profiles. The equal-survey joint favorable-outcome contrast is +5.292 percentage points (95% CI 1.646 to 8.938; Holm p=.0341). The friend-rich component is +4.392 pp (95% CI 1.284 to 7.499; Holm p=.0341); conditional non-loneliness among friend-rich participants is +0.900 pp (95% CI -1.400 to 3.200; Holm p=.407); their difference is +3.492 pp (95% CI -0.583 to 7.566; Holm p=.172). These outputs do not demonstrate component dominance or causal mediation.

## Additional interpretation from existing model inventory
- The existing parametric decomposition uses only 8 surveys because of sparse cell and convergence/rank requirements. It estimates +7.076 pp for the joint outcome, but neither decomposition component independently survives the reported multiplicity correction.
- The nonparametric exact-support result is more transparent, but its target population is the retained overlap population, not all GSHS students. Survey-specific retention is heterogeneous (mean 83.1%, range approximately 40.1%–100%).
- The README reports a stricter support estimate of +7.265 pp, an exact 0–7 MVPA-days sensitivity of +5.409 pp (Holm p=.0601), and a regular-participation threshold estimate of +2.140 pp (95% CI -1.257 to 5.437). These should be interpreted as threshold sensitivity, not dose-response evidence.
- The README reports 10/12 surveys positive for the exact-support joint outcome; do not claim all 12 are positive. Earlier conversational charts included country-specific estimates that should not be reused without verifying the exact CSV rows and labels.

## Literature overlap confirmed
1. dos Santos et al. (2021), DOI 10.1177/1359105320922298, used 102,072 Brazilian adolescents and examined PE, leisure physical activity, active commuting, loneliness, friend count, and social isolation.
2. Araujo et al. (2024), DOI 10.1016/j.mhpa.2024.100583, harmonized 266,156 adolescents from 69 countries and examined PE frequency, friend count, loneliness, and a combined social-isolation outcome.
3. Owen et al. (2024), DOI 10.1123/jpah.2024-0319, used longitudinal LSAC data (n=4,241) and latent sport-participation trajectories to study later loneliness, including team versus individual sport trajectories.

The current GSHS contribution is therefore not the general PE–social isolation association, not the use of friends and loneliness jointly, and not latent trajectory modelling. A defensible incremental contribution would require a distinct exposure contrast or effect-modification result not already covered by the 69-country paper, plus clear robustness.

## Four-profile analysis specification (not yet run)
Define the four mutually exclusive groups from harmonized weekly frequency items:
A: PE >=1 day and active travel >=1 day;
B: PE >=1 day and active travel =0;
C: PE =0 and active travel >=1 day;
D: PE =0 and active travel =0.

Estimate survey-weighted marginal prevalences and adjusted risk differences for:
- friend-rich outcome (>=3 close friends);
- frequent loneliness (most/always);
- joint favorable outcome (>=3 friends and not frequent loneliness).

Primary contrasts: A vs D (combined participation), B vs D (PE-only), C vs D (active-travel-only), and interaction contrast:
[p(A)-p(B)] - [p(C)-p(D)].
Do not interpret this interaction as synergy without checking additive and multiplicative scales. Use country-specific strata/PSU/weights, harmonized covariates, and a common complete-case definition. Pool country-specific contrasts with a random-effects meta-analysis and also show equal-survey estimates. Test sex interaction within each survey, then pool interaction estimates; do not pool raw student weights across countries as if there were one global sampling frame.

## Required quality gates before interpretation
1. Verify item labels, coding direction, and recall periods from each survey's questionnaire/codebook; harmonize travel-to/from-school and PE items.
2. Quantify missingness by exposure group, sex, age, country and outcome; compare complete-case estimates with a missingness-weight sensitivity or multiple-imputation approach only if defensible for the complex survey design.
3. Check PSU/stratum nesting, singleton strata handling, and degrees of freedom. The current custom Taylor-type sandwich should be independently validated against Stata/R survey package output for at least two country files.
4. Report survey-specific effective sample sizes, design effects, and confidence intervals. Sparse-cell exclusions must be explicit.
5. Use pre-specified contrasts and multiplicity control. Do not select the best-looking outcome or cutpoint post hoc.

## Decision
Proceed with the four-profile model only after raw data are restored locally and the quality gates are passed. If the interaction contrast is null or unstable, or the findings simply reproduce the 69-country paper, stop this particular GSHS line. Do not frame the existing decomposition as a proven “social integration paradox” or a causal mechanism.
