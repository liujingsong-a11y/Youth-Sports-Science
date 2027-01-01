# GSHS continuation: literature update and model correction (2027-01-02)

## New direct-overlap finding
Mallari et al. (2026), Journal of Physical Activity and Health, DOI 10.1123/jpah.2025-0791, analyzed Filipino GSHS waves 2011, 2015, and 2019. The paper reports that frequent active travel was associated with both:
- higher likelihood of loneliness; and
- lower likelihood of having no close friends.

This is a direct empirical example of the proposed "more friends but still lonely" pattern in GSHS. Therefore, the proposed discordance/paradox is not novel by itself. PubMed record: https://pubmed.ncbi.nlm.nih.gov/41679290/

## Established overlap
- 2015/2016 GSHS study (n=4,207): PE, physical activity, loneliness and few friends; sex-stratified association reported.
  https://pubmed.ncbi.nlm.nih.gov/26113429/
- dos Santos et al. (2021), DOI 10.1177/1359105320922298 (n=102,072 Brazil): PE, leisure activity, active commuting, loneliness and friend count.
  https://pubmed.ncbi.nlm.nih.gov/32493064/
- 79-country GSHS study (n=296,861): combined friend-count/loneliness social isolation and physical activity/sedentary behavior.
  https://pubmed.ncbi.nlm.nih.gov/37607660/
- Araujo et al. (2024), DOI 10.1016/j.mhpa.2024.100583 (n=266,156, 69 countries): PE frequency, friend count, loneliness, combined social isolation.
  https://www.sciencedirect.com/science/article/pii/S1755296624000085

## Important model correction
The primary four-profile model in `src/gshs/four_profile_missingness.R` has been changed to exclude overall MVPA (q49) from the primary adjustment set. Total MVPA may partly be downstream of PE and active commuting; conditioning on it can block part of the exposure association or introduce overadjustment. Age, sex, and hunger remain in the primary model. MVPA-adjusted estimates should be reported only as a clearly labeled sensitivity analysis, not the primary estimand.

## Estimand and interpretation
The PE × active-travel product coefficient in a linear probability model is an additive interaction in risk differences. It tests departure from additivity on the probability scale. It does not by itself establish biological/behavioral synergy, causal complementarity, or a policy effect. A multiplicative interaction (e.g., logistic model) is a different estimand and should be secondary.

## Four-profile model is not yet run
No raw GSHS `.dta` microdata are present in the repository or the current execution environment. No fresh four-profile coefficients, missingness estimates, sex interactions, or robustness results are available. The R script remains an unexecuted implementation draft and needs country-specific questionnaire/codebook validation (especially exposure item codes, weight, strata and PSU) before use.

## Research decision
The "social integration paradox" is no longer defensible as the novel contribution. The only candidate incremental analysis is a pre-specified PE × active-commuting additive interaction and its heterogeneity by sex and country, provided the exposure interaction is not already covered by the 2021 Brazil paper or other country-specific literature. A null or unstable interaction should trigger stopping this GSHS line. A positive interaction alone is not sufficient for top-tier novelty; the paper must demonstrate an important cross-national insight beyond the 2024 69-country PE paper.
