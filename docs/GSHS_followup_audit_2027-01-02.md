# GSHS follow-up audit: model specification and novelty (2027-01-02)

## Scope
This is a repository/code/results audit, not a fresh execution of GSHS microdata. Raw country DTA files are not present in the repository and were not downloaded in this step. No new coefficients are claimed.

## Reconfirmed result from existing common-support output
The existing exact-covariate-support analysis reports an equal-survey contrast for the exclusive PE-only versus active-travel-only profiles:
- Joint outcome (>=3 close friends and non-frequent loneliness): +5.292 percentage points (95% CI 1.646 to 8.938; 12 surveys; 31,600 retained observations; Holm p=.0341).
- Friend-quantity component: +4.392 pp (95% CI 1.284 to 7.499; Holm p=.0341).
- Conditional non-loneliness among friend-rich students: +0.900 pp (95% CI -1.400 to 3.200; Holm p=.407).
- Difference between the two decomposition components: +3.492 pp (95% CI -0.583 to 7.566; Holm p=.172).
These are descriptive standardized associations, not mediation or causal effects. The two components are not statistically distinguishable.

## Code and interpretation audit
1. `discordance_exact_support.py` explicitly drops students with both exposures or neither exposure (`p != c`). Its contrast is therefore PE-only versus active-travel-only, not the population-level effect of PE versus commuting.
2. The main `social_discordance.py` specification retains all exposure combinations and estimates separate PE and active-travel terms. It should not be described as the same exclusive-profile estimand.
3. The decomposition conditions the loneliness component on having >=3 close friends. This is a descriptive conditional decomposition. Friendship quantity may itself be downstream of activity and may induce selection/collider bias; do not call it a mediator.
4. Common-support estimates depend on cut points for age, hunger, MVPA, and friend count. Retention is heterogeneous across surveys (mean weighted retention 83.1%, range about 40.1% to 100%). Report retained populations and avoid implying a global GSHS population estimate.
5. GSHS country/territory samples are separate cross-sectional surveys. Country-level average estimates do not establish temporal trends or causal national context effects.
6. Before further modelling, verify item labels and recall periods in every country file; retain the complex design variables and use survey-specific weights. Do not combine country weights as though they define one global probability sample.

## Literature overlap and novelty decision
The broad PE/physical-activity–loneliness/friend-count/social-isolation question is already directly studied:
- Dos Santos et al. (2021), DOI 10.1177/1359105320922298, studied 102,072 Brazilian adolescents and included PE, leisure activity, active commuting, loneliness, and number of friends.
- A harmonized 69-country analysis with 266,156 adolescents examined PE frequency, low friend count, loneliness, and a combined social-isolation outcome (DOI 10.1016/j.mhpa.2024.100583).
- A longitudinal Australian study has already used latent class trajectories of sport participation and loneliness (DOI can be verified from PubMed PMID 39304176).
Therefore, simply adding latent classes, repeating PE-dose models, or presenting friend-count/loneliness discordance as wholly novel is not defensible.

## Recommended next analysis
Rebuild exposure as four mutually exclusive groups using all eligible students:
A. PE and active travel; B. PE only; C. active travel only; D. neither.
Estimate survey-weighted contrasts for friend count, loneliness, and joint outcome with country-specific design-based uncertainty; test PE x active-travel interaction; report country heterogeneity and sex interaction. Use the same complete-case and common-support samples as sensitivity analyses. Do not condition the primary loneliness model on friend count. If the four-group estimates do not yield a stable and interpretable contrast beyond the 69-country literature, stop this GSHS line rather than add increasingly complex models.

## Decision
Current evidence supports a modest cross-survey association for the exclusive PE-only versus active-travel-only contrast, driven more clearly by friend quantity than by conditional loneliness. It does not support the proposed mechanism that sport improves objective social contact but fails to improve subjective loneliness, because the component difference is not significant and the decomposition is observational. The project is not yet ready to be framed as a top-tier novel contribution.
