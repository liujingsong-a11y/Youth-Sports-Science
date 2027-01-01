# GSHS project: completed novelty and feasibility review

Date: 2027-01-02

## Executive decision
The current broad research question—physical activity / PE and adolescent social isolation measured by loneliness and friend count—is already substantially covered. The current GSHS result should not be framed as a new social-integration paradox. A narrowly defined PE × active-commuting interaction or four-profile comparison could be incremental, but its novelty and top-tier potential remain unproven until a fresh analysis shows a stable interaction beyond existing studies.

## Directly overlapping literature
1. Association between physical activity, participation in Physical Education classes, and social isolation in adolescents (2015/2016; GSHS; n=4,207). It already studies physical activity, PE participation, loneliness and few friends; sex-stratified findings were reported.
   - PubMed: https://pubmed.ncbi.nlm.nih.gov/26113429/
   - ScienceDirect: https://www.sciencedirect.com/science/article/pii/S0021755715000807
2. Dos Santos et al. (2021), Journal of Health Psychology, DOI 10.1177/1359105320922298; n=102,072 Brazilian adolescents. It directly includes PE, leisure-time physical activity, active commuting, friend count, loneliness and social isolation.
   - https://pubmed.ncbi.nlm.nih.gov/32493064/
3. Multi-country study (2023), Preventive Medicine, n=296,861 from 79 countries. It combines friend count and loneliness to measure social isolation, and relates isolation to physical activity and sedentary behavior. This already covers the proposed multidimensional social-isolation construct in a very large GSHS sample.
   - https://pubmed.ncbi.nlm.nih.gov/37607660/
4. Araujo et al. (2024), Mental Health and Physical Activity, DOI 10.1016/j.mhpa.2024.100583; n=266,156 from 69 countries/territories. It directly examines PE frequency and social isolation using friend count and loneliness, including a combined outcome and harmonized country meta-analysis.
   - https://www.sciencedirect.com/science/article/pii/S1755296624000085
5. Active commuting and PA/sedentary behavior in 277,833 adolescents across 80 countries (2021), DOI 10.1016/j.jsams.2020.12.002. It covers active commuting and physical activity in a large GSHS cross-national sample, though not the proposed social-outcome interaction.
   - https://pubmed.ncbi.nlm.nih.gov/33376077/

## Implications for novelty
- Not novel: PE vs no PE and loneliness/friend count.
- Not novel: PE frequency dose and combined social-isolation outcome.
- Not novel: active commuting and PA in GSHS.
- Not novel by itself: a composite of loneliness and friend count, or latent classes based only on those two variables.
- Potential incremental question: Does the joint occurrence of PE participation and active commuting show an additive association with social connection outcomes beyond the separate associations of each domain? Is this interaction robust across sex and national contexts?
- This is only a candidate incremental contribution. A four-profile exposure model is not automatically a top-tier contribution, and the exact exposure interaction may have been tested in country-specific literature not yet fully exhausted.

## Data access and execution status
- WHO catalog entries are public-use records, but the "Get Microdata" route presents terms that are accepted by continuing to retrieval. For the Argentina record, the terms include no redistribution, statistical/scientific aggregate reporting only, no re-identification/linkage, source citation, and sending WHO an electronic copy of publications. See https://extranet.who.int/ncdsmicrodata/index.php/catalog/866/get-microdata
- Country metadata can impose further conditions. Philippines 2019 and Thailand 2021 records require source acknowledgement, pre-publication sharing with WHO, an offer of co-authorship to the survey coordinator, and non-commercial/not-for-profit public-health use.
- This assistant cannot accept binding data-use terms on the user's behalf. The data retrieval page's interactive consent step was not submitted; no microdata were downloaded in this step.
- Raw microdata are not present in the repository or execution container. Therefore no new four-profile coefficients, missingness model, sex interactions, or robustness results are reported.
- The four-profile R script is an implementation draft and has not been run against actual country files. The q51 valid range was corrected to 1:6 based on the existing Python pipeline. It still requires per-country codebook validation before execution.

## Correct next analysis if the user elects to accept terms
1. Download only national files, not regional/subnational supplements. Exclude Rodrigues as a national country sample.
2. Confirm country-specific variable names and coding, including q50/q51 response scales, weight, strata, PSU, and item recall period.
3. Estimate survey-weighted risk differences for friend-rich, frequent loneliness, and joint favorable outcome across the four PE × active-travel groups.
4. Pre-specify the additive interaction: [p(PE=1, travel=1)-p(PE=1, travel=0)] - [p(PE=0, travel=1)-p(PE=0, travel=0)].
5. Fit loneliness as its own outcome without controlling for friend count in the primary model. Friend count is potentially downstream of activity and may induce post-treatment/collider bias if conditioned on.
6. Estimate sex interactions within surveys; summarize country-specific coefficients using random-effects meta-analysis and report equal-survey means separately. Do not pool country weights as if a single global sampling frame.
7. Missingness: compare complete-case vs appropriate multiple imputation or inverse-probability weighting; preserve survey design where feasible.
8. Sensitivity: exposure thresholds, loneliness cut-points, friend-count cut-points, country influence/leave-one-out, exclude non-national records, and no-MVPA-adjustment model.
9. Validate variance estimates against Stata svy or an independently coded R survey workflow for at least two surveys.

## Stop/go criterion
Proceed only if the interaction or a pre-specified contrast is stable, substantively meaningful, and demonstrably beyond the 69-country 2024 study. If the interaction is null, heterogeneous without explanation, or sensitive to one country/threshold, stop the GSHS line rather than add post-hoc classes or outcomes.
