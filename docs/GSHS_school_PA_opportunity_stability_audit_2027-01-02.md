# GSHS school-PA-opportunity stability audit (2027-01-02)

## Executive conclusion
No stable cross-national empirical result can currently be reported for the proposed school-opportunity idea. The existing Youth-Sports-Science GSHS inventory covers the prior PA/loneliness analysis and does not document the expanded school-opportunity items. Raw student microdata and country-level codebooks are not present in the repository. One concrete WHO GSHS student-level metadata record was verified for Solomon Islands 2023: after-school activity on school grounds (pa_afterschl), valid n=1,919, invalid n=76; 1,508 yes (78.6%), 411 no (21.4%). WHO explicitly warns these case counts are not population estimates. The 21.4% "no" group is not negligible but may limit precision; design-weighted prevalence and effective sample size remain unknown.

## Distinguish two WHO datasets
1. GSHS is a student-level school-based survey. Its 2021 Core-Expanded physical activity module asks whether teachers provided short activity breaks during class and whether the student was physically active on school grounds after school.
2. GSHPPS (Global School Health Policies and Practices Survey) is a school-policy/practice survey. It records school-level facilities, physical activity breaks/recess, sports clubs and sponsored teams. It is not interchangeable with student-level GSHS and cannot be linked to individual GSHS respondents without a shared school identifier and compatible sampling frame. Do not merge the two datasets as if they were one multilevel sample.

## Literature overlap
- 2024 school-environment meta-analysis included 18 studies and 340,749 participants; school-offered PE, school-organized extracurricular activities and encouragement to use sports facilities were associated with adolescent PA. DOI: 10.1016/j.ypmed.2025.108? (verify exact DOI from publisher before citation). Source: https://www.sciencedirect.com/science/article/pii/S0091743525000040
- 2024 Health & Place meta-analysis concluded school-based interventions have small positive effects overall, largest during school time, with no observed leisure-time effect. https://www.sciencedirect.com/science/article/pii/S1353829224001618
- 2024 secondary-school systematic review/meta-analysis found small or null effects for many school-based interventions and noted high heterogeneity and implementation limitations. DOI 10.1186/s40798-024-00688-7. https://pmc.ncbi.nlm.nih.gov/articles/PMC10933250/
- A 2022 systematic review of active breaks in secondary/high schools found only three eligible studies, with mixed effects on whole-day PA and sedentary behavior. https://pubmed.ncbi.nlm.nih.gov/35737219/
- Swedish study (n=1,139, 34 schools) examined school environment, organized break activities, activity breaks and accelerometer-measured PA. https://pubmed.ncbi.nlm.nih.gov/34639539/
- A 2021 review of classroom physical activity in high schools identifies a gap in adolescent classroom-intervention evidence, but that is intervention literature, not evidence that a cross-sectional GSHS student-reported item yields a novel association. https://pmc.ncbi.nlm.nih.gov/articles/PMC8776126/

## Interpretation
The broad claim "school activity opportunities are associated with adolescent PA" is already established and should be rejected as a novel contribution. A potentially narrower GSHS contribution is the distinction between:
- teacher-provided in-class movement breaks (school-provided opportunity), and
- the student's own after-school use of school grounds (realized participation/access).
These are conceptually different exposures and should not be collapsed into an unvalidated opportunity count. A potentially interesting but unconfirmed question is whether the two opportunity types have different associations with meeting the 60-min/day PA threshold, and whether their association differs by sex or socioeconomic disadvantage. This remains an incremental candidate, not a confirmed gap.

## Stability gates
Do not call an association stable unless all conditions are met:
1. At least 8-10 national GSHS surveys contain both items, PA-days outcome, sex/age, weights, strata and PSU with harmonizable coding.
2. Both exposure groups have adequate design-effective sample sizes in each survey; inspect weighted prevalence, unweighted cell counts and design effects.
3. Estimate country-specific survey-weighted risk differences for 7/7 active days and continuous 0-7 active days; report country estimates and random-effects meta-analysis, not a pooled raw-weight global regression.
4. Prespecify sex and socioeconomic interaction; avoid exploratory subgroup fishing.
5. Leave-one-country-out and alternative PA thresholds; account for multiple comparisons.
6. Confirm question wording and recall period across each country's actual questionnaire and data dictionary.
7. Compare estimates against a model including PE and sports-team participation to distinguish opportunity from existing organized sport access.
8. Missingness by sex, age and activity level; complete-case versus appropriate sensitivity.
9. Do not interpret cross-sectional associations as effects of school policy or intervention.

## Current decision
- The idea "school opportunity availability predicts PA" is too broad and overlaps established evidence.
- Do not approve as a paper until multi-country coverage is demonstrated.
- First candidate to check is the exact 2021 Core-Expanded student-level module; Solomon Islands 2023 provides a confirmed after-school school-ground item. The corresponding in-class break item and the same items in other project surveys remain unverified.
- If fewer than 8 comparable national GSHS surveys contain both items, abandon cross-national pooling and reconsider a single-country descriptive paper only if it adds a defensible theoretical or methodological contribution.
- No new regression, interaction, or meta-analysis has been run. The only numeric data point in this audit is the WHO catalog's unweighted case distribution for Solomon Islands pa_afterschl, not a weighted population estimate.
