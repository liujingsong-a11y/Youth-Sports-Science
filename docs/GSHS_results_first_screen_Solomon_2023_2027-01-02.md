# GSHS results-first screen: Solomon Islands 2023 available metadata

Date: 2027-01-02
Purpose: inspect observed WHO catalog distributions before approving any candidate idea.

## Verified WHO catalog data (unweighted case counts only)
Solomon Islands GSHS 2023 (SLB_2023_GSHS_v01):
- Physical activity (pa_days): valid 1,936 / invalid 59. 7 days >=60 min/day: 249/1,936 = 12.9%; 0 days: 410/1,936 = 21.2%. WHO catalog explicitly warns these are file case counts, not population estimates.
  https://extranet.who.int/ncdsmicrodata/index.php/catalog/992/variable/F1/V70
- PE attendance (pa_pe): valid 1,904 / invalid 91. 0 days: 651/1,904 = 34.2%; 5+ days: 579/1,904 = 30.4%.
  https://extranet.who.int/ncdsmicrodata/index.php/catalog/992/variable/V72
- Strength training (pa_strength): valid 1,967 / invalid 28. 0 days: 619/1,967 = 31.5%; 3+ days: (226+115+111+55+181)/1,967 = 35.1%.
  https://extranet.who.int/ncdsmicrodata/index.php/catalog/992/variable/V70
- After-school activity on school grounds (pa_afterschl): valid 1,919 / invalid 76. Yes 1,508/1,919 = 78.6%; No 411/1,919 = 21.4%.
  https://extranet.who.int/ncdsmicrodata/index.php/catalog/992/variable/V73

## Critical construct correction
The item pa_afterschl asks whether the student personally plays sports/games, exercises for fun, or is physically active on school grounds after school. It is NOT a measure of school-provided opportunity, school facility availability, or school policy. Therefore do not label it "school opportunity provision". It measures realized after-school on-campus activity, mixing access and participation.

The separate GSHPPS school-level item q6_18 ("physical activity breaks/recess provided") measures school practice, but it belongs to a different survey of school administrators. Do not combine it with GSHS student records absent a valid school-level linkage key and compatible sampling frame.
Example GSHPPS records:
- Morocco Fez 2023: https://extranet.who.int/ncdsmicrodata/index.php/catalog/987/variable/V266
- Jamaica St Catherine 2023: https://extranet.who.int/ncdsmicrodata/index.php/catalog/989/variable/V265
These are subnational administrative samples, not national student-level records.

## What the descriptive margins do and do not show
The Solomon Islands distributions show usable variation in PA, PE, strength training, and after-school activity. They establish single-variable feasibility in this survey. They do NOT establish associations among these variables because no cross-tabulation, microdata regression, survey weights, PSU/strata variance estimation, or effective sample-size analysis was run. The high 78.6% yes prevalence for after-school activity leaves a 21.4% no group; subgroup precision may be limited after design effects.

## Literature context
- A 2025 systematic review/meta-analysis of school environment and adolescent PA included 18 studies and 340,749 participants; school-offered PE, organized extracurricular activities, encouragement to use facilities, and facilities were associated with PA: https://www.sciencedirect.com/science/article/pii/S0091743525000040
- 2024 secondary-school intervention meta-analysis found school interventions often have null-to-small effects and implementation heterogeneity: https://link.springer.com/article/10.1186/s40798-024-00688-7
- A 2022 review of active breaks in secondary/high schools found only three eligible studies and mixed whole-day PA effects: https://pubmed.ncbi.nlm.nih.gov/35737219/
- 2026 meta-analysis of active breaks/physically active lessons (14 studies, 6,363 participants) addressed motivation, self-perception and attitudes, not the specific GSHS after-school item: https://www.sciencedirect.com/science/article/pii/S2211335526004183

## Decision
1. Do not approve "school-provided opportunity vs student uptake" using GSHS pa_afterschl; the exposure is mislabeled if interpreted as school provision.
2. Do not approve a cross-national paper based on one Solomon Islands descriptive table.
3. Current one-country margins are not a stable result and cannot support inferential claims.
4. To continue results-first, acquire/inspect authorized student microdata and country dictionaries for the other project surveys; calculate survey-weighted cross-tabs and models only after exact items are confirmed.
5. Candidate potentially testable within the Solomon Islands dataset: contrast strength-training frequency, PE attendance, and after-school on-campus activity in relation to PA guideline attainment. This is only a feasibility analysis and is likely incremental given the existing school-environment and adolescent PA literature. No novelty claim.
