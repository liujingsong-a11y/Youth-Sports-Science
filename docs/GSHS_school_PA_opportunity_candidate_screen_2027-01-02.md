# GSHS candidate screening — physical activity education and school opportunity variables

Date: 2027-01-02
Status: screening memo only; no new microdata analysis or novel-idea approval.

## Official instrument facts
The WHO 2018 Core-Expanded physical activity module includes:
- sports teams in past 12 months;
- muscle-strengthening days in past 7 days;
- stretching days in past 7 days;
- average school-night sleep;
- taught how to develop a personal fitness plan;
- taught injury prevention during physical activity;
- taught benefits of physical activity;
- taught community opportunities for physical activity.
Source: https://cdn.who.int/media/docs/default-source/ncds/ncd-surveillance/gshs/2018-gshs-core-expanded-english.pdf

The 2021 Core-Expanded physical activity module includes:
- sports teams;
- stretching;
- short physical activity breaks during regular class time;
- after-school sports/games/exercise on school grounds;
- exposure to advertisements promoting physical activity;
- fitness-plan education;
- injury-prevention education;
- benefits-of-physical-activity education;
- community activity-opportunity education.
Source: https://cdn.who.int/media/docs/default-source/ncds/ncd-surveillance/gshs/gshs_core_expanded_questions_2021.pdf

GSHS is not a uniform global instrument: countries select at least six of ten core modules and may add expanded or country-specific items. Therefore these expanded items cannot be presumed available across the 13 project surveys. Source: https://www.who.int/teams/noncommunicable-diseases/surveillance/systems-tools/global-school-based-student-health-survey/questionnaire/

## Direct overlap / caution
- PE participation and physical activity have already been analyzed in 65 countries (n=206,417), and 50 LMICs (n=187,386): https://pubmed.ncbi.nlm.nih.gov/33335213/ and https://pmc.ncbi.nlm.nih.gov/articles/PMC9432058/
- School physical activity breaks and school-ground activity are not the same exposure as PE attendance; however, before claiming novelty, search school-based PA opportunity interventions and school environment literature outside GSHS.
- School-taught PA benefits / fitness planning / injury prevention are self-reported exposure to curricular content, not validated knowledge, skill acquisition, teaching quality, or intervention dose. Avoid calling them "health literacy" without a validated measure.
- Injury prevention teaching and injuries have a temporal-order problem: the past-12-month injury may precede current-school-year teaching. Cross-sectional association cannot estimate prevention efficacy.
- A WHO catalog example confirms the injury-prevention teaching variable in India Jaipur GSHS 2022 (4,147 valid, 152 invalid; yes 42.2%, no 57.8% among valid binary responses): https://extranet.who.int/ncdsmicrodata/index.php/catalog/984/variable/V278. This is a metadata example, not a representative prevalence estimate.

## Candidate ranking after this screen
1. School-provided PA opportunities (in-class movement breaks; after-school access to school grounds) and actual PA guideline attainment. Candidate only; likely more policy-actionable than knowledge-teaching questions. Need check exact cross-country literature and item coverage. The 2021 instrument includes both items.
2. PA education content and behavioral translation (fitness-plan education, benefits education, community opportunities) versus sports team participation, strength training, stretching, and guideline attainment. Potentially useful but measurement is coarse and subject to reverse interpretation; do not label as knowledge-to-behavior mechanism.
3. Injury-prevention education and severe sports-related injury. Lower priority due to temporal ambiguity, selective expanded-item availability, and previous GSHS injury literature.

## Pre-analysis literature gate
Before approval, retrieve and inspect full texts and supplements for:
- PE attendance and PA (65-country and 50-LMIC studies);
- school-based PA breaks / classroom movement breaks;
- after-school school-ground access and adolescent PA;
- school physical activity policies/opportunities and PA;
- GSHS injury and sports-related injury papers.
Build a matrix of exact exposure, outcome, countries/waves, design, and overlap. No idea is approved until the closest studies and their supplements are checked.

## Data coverage gate
For each of the 13 existing project surveys, inspect questionnaire, codebook, and microdata labels. Record:
- availability and coding of each expanded exposure;
- availability of q49 PA, q51 PE, weight, strata, PSU;
- raw and valid n, missingness, design effect / effective n where possible;
- whether the country sample is national or subnational.
Do not infer availability from the global WHO core-expanded template. Do not infer data file access from catalog listing.

## Recommended estimand if coverage and novelty pass
Primary exposure: two school opportunity items (movement breaks in regular classes; after-school activity on school grounds), analyzed separately and as a prespecified 0/1/2 opportunity count only if coding and meaning are harmonized.
Primary outcome: meeting PA guideline proxy (>=60 min/day on all 7 days), with continuous 0–7 active days secondary.
Comparators: PE frequency, sports-team participation, sex, age, hunger/food insecurity where appropriate.
Design: country-specific survey-weighted estimates; country random-effects meta-analysis; sex interaction; leave-one-country-out; harmonized complete-case and missingness sensitivity.
Interpretation: cross-sectional association, not causal policy effect. Distinguish school opportunity availability from actual participation.
Stop if fewer than a sufficient number of comparable national surveys have both exposure items and PA outcome, or if direct prior studies have already tested the same exposure-outcome estimand.

## Current decision
Do not approve the injury-prevention-education idea as the primary paper. Advance the school-opportunity variables to the next literature and coverage audit, not to outcome fishing. The PA education content idea remains a secondary candidate.
