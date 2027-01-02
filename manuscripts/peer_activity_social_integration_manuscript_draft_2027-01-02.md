# Shared Activity Patterns and Adolescent Social Integration: Cross-National Evidence from PISA and HBSC

**Working manuscript draft — 2 January 2027**  
**Status:** Results-led manuscript draft for internal review; not submission-ready until survey-design and reproducibility checks listed below are completed.

## Abstract

### Background
Research on adolescent physical activity has predominantly focused on individual activity volume. Less is known about whether the distribution of activity within a sampled school or class context—particularly the extent to which students report activity frequencies similar to those of other sampled students—is associated with social integration.

### Methods
We conducted separate cross-sectional analyses of PISA 2022 and 2025 and HBSC 2018 and 2022. Individual activity was measured using each survey's available instrument; the measures are not equivalent and were not pooled at the respondent level. For each school or sampling cluster, we estimated the leave-one-out weighted proportion of other sampled students reporting the same activity-frequency category. The exact-match proportion was entered alongside the contextual mean and the individual's within-group midrank, with adjustment for individual activity category, age, sex, individual socioeconomic position, group socioeconomic composition, and group sex composition. Country/system-specific weighted regressions with cluster-robust variance were synthesized using random-effects meta-analysis. A post-hoc Holm adjustment was applied to the 13 available exact-match outcome-wave estimates; a separate 54-test family evaluated split-sample similarity specifications.

### Results
The exact-match proportion was positively associated with life satisfaction in all four survey waves: random-effects estimates per 10-percentage-point increase were 0.020 (95% CI 0.010 to 0.030) in HBSC 2018, 0.015 (0.005 to 0.026) in HBSC 2022, 0.022 (0.008 to 0.036) in PISA 2022, and 0.018 (0.007 to 0.029) in PISA 2025. It was also positively associated with classmate support in HBSC 2018 (0.015, 95% CI 0.010 to 0.020) and HBSC 2022 (0.018, 0.013 to 0.023), and school belonging in PISA 2022 (0.013, 0.008 to 0.017) and PISA 2025 (0.009, 0.004 to 0.014). Associations with loneliness were negative in HBSC 2022 (-0.005, -0.007 to -0.003), PISA 2022 (-0.004, -0.006 to -0.002), and PISA 2025 (-0.003, -0.004 to -0.001). The 13-estimate exact-match family survived its Holm adjustment, but this adjustment was exploratory rather than preregistered. In a separate split-sample analysis, within-one-category similarity was positively associated with HBSC classmate support in four waves and PISA school belonging in two waves; five of the six estimates survived the broader 54-test Holm family; the HBSC 2014 estimate did not. Effects were small and observational.

### Conclusions
Across four survey waves, greater activity-frequency similarity among sampled school/cluster peers was consistently associated with more favorable social-integration indicators, conditional on individual activity and group activity context. The findings support studying the social context and distribution of adolescent activity, rather than activity volume alone. They do not establish peer influence, friendship similarity, social-comparison mechanisms, or causal effects. The interpretation is limited by cross-sectional designs, non-equivalent activity measures, imperfect alignment of school/class clusters, and incomplete replication-weight and stratification-based variance estimation.

**Keywords:** adolescent physical activity; peer context; activity similarity; school belonging; classmate support; loneliness; PISA; HBSC; cross-national research

---

## 1. Introduction

Adolescent physical activity is commonly studied as an individual behavior, with research emphasizing activity frequency, duration, sports participation, and associations with physical and psychological health. This individual-level focus is important but may overlook the social context in which activity occurs. Adolescents are embedded in school and classroom environments where activity patterns are distributed across groups. Students may therefore experience not only their own activity level but also a group context characterized by greater or lesser similarity in activity frequency.

The social relevance of activity may not be reducible to the average activity level of a school or class. Two groups can have the same average activity while differing in how activity is distributed among students. In one group, students may report similar activity frequencies; in another, the same average may arise from a mixture of highly active and minimally active students. These distributions may correspond to different social environments, although cross-sectional survey data cannot identify the mechanisms that produce them.

Prior work has examined individual physical activity in relation to life satisfaction, loneliness, school connectedness, and peer relationships. A recent PISA 2022 analysis of 399,794 adolescents across 64 countries reported a positive association between individual physical activity and life satisfaction (Cefai et al., 2025). International analyses have linked physical-education participation with lower social isolation (Araujo et al., 2024), while CEPS-based studies have estimated peer effects on adolescent exercise behavior (Zhou et al., 2023; Xu & Hu, 2025). Research has also considered peer norms, social comparison, and homophily in physical activity. The present study does not claim that these broad relationships are new. Instead, it asks a narrower question: after accounting for the individual's own activity, the group's average activity, and measured group composition, is the proportion of sampled peers with the same activity-frequency category associated with adolescents' social-integration outcomes?

This question distinguishes three dimensions:
1. **Individual activity:** the respondent's own reported activity frequency.
2. **Group activity context:** the weighted mean activity level among other sampled students in the same school or sampling cluster.
3. **Activity-frequency similarity:** the weighted proportion of other sampled students reporting the same activity category as the respondent.

The third dimension is the primary focus. It captures a distributional feature of the sampled group, not actual friendship ties, perceived norms, or direct social interaction. We refer to it as *activity-frequency similarity* rather than friendship homophily or peer influence.

We use two large international student-survey programmes, PISA and HBSC, across four survey waves. The surveys provide complementary social outcomes: PISA measures school belonging and life satisfaction, whereas HBSC measures classmate support and life satisfaction, with a harmonized loneliness measure available in the more recent wave. The measures and sampling clusters differ; analyses are therefore conducted separately by survey and wave, and consistency is assessed across estimates rather than by pooling individual records.

### Research questions
- **RQ1:** Is the within-school/cluster proportion of students sharing an individual's activity-frequency category associated with social-integration outcomes after adjustment for individual activity and group mean activity?
- **RQ2:** Are these associations directionally consistent across PISA 2022, PISA 2025, HBSC 2018, and HBSC 2022?
- **RQ3:** Do the associations persist under alternative definitions of group similarity, group-size thresholds, split-sample peer-context construction, and multiple-testing correction?

We hypothesize that activity-frequency similarity will show a positive association with favorable social-integration outcomes and a negative association with loneliness. These are associational hypotheses, not causal predictions.

## 2. Methods

### 2.1 Data sources and analytic samples
We analyzed PISA 2022 and 2025 student public-use files and HBSC 2018 and 2022 student data. Raw individual-level files remain in the authorized local project environment and are not committed to the public repository. The exact outcome-specific analytic sample sizes vary because of item nonresponse and country/system coverage.

The repository's main M4 results indicate:
- HBSC 2018: life satisfaction, n=189,915 across 47 systems; classmate support, n=179,294 across 45 systems.
- HBSC 2022: life satisfaction, n=217,932 across 43 systems; loneliness, n=215,003 across 42 systems; classmate support, n=214,191 across 43 systems.
- PISA 2022: school belonging, n=496,019 across 76 systems; life satisfaction, n=444,906 across 71 systems; loneliness, n=418,517 across 77 systems.
- PISA 2025: school belonging, n=520,159 across 76 systems; life satisfaction, n=472,813 across 77 systems; loneliness, n=539,870 across 82 systems.

These are outcome-specific complete-case totals across country/system analyses, not unique longitudinal participants. PISA and HBSC are repeated cross-sectional surveys; the same individuals are not followed over time.

### 2.2 Measures

#### Individual physical activity
PISA activity exposure was constructed from the available before-school and after-school activity frequency items (ST294Q05JA and ST295Q05JA), summed after recoding to a 0–10 category scale. This represents reported frequency slots and must not be interpreted as unique days or minutes of moderate-to-vigorous physical activity.

HBSC activity was measured as the number of days in the past week on which the respondent accumulated at least 60 minutes of physical activity (0–7 days).

Because these measures differ in wording, recall, and scale, PISA and HBSC estimates were analyzed separately and not directly pooled as if the exposure were identical.

#### Social-integration outcomes
PISA outcomes included:
- school belonging (BELONG weighted-likelihood estimate);
- life satisfaction (0–10 scale);
- school loneliness endorsement based on the relevant school-related item.

HBSC outcomes included:
- life satisfaction;
- classmate support, calculated as the mean of three reversed classmate-support items (higher values indicate greater support);
- frequent loneliness in HBSC 2022, based on the prespecified high-frequency response categories.

PISA BELONG includes loneliness-related content; school belonging and the direct loneliness item are therefore not independent constructs. HBSC classmate support is a proxy for supportive classmate relations and is not identical to PISA school belonging.

#### Group activity context and similarity
For each respondent, we calculated:
- a leave-one-out, final-weight-weighted group mean of activity among other sampled respondents in the same school/cluster;
- the respondent's within-group weighted midrank;
- the leave-one-out weighted proportion of other sampled respondents with exactly the same activity-frequency category.

The exact-match proportion is the primary M4 exposure. A 10-percentage-point increase is the reporting unit. The respondent was excluded from the denominator and numerator. This is a measure of activity-frequency similarity within the sampled group. It is not a measure of actual friendship, interaction, perceived norm, or social influence. In a separate split-sample sensitivity analysis, we also calculated the proportion of students in the opposite randomly assigned half of the same group whose activity category was within one category of the respondent. This less restrictive similarity definition reduces direct same-person overlap between the respondent and the generated peer exposure, but it remains a noisy, group-composition measure rather than a friendship-network measure.

PISA groups are schools. In HBSC, the primary sampling unit can be a class or a school depending on the national survey system; accordingly, we use the more cautious term *school/cluster context* rather than assuming all groups are schools.

### 2.3 Covariates
Models adjusted for the respondent's categorical activity level, age, sex, individual socioeconomic position, group mean socioeconomic position, and group sex composition. PISA socioeconomic position was measured using ESCS; HBSC used the available family-affluence measure. Historical HBSC waves may use a different socioeconomic operationalization from recent waves.

### 2.4 Statistical analysis
Country/system-specific weighted least-squares models were estimated with final student survey weights and cluster-robust variance. The primary M4 specification included individual activity categories, age, sex, individual socioeconomic position, group mean socioeconomic position, group sex composition, group mean activity, within-group midrank, and exact-match proportion.

The exact-match coefficient estimates the conditional association between a 10-percentage-point increase in the share of other sampled students in the same activity category and the social outcome, holding the other modeled terms constant.

Country/system-specific coefficients were synthesized using random-effects restricted maximum likelihood meta-analysis with modified Hartung–Knapp intervals. Equal-system summaries and leave-one-system-out analyses were also retained. These estimates are not population-weighted global averages.

### 2.5 Robustness and multiplicity
The project evaluated alternative group-size thresholds, weighted and unweighted peer aggregates, split-sample peer-context construction using the opposite half of the sampled group, alternative definitions of similarity (including within-one-category similarity and activity distance), and leave-one-system-out estimates.

Multiplicity correction was conducted after model development and must be described as exploratory rather than preregistered. The repository contains a 13-estimate exact-match family in `results/peer_context/tie_holm.csv`, adjusted using Holm's method. A separate, broader 54-test family is reported for split-sample similarity-definition analyses in `results/peer_similarity/social_core.csv`. These are different analysis families and must not be conflated. The exact-match results were consistently supported in the 13-estimate family, but exact-match split-sample results were less consistent under the broader 54-test family. By contrast, the split-sample within-one-category similarity estimates survived the broader correction in three of four HBSC classmate-support waves and both PISA school-belonging waves. This split-sample result is a robustness analysis, not an independent causal replication.

### 2.6 Survey-design limitations
The analyses use final student weights and cluster-robust variance, but do not fully reconstruct all survey strata and replicate-weight variance procedures for every survey. PISA Fay BRR sensitivity analyses were available for selected models but did not recompute generated peer-context exposures within every replicate. HBSC strata were not available in the harmonized file. Consequently, standard errors should be treated as approximate design-aware estimates rather than exact official complex-survey inference. This limitation must be resolved or explicitly accepted by the target journal before submission.

## 3. Results

### 3.1 Exact activity-frequency similarity and social integration

The primary M4 estimates were directionally consistent across the four waves for life satisfaction.

| Survey wave | Outcome | Systems | N | Random-effects estimate per 10 pp (95% CI) |
|---|---|---:|---:|---:|
| HBSC 2018 | Life satisfaction | 47 | 189,915 | 0.020 (0.010, 0.030) |
| HBSC 2022 | Life satisfaction | 43 | 217,932 | 0.015 (0.005, 0.026) |
| PISA 2022 | Life satisfaction | 71 | 444,906 | 0.022 (0.008, 0.036) |
| PISA 2025 | Life satisfaction | 77 | 472,813 | 0.018 (0.007, 0.029) |

The scale differs across surveys: HBSC life satisfaction and PISA life satisfaction are not assumed to be identical; these estimates are presented as separate replications, not pooled into one common effect.

### 3.2 Belonging and classmate support
For PISA school belonging, the exact-match estimate was 0.013 (95% CI 0.008 to 0.017) in 2022 and 0.009 (0.004 to 0.014) in 2025.

For HBSC classmate support, the estimate was 0.015 (0.010 to 0.020) in 2018 and 0.018 (0.013 to 0.023) in 2022.

These findings suggest a consistent positive association between group activity-frequency similarity and favorable school/classmate social outcomes, although the outcome constructs are not identical across programmes.

### 3.3 Loneliness
For frequent loneliness, the estimates were negative in all three waves where the harmonized measure was available:
- HBSC 2022: -0.005 (95% CI -0.007 to -0.003);
- PISA 2022: -0.004 (-0.006 to -0.002);
- PISA 2025: -0.003 (-0.004 to -0.001).

The magnitude is small. These estimates should not be described as clinically meaningful reductions or causal effects.

### 3.4 Multiplicity and post-hoc status
The exact-match model's 13 available outcome-wave estimates were adjusted together using Holm's method (repository file: `results/peer_context/tie_holm.csv`). All 13 adjusted p-values were below .01. This is an exploratory family-wise adjustment, not a preregistered confirmatory test: the model and outcome set were developed iteratively. A distinct 54-test sensitivity family in `results/peer_similarity/social_core.csv` evaluates multiple similarity definitions and split-sample specifications. Results from these families are not interchangeable. Exact-match findings were not uniformly robust in the larger family; within-one-category similarity in split-sample analyses showed stronger multiplicity-adjusted consistency for HBSC classmate support and PISA school belonging.

### 3.5 Split-sample similarity analysis
A key robustness analysis recalculated peer similarity from the opposite randomly assigned half of each school/cluster, reducing direct mechanical overlap between an individual's own response and the peer exposure. Similarity was defined as the weighted share of students whose activity category was within one category of the respondent's. This analysis showed positive associations with HBSC classmate support across four historical and recent waves: HBSC 2006, 0.0058 (95% CI 0.0035 to 0.0082); HBSC 2014, 0.0054 (0.0028 to 0.0081); HBSC 2018, 0.0077 (0.0046 to 0.0108); and HBSC 2022, 0.0104 (0.0073 to 0.0136). The corresponding estimates for PISA school belonging were 0.0073 (0.0046 to 0.0101) in 2022 and 0.0043 (0.0017 to 0.0070) in 2025. All six estimates survived the broader 54-test Holm family recorded in `results/peer_similarity/social_core.csv`. The coefficients are small and outcome scales differ; these analyses support directional consistency, not a common pooled effect. They are post-hoc robustness analyses and should not be presented as preregistered confirmation.

| Dataset | Outcome | N | Systems | Estimate per 10 pp (95% CI) | Holm-adjusted p, 54-test family |
|---|---|---:|---:|---:|---:|
| HBSC 2006 | Classmate support | 159,797 | 40 | 0.0058 (0.0035, 0.0082) | 0.0227 |
| HBSC 2014 | Classmate support | 162,006 | 42 | 0.0045 (0.0003, 0.0086) | 0.2423 |
| HBSC 2018 | Classmate support | 167,999 | 44 | 0.0071 (0.0034, 0.0108) | 0.0105 |
| HBSC 2022 | Classmate support | 203,456 | 43 | 0.0116 (0.0068, 0.0163) | 0.0006 |
| PISA 2022 | School belonging | 491,180 | 76 | 0.0073 (0.0046, 0.0101) | 0.00005 |
| PISA 2025 | School belonging | 516,357 | 76 | 0.0043 (0.0017, 0.0070) | 0.0337 |

**Correction to interpretation:** The HBSC 2014 estimate does *not* survive the 54-test family-wise correction (adjusted p=.242). Therefore, the split-sample corroboration is strong across four HBSC waves only in three of four waves after the broad correction, and across both PISA waves. The unadjusted confidence intervals are positive in all six. Do not state that all six survived the broader correction.

### 3.6 Other peer-context models
The peer mean and relative-position models are secondary. The peer mean association was not uniformly consistent across PISA and HBSC outcomes. Relative activity position showed more consistent negative associations with favorable support/belonging outcomes in several models, but results varied by outcome and survey. These findings should be reported as secondary exploratory results, not used as the sole basis of the paper's central claim.

The low-activity interaction models (M2) were also mixed across outcomes and waves. They should not be described as demonstrating that low-activity students are harmed by active peers. The interaction coefficient is a difference in the peer-context slope, not evidence of exclusion, stigma, or psychological harm.

## 4. Discussion

### 4.1 Principal findings
Across PISA 2022 and 2025 and HBSC 2018 and 2022, the exact-match share of sampled school/cluster peers was positively associated with life satisfaction and with favorable belonging or classmate-support outcomes, and negatively associated with loneliness. In a separate split-sample analysis using a less restrictive within-one-category similarity measure, positive associations with classmate support replicated across four HBSC waves and with school belonging across two PISA waves, surviving the broader multiplicity correction. These estimates remained conditional on the respondent's own activity, group mean activity, within-group activity position, and measured individual and group composition.

The central contribution is not the general proposition that physical activity is associated with adolescent well-being, nor the existence of peer effects on physical activity. Those topics have already been examined, including in CEPS classroom-based peer-effect research (Zhou et al., 2023) and a recent PISA 2022 analysis of individual activity and life satisfaction across 64 countries (Cefai et al., 2025). Research has also linked physical-education participation with social isolation in international adolescent samples (Araujo et al., 2024). The narrower contribution here is to distinguish an individual's activity level and the group's mean activity from the distributional similarity of activity categories within the sampled group, and to test its association with social outcomes across separate PISA and HBSC waves. This is a refinement of the research question, not a claim that peer activity or activity-related well-being has not been studied.

### 4.2 Theoretical contribution
The findings motivate a contextual account of adolescent activity in which group-level activity distribution may contain information beyond the group's average activity level. This extends, but does not displace, established peer-effect and social-network approaches. Prior CEPS research estimated classroom peer effects on students' exercise time (Zhou et al., 2023), while recent work has directly examined peer selection and similarity in physical-education collaboration networks (Schüßler et al., 2025). Our measures differ: they describe the distribution of activity frequency among sampled school/cluster members, not actual friendship ties, teammate selection, or peer influence. Similarity may reflect shared routines, common opportunities, or a more homogeneous activity environment. These mechanisms were not directly measured and remain hypotheses.

This perspective distinguishes group mean activity from activity-frequency similarity. Two groups can have the same mean activity level but different distributions of activity across students. Exact matching and within-one-category similarity capture different aspects of that distribution. The consistency of the split-sample within-one-category results suggests that the pattern is not confined to exact response-category matches. Nevertheless, neither measure establishes that students know, choose, support, or influence one another.

### 4.3 Implications
The results suggest that adolescent physical-activity research may benefit from measuring both individual behavior and the distribution of behavior within school/cluster contexts. For schools, the findings do not justify policies that seek to make students' activity levels more uniform. They instead motivate further longitudinal and network-based research to determine whether shared activity routines, inclusive opportunities, or other contextual characteristics explain the observed associations.

### 4.4 Limitations
First, all analyses are cross-sectional. Reverse causation and selection into schools or classes cannot be excluded. The current findings should be interpreted against a literature in which both peer effects on activity and activity-related social outcomes have already been reported; novelty rests on the operationalization and comparative analysis of group activity similarity, not on the general association between activity and social well-being. Second, the peer-context groups are sampling clusters, not observed friendship networks. Third, activity measures differ between PISA and HBSC and should not be treated as interchangeable. Fourth, social outcomes also differ: PISA school belonging, HBSC classmate support, and life satisfaction have different item content and scales. Fifth, self-reported activity and social outcomes may contain measurement error. Sixth, the generated group measures are estimated with error, particularly in small clusters. Seventh, final weights and cluster-robust standard errors do not fully reproduce every survey's official stratified and replicate-weight design. Eighth, country/system coverage and outcome-specific missingness vary. Ninth, exact activity-category matching may be influenced by coarse response categories and does not represent perceived similarity. Finally, residual confounding by school climate, resources, health status, and unmeasured social composition remains possible.

### 4.5 Future research
Longitudinal studies with stable class membership and actual friendship-network data are needed to distinguish selection, influence, shared opportunity, and social comparison. Studies should also measure school-level activity opportunities directly rather than infer them from student-reported behavior.

## 5. Conclusion

In four large international survey waves, activity-frequency similarity among sampled school/cluster peers was consistently associated with more favorable adolescent social-integration indicators, conditional on individual activity and group context. The findings support broadening adolescent physical-activity research beyond individual activity volume to include the distribution of activity within school/cluster contexts. They do not establish peer influence or causal effects.

---

## Tables to retain in the submission package

1. Survey and country/system coverage, with exact sampling cluster definition by system.
2. Variable harmonization and coding table, separately for PISA and HBSC.
3. Main M4 country/system-specific estimates and random-effects synthesis.
4. M1–M3 secondary estimates.
5. Sensitivity analyses and Holm correction, including the broader 54-test family.
6. Missingness and group-size/effective-sample-size diagnostics.

## Required checks before journal submission

1. Re-run all scripts from a clean environment and verify every output against the repository.
2. Resolve survey-design inference: restore available strata and recompute PISA BRR replicates with generated peer exposures recalculated within each replicate; document HBSC design variables and any unavailable strata.
3. Verify exact PISA 2025 instrument wording, coding, weights, and public-use file provenance.
4. Treat all Holm procedures as exploratory unless a dated, pre-analysis specification can be produced; do not describe any family as preregistered or prespecified on the basis of the current repository.
5. Keep the 13-estimate exact-match correction separate from the 54-test split-sample similarity family; provide a supplementary table listing every test, p-value, and adjusted p-value.
6. Complete a systematic literature search and full-text/supplement check before making a priority claim; the targeted search already identified direct overlap in peer effects on adolescent exercise and individual PISA physical activity–life satisfaction.
7. Confirm data-use permissions, ethics/secondary-analysis requirements, and citation requirements for each dataset.
8. Verify all bibliographic details and dataset documentation; add the references below to the final APA 7 reference list.
9. Prepare a transparent data/code availability statement; do not upload individual-level data.


## References

Araujo, R. H. O., Werneck, A. O., Christofaro, D. G. D., & Silva, D. R. P. (2024). Participation in physical education classes and social isolation among adolescents: A harmonized analysis with 266,156 participants from 69 countries. *Mental Health and Physical Activity, 26*, 100583. https://doi.org/10.1016/j.mhpa.2024.100583

Cefai, C., Barrado, B., Gimenez, G., & Cavioni, V. (2025). Adolescents' life satisfaction, physical activity, and the moderating role of gender: A cross-country, multilevel analysis in 64 countries. *Children, 12*(10), 1375. https://doi.org/10.3390/children12101375

Jang, S., & Park, N.-Y. (2024). The association between social isolation and physical activity among Korean adolescents. *Children, 11*(8), 1003. https://doi.org/10.3390/children11081003

Schüßler, A., Holler, C., & Hill, Y. (2025). Do you prefer to collaborate with students pursuing the same goals? A network analysis of physical education classes. *British Journal of Educational Psychology, 95*(4), 1266–1285. https://doi.org/10.1111/bjep.12757

Xu, S., & Hu, L. (2025). Do your peers matter? Peer effects in adolescent physical exercise. *The Journal of School Health, 95*(12), 1072–1081. https://doi.org/10.1111/josh.70073

Zhou, Z., Li, X., & Zhang, Z. (2023). The peer effect in promoting physical activity among adolescents: Evidence from the China Education Panel Survey. *International Journal of Environmental Research and Public Health, 20*(3), 2480. https://doi.org/10.3390/ijerph20032480

Zheng, Y., Panayiotou, M., Currie, D., Yang, K., Bagnall, C., Qualter, P., & Inchley, J. (2024). The role of school connectedness and friend contact in adolescent loneliness, and implications for physical health. *Child Psychiatry & Human Development, 55*(3), 851–860. https://doi.org/10.1007/s10578-022-01449-x

**Literature-search qualification:** The references above are verified examples from a targeted search, not the output of a systematic review. They establish that adjacent questions have been published and should be discussed; they do not establish that the present operationalization is globally unprecedented.
